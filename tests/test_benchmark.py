"""The benchmark, the stress command, and how processors are put to work.

The benchmark measures speed and memory and nothing else, and the table in the
README is built from its files and from nothing else. These tests hold both:
the words that say what a measurement is, and the rule that the README's table
is exactly what the files in ``benchmarks/`` give.

The tests that run the pipeline need BLAST+ on PATH and skip without it. They
use a workload of a few thousand reads, not one of the real ones.
"""

import contextlib
import io
import json
import os
import sys
import tempfile
import unittest
from unittest import mock

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)

from tests.test_constraints import claims_in  # noqa: E402
from virusmapper import cli  # noqa: E402
from virusmapper.core import benchmark, blast, hostfilter, tools  # noqa: E402

CATALOGUE = os.path.join(REPO, "testdata", "catalogue")
BENCHMARKS = os.path.join(REPO, "benchmarks")
TABLE_START = "<!-- benchmark-table:start -->"
TABLE_END = "<!-- benchmark-table:end -->"


def has_blastn():
    return tools.find("blastn").available and tools.find("makeblastdb").available


def run_cli(*argv):
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = cli.main(list(argv))
    return code, out.getvalue(), err.getvalue()


def a_record(seconds=(100.0, 40.0, 50.0), label="Lab desktop 2", size_gb=1.0,
             measured="2026-12-30T08:00:00-05:00"):
    passes = []
    for (key, name), value in zip(benchmark.PASSES, seconds):
        passes.append({"key": key, "name": name, "seconds": value, "reads": 3921568,
                       "stages": {"dedup": 1.0, "search": value - 1.0},
                       "peak_memory_mb": {"virusmapper": 900.0, "search_programs": 1500.0}})
    return {
        "benchmark_version": benchmark.BENCHMARK_VERSION,
        "what_this_is": benchmark.SPEED_ONLY, "label": label, "where": "own computer",
        "measured_at": measured, "virusmapper": "2.0.0.dev0",
        "tools": {"blastn": "blastn: 2.16.0+", "makeblastdb": "makeblastdb: 2.16.0+"},
        "machine": {"system": "Linux", "system_name": "Linux Mint 22", "processor": "Some CPU",
                    "logical_processors": 8, "memory_gb": 15.6},
        "workload": {"name": "standard", "size_gb": size_gb, "seed": benchmark.SEED},
        "passes": passes,
    }


class ThreadingTests(unittest.TestCase):
    """More processors only help if BLAST+ is told to share the queries out."""

    def setUp(self):
        tools._query_threading.clear()
        self.addCleanup(tools._query_threading.clear)

    def with_version(self, version):
        found = tools.ExternalTool("blastn", path="/somewhere/blastn", version=version)
        return (mock.patch.object(tools.shutil, "which", return_value="/somewhere/blastn"),
                mock.patch.object(tools, "find", return_value=found))

    def test_versions_are_read_from_what_blast_prints(self):
        self.assertEqual(tools.version_tuple("blastn: 2.12.0+"), (2, 12, 0))
        self.assertEqual(tools.version_tuple("blastn: 2.17.0+"), (2, 17, 0))
        self.assertIsNone(tools.version_tuple(None))
        self.assertIsNone(tools.version_tuple("no version here"))

    def test_one_thread_or_none_adds_nothing(self):
        which, find = self.with_version("blastn: 2.16.0+")
        with which, find:
            self.assertEqual(tools.thread_arguments(None), [])
            self.assertEqual(tools.thread_arguments(1), [])
            self.assertEqual(tools.threading_used(None), "one processor")

    def test_several_threads_share_the_queries_on_a_blast_that_can(self):
        which, find = self.with_version("blastn: 2.12.0+")
        with which, find:
            self.assertEqual(tools.thread_arguments(8), ["-num_threads", "8", "-mt_mode", "1"])
            self.assertEqual(tools.threading_used(8), "by query")

    def test_an_older_blast_is_given_the_thread_count_alone(self):
        which, find = self.with_version("blastn: 2.10.1+")
        with which, find:
            self.assertEqual(tools.thread_arguments(8), ["-num_threads", "8"])
            self.assertEqual(tools.threading_used(8), "by database")

    def test_sharing_the_database_is_asked_for_by_leaving_the_mode_out(self):
        which, find = self.with_version("blastn: 2.16.0+")
        with which, find:
            self.assertEqual(tools.thread_arguments(8, by_query=False), ["-num_threads", "8"])
            self.assertEqual(tools.threading_used(8, by_query=False), "by database")
            self.assertEqual(tools.threading_used(1, by_query=False), "one processor")

    @staticmethod
    def sequence_file(path, megabases):
        """A stand-in for a ``.nsq`` file: four bases to a byte."""

        with open(path, "wb") as handle:
            handle.truncate(int(megabases * 1e6 / 4))

    def test_the_size_of_a_database_is_read_from_its_sequence_files(self):
        with tempfile.TemporaryDirectory() as work:
            stem = os.path.join(work, "db")
            self.assertIsNone(tools.database_megabases(stem))
            self.sequence_file(stem + ".nsq", 1)
            self.assertAlmostEqual(tools.database_megabases(stem), 1.0)
            # A database in volumes is the sum of them.
            volumes = os.path.join(work, "big")
            self.sequence_file(volumes + ".00.nsq", 2)
            self.sequence_file(volumes + ".01.nsq", 1)
            self.assertAlmostEqual(tools.database_megabases(volumes), 3.0)
            # A neighbour whose name only starts the same is another database.
            self.sequence_file(os.path.join(work, "db2.nsq"), 40)
            self.sequence_file(os.path.join(work, "db.old.nsq"), 40)
            self.assertAlmostEqual(tools.database_megabases(stem), 1.0)
            self.assertIsNone(tools.database_megabases(os.path.join(work, "gone", "db")))

    def test_the_search_shares_reads_below_the_measured_size_and_the_database_above(self):
        self.assertTrue(tools.search_shares_queries(0.03))
        self.assertTrue(tools.search_shares_queries(3.9))
        self.assertFalse(tools.search_shares_queries(tools.QUERY_THREADING_BELOW_MB))
        self.assertFalse(tools.search_shares_queries(113.0))
        # A size that cannot be read is treated as large: sharing the database
        # is the way that is never slower than one thread.
        self.assertFalse(tools.search_shares_queries(None))

    def test_the_search_chooses_by_size_and_the_host_step_shares_the_reads(self):
        which, find = self.with_version("blastn: 2.16.0+")
        with tempfile.TemporaryDirectory() as work, which, find:
            small, large = os.path.join(work, "small"), os.path.join(work, "large")
            self.sequence_file(small + ".nsq", 1)
            self.sequence_file(large + ".nsq", 113)
            on_small = blast.DiscontiguousMegablast(small, threads=4).argv("q.fasta", "o.tsv")
            on_large = blast.DiscontiguousMegablast(large, threads=4).argv("q.fasta", "o.tsv")
            host = hostfilter.argv(large, "q.fasta", "o.tsv", threads=4)
            alone = blast.DiscontiguousMegablast(small).argv("q.fasta", "o.tsv")
        self.assertEqual(on_small[-4:], ["-num_threads", "4", "-mt_mode", "1"])
        self.assertEqual(on_large[-2:], ["-num_threads", "4"])
        self.assertNotIn("-mt_mode", on_large)
        self.assertEqual(host[-4:], ["-num_threads", "4", "-mt_mode", "1"])
        self.assertNotIn("-num_threads", alone)
        self.assertNotIn("-mt_mode", alone)


@unittest.skipUnless(has_blastn(), "BLAST+ not on PATH")
class SameAnswerTests(unittest.TestCase):
    """How the threads are shared changes the time and not one byte of the answer."""

    def test_sharing_the_reads_and_sharing_the_database_write_the_same(self):
        from virusmapper.core import pipeline

        reads = os.path.join(REPO, "testdata", "reads")
        tables, shared = [], []
        with tempfile.TemporaryDirectory() as work:
            # The demo catalogue is far below the limit, so it shares the reads;
            # a limit of nothing makes the same search share the database.
            for limit in (tools.QUERY_THREADING_BELOW_MB, 0.0):
                with mock.patch.object(tools, "QUERY_THREADING_BELOW_MB", limit):
                    result = pipeline.run(
                        r1=os.path.join(reads, "demo_divergent_R1.fastq.gz"),
                        r2=os.path.join(reads, "demo_divergent_R2.fastq.gz"),
                        database=CATALOGUE, output_root=os.path.join(work, str(limit)),
                        threads=4)
                with open(os.path.join(result.directory, "demo_divergent_R1_hits.jsonl"),
                          "rb") as handle:
                    tables.append(handle.read())
                with open(os.path.join(result.directory, "run_manifest.json"),
                          encoding="utf-8") as handle:
                    shared.append(json.load(handle)["resources"]["threads_shared"])
        can = tools.supports_query_threading()
        self.assertEqual(shared, ["by query" if can else "by database", "by database"])
        self.assertEqual(tables[0], tables[1])
        self.assertTrue(tables[0])

    def test_four_threads_write_what_one_thread_writes(self):
        from virusmapper.core import pipeline

        reads = os.path.join(REPO, "testdata", "reads")
        tables = []
        with tempfile.TemporaryDirectory() as work:
            for threads in (None, 4):
                result = pipeline.run(
                    r1=os.path.join(reads, "demo_positive_R1.fastq.gz"),
                    r2=os.path.join(reads, "demo_positive_R2.fastq.gz"),
                    database=CATALOGUE, output_root=os.path.join(work, str(threads)),
                    threads=threads)
                with open(os.path.join(result.directory, "demo_positive_R1_hits.jsonl"),
                          "rb") as handle:
                    tables.append(handle.read())
                with open(os.path.join(result.directory, "run_manifest.json"),
                          encoding="utf-8") as handle:
                    shared = json.load(handle)["resources"]["threads_shared"]
                self.assertIn(shared, ("one processor", "by query", "by database"))
                self.assertEqual(shared == "one processor", threads is None)
        self.assertEqual(tables[0], tables[1])
        self.assertTrue(tables[0])


class MachineTests(unittest.TestCase):
    def test_the_computer_is_described_without_naming_it_or_its_user(self):
        import getpass
        import socket

        facts = benchmark.machine()
        self.assertEqual(sorted(facts), [
            "architecture", "graphics_card_used", "logical_processors", "memory_gb",
            "platform", "processor", "python", "system", "system_name"])
        self.assertIs(facts["graphics_card_used"], False)
        self.assertGreaterEqual(facts["logical_processors"], 1)
        self.assertTrue(facts["processor"])
        text = json.dumps(facts).lower()
        host = socket.gethostname().lower()
        if len(host) > 3:
            self.assertNotIn(host, text)
        try:
            user = getpass.getuser().lower()
        except Exception:  # no user database in some containers
            user = ""
        if len(user) > 4:
            self.assertNotIn(user, text)

    def test_memory_is_reported_where_the_system_says_it(self):
        memory = benchmark.machine()["memory_gb"]
        if sys.platform.startswith(("linux", "darwin", "win")):
            self.assertIsNotNone(memory)
            self.assertGreater(memory, 0.2)

    def test_a_run_on_a_github_machine_says_so(self):
        with mock.patch.dict(os.environ, {"GITHUB_ACTIONS": "true", "ImageOS": "ubuntu24"}):
            self.assertEqual(benchmark.where_measured(), "GitHub-hosted runner (ubuntu24)")
        with mock.patch.dict(os.environ, {}, clear=True):
            self.assertEqual(benchmark.where_measured(), "own computer")


class TableTests(unittest.TestCase):
    def test_times_are_written_for_people(self):
        self.assertEqual(benchmark.clock(7.26), "7.3 s")
        self.assertEqual(benchmark.clock(75.4), "1 min 15 s")
        self.assertEqual(benchmark.clock(3725), "1 h 02 min")
        self.assertEqual(benchmark.clock(None), "not measured")

    def test_a_row_holds_only_what_its_file_holds(self):
        row = benchmark.table_rows([a_record()])[0]
        self.assertEqual(len(row), len(benchmark.TABLE_HEAD))
        self.assertEqual(row[0], "Lab desktop 2<br>Some CPU<br>Linux Mint 22; own computer")
        hosted = a_record(label="GitHub-hosted runner, ubuntu-latest")
        hosted["where"] = "GitHub-hosted runner (ubuntu26)"
        self.assertEqual(benchmark.table_rows([hosted])[0][0],
                         "GitHub-hosted runner, ubuntu-latest<br>Some CPU<br>Linux Mint 22")
        self.assertEqual(row[1], "8")
        self.assertEqual(row[2], "15.6 GB")
        self.assertEqual(row[3], "3.9 million (1 GB)")
        self.assertEqual(row[4:7], ("1 min 40 s", "40.0 s", "50.0 s"))
        self.assertEqual(row[7], "1.5 GB")
        # Where the search programs' memory could not be read, the figure is
        # VirusMAPPER's alone and the row says so.
        partial = a_record()
        for entry in partial["passes"]:
            entry["peak_memory_mb"]["search_programs"] = None
        self.assertEqual(benchmark.table_rows([partial])[0][7], "900 MB<br>VirusMAPPER only")
        self.assertEqual(row[8], "2026-12-30<br>VirusMAPPER 2.0.0.dev0<br>BLAST+ 2.16.0+")

    def test_no_measurement_gives_a_line_saying_so_and_no_numbers(self):
        lines = benchmark.table_markdown([])
        self.assertEqual(lines, ["*No measurement has been recorded yet.*"])

    def test_the_table_has_one_line_per_measurement(self):
        lines = benchmark.table_markdown([a_record(), a_record(label="Laptop")])
        self.assertEqual(len(lines), 4)
        self.assertTrue(lines[0].startswith("| Computer |"))

    def test_only_benchmark_files_are_loaded_and_smaller_workloads_come_first(self):
        with tempfile.TemporaryDirectory() as work:
            for name, record in (("b.json", a_record(size_gb=10.0, label="big")),
                                 ("a.json", a_record(size_gb=1.0, label="small")),
                                 ("other.json", {"something": "else"})):
                with open(os.path.join(work, name), "w", encoding="utf-8") as handle:
                    json.dump(record, handle)
            with open(os.path.join(work, "broken.json"), "w", encoding="utf-8") as handle:
                handle.write("{not json")
            loaded = benchmark.load(work)
        self.assertEqual([record["label"] for record in loaded], ["small", "big"])

    def test_the_summary_says_what_a_measurement_is_and_states_no_performance_claim(self):
        text = benchmark.summary(a_record())
        self.assertIn(benchmark.SPEED_ONLY, text)
        self.assertIn("Graphics card: not used", text)
        self.assertEqual(claims_in(text), [])
        self.assertEqual(claims_in(benchmark.__doc__), [])


class CommittedMeasurementsTests(unittest.TestCase):
    """The README's table is what ``benchmarks/`` gives, to the character."""

    def test_every_committed_file_is_a_measurement_with_its_three_passes(self):
        records = benchmark.load(BENCHMARKS)
        names = [name for name in os.listdir(BENCHMARKS) if name.endswith(".json")]
        self.assertEqual(len(records), len(names), "a file in benchmarks/ is not a measurement")
        for record in records:
            with self.subTest(file=record["file"]):
                self.assertEqual(record["what_this_is"], benchmark.SPEED_ONLY)
                self.assertEqual([entry["key"] for entry in record["passes"]],
                                 [key for key, _name in benchmark.PASSES])
                self.assertEqual(record["workload"]["seed"], benchmark.SEED)
                self.assertIs(record["machine"]["graphics_card_used"], False)
                for entry in record["passes"]:
                    self.assertGreater(entry["seconds"], 0)
                    self.assertGreater(entry["reads"], 0)

    def test_the_readme_table_is_built_from_those_files_and_nothing_else(self):
        with open(os.path.join(REPO, "README.md"), encoding="utf-8") as handle:
            readme = handle.read()
        self.assertEqual(readme.count(TABLE_START), 1)
        self.assertEqual(readme.count(TABLE_END), 1)
        between = readme.split(TABLE_START, 1)[1].split(TABLE_END, 1)[0].strip().splitlines()
        self.assertEqual(between, benchmark.table_markdown(benchmark.load(BENCHMARKS)),
                         "run `python scripts/make_benchmark_table.py`")

    def test_the_readme_says_these_are_speed_measurements_only(self):
        with open(os.path.join(REPO, "README.md"), encoding="utf-8") as handle:
            readme = " ".join(handle.read().split())
        self.assertIn("speed and memory", readme)
        self.assertIn("virusmapper benchmark", readme)


@unittest.skipUnless(has_blastn(), "BLAST+ not on PATH")
class RunTests(unittest.TestCase):
    """The whole benchmark, on a workload of a few thousand reads."""

    @classmethod
    def setUpClass(cls):
        cls.work = tempfile.mkdtemp(prefix="vm_bench_")
        with mock.patch.dict(benchmark.WORKLOADS, {"tiny": {"size_gb": 0.002, "about": ""}}), \
                mock.patch.object(benchmark, "BACKGROUND_MB", 0.2):
            cls.record = benchmark.run("tiny", out_dir=cls.work, label="A test", threads=2)

    @classmethod
    def tearDownClass(cls):
        import shutil

        shutil.rmtree(cls.work, ignore_errors=True)

    def test_three_passes_are_timed_by_stage(self):
        record = self.record
        self.assertEqual([entry["key"] for entry in record["passes"]],
                         ["one_processor", "all_processors", "all_processors_host"])
        self.assertEqual([entry["threads"] for entry in record["passes"]], [1, 2, 2])
        self.assertEqual([entry["host_database"] for entry in record["passes"]],
                         [False, False, True])
        for entry in record["passes"]:
            self.assertGreater(entry["seconds"], 0)
            self.assertIn("dedup", entry["stages"])
            self.assertIn("search", entry["stages"])
            self.assertIn("report", entry["stages"])
            self.assertEqual(entry["reads"], record["passes"][0]["reads"])
        self.assertIn("host", record["passes"][2]["stages"])
        self.assertGreater(record["passes"][2]["reads_removed_as_host"], 0)
        self.assertEqual(record["passes"][0]["reads_removed_as_host"], 0)

    def test_one_small_file_is_left_and_the_reads_are_gone(self):
        self.assertEqual(os.listdir(self.work), [os.path.basename(self.record["path"])])
        with open(self.record["path"], encoding="utf-8") as handle:
            on_disk = json.load(handle)
        self.assertEqual(on_disk["label"], "A test")
        self.assertEqual(on_disk["what_this_is"], benchmark.SPEED_ONLY)
        self.assertEqual(on_disk["workload"]["seed"], benchmark.SEED)
        self.assertNotIn("path", on_disk)
        self.assertEqual(benchmark.load(self.work)[0]["label"], "A test")

    def test_an_unknown_workload_is_refused(self):
        with self.assertRaises(benchmark.BenchmarkError):
            benchmark.run("enormous", out_dir=self.work)


@unittest.skipUnless(has_blastn(), "BLAST+ not on PATH")
class StressCommandTests(unittest.TestCase):
    def test_the_command_writes_the_set_and_says_what_to_run_next(self):
        with tempfile.TemporaryDirectory() as work:
            code, out, _err = run_cli(
                "stress", "--out", work, "--size-gb", "0.002", "--virus-only-gb", "0.001",
                "--background-mb", "0.2")
            self.assertEqual(code, 0)
            names = sorted(os.listdir(work))
        self.assertEqual(names, [
            "stress_background.fasta", "stress_mixed_R1.fastq", "stress_mixed_R2.fastq",
            "stress_truth.json", "stress_virus_only_R1.fastq", "stress_virus_only_R2.fastq"])
        self.assertIn("written by a program", out)
        self.assertIn("makeblastdb -in", out)
        self.assertIn("virusmapper run --r1", out)
        self.assertIn("--host-db", out)
        self.assertEqual(claims_in(out), [])

    def test_a_request_the_disk_cannot_hold_is_an_error_not_a_traceback(self):
        with tempfile.TemporaryDirectory() as work:
            code, _out, err = run_cli("stress", "--out", work, "--size-gb", "1e9")
        self.assertEqual(code, 1)
        self.assertIn("Not done. ", err)
        self.assertNotIn("Traceback", err)


if __name__ == "__main__":
    unittest.main()
