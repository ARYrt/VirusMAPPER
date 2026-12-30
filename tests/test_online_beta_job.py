"""The online beta's job: what one run does with somebody's files.

S3 is replaced by a folder, so nothing here needs AWS or boto3. The runs that
search need BLAST+ on PATH and skip without it.
"""

import contextlib
import gzip
import importlib.util
import io
import json
import os
import shutil
import signal
import subprocess
import sys
import tempfile
import time
import unittest
import zipfile
from unittest import mock

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)

from tests.test_constraints import claims_in, has_blastn  # noqa: E402
from virusmapper.core import constraints  # noqa: E402

JOB = os.path.join(REPO, "online_beta", "job")
READS = os.path.join(REPO, "testdata", "reads")
CATALOGUE = os.path.join(REPO, "testdata", "catalogue")
RUN_ID = "run-0123456789"

_module = importlib.util.spec_from_file_location(
    "online_beta_worker", os.path.join(JOB, "worker.py"))
worker = importlib.util.module_from_spec(_module)
_module.loader.exec_module(worker)


class FolderStore:
    """S3, as a folder. Remembers the order of writes and deletions."""

    def __init__(self, root):
        self.root = root
        self.events = []

    def path(self, key):
        return os.path.join(self.root, *key.split("/"))

    def put(self, role, data):
        path = self.path("uploads/%s/%s" % (RUN_ID, role))
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "wb") as handle:
            handle.write(data)

    def download(self, key, path):
        shutil.copyfile(self.path(key), path)

    def upload(self, path, key, content_type):
        target = self.path(key)
        os.makedirs(os.path.dirname(target), exist_ok=True)
        shutil.copyfile(path, target)
        self.events.append(("put", key.rsplit("/", 1)[-1]))

    def delete(self, key):
        os.remove(self.path(key))
        self.events.append(("delete", key.rsplit("/", 1)[-1]))

    def result(self, name):
        with open(self.path("results/%s/%s" % (RUN_ID, name)), "rb") as handle:
            return handle.read()

    def uploads_left(self):
        folder = self.path("uploads/" + RUN_ID)
        return sorted(os.listdir(folder)) if os.path.isdir(folder) else []


def read(path):
    with open(path, "rb") as handle:
        return handle.read()


def fastq(count=4, name="SECRETNAME", base="A"):
    return "".join("@%s%d\n%s\n+\n%s\n" % (name, i, base * 60, "I" * 60)
                   for i in range(count)).encode()


def job_spec(files, catalogue="demo"):
    return worker.parse_spec(json.dumps({
        "id": RUN_ID, "catalogue": catalogue,
        "files": [{"role": role, "name": name} for role, name in files]}))


class JobTestCase(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.work = os.path.join(folder.name, "work")
        os.makedirs(self.work)
        self.store = FolderStore(os.path.join(folder.name, "s3"))
        previous = signal.getsignal(signal.SIGTERM)
        self.addCleanup(signal.signal, signal.SIGTERM, previous)
        path = os.pathsep.join(filter(None, [REPO, os.environ.get("PYTHONPATH")]))
        patch = mock.patch.dict(os.environ, {"PYTHONPATH": path, "THREADS": "1"})
        patch.start()
        self.addCleanup(patch.stop)

    def execute(self, spec, **options):
        log = io.StringIO()
        with contextlib.redirect_stdout(log):
            outcome = worker.execute(spec, self.store, CATALOGUE, workdir=self.work, **options)
        self.log = log.getvalue()
        return outcome

    def assertCleanFailure(self, outcome, spec):
        self.assertEqual(outcome["status"], "failed")
        self.assertEqual(self.store.uploads_left(), [])
        self.assertEqual(self.store.events[-1], ("put", "outcome.json"))
        self.assertEqual(json.loads(self.store.result("outcome.json")), outcome)
        self.assertEqual(os.listdir(self.work), [])
        for name in list(spec["files"].values()) + ["SECRETNAME", self.work]:
            self.assertNotIn(name, outcome["message"])
            self.assertNotIn(name, self.log)


class SpecTests(unittest.TestCase):
    def test_a_name_is_only_ever_a_file_name(self):
        cases = {
            "../../etc/passwd": "passwd",
            "C:\\data\\leaf 1.fastq.gz": "leaf_1.fastq.gz",
            "--out=x.fastq": "out_x.fastq",
            "...": "r1", "": "r1", None: "r1", "\u00f1\n;rm": "rm",
        }
        for given, expected in cases.items():
            self.assertEqual(worker.safe_name(given, "r1"), expected)
        long = worker.safe_name("a" * 500 + ".fastq", "r1")
        self.assertTrue(len(long) <= 100 and long.endswith(".fastq"))

    def test_bad_specifications_are_refused(self):
        good = {"id": RUN_ID, "catalogue": "demo", "files": [{"role": "r1", "name": "a"}]}
        worker.parse_spec(json.dumps(good))
        reference = {"role": "reference", "name": "b"}
        for change in (
            {"id": "../../x"}, {"id": ""}, {"files": []}, {"catalogue": "/etc"},
            {"catalogue": "own"}, {"files": good["files"] + [reference]},
            {"files": good["files"] * 2}, {"files": [{"role": "../r1", "name": "a"}]},
        ):
            with self.assertRaises(ValueError, msg=str(change)):
                worker.parse_spec(json.dumps(dict(good, **change)))

    def test_the_tool_gets_no_credentials(self):
        with mock.patch.dict(os.environ, {
                "AWS_CONTAINER_CREDENTIALS_RELATIVE_URI": "/x", "ECS_AGENT_URI": "y",
                "JOB_SPEC": "{}", "BUCKET": "b"}):
            env = worker.child_environment()
        self.assertFalse([k for k in env if k.startswith(("AWS_", "ECS_"))])
        self.assertNotIn("JOB_SPEC", env)
        self.assertEqual(env["BLAST_USAGE_REPORT"], "false")

    def test_messages_make_no_claim(self):
        text = " ".join([worker.FINISHED, worker.STOPPED, worker.UNEXPECTED]
                        + [message for _needle, _code, message in worker.KNOWN_ERRORS])
        self.assertEqual(claims_in(text), [])
        for word in ("infect", "diagnos", "healthy", "virus-free"):
            self.assertNotIn(word, text.lower())

    def test_running_out_of_memory_is_named(self):
        for code, text in ((-9, ""), (1, "error: blastn exited with status -9: no message"),
                           (1, "MemoryError")):
            self.assertEqual(worker.explain(code, text).code, "out_of_memory")


class RefusalTests(JobTestCase):
    """Files that are refused before the tool starts. No BLAST+ needed."""

    def refuse(self, data, expected, **options):
        self.store.put("r1", data)
        spec = job_spec([("r1", "grower_field.fastq.gz")])
        outcome = self.execute(spec, **options)
        self.assertCleanFailure(outcome, spec)
        self.assertIn('"code": "%s"' % expected, self.log)

    def test_a_gzip_bomb_is_stopped_at_the_cap(self):
        self.refuse(gzip.compress(b"\0" * (30 << 20)), "too_large_unpacked",
                    max_unpacked=2 << 20)

    def test_a_file_that_is_not_fastq(self):
        self.refuse(b"%PDF-1.7 SECRETNAME", "not_fastq")

    def test_a_damaged_gzip(self):
        self.refuse(gzip.compress(fastq(200))[:-20], "gzip_damaged")

    def test_an_empty_file(self):
        self.refuse(b"", "file_empty")

    def test_the_cap_counts_the_files_together(self):
        one = fastq(20)
        self.store.put("r1", one)
        self.store.put("r2", gzip.compress(one))
        spec = job_spec([("r1", "a_field.fastq"), ("r2", "b_field.fastq.gz")])
        outcome = self.execute(spec, max_unpacked=int(len(one) * 1.5))
        self.assertCleanFailure(outcome, spec)
        self.assertIn("too_large_unpacked", self.log)

    def test_a_missing_upload_is_our_problem_and_says_so(self):
        spec = job_spec([("r1", "grower_field.fastq")])
        with mock.patch.object(self.store, "delete"):
            outcome = self.execute(spec)
        self.assertEqual(outcome["message"], worker.UNEXPECTED)

    @unittest.skipUnless(has_blastn(), "BLAST+ is not on PATH")
    def test_a_malformed_record_is_explained_without_quoting_it(self):
        # The tool's own message quotes the header. It must not travel.
        self.store.put("r1", fastq(2) + b"SECRETNAME broken\nACGT\n+\nIIII\n")
        spec = job_spec([("r1", "grower_field.fastq")])
        outcome = self.execute(spec)
        self.assertCleanFailure(outcome, spec)
        self.assertIn("fastq_malformed", self.log)


@unittest.skipUnless(os.name == "posix", "SIGTERM is how AWS stops a container")
class StopTests(JobTestCase):
    def test_the_time_limit_still_deletes_the_upload(self):
        self.store.put("r1", fastq())
        spec = job_spec([("r1", "grower_field.fastq")])
        beat = os.path.join(self.work, "..", "beat")
        search = "import sys, time\nwhile True:\n    open(sys.argv[1], 'a').write('.')\n" \
                 "    time.sleep(0.05)\n"
        tool = ("import subprocess, sys\n"
                "subprocess.run([sys.executable, '-c', sys.argv[1], sys.argv[2]])\n")
        real = subprocess.Popen

        def stand_in(_argv, **options):
            # The tool, with a blastn of its own running, when AWS says stop.
            process = real([sys.executable, "-c", tool, search, beat], **options)
            deadline = time.time() + 20
            while not os.path.exists(beat) and time.time() < deadline:
                time.sleep(0.05)
            sender = real([sys.executable, "-c",
                           "import os, signal; os.kill(%d, signal.SIGTERM)" % os.getpid()])
            self.addCleanup(sender.wait)
            return process

        started = time.time()
        with mock.patch.object(worker.subprocess, "Popen", stand_in):
            outcome = self.execute(spec)
        self.assertLess(time.time() - started, 45)
        self.assertCleanFailure(outcome, spec)
        self.assertEqual(outcome["message"], worker.STOPPED)
        beats = os.path.getsize(beat)
        self.assertGreater(beats, 0)
        time.sleep(0.5)
        self.assertEqual(os.path.getsize(beat), beats, "the search was left running")


@unittest.skipUnless(has_blastn(), "BLAST+ is not on PATH")
class RunTests(JobTestCase):
    def put_sample(self, sample):
        for number, role in ((1, "r1"), (2, "r2")):
            self.store.put(role, read(os.path.join(
                READS, "demo_%s_R%d.fastq.gz" % (sample, number))))
        return [("r1", "leaf 7_R1.fastq.gz"), ("r2", "leaf 7_R2.fastq.gz")]

    def summary(self):
        return json.loads(self.store.result("summary.json"))

    def assertFinished(self, outcome):
        self.assertEqual(outcome["status"], "finished", self.log)
        self.assertEqual(self.store.uploads_left(), [])
        self.assertEqual(self.store.events[-1], ("put", "outcome.json"))
        self.assertEqual(os.listdir(self.work), [])

    def test_a_run_against_the_demo_catalogue(self):
        spec = job_spec(self.put_sample("positive"))
        self.assertFinished(self.execute(spec))
        summary = self.summary()
        self.assertEqual(
            {v["reference"]: v["call"] for v in summary["viruses"]},
            {"NC_001616.1": "detected", "NC_011620.1": "detected"})
        self.assertEqual(summary["viruses_total"], 2)
        self.assertEqual(summary["run"]["sample"], "leaf_7_R1")
        self.assertIn("EPPO PM 7/151", summary["report_text"])
        self.assertEqual(self.store.result("report.txt").decode(), summary["report_text"])
        with zipfile.ZipFile(io.BytesIO(self.store.result("results.zip"))) as archive:
            names = archive.namelist()
        for ending in ("report.txt", "run_manifest.json", "_summary.tsv", "_consensus.fasta"):
            self.assertTrue([n for n in names if n.endswith(ending)], ending)

    def test_a_divergent_match_keeps_its_caveat(self):
        self.assertFinished(self.execute(job_spec(self.put_sample("divergent"))))
        virus = self.summary()["viruses"][0]
        self.assertEqual(virus["call"], "weak")
        self.assertIn("ref_below_species_demarcation", virus["flags"])
        self.assertTrue(virus["confirmation_required"])

    def test_nothing_reported_is_a_finished_run(self):
        self.assertFinished(self.execute(job_spec(self.put_sample("negative"))))
        self.assertEqual(self.summary()["viruses"], [])

    def test_a_gzipped_fasta_of_ones_own(self):
        files = self.put_sample("positive")
        self.store.put("reference", gzip.compress(read(
            os.path.join(CATALOGUE, "sequences.fasta"))))
        self.assertFinished(self.execute(
            job_spec(files + [("reference", "mine.fa.gz")], "own")))
        summary = self.summary()
        self.assertEqual(summary["catalogue"]["catalogue_class"], "custom")
        self.assertIn("NC_001616.1", [v["reference"] for v in summary["viruses"]])

    def test_a_genbank_file_of_ones_own(self):
        with open(os.path.join(CATALOGUE, "sequences.fasta")) as handle:
            sequence = "".join(handle.read().split(">")[1].split("\n")[1:]).lower()
        record = ["LOCUS       MINE01 %d bp RNA linear VRL 01-JAN-2020" % len(sequence),
                  "DEFINITION  a test record.", "ACCESSION   MINE01", "VERSION     MINE01.1",
                  "FEATURES             Location/Qualifiers",
                  "     source          1..%d" % len(sequence), "ORIGIN"]
        for start in range(0, len(sequence), 60):
            row = sequence[start:start + 60]
            record.append("%9d %s" % (start + 1, " ".join(
                row[i:i + 10] for i in range(0, len(row), 10))))
        self.store.put("reference", ("\n".join(record) + "\n//\n").encode())
        files = self.put_sample("positive")
        self.assertFinished(self.execute(job_spec(files + [("reference", "mine.gb")], "own")))
        self.assertEqual(self.summary()["catalogue"]["record_count"], 1)

    def test_a_reference_in_another_format_is_explained(self):
        files = self.put_sample("positive")
        self.store.put("reference", b"SECRETNAME,ACGT\n")
        spec = job_spec(files + [("reference", "grower_table.csv")], "own")
        outcome = self.execute(spec)
        self.assertCleanFailure(outcome, spec)
        self.assertIn("reference_format", self.log)

    def test_summary_tells_nothing_the_constraints_forbid(self):
        self.execute(job_spec(self.put_sample("positive")))
        text = self.store.result("summary.json").decode()
        self.assertEqual(claims_in(text), [])
        self.assertIn(constraints.SCOPE[:40], text)


class ImageTests(unittest.TestCase):
    """The image definition is not built here, so its inputs are checked."""

    def test_everything_copied_exists_and_is_let_through(self):
        with open(os.path.join(JOB, "Dockerfile"), encoding="utf-8") as handle:
            lines = handle.read().splitlines()
        with open(os.path.join(JOB, "Dockerfile.dockerignore"), encoding="utf-8") as handle:
            allowed = {line[1:].strip() for line in handle if line.startswith("!")}
        sources = {line.split()[1] for line in lines if line.startswith("COPY ")}
        self.assertEqual(sources, allowed)
        for source in sources:
            self.assertTrue(os.path.exists(os.path.join(REPO, source)), source)
        self.assertIn("USER worker", lines)


if __name__ == "__main__":
    unittest.main()
