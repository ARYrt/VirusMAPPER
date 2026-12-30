"""``--host-db`` subtracts host reads, and says exactly what it removed.

The option was once accepted, written into the run manifest and then ignored:
a run looked host-filtered and was not. These tests pin the behaviour so that
cannot come back, and pin the direction of its mistakes: a read is removed only
when it is plainly host, because a virus read removed by mistake is a missed
detection.

The end-to-end tests need BLAST+ on PATH and skip without it.
"""

import json
import os
import random
import shutil
import subprocess
import sys
import tempfile
import unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)

from virusmapper.core import hostfilter, pipeline, report, seqio  # noqa: E402

TESTDATA = os.path.join(REPO, "testdata")
READS = os.path.join(TESTDATA, "reads")
PVY, PVX = "NC_001616.1", "NC_011620.1"


def has_blastn():
    from virusmapper.core import tools

    return tools.find("blastn").available and tools.find("makeblastdb").available


def touch(path):
    with open(path, "w", encoding="utf-8"):
        pass


class ResolveTests(unittest.TestCase):
    """What counts as a host database is decided before a run starts."""

    def setUp(self):
        self.directory = tempfile.mkdtemp(prefix="virusmapper-host-")
        self.addCleanup(shutil.rmtree, self.directory, ignore_errors=True)

    def test_a_stem_resolves_to_itself(self):
        stem = os.path.join(self.directory, "potato")
        touch(stem + ".nin")
        self.assertEqual(hostfilter.resolve(stem), stem)

    def test_one_of_the_database_files_resolves_to_the_stem(self):
        stem = os.path.join(self.directory, "potato")
        touch(stem + ".nin")
        touch(stem + ".nsq")
        self.assertEqual(hostfilter.resolve(stem + ".nsq"), stem)

    def test_a_directory_holding_one_database_resolves_to_it(self):
        stem = os.path.join(self.directory, "potato")
        touch(stem + ".nin")
        self.assertEqual(hostfilter.resolve(self.directory), stem)

    def test_a_multi_volume_database_is_one_database(self):
        for name in ("potato.00.nin", "potato.01.nin", "potato.nal"):
            touch(os.path.join(self.directory, name))
        self.assertEqual(hostfilter.resolve(self.directory),
                         os.path.join(self.directory, "potato"))

    def test_a_directory_holding_two_databases_is_refused_by_name(self):
        for name in ("potato.nin", "tomato.nin"):
            touch(os.path.join(self.directory, name))
        with self.assertRaises(hostfilter.HostDatabaseError) as caught:
            hostfilter.resolve(self.directory)
        self.assertIn("potato", str(caught.exception))
        self.assertIn("tomato", str(caught.exception))

    def test_a_fasta_is_refused_with_the_command_that_builds_one(self):
        fasta = os.path.join(self.directory, "potato.fasta")
        with open(fasta, "w", encoding="utf-8") as handle:
            handle.write(">chr1\nACGT\n")
        with self.assertRaises(hostfilter.HostDatabaseError) as caught:
            hostfilter.resolve(fasta)
        self.assertIn("makeblastdb", str(caught.exception))

    def test_a_missing_path_is_refused(self):
        with self.assertRaises(hostfilter.HostDatabaseError):
            hostfilter.resolve(os.path.join(self.directory, "nothing-here"))

    def test_a_bad_host_database_stops_the_run_before_anything_is_written(self):
        out = os.path.join(self.directory, "results")
        with self.assertRaises(hostfilter.HostDatabaseError):
            pipeline.run(
                r1=os.path.join(READS, "demo_positive_R1.fastq.gz"),
                database=os.path.join(TESTDATA, "catalogue"),
                output_root=out,
                host_db=os.path.join(self.directory, "nothing-here"),
            )
        self.assertFalse(os.path.exists(out))


class ThresholdTests(unittest.TestCase):
    """A read is removed only when its host alignment is long and close."""

    def table(self, *rows):
        directory = tempfile.mkdtemp(prefix="virusmapper-host-")
        self.addCleanup(shutil.rmtree, directory, ignore_errors=True)
        path = os.path.join(directory, "host.tsv")
        with open(path, "w", encoding="utf-8") as handle:
            for row in rows:
                handle.write("\t".join(str(field) for field in row) + "\n")
        return path

    def test_a_close_full_length_alignment_is_host(self):
        self.assertEqual(hostfilter.host_ids(self.table(("SEQ_1", 99.3, 100, 1e-70))),
                         {"SEQ_1"})

    def test_a_distant_alignment_is_not_host(self):
        """Below the identity floor: it resembles the host, it is not the host."""

        self.assertEqual(hostfilter.host_ids(self.table(("SEQ_1", 85.0, 100, 1e-30))), set())

    def test_a_short_alignment_is_not_host(self):
        """A third of a read matching the host is how a chimera or an
        endogenous element looks. The read stays in."""

        self.assertEqual(hostfilter.host_ids(self.table(("SEQ_1", 100.0, 35, 1e-20))), set())

    def test_a_weak_alignment_is_not_host(self):
        self.assertEqual(hostfilter.host_ids(self.table(("SEQ_1", 95.0, 90, 1e-3))), set())

    def test_the_thresholds_are_applied_here_and_not_only_by_blastn(self):
        argv = hostfilter.argv("host", "reads.fasta", "out.tsv")
        self.assertEqual(argv[argv.index("-perc_identity") + 1], str(hostfilter.MIN_IDENTITY))
        self.assertEqual(argv[argv.index("-qcov_hsp_perc") + 1],
                         str(hostfilter.MIN_QUERY_COVERAGE))
        self.assertEqual(argv[argv.index("-task") + 1], "megablast")

    def test_a_missing_table_removes_nothing(self):
        self.assertEqual(hostfilter.host_ids("/nonexistent/host.tsv"), set())

    def test_the_report_line_is_never_silent(self):
        self.assertEqual(report.host_line({}),
                         "host subtraction: none (no --host-db given)")
        line = report.host_line({"host_subtraction": {
            "name": "potato", "reads_removed": 750, "reads_kept": 250}})
        self.assertEqual(line, "host subtraction: 750 of 1000 reads (75.0%) removed against potato")


@unittest.skipUnless(has_blastn(), "BLAST+ not on PATH")
class HostSubtractionTests(unittest.TestCase):
    """Runs over the bundled samples, with one of the demo genomes cast as host.

    Calling Potato virus X "the host" is a device: it gives a sample in which
    half the reads are known to be host and half are known not to be.
    """

    @classmethod
    def setUpClass(cls):
        cls.directory = tempfile.mkdtemp(prefix="virusmapper-host-")
        cls.catalogue = os.path.join(cls.directory, "catalogue")
        shutil.copytree(os.path.join(TESTDATA, "catalogue"), cls.catalogue,
                        ignore=shutil.ignore_patterns("sequences.n??"))
        genomes = dict(
            (name.split()[0], sequence)
            for name, sequence in seqio.read_fasta(os.path.join(cls.catalogue, "sequences.fasta"))
        )
        rng = random.Random(20261230)
        unrelated = "".join(rng.choice("ACGT") for _ in range(20000))
        cls.hosts = {
            "pvx": cls.make_host("pvx-as-host", {PVX: genomes[PVX]}),
            "pvy": cls.make_host("pvy-as-host", {PVY: genomes[PVY]}),
            "both": cls.make_host("both-as-host", {PVX: genomes[PVX], PVY: genomes[PVY]}),
            "unrelated": cls.make_host("unrelated", {"HOST_1": unrelated}),
        }

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.directory, ignore_errors=True)

    @classmethod
    def make_host(cls, name, sequences):
        fasta = os.path.join(cls.directory, name + ".fasta")
        with open(fasta, "w", encoding="utf-8") as handle:
            for identifier, sequence in sequences.items():
                handle.write(">%s\n%s\n" % (identifier, sequence))
        stem = os.path.join(cls.directory, name)
        subprocess.run(["makeblastdb", "-in", fasta, "-dbtype", "nucl", "-out", stem],
                       check=True, capture_output=True)
        return stem

    def run_sample(self, sample, host=None):
        out = tempfile.mkdtemp(prefix="virusmapper-host-out-", dir=self.directory)
        return pipeline.run(
            r1=os.path.join(READS, sample + "_R1.fastq.gz"),
            r2=os.path.join(READS, sample + "_R2.fastq.gz"),
            database=self.catalogue, output_root=out,
            host_db=self.hosts[host] if host else None,
        )

    @staticmethod
    def calls(result):
        return {record["reference"]: record["call"] for record in result.payload["viruses"]}

    def test_host_reads_are_removed_and_never_reach_the_virus_search(self):
        """The regression: with --host-db, the host's reads must be gone."""

        without = self.run_sample("demo_positive")
        self.assertEqual(self.calls(without), {PVY: "detected", PVX: "detected"})

        result = self.run_sample("demo_positive", host="pvx")
        calls = self.calls(result)
        self.assertEqual(calls[PVY], "detected")
        self.assertNotEqual(calls.get(PVX), "detected")

        host = result.payload["run"]["host_subtraction"]
        total = result.payload["run"]["total_reads"]
        self.assertEqual(host["reads_removed"] + host["reads_kept"], total)
        # Half the sample was simulated from the genome cast as host, at 97%
        # identity to it. Nearly all of that half goes; never more than it.
        self.assertGreater(host["reads_removed"], 0.45 * total)
        self.assertLessEqual(host["reads_removed"], 0.50 * total)

        def reads(run, reference):
            for record in run.payload["viruses"]:
                if record["reference"] == reference:
                    return record["reads"]["total"]
            return 0

        # The filter is conservative on purpose, so the least similar reads of
        # the "host" get through. What reaches the virus search is a remnant.
        self.assertLess(reads(result, PVX), 0.10 * reads(without, PVX))

    def test_the_reads_that_are_not_host_are_untouched(self):
        without = self.run_sample("demo_positive")
        result = self.run_sample("demo_positive", host="pvx")
        pvy = {record["reference"]: record for record in result.payload["viruses"]}[PVY]
        before = {record["reference"]: record for record in without.payload["viruses"]}[PVY]
        self.assertEqual(pvy["reads"]["total"], before["reads"]["total"])
        self.assertEqual(pvy["coverage"], before["coverage"])
        # RPM is per million reads of the sample, not of what survived the
        # filter, so removing host reads must not inflate it.
        self.assertEqual(pvy["reads"]["rpm"], before["reads"]["rpm"])

    def test_the_manifest_records_what_was_subtracted_against_what(self):
        result = self.run_sample("demo_positive", host="pvx")
        with open(os.path.join(result.directory, "run_manifest.json"), encoding="utf-8") as handle:
            manifest = json.load(handle)
        host = manifest["host_database"]
        self.assertEqual(host["name"], "pvx-as-host")
        self.assertEqual(host["parameters"], hostfilter.parameters())
        self.assertGreater(host["sequences_removed"], 0)
        self.assertTrue(host["files"])
        self.assertTrue(all(entry["sha256"].startswith("sha256:") for entry in host["files"]))
        stages = {stage["name"]: stage for stage in manifest["stages"]}
        self.assertEqual(stages["host"]["dropped"], host["sequences_removed"])
        self.assertEqual(stages["host"]["out"], host["sequences_kept"])
        self.assertEqual(stages["search"]["in"], host["sequences_kept"])
        flags = {flag["flag"]: flag for flag in manifest["flags"]}
        self.assertEqual(flags["host_reads_subtracted"]["count"], host["reads_removed"])
        self.assertNotIn("host_filter_skipped", flags)

    def test_the_report_says_what_was_removed(self):
        result = self.run_sample("demo_positive", host="pvx")
        text = report.render_text_report(result.payload)
        self.assertIn("removed against pvx-as-host", text)
        self.assertIn("host_reads_subtracted", text)

    def test_without_a_host_database_the_run_says_so(self):
        result = self.run_sample("demo_positive")
        self.assertIsNone(result.payload["run"]["host_subtraction"])
        self.assertIn("host_filter_skipped", result.flags)
        self.assertNotIn("host_reads_subtracted", result.flags)
        self.assertIn("Host subtraction:         none (no --host-db given)\n",
                      report.render_text_report(result.payload))

    def test_an_unrelated_host_removes_nothing(self):
        result = self.run_sample("demo_positive", host="unrelated")
        self.assertEqual(result.payload["run"]["host_subtraction"]["reads_removed"], 0)
        self.assertEqual(self.calls(result), {PVY: "detected", PVX: "detected"})
        self.assertNotIn("host_reads_subtracted", result.flags)
        self.assertNotIn("host_filter_skipped", result.flags)

    def test_a_read_that_only_resembles_the_host_is_kept(self):
        """The direction of the mistakes. ``demo_divergent`` is 85% identical
        to PVY. With PVY cast as host, those reads resemble the host and are
        not the host, and removing them would hide the very thing the sample
        is there to show."""

        result = self.run_sample("demo_divergent", host="pvy")
        host = result.payload["run"]["host_subtraction"]
        total = host["reads_removed"] + host["reads_kept"]
        # Identity varies read to read around 85%, so a few happen to clear the
        # 90% floor and go. The great majority stay, and so does the call.
        self.assertLess(host["reads_removed"], 0.15 * total)
        self.assertEqual(self.calls(result), {PVY: "weak"})
        record = result.payload["viruses"][0]
        self.assertGreater(record["coverage"]["breadth_fraction"], 0.99)

    def test_a_sample_that_is_all_host_reports_nothing_and_does_not_fail(self):
        result = self.run_sample("demo_positive", host="both")
        host = result.payload["run"]["host_subtraction"]
        self.assertGreater(host["reads_removed"], 0.9 * result.payload["run"]["total_reads"])
        # Whatever survives is too little to be called; nothing is detected.
        self.assertNotIn("detected", self.calls(result).values())
        self.assertEqual(result.manifest["status"], "completed")

    def test_the_filtered_reads_are_not_left_behind(self):
        result = self.run_sample("demo_positive", host="pvx")
        leftovers = [name for name in os.listdir(result.directory)
                     if name.endswith((".fasta.host.tsv", "_nr_nohost.fasta", "_nr.fasta"))]
        self.assertEqual(leftovers, [])


if __name__ == "__main__":
    unittest.main()
