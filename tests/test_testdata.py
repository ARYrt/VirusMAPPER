"""The bundled test files are a contract, so they are asserted, not just shipped.

Each sample under ``testdata/reads`` was simulated at a known identity from a
known set of accessions, and the right answer for each is written down in
``testdata/testdata.json``. These tests run the pipeline over all three and
check that the answer comes back.

They need BLAST+ on PATH and skip without it.
"""

import json
import os
import sys
import tempfile
import unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)

TESTDATA = os.path.join(REPO, "testdata")
CATALOGUE = os.path.join(TESTDATA, "catalogue")
READS = os.path.join(TESTDATA, "reads")
MANIFEST = os.path.join(TESTDATA, "testdata.json")


def has_blastn():
    from virusmapper.core import tools

    return tools.find("blastn").available and tools.find("makeblastdb").available


class ManifestTests(unittest.TestCase):
    """The manifest and the files on disk must not drift apart."""

    def setUp(self):
        with open(MANIFEST, encoding="utf-8") as handle:
            self.manifest = json.load(handle)

    def test_every_listed_file_exists(self):
        for sample in self.manifest["samples"]:
            for mate in ("r1", "r2"):
                path = os.path.join(READS, sample[mate])
                self.assertTrue(os.path.isfile(path), path)

    def test_every_file_on_disk_is_listed(self):
        listed = set()
        for sample in self.manifest["samples"]:
            listed.add(sample["r1"])
            listed.add(sample["r2"])
        on_disk = {name for name in os.listdir(READS) if name.endswith(".fastq.gz")}
        self.assertEqual(on_disk, listed)

    def test_simulated_accessions_resolve_against_the_catalogue(self):
        from virusmapper.core.catalogue import Catalogue

        catalogue = Catalogue.load(CATALOGUE)
        for sample in self.manifest["samples"]:
            for accession in sample["simulated_from"]:
                if accession.startswith("DECOY"):
                    self.assertNotIn(accession, catalogue)
                else:
                    self.assertIn(accession, catalogue)

    def test_the_simulated_caveat_is_carried(self):
        self.assertIn("not evidence of sensitivity", self.manifest["caveat"])


@unittest.skipUnless(has_blastn(), "BLAST+ not on PATH")
class BundledSampleTests(unittest.TestCase):
    """Run all three bundled samples and check the call for each."""

    @classmethod
    def setUpClass(cls):
        from virusmapper.cli import main

        if main(["db", "index", CATALOGUE]) != 0:
            raise unittest.SkipTest("could not build the demo BLAST index")
        cls.directory = tempfile.mkdtemp(prefix="virusmapper-testdata-")
        cls.results = {}
        for name in ("demo_positive", "demo_divergent", "demo_negative"):
            cls.results[name] = cls._run(name)

    @classmethod
    def _run(cls, name):
        from virusmapper.core import pipeline

        result = pipeline.run(
            r1=os.path.join(READS, name + "_R1.fastq.gz"),
            r2=os.path.join(READS, name + "_R2.fastq.gz"),
            database=CATALOGUE,
            output_root=os.path.join(cls.directory, name),
        )
        return result

    @classmethod
    def tearDownClass(cls):
        import shutil

        shutil.rmtree(cls.directory, ignore_errors=True)

    def _calls(self, name):
        return {
            record["reference"]: record["call"]
            for record in self.results[name].payload["viruses"]
        }

    def test_every_sample_gives_the_calls_recorded_beside_the_files(self):
        """testdata.json states the answer; the tool has to give it.

        The release check reads the same field, so the tests, the bundle and
        the walkthroughs are all held to one written-down answer.
        """

        with open(os.path.join(REPO, "testdata", "testdata.json"), encoding="utf-8") as handle:
            samples = json.load(handle)["samples"]
        self.assertEqual(len(samples), 3)
        for sample in samples:
            self.assertEqual(self._calls(sample["sample"]), sample["expected_calls"],
                             sample["sample"])

    def test_positive_detects_both_simulated_viruses(self):
        calls = self._calls("demo_positive")
        self.assertEqual(calls.get("NC_001616.1"), "detected")
        self.assertEqual(calls.get("NC_011620.1"), "detected")

    def test_positive_does_not_report_the_other_three_references(self):
        calls = self._calls("demo_positive")
        for absent in ("NC_007289.1", "NC_001747.1", "NC_006062.1"):
            self.assertNotIn(absent, calls)

    def test_positive_reconstructs_the_simulated_identity(self):
        for record in self.results["demo_positive"].payload["viruses"]:
            self.assertAlmostEqual(
                record["consensus"]["identity_percent"], 97.0, delta=0.5,
                msg=record["reference"],
            )
            self.assertEqual(record["consensus"]["tie_positions"], 0)

    def test_negative_reports_nothing(self):
        self.assertEqual(self.results["demo_negative"].payload["viruses"], [])

    def test_divergent_is_not_called_as_the_named_species(self):
        """At 85 percent identity the reads are a potyvirus, not PVY.

        The identity floor must stop the call and the demarcation flag must
        reach the report, or a user reads 'Potato virus Y, detected' off a
        sample that contains no PVY.
        """

        record = self.results["demo_divergent"].payload["viruses"][0]
        self.assertEqual(record["reference"], "NC_001616.1")
        self.assertNotEqual(record["call"], "detected")
        self.assertTrue(record["identity"]["below_species_demarcation"])
        raised = {
            entry["flag"] for entry in self.results["demo_divergent"].payload["flags"]
        }
        self.assertIn("ref_below_species_demarcation", raised)

    def test_every_record_requires_confirmation(self):
        for name in ("demo_positive", "demo_divergent"):
            for record in self.results[name].payload["viruses"]:
                self.assertTrue(record["confirmation_required"])


if __name__ == "__main__":
    unittest.main()
