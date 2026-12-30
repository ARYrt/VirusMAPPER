"""The limits of what the tool may claim, enforced over real output.

These run the pipeline and then read every file it wrote. They are the reason
a change to a report cannot quietly reintroduce a diagnostic claim, drop the
confirmation notice, or state a performance figure nobody measured.

They need BLAST+ on PATH and skip without it.
"""

import json
import os
import re
import sys
import tempfile
import unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)

from virusmapper.core import constraints, report  # noqa: E402
from virusmapper.core.evidence import Thresholds  # noqa: E402

CATALOGUE = os.path.join(REPO, "testdata", "catalogue")
READS = os.path.join(REPO, "testdata", "reads")

#: A prohibited term turns from a disclaimer into a claim when a figure sits
#: beside it. "No limit of detection is stated" is fine; "limit of detection:
#: 50 copies" is not.
_NUMBER = r"\d+(?:\.\d+)?\s*(?:%|percent|copies|reads|ng|pg|fold)"


def claims_in(text):
    """Prohibited metric terms that appear within 60 characters of a figure."""

    found = []
    lowered = text.lower()
    for term in constraints.PROHIBITED_METRICS:
        pattern = r"\b%s\b[^.\n]{0,60}?%s|%s[^.\n]{0,60}?\b%s\b" % (
            re.escape(term), _NUMBER, _NUMBER, re.escape(term))
        for match in re.finditer(pattern, lowered):
            found.append((term, match.group(0)))
    return found


def has_blastn():
    from virusmapper.core import tools

    return tools.find("blastn").available and tools.find("makeblastdb").available


class ClaimDetectorTests(unittest.TestCase):
    """The detector itself has to work, or the tests below prove nothing."""

    def test_a_figure_beside_a_prohibited_term_is_caught(self):
        self.assertTrue(claims_in("Sensitivity was 98.5% on field samples."))
        self.assertTrue(claims_in("limit of detection: 50 copies per reaction"))
        self.assertTrue(claims_in("a 2% false positive rate"))

    def test_a_denial_is_not_a_claim(self):
        self.assertEqual(claims_in(constraints.NO_PERFORMANCE_CLAIM), [])
        self.assertEqual(claims_in(constraints.CONFIDENCE_IS), [])
        self.assertEqual(claims_in("No sensitivity figure is stated."), [])

    def test_the_constraint_text_makes_no_claim_itself(self):
        for paragraph in constraints.notice_lines():
            self.assertEqual(claims_in(paragraph), [])


class ConstraintRecordTests(unittest.TestCase):
    def test_the_record_says_what_the_tool_is(self):
        record = constraints.as_record()
        self.assertEqual(record["tool_class"], "screening_triage")
        self.assertIs(record["is_diagnostic"], False)
        self.assertIs(record["wet_lab_validation"], False)
        self.assertIs(record["performance_metrics_stated"], False)
        self.assertIs(record["confirmation_required"], True)
        self.assertEqual(record["confirmation_standard"], "EPPO PM 7/151")

    def test_confidence_is_described_as_a_read_distribution_score(self):
        text = constraints.CONFIDENCE_IS
        self.assertIn("read-distribution score", text)
        self.assertIn("NOT a probability of infection", text)
        self.assertIn("twelve characterised datasets", text)
        self.assertIn("call, the flags and the mean", text)

    def test_no_threshold_can_clear_the_confirmation_requirement(self):
        """There is no option that turns confirmation off, by design."""

        for name in Thresholds.DEFAULTS:
            self.assertNotIn("confirm", name)

        from virusmapper.cli import build_parser

        help_text = build_parser().format_help()
        for forbidden in ("--no-confirm", "--skip-confirmation", "--diagnostic"):
            self.assertNotIn(forbidden, help_text)

    def test_the_cli_help_carries_the_constraints(self):
        from virusmapper.cli import build_parser

        flat = " ".join(build_parser().format_help().split())
        self.assertIn("screening and triage tool, not a diagnostic", flat)
        self.assertIn("EPPO PM 7/151", flat)
        self.assertIn("NOT a probability of infection", flat)
        self.assertIn("no wet-lab validation", flat)


@unittest.skipUnless(has_blastn(), "BLAST+ not on PATH")
class OutputConstraintTests(unittest.TestCase):
    """Every file a run writes carries the constraints and makes no claim."""

    @classmethod
    def setUpClass(cls):
        from virusmapper.cli import main
        from virusmapper.core import pipeline

        if main(["db", "index", CATALOGUE]) != 0:
            raise unittest.SkipTest("could not build the demo BLAST index")
        cls.directory = tempfile.mkdtemp(prefix="virusmapper-constraints-")
        cls.results = {}
        for name in ("demo_positive", "demo_divergent", "demo_negative"):
            cls.results[name] = pipeline.run(
                r1=os.path.join(READS, name + "_R1.fastq.gz"),
                r2=os.path.join(READS, name + "_R2.fastq.gz"),
                database=CATALOGUE,
                output_root=os.path.join(cls.directory, name),
            )

    @classmethod
    def tearDownClass(cls):
        import shutil

        shutil.rmtree(cls.directory, ignore_errors=True)

    def _files(self, name, suffix):
        directory = self.results[name].directory
        return [
            os.path.join(directory, entry)
            for entry in sorted(os.listdir(directory))
            if entry.endswith(suffix)
        ]

    def _read(self, path):
        with open(path, encoding="utf-8") as handle:
            return handle.read()

    # --- every export carries the constraints -----------------------------

    def test_results_json_carries_the_constraint_block(self):
        for name in self.results:
            (path,) = self._files(name, "_results.json")
            payload = json.loads(self._read(path))
            self.assertEqual(payload["constraints"], constraints.as_record())
            self.assertIs(payload["confirmation_required"], True)

    def test_run_manifest_carries_the_constraint_block(self):
        for name in self.results:
            (path,) = self._files(name, "run_manifest.json")
            manifest = json.loads(self._read(path))
            self.assertEqual(manifest["constraints"], constraints.as_record())

    def test_a_failed_run_still_writes_the_constraints(self):
        from virusmapper.core import pipeline

        out = os.path.join(self.directory, "failed")
        with self.assertRaises((FileNotFoundError, KeyError, ValueError, OSError)):
            pipeline.run(
                r1=os.path.join(READS, "demo_negative_R1.fastq.gz"),
                database="/nonexistent/catalogue", output_root=out,
            )
        manifests = []
        for root, _dirs, files in os.walk(out):
            if "run_manifest.json" in files:
                manifests.append(json.loads(
                    self._read(os.path.join(root, "run_manifest.json"))))
        self.assertTrue(manifests)
        for manifest in manifests:
            self.assertEqual(manifest["status"], "failed")
            self.assertIs(manifest["constraints"]["confirmation_required"], True)

    def test_summary_tsv_opens_with_the_constraints(self):
        for name in ("demo_positive", "demo_divergent"):
            (path,) = self._files(name, "_summary.tsv")
            lines = self._read(path).splitlines()
            comments = [line for line in lines if line.startswith("#")]
            joined = " ".join(comments)
            self.assertIn("not a diagnostic", joined)
            self.assertIn("EPPO PM 7/151", joined)
            self.assertIn("not a probability of infection", joined)
            header = next(line for line in lines if not line.startswith("#"))
            self.assertIn("confirmation_required", header.split("\t"))
            self.assertIn("below_species_demarcation", header.split("\t"))

    def test_consensus_fasta_headers_carry_the_constraint(self):
        """A consensus sequence travels without its report, so it says so itself."""

        for name in ("demo_positive", "demo_divergent"):
            (path,) = self._files(name, "_consensus.fasta")
            headers = [line for line in self._read(path).splitlines()
                       if line.startswith(">")]
            self.assertTrue(headers)
            for header in headers:
                self.assertIn("screening-not-diagnostic", header)
                self.assertIn("EPPO-PM-7/151", header)
                self.assertIn("confidence_read_distribution=", header)
                self.assertNotIn("probability", header)

    def test_a_divergent_consensus_says_so_on_its_own_header(self):
        (path,) = self._files("demo_divergent", "_consensus.fasta")
        header = self._read(path).splitlines()[0]
        self.assertIn("below_species_demarcation=true", header)

    # --- no performance claim, anywhere -----------------------------------

    def test_no_output_file_states_a_performance_figure(self):
        for name in self.results:
            directory = self.results[name].directory
            for entry in sorted(os.listdir(directory)):
                path = os.path.join(directory, entry)
                if not os.path.isfile(path):
                    continue
                if entry.endswith(".pdf"):
                    # The PDF report is not text on disk; its words are read
                    # back out of it, page by page.
                    from virusmapper.core import pdfcanvas

                    text = " ".join(" ".join(page) for page in pdfcanvas.text_of(path))
                else:
                    text = self._read(path)
                self.assertEqual(claims_in(text), [], path)

    def test_the_text_report_states_no_performance_figure(self):
        for name in self.results:
            text = report.render_text_report(self.results[name].payload)
            self.assertEqual(claims_in(text), [], name)

    # --- neutral wording --------------------------------------------------

    def test_the_text_report_opens_with_the_scope_banner(self):
        for name in self.results:
            text = report.render_text_report(self.results[name].payload)
            head = " ".join(text.splitlines()[:6])
            self.assertIn("screening and triage tool, not a diagnostic", head)
            self.assertIn("EPPO PM 7/151", head)

    def test_the_text_report_makes_no_infection_claim(self):
        """Outside the notices that deny it, the report never says 'infect'.

        The constraint paragraphs legitimately contain the word, in sentences
        that say what a record does NOT mean. Everything else -- the table, the
        headings, the flag descriptions -- must not use it at all.
        """

        allowed = (
            constraints.banner().splitlines()
            + constraints.notice_lines()
        )
        for name in self.results:
            text = report.render_text_report(self.results[name].payload)
            body = [
                line for line in text.splitlines()
                if line.lstrip("! ").strip() not in {a.strip() for a in allowed}
            ]
            for line in body:
                lowered = line.lower()
                self.assertNotIn("infect", lowered, line)
                self.assertNotIn("diseas", lowered, line)
                self.assertNotIn("positive for", lowered, line)
                if "diagnos" in lowered:
                    self.assertIn("not a diagnosis", lowered, line)

    def test_the_table_does_not_call_the_reference_the_virus(self):
        text = report.render_text_report(self.results["demo_positive"].payload)
        self.assertIn("CLOSEST REFERENCE", text)
        self.assertNotIn(" VIRUS  ", text)
        self.assertIn("sequence similarity, not a diagnosis", text)

    # --- call, flags and identity are read together -----------------------

    def test_identity_is_on_the_same_row_as_the_call_and_confidence(self):
        text = report.render_text_report(self.results["demo_positive"].payload)
        header = next(line for line in text.splitlines() if "ACCESSION" in line)
        for column in ("CALL", "IDENT", "CONF"):
            self.assertIn(column, header)
        self.assertLess(header.index("CALL"), header.index("IDENT"))
        self.assertLess(header.index("IDENT"), header.index("CONF"))

    def test_divergent_scores_100_and_is_still_not_the_named_species(self):
        """The caveat the whole confidence wording exists for.

        `demo_divergent` is PVY simulated at 85 percent identity. Its
        read-distribution score is 100, and it is not PVY. If the report ever
        shows that 100 without the call, the identity and the demarcation line
        beside it, a reader will take it for the species.
        """

        record = self.results["demo_divergent"].payload["viruses"][0]
        self.assertEqual(record["confidence_percent"], 100.0)
        self.assertNotEqual(record["call"], "detected")
        self.assertLess(record["identity"]["mean_percent"], 90.0)
        self.assertTrue(record["identity"]["below_species_demarcation"])

        text = report.render_text_report(self.results["demo_divergent"].payload)
        lines = text.splitlines()
        row = next(i for i, line in enumerate(lines) if line.startswith("NC_001616.1"))
        self.assertIn("weak", lines[row])
        self.assertIn("86.", lines[row])
        self.assertIn("100.0", lines[row])
        # The very next line, not a footnote somewhere below.
        self.assertIn("NOT of Potato virus Y", lines[row + 1])
        self.assertIn("genus Potyvirus", lines[row + 1])

    def test_a_negative_result_is_not_presented_as_virus_free(self):
        text = report.render_text_report(self.results["demo_negative"].payload)
        self.assertIn("not evidence that the sample is free of viruses", text)
        self.assertIn("5 references searched", text)

    def test_every_record_requires_confirmation(self):
        for name in ("demo_positive", "demo_divergent"):
            for record in self.results[name].payload["viruses"]:
                self.assertIs(record["confirmation_required"], True)

    def test_the_report_names_the_class_of_catalogue_behind_it(self):
        text = report.render_text_report(self.results["demo_positive"].payload)
        self.assertIn("Catalogue class:          demo\n", text)
        # The note is wrapped, each line marked "!"; read it as one sentence.
        flat = " ".join(text.replace("!", " ").split())
        self.assertIn("Not a screening database", flat)


if __name__ == "__main__":
    unittest.main()
