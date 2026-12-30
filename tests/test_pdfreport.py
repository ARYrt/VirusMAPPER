"""The PDF report of a run, and the consolidated report over several runs.

Every run leaves one PDF in its own folder. ``virusmapper report RUN --pdf``
writes the same file again and ``virusmapper consolidate`` writes one report,
one table and one JSON file over several runs. These tests read the text back
out of the PDFs, because the rules that bind the text report bind these too:
neutral wording, the confirmation notice on every page, the score never shown
without what it is, and no performance figure anywhere.

The tests need BLAST+ on PATH and skip without it: the reports are checked on
real runs of the bundled test files, not on made-up payloads.
"""

import contextlib
import csv
import datetime
import io
import json
import os
import shutil
import sys
import tempfile
import unittest
from unittest import mock

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)

from tests import test_groups  # noqa: E402
from tests.test_constraints import claims_in  # noqa: E402
from virusmapper import cli  # noqa: E402
from virusmapper.core import constraints, pdfcanvas, pdfreport, pipeline, stages  # noqa: E402

CATALOGUE = os.path.join(REPO, "testdata", "catalogue")
READS = os.path.join(REPO, "testdata", "reads")
WHEN = datetime.datetime(2026, 12, 30, 5, 30,
                         tzinfo=datetime.timezone(datetime.timedelta(hours=-5)))
SAMPLES = ("demo_positive", "demo_negative", "demo_divergent")


def has_blastn():
    from virusmapper.core import tools

    return tools.find("blastn").available and tools.find("makeblastdb").available


def words(path):
    """Every string on every page, one string per page."""

    return [" ".join(page) for page in pdfcanvas.text_of(path)]


def run_cli(*argv):
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = cli.main(list(argv))
    return code, out.getvalue(), err.getvalue()


class ProcessorLineTests(unittest.TestCase):
    """The last page says how many processors were asked for and how they were shared."""

    def test_the_line_says_what_was_asked_and_how_each_search_was_shared(self):
        line = pdfreport._threads_line
        self.assertEqual(line({}), "the search used one processor (--threads was not given)")
        self.assertEqual(line({"threads_requested": 1, "threads_shared": "one processor"}),
                         "the search used one processor (--threads 1)")
        self.assertEqual(line({"threads_requested": 8, "threads_shared": "by database"}),
                         "--threads 8, the search shared by database")
        self.assertEqual(
            line({"threads_requested": 8, "threads_shared": "by database",
                  "threads_shared_host": "by query"}),
            "--threads 8, the search shared by database, the host step shared by query")


class StructureGreenTests(unittest.TestCase):
    """The university green marks the structure of a page and never a result.

    On a result green reads as healthy, so no mark, call, score or word is
    ever drawn in it. The window keeps the same rule.
    """

    @staticmethod
    def luminance(colour):
        parts = [int(colour[index:index + 2], 16) / 255.0 for index in (1, 3, 5)]
        parts = [part / 12.92 if part <= 0.03928 else ((part + 0.055) / 1.055) ** 2.4
                 for part in parts]
        return 0.2126 * parts[0] + 0.7152 * parts[1] + 0.0722 * parts[2]

    def contrast(self, one, other):
        high, low = sorted((self.luminance(one), self.luminance(other)), reverse=True)
        return (high + 0.05) / (low + 0.05)

    @staticmethod
    def blocks(page):
        """The drawing calls of a page, each from its ``q`` to its ``Q``."""

        found, current = [], None
        for op in page._ops:
            if op == "q":
                current = []
            elif op == "Q" and current is not None:
                found.append(current)
                current = None
            elif current is not None:
                current.append(op)
        return found

    def green_blocks(self, page, paper="dark"):
        operand = pdfcanvas._rgb(pdfreport._PALETTES[paper]["structure"])
        return [block for block in self.blocks(page)
                if any(op in (operand + " rg", operand + " RG") for op in block)]

    def a_document(self, paper="dark", records=None):
        """A whole run report, kept as pages instead of being saved."""

        from tests.test_groups import a_run_folder, many_isolates

        kept = []
        with tempfile.TemporaryDirectory() as work:
            directory = a_run_folder(work, many_isolates() if records is None else records)
            with mock.patch.object(pdfcanvas.Document, "save", autospec=True,
                                   side_effect=lambda document, path: kept.append(document)):
                pdfreport.write_run_pdf(directory, paper=paper, created=WHEN)
        return kept[0]

    def test_it_is_the_university_green_and_is_darkened_for_white_paper(self):
        dark, light = pdfreport._PALETTES["dark"], pdfreport._PALETTES["light"]
        self.assertEqual(pdfreport.STRUCTURE_GREEN, "#94b43b")
        self.assertEqual(dark["structure"], pdfreport.STRUCTURE_GREEN)
        # A thin line has to stand out from its page: three to one at least.
        self.assertGreaterEqual(self.contrast(dark["structure"], dark["page"]), 3.0)
        self.assertGreaterEqual(self.contrast(light["structure"], light["page"]), 3.0)
        self.assertLess(self.contrast(pdfreport.STRUCTURE_GREEN, light["page"]), 3.0)

    def test_every_page_has_it_in_the_header_the_footer_and_the_section_bars(self):
        for paper in pdfreport.PAPERS:
            with self.subTest(paper=paper):
                document = self.a_document(paper)
                for page in document.pages:
                    green = self.green_blocks(page, paper)
                    strokes = [block for block in green if any(op.endswith(" RG") for op in block)]
                    fills = [block for block in green if any(op.endswith(" rg") for op in block)]
                    self.assertGreaterEqual(len(strokes), 2)   # header line and footer line
                    self.assertGreaterEqual(len(fills), 1)     # at least one section bar

    def test_no_word_is_ever_written_in_it(self):
        for paper in pdfreport.PAPERS:
            document = self.a_document(paper)
            for page in document.pages:
                for block in self.green_blocks(page, paper):
                    self.assertFalse(any(op == "BT" or op.startswith("BT ") for op in block),
                                     "text drawn in the structure green: %r" % (block[:6],))

    def test_no_figure_uses_it(self):
        from tests.test_groups import many_isolates

        records = many_isolates()[:9]
        for paper in pdfreport.PAPERS:
            c = pdfreport._PALETTES[paper]
            document = pdfcanvas.Document("figures")
            page = document.new_page(background=c["page"])
            pdfreport._donut(page, c, 36, 60, 232,
                             {"total": 4800, "aligned": 4000, "unaligned": 700, "host": 100})
            pdfreport._scatter(page, c, 280, 60, 280, 186, records, 90.0)
            pdfreport._scatter(page, c, 280, 300, 280, 186, records, 90.0,
                               labels={record["reference"]: "A group (3)" for record in records})
            pdfreport._strip(page, c, 36, 520, 220, 13, records[0]["position_bins"])
            self.assertEqual(self.green_blocks(page, paper), [])

    def test_a_table_uses_it_for_the_rule_under_its_header_and_for_no_row(self):
        from tests.test_groups import many_isolates

        c = pdfreport._PALETTES["dark"]
        document = pdfcanvas.Document("table")
        flow = pdfreport._Flow(document, c, "Run report", "sample")
        before = len(self.green_blocks(flow.page))
        pdfreport._table(flow, pdfreport.REFERENCE_COLUMNS,
                         pdfreport._reference_rows(many_isolates()[:12]))
        self.assertEqual(len(document.pages), 1)
        self.assertEqual(len(self.green_blocks(flow.page)) - before, 1)


class NamesTests(unittest.TestCase):
    """What needs no run to check."""

    def test_the_consolidated_folder_says_how_many_runs_and_when(self):
        self.assertEqual(pdfreport.consolidated_folder_name(4, WHEN),
                         "consolidated-4_runs-20261230-053000")

    def test_a_folder_without_results_is_refused_in_plain_words(self):
        with tempfile.TemporaryDirectory() as empty:
            with self.assertRaises(pdfreport.ReportError) as caught:
                pdfreport.write_run_pdf(empty)
            self.assertIn("not a finished run", str(caught.exception))
            with self.assertRaises(pdfreport.ReportError):
                pdfreport.write_consolidated([empty])

    def test_an_unknown_paper_is_refused(self):
        with self.assertRaises(pdfreport.ReportError):
            pdfreport.write_consolidated(["anything"], paper="sepia")

    def test_the_stage_names_are_the_five_agreed_ones(self):
        self.assertEqual(
            [title for _key, title, *_rest in stages.STAGES],
            ["Read and collapse", "Remove host reads", "Search", "Score", "Write the report"])
        self.assertEqual([key for key, *_rest in stages.STAGES if _rest[1]], ["host"])
        self.assertEqual(stages.title("consensus"), "Score")
        self.assertEqual(stages.title("something_new"), "something_new")


def strings(path):
    """Every string drawn in a PDF, as it was drawn, in page order."""

    return [text for page in pdfcanvas.text_of(path) for text in page]


class SlotLabelTests(unittest.TestCase):
    """One sample searched on several catalogues, then joined in one report.

    Where the runs of a report did not all search the same catalogue, four
    places that name a run by its number and its sample name its catalogue
    too: the bars of where the reads went, the column heads of the "by run"
    table, the first row of each run in the companion table, and the heading
    over each run's figure. Where they all searched the same catalogue, those
    places are exactly as they were.
    """

    LONG = "laboratorio-microbiologia-industrial-coleccion-papa-antioquia-con-un-nombre-largo"

    def setUp(self):
        self.work = tempfile.mkdtemp(prefix="vm_slots_")
        self.addCleanup(shutil.rmtree, self.work, ignore_errors=True)
        self.count = 0

    def slot(self, catalogue, version, sample="plot_7_R1", records=None):
        """A results folder of ``sample`` whose results say which catalogue was searched."""

        self.count += 1
        if records is None:
            records = [test_groups.a_record("NC_001616.1", "Potato virus Y"),
                       test_groups.a_record("NC_011620.1", "Potato virus X", call="weak",
                                            reads=300)]
        directory = test_groups.a_run_folder(
            os.path.join(self.work, "runs"), records, sample=sample,
            folder="results-RUN-%s-slot%d-20261230-01010%d-aaaaa%d" % (
                sample, self.count, self.count, self.count))
        path = os.path.join(directory, sample + "_results.json")
        with open(path, encoding="utf-8") as handle:
            payload = json.load(handle)
        payload["catalogue"]["catalogue_id"] = catalogue
        payload["catalogue"]["version"] = version
        with open(path, "w", encoding="utf-8") as handle:
            json.dump(payload, handle)
        return directory

    def write(self, runs, paper="dark", name="joined"):
        return pdfreport.write_consolidated(
            runs, out_directory=os.path.join(self.work, "%s-%s" % (name, paper)), created=WHEN,
            paper=paper)

    def joined(self, runs, paper="dark"):
        return strings(self.write(runs, paper)["pdf"])

    def test_different_catalogues_are_named_in_the_four_places(self):
        for paper in pdfreport.PAPERS:
            drawn = self.joined([self.slot("mine", "20261230"), self.slot("lab-potato", "3")],
                                paper)
            for number, label in ((1, "mine 20261230"), (2, "lab-potato 3")):
                # the bars, the column head, the companion table, the heading
                self.assertIn("catalogue " + label, drawn, paper)
                self.assertIn(label, drawn, paper)
                self.assertIn("catalogue: " + label, drawn, paper)
                self.assertIn("Run %d, plot_7_R1 (catalogue %s): where the alignments fall"
                              % (number, label), drawn, paper)
            self.assertTrue(any(text.startswith(pdfreport.CATALOGUE_UNDER_SAMPLE.strip())
                                for text in drawn), paper)

    def test_the_column_head_has_the_run_then_the_sample_then_the_catalogue(self):
        drawn = self.joined([self.slot("mine", "20261230"), self.slot("lab-potato", "3")])
        at = drawn.index("run 1")
        self.assertEqual(drawn[at:at + 6], ["run 1", "plot_7_R1", "mine 20261230",
                                            "run 2", "plot_7_R1", "lab-potato 3"])

    def test_the_catalogue_is_written_once_for_each_run_in_the_companion_table(self):
        drawn = self.joined([self.slot("mine", "20261230"), self.slot("lab-potato", "3")])
        self.assertEqual(drawn.count("catalogue: mine 20261230"), 1)
        self.assertEqual(drawn.count("catalogue: lab-potato 3"), 1)
        # under the sample, before the flags of the run's first reference
        at = drawn.index("catalogue: mine 20261230")
        self.assertEqual(drawn[at + 1], "flags: none")

    def test_one_catalogue_leaves_every_label_as_it_was(self):
        runs = [self.slot("mine", "20261230", sample="plot_7_R1"),
                self.slot("mine", "20261230", sample="plot_8_R1")]
        self.assertEqual(
            pdfreport.catalogue_labels([pdfreport.load_run(run) for run in runs]), [None, None])
        drawn = self.joined(runs)
        self.assertEqual([text for text in drawn if text.startswith("catalogue")], [])
        self.assertEqual([text for text in drawn if "(catalogue" in text], [])
        self.assertFalse(any("under its sample" in text for text in drawn))
        at = drawn.index("run 1")
        self.assertEqual(drawn[at:at + 4], ["run 1", "plot_7_R1", "run 2", "plot_8_R1"])
        self.assertIn("1  plot_7_R1", drawn)
        self.assertIn("Run 1, plot_7_R1: where the alignments fall", drawn)
        self.assertIn("Run 2, plot_8_R1: where the alignments fall", drawn)

    def test_the_labels_follow_the_note_that_the_catalogues_differ(self):
        same = [pdfreport.load_run(self.slot("mine", "1")) for _ in range(2)]
        mixed = same + [pdfreport.load_run(self.slot("mine", "2"))]
        self.assertEqual(pdfreport.comparability_warnings(same), [])
        self.assertEqual(pdfreport.catalogue_labels(same), [None, None])
        self.assertTrue(any("different catalogues" in warning
                            for warning in pdfreport.comparability_warnings(mixed)))
        # Every run is labelled then, also the two that share a catalogue.
        self.assertEqual(pdfreport.catalogue_labels(mixed),
                         [("mine", "1", True), ("mine", "1", True), ("mine", "2", True)])

    def test_a_long_name_is_cut_short_and_stays_inside_its_place(self):
        long = self.write([self.slot(self.LONG, "20261230"), self.slot("mine", "20261230")])
        drawn = strings(long["pdf"])
        width = pdfcanvas.A4[0] - 2 * pdfreport.MARGIN
        cell = (width - 140.0) / pdfreport.MATRIX_COLUMNS - 6
        start = self.LONG[:12]
        # under the bar of run 1
        bar = [text for text in drawn if text.startswith("catalogue " + start)]
        self.assertEqual(len(bar), 1, drawn)
        self.assertTrue(bar[0].endswith("..."), bar)
        self.assertLessEqual(pdfcanvas.text_width(bar[0], 6.4), 150.0)
        # in the column head of run 1: the run, the sample, then the catalogue
        head = drawn[drawn.index("run 1") + 2]
        self.assertTrue(head.startswith(start) and head.endswith("..."), head)
        self.assertLessEqual(pdfcanvas.text_width(head, 6.2), cell)
        # in the heading over the figure of run 1, which is one line
        heading = [text for text in drawn if text.startswith("Run 1, plot_7_R1 (catalogue ")]
        self.assertEqual(len(heading), 1, drawn)
        self.assertTrue(heading[0].endswith("...): where the alignments fall"), heading)
        self.assertLessEqual(pdfcanvas.text_width(heading[0], 11.5, "bold"), width - 8.5)
        # The companion table has the whole width, and writes the name whole.
        self.assertIn("catalogue: %s 20261230" % self.LONG, drawn)
        # The same two runs under short names take the same number of pages.
        short = self.write([self.slot("a", "1"), self.slot("b", "1")], name="short")
        self.assertEqual(len(pdfcanvas.text_of(long["pdf"])), len(pdfcanvas.text_of(short["pdf"])))

    def test_a_version_that_tells_two_runs_apart_is_never_the_part_cut_off(self):
        label = (self.LONG, "20200401", True)
        for width in (60.0, 90.0, 150.0, 300.0):
            text = pdfreport._catalogue_text(label, width, 6.2)
            self.assertLessEqual(pdfcanvas.text_width(text, 6.2), width)
            self.assertTrue(text.endswith(" 20200401"), text)
        # Where the names tell the runs apart, the version is what goes first.
        text = pdfreport._catalogue_text((self.LONG, "20200401", False), 150.0, 6.2)
        self.assertLessEqual(pdfcanvas.text_width(text, 6.2), 150.0)
        self.assertTrue(text.endswith("..."), text)
        self.assertEqual(pdfreport._catalogue_text(("mine", "7", False), 150.0, 6.2), "mine 7")
        self.assertEqual(pdfreport._catalogue_text(("mine", "", False), 150.0, 6.2), "mine")

    def test_two_versions_of_one_catalogue_show_the_version_in_every_place(self):
        drawn = self.joined([self.slot(self.LONG, "20261230"), self.slot(self.LONG, "20200401")])
        for version in ("20261230", "20200401"):
            self.assertTrue(any(text.startswith("catalogue ") and text.endswith("... " + version)
                                for text in drawn), drawn)
            self.assertTrue(any(text.endswith("... %s): where the alignments fall" % version)
                                for text in drawn), drawn)

    def test_a_sample_too_long_for_the_heading_gets_its_catalogue_in_a_note(self):
        sample = "a_sample_with_a_very_long_name_that_fills_the_whole_heading_by_itself_R1"
        drawn = self.joined([self.slot("mine", "1", sample=sample),
                             self.slot("lab-potato", "3", sample=sample)])
        width = pdfcanvas.A4[0] - 2 * pdfreport.MARGIN - 8.5
        for number, catalogue in ((1, "mine 1"), (2, "lab-potato 3")):
            heading = [text for text in drawn if text.startswith("Run %d, a_sample" % number)]
            self.assertEqual(len(heading), 1, drawn)
            self.assertTrue(heading[0].endswith("...: where the alignments fall"), heading)
            self.assertLessEqual(pdfcanvas.text_width(heading[0], 11.5, "bold"), width)
            # the note comes straight after its heading
            self.assertEqual(drawn[drawn.index(heading[0]) + 1], "Catalogue: %s." % catalogue)

    def test_long_runs_shown_by_name_group_get_the_catalogue_in_their_column_heads(self):
        many = test_groups.many_isolates()
        drawn = self.joined([self.slot("mine", "20261230", records=many),
                             self.slot("lab-potato", "3", records=many[:3])])
        at = drawn.index("run 1")
        self.assertEqual(drawn[at - 1], "Name group")
        self.assertEqual(drawn[at:at + 6], ["run 1", "plot_7_R1", "mine 20261230",
                                            "run 2", "plot_7_R1", "lab-potato 3"])
        self.assertIn("catalogue: mine 20261230", drawn)

    def test_the_table_file_and_the_notices_are_untouched(self):
        runs = [self.slot("mine", "20261230"), self.slot("lab-potato", "3")]
        written = pdfreport.write_consolidated(
            runs, out_directory=os.path.join(self.work, "joined"), created=WHEN)
        with open(written["table_tsv"], encoding="utf-8") as handle:
            rows = list(csv.DictReader(
                (line for line in handle if not line.startswith("#")), delimiter="\t"))
        self.assertEqual(sorted({(row["catalogue"], row["catalogue_version"]) for row in rows}),
                         [("lab-potato", "3"), ("mine", "20261230")])
        for page in words(written["pdf"]):
            self.assertIn(constraints.CONFIRMATION, page)
            self.assertEqual(claims_in(page), [])


@unittest.skipUnless(has_blastn(), "BLAST+ not on PATH")
class ReportTests(unittest.TestCase):
    """Real runs of the three bundled samples, made once."""

    @classmethod
    def setUpClass(cls):
        cls.root = tempfile.mkdtemp(prefix="vm_pdf_")
        cls.runs = {}
        for sample in SAMPLES:
            result = pipeline.run(
                r1=os.path.join(READS, sample + "_R1.fastq.gz"),
                r2=os.path.join(READS, sample + "_R2.fastq.gz"),
                database=CATALOGUE, output_root=os.path.join(cls.root, "out"),
            )
            cls.runs[sample] = result

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.root, ignore_errors=True)

    def pdf_of(self, sample):
        return os.path.join(self.runs[sample].directory, sample + "_R1_report.pdf")

    def manifest_of(self, sample):
        with open(os.path.join(self.runs[sample].directory, "run_manifest.json"),
                  encoding="utf-8") as handle:
            return json.load(handle)

    # ------------------------------------------------------ one per run

    def test_every_run_leaves_a_pdf_in_its_own_folder(self):
        for sample in SAMPLES:
            with self.subTest(sample=sample):
                path = self.pdf_of(sample)
                self.assertTrue(os.path.isfile(path), path)
                with open(path, "rb") as handle:
                    self.assertEqual(handle.read(5), b"%PDF-")
                self.assertGreaterEqual(len(pdfcanvas.text_of(path)), 1)

    def test_the_manifest_lists_the_pdf_and_says_it_was_written(self):
        for sample in SAMPLES:
            with self.subTest(sample=sample):
                manifest = self.manifest_of(sample)
                self.assertEqual(manifest["report_pdf"]["written"], True)
                self.assertEqual(manifest["report_pdf"]["name"], sample + "_R1_report.pdf")
                # A handful of references: every one has its own row.
                self.assertIs(manifest["report_pdf"]["summarised"], False)
                kinds = [output["kind"] for output in manifest["outputs"]]
                self.assertIn("report_pdf", kinds)
                self.assertEqual(self.runs[sample].payload["outputs"]["report_pdf"],
                                 self.pdf_of(sample))

    def test_the_run_records_a_stage_for_writing_the_report(self):
        names = [stage["name"] for stage in self.manifest_of("demo_positive")["stages"]]
        self.assertEqual(names, ["dedup", "search", "consensus", "report"])
        for name in names:
            self.assertIn(name, stages.TITLES)

    def test_a_report_that_cannot_be_written_never_fails_the_run(self):
        with mock.patch.object(pdfreport, "write_run_pdf",
                               side_effect=RuntimeError("disk said no")):
            result = pipeline.run(
                r1=os.path.join(READS, "demo_positive_R1.fastq.gz"),
                r2=os.path.join(READS, "demo_positive_R2.fastq.gz"),
                database=CATALOGUE, output_root=os.path.join(self.root, "nopdf"),
            )
        with open(os.path.join(result.directory, "run_manifest.json"),
                  encoding="utf-8") as handle:
            manifest = json.load(handle)
        self.assertEqual(manifest["status"], "completed")
        self.assertEqual(manifest["report_pdf"]["written"], False)
        self.assertIn("disk said no", manifest["report_pdf"]["error"])
        self.assertNotIn("report_pdf", [output["kind"] for output in manifest["outputs"]])
        self.assertEqual(len(result.detected), 2)
        # ... and the command that writes it afterwards does.
        code, out, _err = run_cli("report", result.directory, "--pdf")
        self.assertEqual(code, 0)
        self.assertTrue(os.path.isfile(
            os.path.join(result.directory, "demo_positive_R1_report.pdf")), out)

    # ------------------------------------------------- what the pages say

    def test_every_page_carries_the_confirmation_notice_and_the_score_note(self):
        for sample in SAMPLES:
            for page in words(self.pdf_of(sample)):
                with self.subTest(sample=sample):
                    self.assertIn(constraints.CONFIRMATION, page)
                    self.assertIn("Not a probability of infection", page)

    def test_the_first_page_says_screening_not_diagnosis(self):
        for sample in SAMPLES:
            first = words(self.pdf_of(sample))[0]
            with self.subTest(sample=sample):
                self.assertIn("Screening and triage. Not a diagnosis.", first)
                self.assertIn("TEST RUN", first)

    def test_no_page_states_a_performance_figure_or_an_infection(self):
        for sample in SAMPLES:
            text = " ".join(words(self.pdf_of(sample)))
            with self.subTest(sample=sample):
                self.assertEqual(claims_in(text), [])
                lowered = text.lower()
                # The only "infected" on any page is the sentence saying what a
                # record does not mean.
                self.assertEqual(lowered.count("infected"),
                                 lowered.count("does not mean the plant is infected"))
                for phrase in ("infected with", "diagnosed", "tested positive", "virus-free",
                               "probability of infection is"):
                    self.assertNotIn(phrase, lowered)

    def test_call_identity_score_and_flags_sit_in_one_row(self):
        text = pdfcanvas.text_of(self.pdf_of("demo_divergent"))[0]
        start = text.index("NC_001616.1")
        row = text[start:start + 12]
        self.assertIn("weak", row)
        self.assertTrue(any(cell.endswith("%") for cell in row), row)
        self.assertTrue(any("ref_below_species_demarcation" in cell for cell in row), row)
        joined = " ".join(row)
        self.assertIn("below the species demarcation", joined)

    def test_an_empty_report_says_what_it_does_not_show(self):
        text = " ".join(words(self.pdf_of("demo_negative")))
        self.assertIn("not evidence that the sample is free of viruses", text)
        self.assertIn("No reference had a retained alignment", text)

    def test_the_run_record_names_the_stages_and_says_no_graphics_card(self):
        text = " ".join(words(self.pdf_of("demo_positive")))
        for title in ("Read and collapse", "Search", "Score", "Write the report"):
            self.assertIn(title, text)
        self.assertIn("Graphics card", text)
        self.assertIn("not used. BLAST+ runs on the processor.", text)
        self.assertIn("the search used one processor", text)

    def test_the_folder_and_the_run_id_are_on_the_first_page(self):
        result = self.runs["demo_positive"]
        first = words(self.pdf_of("demo_positive"))[0]
        self.assertIn(os.path.basename(result.directory), first)
        self.assertIn(result.run_id, first)

    def test_the_bins_drawn_are_the_bins_the_run_recorded(self):
        run = pdfreport.load_run(self.runs["demo_positive"].directory)
        for record in run["payload"]["viruses"]:
            bins = pdfreport.bins_of(run, record)
            self.assertEqual(len(bins), 100)
            self.assertEqual(sum(bins), record["reads"]["unique"])

    def test_an_older_run_without_bins_is_read_from_its_alignments(self):
        source = self.runs["demo_positive"].directory
        older = os.path.join(self.root, "older", os.path.basename(source))
        shutil.copytree(source, older)
        results = os.path.join(older, "demo_positive_R1_results.json")
        with open(results, encoding="utf-8") as handle:
            payload = json.load(handle)
        recorded = {record["reference"]: record.pop("position_bins")
                    for record in payload["viruses"]}
        payload["run"].pop("reads_aligned", None)
        payload["run"].pop("reads_unaligned", None)
        with open(results, "w", encoding="utf-8") as handle:
            json.dump(payload, handle)
        run = pdfreport.load_run(older)
        for record in run["payload"]["viruses"]:
            self.assertEqual(pdfreport.bins_of(run, record), recorded[record["reference"]])
        shares = pdfreport.read_shares(run)
        self.assertEqual(shares["aligned"],
                         self.runs["demo_positive"].payload["run"]["reads_aligned"])
        self.assertTrue(os.path.isfile(pdfreport.write_run_pdf(older, created=WHEN)))

    def test_the_same_run_and_moment_give_the_same_bytes(self):
        directory = self.runs["demo_positive"].directory
        first = os.path.join(self.root, "same_1.pdf")
        second = os.path.join(self.root, "same_2.pdf")
        pdfreport.write_run_pdf(directory, first, created=WHEN)
        pdfreport.write_run_pdf(directory, second, created=WHEN)
        with open(first, "rb") as one, open(second, "rb") as two:
            self.assertEqual(one.read(), two.read())

    def test_the_light_paper_says_the_same_things(self):
        directory = self.runs["demo_divergent"].directory
        dark = os.path.join(self.root, "paper_dark.pdf")
        light = os.path.join(self.root, "paper_light.pdf")
        pdfreport.write_run_pdf(directory, dark, created=WHEN)
        pdfreport.write_run_pdf(directory, light, paper="light", created=WHEN)
        self.assertEqual(pdfcanvas.text_of(dark), pdfcanvas.text_of(light))
        with open(dark, "rb") as one, open(light, "rb") as two:
            self.assertNotEqual(one.read(), two.read())

    def test_report_pdf_on_light_paper_keeps_the_runs_own_report(self):
        directory = self.runs["demo_negative"].directory
        with open(self.pdf_of("demo_negative"), "rb") as handle:
            before = handle.read()
        code, out, _err = run_cli("report", directory, "--pdf", "--paper", "light")
        self.assertEqual(code, 0)
        light = os.path.join(directory, "demo_negative_R1_report_light.pdf")
        self.assertTrue(os.path.isfile(light))
        self.assertIn(light, out)
        with open(self.pdf_of("demo_negative"), "rb") as handle:
            self.assertEqual(handle.read(), before)

    # ------------------------------------------------------ several runs

    def consolidated(self, name="cons", **keywords):
        return pdfreport.write_consolidated(
            [os.path.join(self.root, "out")], out_directory=os.path.join(self.root, name),
            created=WHEN, **keywords)

    def test_the_consolidated_report_writes_a_pdf_a_table_and_a_record(self):
        written = self.consolidated()
        self.assertEqual(os.path.basename(written["directory"]),
                         "consolidated-3_runs-20261230-053000")
        self.assertEqual(sorted(os.listdir(written["directory"])),
                         ["consolidated.json", "consolidated_report.pdf",
                          "consolidated_table.tsv"])
        self.assertEqual(written["runs"], 3)

    def test_the_companion_table_holds_the_runs_own_figures_and_nothing_else(self):
        written = self.consolidated("cons_table")
        with open(written["table_tsv"], encoding="utf-8", newline="") as handle:
            lines = [line for line in handle if not line.startswith("#")]
        rows = list(csv.DictReader(lines, delimiter="\t"))
        self.assertEqual(tuple(rows[0].keys()), pdfreport.COMPANION_COLUMNS)
        expected = {}
        for sample, result in self.runs.items():
            for record in result.payload["viruses"]:
                expected[(sample + "_R1", record["reference"])] = record
        self.assertEqual(len(rows), len(expected))
        for row in rows:
            record = expected[(row["sample"], row["reference"])]
            self.assertEqual(row["call"], record["call"])
            self.assertEqual(int(row["reads"]), record["reads"]["total"])
            self.assertAlmostEqual(float(row["confidence_percent"]),
                                   record["confidence_percent"], places=3)
            self.assertEqual(row["confirmation_required"], "true")
        forbidden = ("sensitivity", "specificity", "accuracy", "p_value", "probability",
                     "infected", "diagnosis")
        for column in pdfreport.COMPANION_COLUMNS:
            for word in forbidden:
                self.assertNotIn(word, column)

    def test_the_table_file_starts_with_what_the_numbers_are(self):
        written = self.consolidated("cons_head")
        with open(written["table_tsv"], encoding="utf-8") as handle:
            head = [line for line in handle if line.startswith("#")]
        text = " ".join(head)
        self.assertIn(constraints.CONFIRMATION, text)
        self.assertIn("not a probability of infection", text.lower())

    def test_the_record_names_every_run_and_the_checksum_of_what_was_read(self):
        written = self.consolidated("cons_json")
        with open(written["json"], encoding="utf-8") as handle:
            record = json.load(handle)
        self.assertEqual(len(record["runs"]), 3)
        import hashlib

        for entry in record["runs"]:
            results = os.path.join(entry["directory"], entry["results_json"])
            with open(results, "rb") as handle:
                self.assertEqual(entry["results_sha256"],
                                 "sha256:" + hashlib.sha256(handle.read()).hexdigest())
        self.assertEqual(record["constraints"], constraints.as_record())

    def test_the_consolidated_pages_carry_the_same_notices(self):
        written = self.consolidated("cons_text")
        pages = words(written["pdf"])
        for page in pages:
            self.assertIn(constraints.CONFIRMATION, page)
            self.assertIn("Not a probability of infection", page)
        text = " ".join(pages)
        self.assertIn("Screening and triage. Not a diagnosis.", text)
        self.assertIn("INCLUDES TEST RUNS", text)
        self.assertEqual(claims_in(text), [])
        self.assertIn("not evidence that the virus is absent", text)
        for sample in SAMPLES:
            self.assertIn(sample + "_R1", text)

    def test_runs_that_are_not_alike_are_said_to_be_not_alike(self):
        runs = [pdfreport.load_run(result.directory) for result in self.runs.values()]
        self.assertEqual(pdfreport.comparability_warnings(runs), [])
        other = json.loads(json.dumps(runs[0]["payload"]))
        other["catalogue"]["version"] = "another"
        changed = dict(runs[0], payload=other)
        warnings = pdfreport.comparability_warnings([changed, runs[1]])
        self.assertTrue(any("different catalogues" in warning for warning in warnings),
                        warnings)

    def test_a_stopped_consolidation_leaves_nothing_behind(self):
        out = os.path.join(self.root, "stopped")
        calls = []

        def stop():
            calls.append(1)
            return len(calls) > 2

        with self.assertRaises(pdfreport.Stopped):
            pdfreport.write_consolidated([os.path.join(self.root, "out")], out_directory=out,
                                         stop=stop, created=WHEN)
        self.assertFalse(os.path.isdir(out) and os.listdir(out))

    def test_the_consolidate_command_prints_what_it_wrote(self):
        out_dir = os.path.join(self.root, "cli_cons")
        code, out, _err = run_cli("consolidate", os.path.join(self.root, "out"),
                                  "--out", out_dir, "--title", "First batch")
        self.assertEqual(code, 0)
        self.assertIn("Consolidated report over 3 run(s)", out)
        folder = os.path.join(out_dir, os.listdir(out_dir)[0])
        self.assertIn("First batch", " ".join(words(
            os.path.join(folder, "consolidated_report.pdf"))))

    def test_consolidate_refuses_a_folder_with_no_runs(self):
        with tempfile.TemporaryDirectory() as empty:
            code, _out, err = run_cli("consolidate", empty)
        self.assertEqual(code, 1)
        self.assertIn("Not done. ", err)
        self.assertIn("What to do: ", err)


if __name__ == "__main__":
    unittest.main()
