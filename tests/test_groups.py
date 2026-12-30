"""A long list of references is shown by name group, and nothing is lost by it.

A real catalogue holds many records of one virus, and different reads fit
different records best, so one virus can come back as many references.
These tests pin what the report does then: one mark and one row per name
group, every reference still in the tables on disk, the same notices on every
page, and a full report for whoever asks for it.

No test here needs BLAST+: the run folders are written by hand, which is also
how a report is made from a run copied from another computer.
"""

import contextlib
import csv
import datetime
import io
import json
import os
import sys
import tempfile
import unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)

from tests.test_constraints import claims_in  # noqa: E402
from virusmapper import cli  # noqa: E402
from virusmapper.core import constraints, groups, pdfcanvas, pdfreport, report  # noqa: E402

WHEN = datetime.datetime(2026, 12, 30, 9, 8,
                         tzinfo=datetime.timezone(datetime.timedelta(hours=-5)))


def a_record(accession, name, call="detected", reads=2400, identity=97.0, breadth=0.99,
             species=None):
    below = identity < 90.0
    return {
        "reference": accession,
        "taxonomy": {"name": name, "genus": None, "family": None, "ictv_species": species,
                     "ictv_msl": None},
        "source": {"host": None, "country": None, "segment": None},
        "reads": {"unique": reads, "total": reads, "rpm": 1e6 * reads / 4800.0},
        "coverage": {"breadth_fraction": breadth, "depth_mean": 20.0, "depth_median": 20.0,
                     "depth_max": 40, "uncovered_positions": 10},
        "identity": {"mean_percent": identity, "basis": "alignment",
                     "below_species_demarcation": below},
        "evalue": {"median": 1e-40, "best": 1e-50},
        "evenness": 0.98, "dispersion": 1.0,
        "position_bins": [3 + (index % 7) for index in range(100)],
        "confidence_percent": 100.0 if call == "detected" else 40.0,
        "confidence_basis": "pvdp-2021-logistic",
        "call": call, "call_reasons": [], "call_failures": [],
        "is_demo_slice": False, "confirmation_required": True,
        "flags": ["ref_below_species_demarcation"] if below else [],
    }


def a_payload(records, sample="plot_7_R1"):
    return {
        "run": {"run_id": "a1b2c3d4e5f6", "results_folder": "results-RUN-%s" % sample,
                "kind": "RUN", "started_at": "2026-12-30T09:08:34-05:00", "sample": sample,
                "total_reads": 4800, "collapsed_reads": 4097, "reads_aligned": 4800,
                "reads_unaligned": 0, "aligner": "dc-megablast", "host_subtraction": None},
        "catalogue": {"catalogue_id": "potato-test", "version": "20261230",
                      "catalogue_class": "custom", "record_count": 36521},
        "thresholds": {"species_demarcation": 90.0, "min_identity": 90.0},
        "viruses": records,
        "flags": [],
        "confirmation_required": True,
        "constraints": constraints.as_record(),
    }


def many_isolates():
    """Two viruses as a real catalogue returns them: hundreds of records, plus a third."""

    records = []
    for index in range(300):
        call = ("detected", "weak", "below_threshold")[index % 3]
        records.append(a_record(
            "PVY%06d.1" % index, "Potato virus Y isolate GG%d, complete genome" % index,
            call=call, reads=2400 - index, identity=99.0 - index * 0.04))
    for index in range(250):
        records.append(a_record(
            "PVX%06d.1" % index, "Potato virus X strain RE%d coat protein gene" % index,
            call="detected" if index < 100 else "weak", reads=2300 - index,
            identity=98.0 - index * 0.03))
    records.append(a_record("PLRV00001.1", "Potato leafroll virus isolate L1", call="weak",
                            reads=40, identity=86.0, breadth=0.2))
    return records


def a_run_folder(root, records, sample="plot_7_R1", folder=None):
    directory = os.path.join(root, folder or "results-RUN-%s-potato_test" % sample)
    os.makedirs(directory)
    with open(os.path.join(directory, sample + "_results.json"), "w",
              encoding="utf-8") as handle:
        json.dump(a_payload(records, sample), handle)
    return directory


def pages(path):
    return [" ".join(page) for page in pdfcanvas.text_of(path)]


def run_cli(*argv):
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = cli.main(list(argv))
    return code, out.getvalue(), err.getvalue()


class NameTests(unittest.TestCase):
    def test_a_name_is_cut_after_the_virus_word_and_its_letter_or_number(self):
        for name, group in (
            ("Potato virus Y isolate GG517, complete genome", "Potato virus Y"),
            ("Potato virus Y strain NTN coat protein gene, partial cds", "Potato virus Y"),
            ("Potato virus Y, complete genome", "Potato virus Y"),
            ("Potato virus Y P1 gene", "Potato virus Y"),
            ("Potato virus X", "Potato virus X"),
            ("Tobacco mosaic virus, complete genome", "Tobacco mosaic virus"),
            ("Tomato spotted wilt virus segment L, complete sequence",
             "Tomato spotted wilt virus"),
            ("Potato leafroll virus isolate X1", "Potato leafroll virus"),
            ("Potato spindle tuber viroid isolate A", "Potato spindle tuber viroid"),
            ("Grapevine leafroll-associated virus 3 isolate 621",
             "Grapevine leafroll-associated virus 3"),
            ("Cucumber mosaic virus RNA 2, complete sequence", "Cucumber mosaic virus"),
            ("Influenza A virus (A/Puerto Rico/8/1934(H1N1))", "Influenza A virus"),
            ("Potyvirus yituberosi isolate Q", "Potyvirus yituberosi"),
            ("UNVERIFIED: Potato virus Y isolate Z", "Potato virus Y"),
            ("MAG: Tomato mosaic virus isolate 3", "Tomato mosaic virus"),
        ):
            with self.subTest(name=name):
                self.assertEqual(groups.group_name(name), group)

    def test_a_name_with_no_such_word_is_cut_at_the_first_describing_word(self):
        self.assertEqual(groups.group_name("Solanum tuberosum chloroplast, complete genome"),
                         "Solanum tuberosum chloroplast")
        self.assertEqual(groups.group_name("Unnamed sequence isolate 7"), "Unnamed sequence")
        self.assertEqual(groups.group_name("contig_17"), "contig_17")
        self.assertEqual(groups.group_name(""), "")
        self.assertEqual(groups.group_name(None), "")

    def test_the_species_of_the_catalogue_is_used_where_there_is_one(self):
        record = a_record("NC_1.1", "Potato virus Y isolate Q", species="Potyvirus yituberosi")
        self.assertEqual(groups.name_of(record), "Potyvirus yituberosi")
        nameless = a_record("NC_2.1", "")
        self.assertEqual(groups.name_of(nameless), "NC_2.1")


class GroupTests(unittest.TestCase):
    def test_the_leading_reference_has_the_strongest_call_then_the_most_reads(self):
        records = [
            a_record("A.1", "Potato virus Y isolate a", call="weak", reads=5000),
            a_record("B.1", "potato virus y strain b", call="detected", reads=900),
            a_record("C.1", "Potato virus Y isolate c", call="detected", reads=1200,
                     identity=93.5),
            a_record("D.1", "Potato virus X isolate d", call="below_threshold", reads=9000),
        ]
        found = groups.groups_of(records)
        self.assertEqual([group["name"] for group in found], ["Potato virus Y", "Potato virus X"])
        first = found[0]
        self.assertEqual(first["leader"]["reference"], "C.1")
        self.assertEqual([record["reference"] for record in first["records"]],
                         ["C.1", "B.1", "A.1"])
        self.assertEqual(first["count"], 3)
        self.assertEqual(first["calls"], {"detected": 2, "weak": 1, "below_threshold": 0})
        self.assertEqual(first["identity_range"], (93.5, 97.0))

    def test_every_record_is_in_exactly_one_group(self):
        records = many_isolates()
        found = groups.groups_of(records)
        self.assertEqual(sum(group["count"] for group in found), len(records))
        self.assertEqual(sorted(record["reference"] for group in found
                                for record in group["records"]),
                         sorted(record["reference"] for record in records))
        self.assertEqual([group["name"] for group in found],
                         ["Potato virus Y", "Potato virus X", "Potato leafroll virus"])

    def test_a_list_is_long_above_the_limit_and_not_at_it(self):
        records = [a_record("R%d.1" % index, "Virus %d" % index)
                   for index in range(groups.SUMMARY_ABOVE + 1)]
        self.assertTrue(groups.is_long(records))
        self.assertFalse(groups.is_long(records[:-1]))
        self.assertFalse(groups.is_long([]))

    def test_the_sentence_under_a_row_counts_the_group(self):
        found = groups.groups_of(many_isolates())
        self.assertEqual(
            groups.line(found[0]),
            "Name group Potato virus Y: leading reference of 300 (100 detected, 100 weak, "
            "100 below threshold). Mean identity in the group from 87.0% to 99.0%.")
        self.assertEqual(groups.line(found[2]),
                         "Name group Potato leafroll virus: this is its only reported reference.")
        self.assertEqual(groups.calls_text({"detected": 0, "weak": 2}), "2 weak")
        self.assertEqual(groups.calls_text({}), "none")

    def test_the_rule_says_a_group_is_not_a_species_assignment(self):
        self.assertIn("not a species assignment", groups.RULE)
        self.assertEqual(claims_in(groups.RULE), [])


class LongReportTests(unittest.TestCase):
    """The run report of a run that names 551 references."""

    @classmethod
    def setUpClass(cls):
        cls.work = tempfile.TemporaryDirectory()
        cls.records = many_isolates()
        cls.directory = a_run_folder(cls.work.name, cls.records)
        cls.summary = pdfreport.write_run_pdf(cls.directory, created=WHEN)
        cls.full = pdfreport.write_run_pdf(cls.directory, created=WHEN, full=True)
        cls.summary_pages = pages(cls.summary)
        cls.full_pages = pages(cls.full)

    @classmethod
    def tearDownClass(cls):
        cls.work.cleanup()

    def test_the_report_of_a_long_list_stays_short(self):
        self.assertLessEqual(len(self.summary_pages), 4)
        self.assertGreater(len(self.full_pages), 15)

    def test_the_first_page_says_how_many_references_and_groups_there_are(self):
        first = self.summary_pages[0]
        self.assertIn("Identity and abundance of each name group", first)
        self.assertIn("Potato virus Y (300)", first)
        self.assertIn("Potato virus X (250)", first)
        self.assertIn("One mark per name group; in brackets, its number of references.", first)
        text = " ".join(self.summary_pages)
        self.assertIn("Reads aligned to these references, by name group", text)
        self.assertIn("This run reports 551 references (200 detected, 251 weak, 100 below "
                      "threshold) in 3 name groups.", " ".join(text.split()))

    def test_the_report_says_why_the_list_is_long_and_decides_nothing(self):
        text = " ".join(" ".join(self.summary_pages).split())
        self.assertIn("A read is counted for one reference, the one it fits best among "
                      "up to 50 that the search keeps for it.",
                      text)
        self.assertIn("The tool does not decide which record of a group is the one in the "
                      "sample.", text)
        self.assertIn("It is not a species assignment.", text)

    def test_each_group_has_the_row_of_its_leading_reference(self):
        text = " ".join(" ".join(self.summary_pages).split())
        for leader in ("PVY000000.1", "PVX000000.1", "PLRV00001.1"):
            self.assertIn(leader, text)
        self.assertIn("Name group Potato virus Y: leading reference of 300 (100 detected, "
                      "100 weak, 100 below threshold).", text)
        self.assertIn("Name group Potato leafroll virus: this is its only reported reference.",
                      text)
        # A reference that leads no group has no row in the summary.
        self.assertNotIn("PVY000150.1", text)

    def test_the_summary_says_where_every_reference_is(self):
        text = " ".join(" ".join(self.summary_pages).split())
        self.assertIn("Every reference has its own row in plot_7_R1_summary.tsv", text)
        self.assertIn("report RUN --pdf --full", text)

    def test_the_full_report_has_a_row_for_every_reference(self):
        text = " ".join(self.full_pages)
        for record in self.records:
            self.assertIn(record["reference"], text)
        self.assertIn("Every reference has a row below", " ".join(text.split()))
        # Its figure is still one mark per group: 551 marks are a blot.
        self.assertIn("Identity and abundance of each name group", self.full_pages[0])

    def test_a_weak_record_below_the_demarcation_keeps_its_warning(self):
        text = " ".join(" ".join(self.summary_pages).split())
        self.assertIn("below the species demarcation", text.lower())

    def test_every_page_of_both_reports_carries_the_notices(self):
        for page in self.summary_pages + self.full_pages:
            self.assertIn(constraints.CONFIRMATION, page)
            self.assertIn(pdfreport.SCORE_NOTE, page)

    def test_no_page_states_a_performance_figure_or_an_infection(self):
        for page in self.summary_pages + self.full_pages:
            self.assertEqual(claims_in(page), [])

    def test_the_two_reports_have_names_of_their_own(self):
        self.assertEqual(os.path.basename(self.summary), "plot_7_R1_report.pdf")
        self.assertEqual(os.path.basename(self.full), "plot_7_R1_report_full.pdf")
        run = pdfreport.load_run(self.directory)
        self.assertEqual(os.path.basename(pdfreport.run_pdf_path(run, paper="light", full=True)),
                         "plot_7_R1_report_full_light.pdf")
        self.assertTrue(pdfreport.is_summarised(run))

    def test_the_notes_above_the_figure_no_longer_share_a_line(self):
        first = pdfcanvas.text_of(self.summary)[0]
        self.assertIn("species demarcation 90%", first)
        self.assertNotIn("not every mark is named: see the table", first)

    def test_a_short_list_is_reported_as_before(self):
        with tempfile.TemporaryDirectory() as work:
            directory = a_run_folder(work, many_isolates()[:5])
            text = " ".join(pages(pdfreport.write_run_pdf(directory, created=WHEN)))
            self.assertIn("Identity and abundance of each reference", text)
            self.assertNotIn("name group", text)
            self.assertFalse(pdfreport.is_summarised(pdfreport.load_run(directory)))

    def test_many_different_viruses_show_the_strongest_groups_and_say_how_many(self):
        records = [a_record("V%05d.1" % index, "Madeup %d virus isolate 1" % index,
                            reads=3000 - index) for index in range(70)]
        with tempfile.TemporaryDirectory() as work:
            directory = a_run_folder(work, records)
            text = " ".join(" ".join(pages(
                pdfreport.write_run_pdf(directory, created=WHEN))).split())
        self.assertIn("in 70 name groups", text)
        self.assertIn("The %d strongest groups of 70 are shown." % pdfreport.GROUP_LIMIT, text)
        self.assertIn("V00000.1", text)
        self.assertIn("V%05d.1" % (pdfreport.GROUP_LIMIT - 1), text)
        self.assertNotIn("V%05d.1" % pdfreport.GROUP_LIMIT, text)
        self.assertIn("Not every mark is named: see the table.", text)

    def test_the_command_writes_the_full_report_beside_the_runs_own(self):
        with tempfile.TemporaryDirectory() as work:
            directory = a_run_folder(work, many_isolates())
            code, out, _err = run_cli("report", directory, "--pdf")
            self.assertEqual(code, 0)
            self.assertIn("551 references", out)
            self.assertIn("--full", out)
            code, out, _err = run_cli("report", directory, "--pdf", "--full")
            self.assertEqual(code, 0)
            self.assertNotIn("--full", out)
            self.assertEqual(sorted(name for name in os.listdir(directory)
                                    if name.endswith(".pdf")),
                             ["plot_7_R1_report.pdf", "plot_7_R1_report_full.pdf"])


class LongTextReportTests(unittest.TestCase):
    """What the terminal prints for the same run."""

    @classmethod
    def setUpClass(cls):
        cls.records = many_isolates()
        cls.text = report.render_text_report(a_payload(cls.records))
        cls.flat = " ".join(cls.text.split())

    def test_a_long_list_is_printed_by_name_group(self):
        self.assertIn("Reads aligned to 551 references (200 detected, 251 weak, 100 below "
                      "threshold) in 3 name groups.", self.flat)
        self.assertIn("This is sequence similarity, not a diagnosis.", self.flat)
        self.assertLess(len(self.text.splitlines()), 60)
        for leader in ("PVY000000.1", "PVX000000.1", "PLRV00001.1"):
            self.assertIn(leader, self.text)
        self.assertNotIn("PVY000150.1", self.text)
        self.assertIn("-> Name group Potato virus Y: leading reference of 300 (100 detected, "
                      "100 weak, 100 below threshold).", self.flat)

    def test_it_says_why_the_list_is_long_and_where_every_reference_is(self):
        self.assertIn("A read is counted for one reference, the one it fits best among "
                      "up to 50 that the search keeps for it.",
                      self.flat)
        self.assertIn("It is not a species assignment.", self.flat)
        self.assertIn("Every one of the 551 references has its own row in "
                      "plot_7_R1_summary.tsv", self.flat)
        self.assertIn("`virusmapper report RUN --full` prints them all.", self.flat)

    def test_a_leading_reference_below_the_demarcation_keeps_its_note(self):
        row = self.text.index("PLRV00001.1")
        self.assertIn("below the species demarcation", self.text[row:row + 500].lower())

    def test_the_notice_is_still_first_and_no_claim_is_made(self):
        self.assertTrue(self.text.startswith("! "))
        self.assertIn("EPPO PM 7/151", self.flat)
        self.assertEqual(claims_in(self.text), [])

    def test_full_prints_a_row_for_every_reference(self):
        text = report.render_text_report(a_payload(self.records), full=True)
        for record in self.records:
            self.assertIn(record["reference"], text)
        self.assertNotIn("name group", text)

    def test_a_short_list_is_printed_as_before(self):
        text = report.render_text_report(a_payload(self.records[:5]))
        self.assertIn("Reads aligned to the following references.", text)
        self.assertNotIn("name group", text)

    def test_more_groups_than_fit_are_counted_and_not_dropped_in_silence(self):
        records = [a_record("V%05d.1" % index, "Madeup %d virus isolate 1" % index,
                            reads=3000 - index) for index in range(70)]
        flat = " ".join(report.render_text_report(a_payload(records)).split())
        self.assertIn("The %d strongest name groups of 70 are printed." % groups.GROUP_LIMIT,
                      flat)

    def test_the_command_prints_the_groups_and_full_prints_every_row(self):
        with tempfile.TemporaryDirectory() as work:
            directory = a_run_folder(work, self.records)
            code, out, _err = run_cli("report", directory)
            self.assertEqual(code, 0)
            self.assertIn("in 3 name groups", out)
            self.assertNotIn("PVY000150.1", out)
            code, out, _err = run_cli("report", directory, "--full")
            self.assertEqual(code, 0)
            self.assertIn("PVY000150.1", out)


class LongConsolidatedTests(unittest.TestCase):
    """One report over a long run and a short one."""

    @classmethod
    def setUpClass(cls):
        cls.work = tempfile.TemporaryDirectory()
        cls.long = many_isolates()
        cls.short = [a_record("NC_001616.1", "Potato virus Y"),
                     a_record("NC_011620.1", "Potato virus X", call="weak", reads=300)]
        runs = [a_run_folder(cls.work.name, cls.long, sample="plot_7_R1"),
                a_run_folder(cls.work.name, cls.short, sample="plot_8_R1")]
        cls.written = pdfreport.write_consolidated(
            runs, out_directory=os.path.join(cls.work.name, "cons"), created=WHEN)
        cls.text = " ".join(" ".join(pages(cls.written["pdf"])).split())

    @classmethod
    def tearDownClass(cls):
        cls.work.cleanup()

    def test_the_report_over_a_long_run_stays_short(self):
        self.assertLessEqual(len(pages(self.written["pdf"])), 5)

    def test_references_by_run_become_name_groups_by_run(self):
        self.assertIn("Name group", self.text)
        self.assertIn("The runs in this report name 553 references between them, so each row "
                      "is a name group.", self.text)
        self.assertIn("PVY000000.1, of 300", self.text)
        self.assertIn("NC_001616.1, of 1", self.text)
        self.assertIn("It is not a species assignment.", self.text)

    def test_the_long_run_has_a_row_per_group_and_the_short_one_a_row_per_reference(self):
        self.assertIn("A run that reports more than %d references has one row per name group "
                      "instead" % groups.SUMMARY_ABOVE, self.text)
        self.assertIn("Name group Potato virus Y: leading reference of 300", self.text)
        self.assertNotIn("PVY000150.1", self.text)
        self.assertIn("NC_011620.1", self.text)

    def test_the_table_file_keeps_every_reference_of_every_run(self):
        with open(self.written["table_tsv"], encoding="utf-8") as handle:
            lines = [line for line in handle if not line.startswith("#")]
        rows = list(csv.DictReader(lines, delimiter="\t"))
        self.assertEqual(len(rows), len(self.long) + len(self.short))
        self.assertIn("PVY000150.1", {row["reference"] for row in rows})

    def test_the_pages_carry_the_notices_and_state_no_claim(self):
        for page in pages(self.written["pdf"]):
            self.assertIn(constraints.CONFIRMATION, page)
            self.assertEqual(claims_in(page), [])


if __name__ == "__main__":
    unittest.main()
