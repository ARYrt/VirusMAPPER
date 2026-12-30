"""How the command line prints.

The form is PVDP's: one heading shape, the settings repeated before any work,
numbered steps that each end with their own totals and time, the results, and
the time of the whole run last. These tests hold the form, and the three places
where this tool does not follow PVDP: a failed step ends the output, the words
are this tool's own, and the call, the identity, the score and the flags of a
reference stay together.

The tests that run a sample need BLAST+ on PATH and skip without it.
"""

import contextlib
import io
import json
import os
import re
import shutil
import sys
import tempfile
import unittest
from unittest import mock

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)

from tests.test_constraints import claims_in  # noqa: E402
from virusmapper import DISPLAY_NAME, cli  # noqa: E402
from virusmapper.core import console, constraints, pipeline, report  # noqa: E402

CATALOGUE = os.path.join(REPO, "testdata", "catalogue")
READS = os.path.join(REPO, "testdata", "reads")
GENOMES = os.path.join(REPO, "testdata", "genomes", "viruses_of_resolution.fasta")

#: Labels of PVDP's output that this tool does not use for a result. The notice
#: uses two of the words, in the sentences that say what the score is not.
NOT_OUR_LABELS = ("detected viruses", "probability", "true positive", "infected")


def pvdp_labels_in(text):
    """The lines that begin with a label this tool does not print."""

    return [line for line in text.splitlines()
            if line.strip().lower().startswith(NOT_OUR_LABELS)]


def has_blastn():
    from virusmapper.core import tools

    return tools.find("blastn").available and tools.find("makeblastdb").available


def run_cli(*argv):
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = cli.main(list(argv))
    return code, out.getvalue(), err.getvalue()


def reads(sample, mate):
    return os.path.join(READS, "%s_R%d.fastq.gz" % (sample, mate))


class Clock(object):
    """A clock that moves only when it is told to."""

    def __init__(self):
        self.now = 100.0

    def __call__(self):
        return self.now


class FormTests(unittest.TestCase):
    def test_a_heading_is_a_blank_line_and_two_rules_of_42(self):
        lines = console.heading("Step 2 of 5: Host filter")
        self.assertEqual(lines, ["", "=" * 42, " Step 2 of 5: Host filter", "=" * 42])

    def test_the_program_name_and_results_are_centred(self):
        _blank, rule, title, _rule = console.program_heading()
        self.assertEqual(title.strip(), DISPLAY_NAME)
        left = len(title) - len(title.lstrip())
        self.assertIn(len(rule) - len(title) - left, (0, 1))
        self.assertEqual(console.results_heading()[2].strip(), "Results")

    def test_a_row_is_padded_with_spaces_to_one_column(self):
        short = console.row("Reads", "2,400")
        longer = console.row("Non-redundant sequences", "2,091")
        self.assertEqual(short.index("2,400"), console.LABEL)
        self.assertEqual(longer.index("2,091"), console.LABEL)
        self.assertNotIn("\t", short + longer)
        # A label too long for the column keeps its value, one space on.
        self.assertEqual(console.row("A label that is longer than the column", 1),
                         "A label that is longer than the column: 1")

    def test_numbers_are_grouped_and_other_values_are_left_alone(self):
        self.assertEqual(console.count(1000000), "1,000,000")
        self.assertEqual(console.count(7), "7")
        self.assertEqual(console.count("?"), "?")
        self.assertEqual(console.count(None), "None")

    def test_time_is_in_seconds_and_in_minutes_too_from_two_minutes(self):
        self.assertEqual(console.seconds(0.0321), "0.032 seconds")
        self.assertEqual(console.seconds(119.9), "119.900 seconds")
        self.assertEqual(console.seconds(473.208), "473.208 seconds (7 min 53 s)")
        self.assertEqual(console.step_time(3, 1.5), "Execution time of step 3: 1.500 seconds")
        self.assertEqual(console.total_time(2), "Total execution time: 2.000 seconds")

    def test_the_output_is_plain_ascii_without_colour(self):
        lines = (console.program_heading() + console.results_heading()
                 + [console.row("Reads", console.count(12345)), console.total_time(130)])
        for line in lines:
            self.assertTrue(all(32 <= ord(char) < 127 for char in line), line)


class StoryTests(unittest.TestCase):
    def story(self, **options):
        self.clock = Clock()
        self.stream = io.StringIO()
        return console.Story(stream=self.stream, clock=self.clock, **options)

    def lines(self):
        return self.stream.getvalue().splitlines()

    def test_a_step_ends_with_its_totals_then_its_own_time(self):
        story = self.story(steps=2)
        story.begin("Collapse repeated reads")
        story.say("Reading a.fastq")
        self.clock.now += 0.25
        story.end([("Total reads", "2,400")])
        self.assertEqual(self.lines(), [
            "", "=" * 42, " Step 1 of 2: Collapse repeated reads", "=" * 42,
            "Reading a.fastq",
            "",
            "Total reads:              2,400",
            "",
            "Execution time of step 1: 0.250 seconds",
        ])

    def test_totals_follow_the_heading_directly_when_nothing_was_said(self):
        story = self.story(steps=5)
        story.begin("Scoring")
        story.end([("References scored", "1")])
        self.assertEqual(self.lines()[4:], [
            "References scored:        1", "", "Execution time of step 1: 0.000 seconds"])

    def test_a_step_that_was_not_chosen_is_still_shown(self):
        story = self.story(steps=5)
        story.skip("Host filter", "No host database was given.")
        text = self.stream.getvalue()
        self.assertIn(" Step 1 of 5: Host filter\n", text)
        self.assertIn("No host database was given.\n", text)
        self.assertIn("Execution time of step 1: 0.000 seconds\n", text)

    def test_steps_are_numbered_in_the_order_they_begin(self):
        story = self.story(steps=3)
        for title in ("One", "Two", "Three"):
            story.begin(title)
        story.end()
        text = self.stream.getvalue()
        for number, title in enumerate(("One", "Two", "Three"), 1):
            self.assertIn(" Step %d of 3: %s\n" % (number, title), text)
            self.assertIn("Execution time of step %d: " % number, text)

    def test_a_failed_step_says_where_it_stopped_and_gives_no_time(self):
        story = self.story(steps=5)
        story.begin("Collapse repeated reads")
        story.end()
        story.begin("Catalogue search")
        story.stopped()
        tail = self.lines()[-2:]
        self.assertEqual(tail, ["", "Stopped in step 2."])
        self.assertNotIn("Execution time of step 2", self.stream.getvalue())

    def test_the_total_is_the_whole_command(self):
        story = self.story()
        self.clock.now += 3
        story.total()
        self.assertEqual(self.lines()[-1], "Total execution time: 3.000 seconds")

    def test_quiet_prints_nothing(self):
        story = self.story(steps=1, quiet=True)
        story.program("a notice")
        story.parameters([("Catalogue", "x")])
        story.skip("Host filter", "none")
        story.stopped()
        story.total()
        self.assertEqual(self.stream.getvalue(), "")

    def test_parameters_sit_under_the_heading_or_one_line_under_a_notice(self):
        story = self.story()
        story.program()
        story.parameters([("Catalogue", "x")])
        self.assertEqual(self.lines()[3:], ["=" * 42, "Parameters", "Catalogue:                x"])
        story = self.story()
        story.program("line one", "line two")
        story.parameters([("Catalogue", "x")])
        self.assertEqual(self.lines()[4:], ["! line one", "! line two", "", "Parameters",
                                            "Catalogue:                x"])


class BlockTests(unittest.TestCase):
    """One reference, one fact to a line, under the table and never in its place."""

    RECORD = {
        "reference": "NC_001616.1",
        "taxonomy": {"name": "Potato virus Y", "genus": "Potyvirus", "family": "Potyviridae"},
        "call": "weak", "flags": ["ref_below_species_demarcation"],
        "reads": {"total": 2292, "rpm": 955000.0},
        "coverage": {"breadth_fraction": 1.0, "depth_median": 23},
        "identity": {"mean_percent": 86.2, "below_species_demarcation": True},
        "evalue": {"median": 2.4e-29}, "evenness": 0.99, "dispersion": 2.01,
        "confidence_percent": 100.0,
    }

    def test_the_block_names_the_reference_and_where_it_is_placed(self):
        lines = report.reference_block(self.RECORD)
        self.assertEqual(lines[0], "Potato virus Y, NC_001616.1 (Potyvirus/Potyviridae)")

    def test_the_genus_only_warning_is_directly_under_the_name(self):
        lines = report.reference_block(self.RECORD)
        self.assertTrue(lines[1].startswith("  ! below the species demarcation"), lines[1])
        self.assertIn("NOT of Potato virus Y", lines[1])

    def test_call_identity_score_and_flags_come_first_and_together(self):
        lines = report.reference_block(self.RECORD)
        labels = [line.split(":")[0].strip() for line in lines[2:6]]
        self.assertEqual(labels, ["Call", "Mean identity", "Confidence score", "Flags"])
        score = lines[4]
        self.assertIn("100.0", score)
        self.assertIn("not a probability", score)

    def test_values_are_in_one_column_and_numbers_are_grouped(self):
        lines = report.reference_block(self.RECORD)[2:]
        columns = {len(line) - len(line.split(":", 1)[1].lstrip()) for line in lines}
        self.assertEqual(columns, {console.BLOCK_LABEL + 2})
        text = "\n".join(lines)
        self.assertIn("Reads:                        2,292", text)
        self.assertIn("Reads per million:            955,000.0", text)
        self.assertIn("Median E-value:               2.4e-29", text)

    def test_a_fact_the_record_does_not_carry_is_left_out(self):
        record = {"reference": "X1", "taxonomy": {"name": "x"}, "call": "detected",
                  "identity": {"mean_percent": None}}
        lines = report.reference_block(record)
        self.assertEqual(lines[0], "x, X1")
        self.assertEqual([line.split(":")[0].strip() for line in lines[1:]],
                         ["Call", "Mean identity"])
        self.assertTrue(lines[2].endswith("n/a"))

    def test_the_text_report_keeps_the_table_and_puts_the_blocks_under_it(self):
        text = report.render_text_report({"run": {}, "catalogue": {}, "flags": [],
                                          "viruses": [self.RECORD]})
        lines = text.splitlines()
        header = next(i for i, line in enumerate(lines) if line.startswith("ACCESSION"))
        block = lines.index("Potato virus Y, NC_001616.1 (Potyvirus/Potyviridae)")
        self.assertLess(header, block)
        self.assertTrue(lines[header + 1].startswith("NC_001616.1"))
        self.assertIn("NOT of Potato virus Y", lines[header + 2])
        self.assertEqual(claims_in(text), [])
        self.assertEqual(pvdp_labels_in(text), [])

    def test_a_long_list_is_a_table_and_no_blocks(self):
        from virusmapper.core import groups

        records = []
        for index in range(groups.SUMMARY_ABOVE + 5):
            record = json.loads(json.dumps(self.RECORD))
            record["reference"] = "REF%05d.1" % index
            record["taxonomy"]["name"] = "Madeup %d virus" % index
            records.append(record)
        payload = {"run": {}, "catalogue": {}, "flags": [], "viruses": records}
        for full in (False, True):
            text = report.render_text_report(payload, full=full)
            self.assertNotIn("Confidence score:", text)
            self.assertIn("ACCESSION", text)

    def test_a_flag_is_two_short_lines(self):
        text = report.render_text_report({"run": {}, "catalogue": {}, "viruses": [], "flags": [
            {"severity": "warn", "flag": "ref_tie_position", "count": 4,
             "description": "positions where no base won the vote"}]})
        lines = text.splitlines()
        at = lines.index("QC flags:")
        self.assertEqual(lines[at + 1], "  [warn] ref_tie_position x4")
        self.assertEqual(lines[at + 2], "         positions where no base won the vote")


class EngineEventTests(unittest.TestCase):
    """What the engine tells a front end, so that a step can say what it does."""

    @unittest.skipUnless(has_blastn(), "BLAST+ not on PATH")
    def test_the_events_carry_the_numbers_a_step_prints(self):
        if cli.main(["db", "index", CATALOGUE]) != 0:
            self.skipTest("could not build the demo BLAST index")
        seen = []
        work = tempfile.mkdtemp(prefix="virusmapper-events-")
        self.addCleanup(shutil.rmtree, work, ignore_errors=True)
        with contextlib.redirect_stdout(io.StringIO()):
            pipeline.run(r1=reads("demo_positive", 1), r2=reads("demo_positive", 2),
                         database=CATALOGUE, output_root=work,
                         on_stage=lambda name, fraction, counts: seen.append(
                             (name, fraction, dict(counts))))
        search = next(counts for name, fraction, counts in seen
                      if name == "search" and fraction == 0.0)
        collapse = next(counts for name, fraction, counts in seen
                        if name == "collapse" and fraction == 1.0 and "unique" in counts)
        self.assertEqual(search["doing"], "viruses")
        self.assertEqual(search["catalogue"], "virusmapper-demo")
        # No host database: the search starts with every non-redundant sequence.
        self.assertEqual(search["sequences"], collapse["unique"])
        written = [counts for name, fraction, counts in seen
                   if name == "write" and fraction == 1.0][-1]
        folder = [name for name in os.listdir(work) if name.startswith("results-")]
        self.assertEqual(written["files"], len(os.listdir(os.path.join(work, folder[0]))))


@unittest.skipUnless(has_blastn(), "BLAST+ not on PATH")
class RunStoryTests(unittest.TestCase):
    """`virusmapper run` on the bundled samples, read as a person reads it."""

    @classmethod
    def setUpClass(cls):
        if cli.main(["db", "index", CATALOGUE]) != 0:
            raise unittest.SkipTest("could not build the demo BLAST index")
        cls.work = tempfile.mkdtemp(prefix="virusmapper-story-")
        cls.printed = {}
        for sample in ("demo_positive", "demo_divergent", "demo_negative"):
            cls.printed[sample] = run_cli(
                "run", "--r1", reads(sample, 1), "--r2", reads(sample, 2),
                "--db", CATALOGUE, "--out", cls.work)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.work, ignore_errors=True)

    def test_every_run_ends_well(self):
        for sample, (code, _out, _err) in self.printed.items():
            self.assertEqual(code, 0, sample)

    def test_the_story_is_heading_parameters_then_five_steps(self):
        _code, _out, err = self.printed["demo_positive"]
        lines = err.splitlines()
        self.assertEqual(lines[:5], console.program_heading() + ["Parameters"])
        # The notice is printed once, with the result it is about.
        self.assertNotIn(constraints.banner().splitlines()[0], err)
        titles = [line.strip() for line in lines if line.startswith(" Step ")]
        self.assertEqual(titles, [
            "Step 1 of 5: Collapse repeated reads",
            "Step 2 of 5: Host filter",
            "Step 3 of 5: Catalogue search",
            "Step 4 of 5: Scoring",
            "Step 5 of 5: Report files",
        ])
        times = [line for line in lines if line.startswith("Execution time of step ")]
        self.assertEqual([int(line.split()[4].rstrip(":")) for line in times], [1, 2, 3, 4, 5])
        self.assertTrue(lines[-1].startswith("Total execution time: "), lines[-1])

    def test_the_settings_are_repeated_also_the_ones_not_given(self):
        _code, _out, err = self.printed["demo_positive"]
        for row in (console.row("Sequence file 1", reads("demo_positive", 1)),
                    console.row("Sequence file 2", reads("demo_positive", 2)),
                    console.row("Host database", "none"),
                    console.row("Search", "dc-megablast"),
                    console.row("Thresholds", "default"),
                    console.row("Output folder", self.work)):
            self.assertIn(row + "\n", err)

    def test_each_step_gives_its_own_numbers(self):
        _code, _out, err = self.printed["demo_positive"]
        self.assertIn("Reading demo_positive_R1.fastq.gz\nReading demo_positive_R2.fastq.gz\n", err)
        self.assertRegex(err, r"Total reads: +4,800\n")
        self.assertRegex(err, r"Non-redundant sequences: +[\d,]+\nRedundancy: +\d+\.\d%\n")
        self.assertIn("No host database was given.\n", err)
        self.assertRegex(
            err, r"Running [\d,]+ non-redundant sequences against virusmapper-demo\n")
        self.assertRegex(err, r"Alignments kept: +[\d,]+\n")
        self.assertRegex(err, r"References scored: +2\n")
        self.assertRegex(err, r"Files written: +7\n")

    def test_one_line_per_scored_reference_is_not_printed(self):
        for _code, out, err in self.printed.values():
            self.assertNotIn("scored NC_", out + err)

    def test_the_result_is_on_stdout_and_opens_with_results_then_the_notice(self):
        for sample, (_code, out, err) in self.printed.items():
            lines = out.splitlines()
            self.assertEqual(lines[:4], console.results_heading(), sample)
            self.assertIn("screening and triage tool, not a diagnostic", lines[4], sample)
            self.assertIn("EPPO PM 7/151", " ".join(lines[4:9]), sample)
            self.assertNotIn(" Step ", out)
            self.assertNotIn("Results\n", err)
            self.assertRegex(out, r"\nResults written to .+results-TEST-%s_R1-" % sample)

    def test_the_words_are_this_tools_and_no_figure_is_claimed(self):
        for sample, (_code, out, err) in self.printed.items():
            self.assertEqual(claims_in(out + err), [], sample)
            self.assertEqual(pvdp_labels_in(out + err), [], sample)

    def test_the_divergent_sample_keeps_its_warning_in_the_table_and_in_the_block(self):
        _code, out, _err = self.printed["demo_divergent"]
        lines = out.splitlines()
        row = next(i for i, line in enumerate(lines) if line.startswith("NC_001616.1"))
        self.assertIn("NOT of Potato virus Y", lines[row + 1])
        block = lines.index("Potato virus Y, NC_001616.1 (Potyvirus/Potyviridae)")
        self.assertIn("NOT of Potato virus Y", lines[block + 1])
        self.assertRegex(lines[block + 2], r"^  Call: +weak$")

    def test_a_sample_without_alignments_is_not_called_free_of_viruses(self):
        _code, out, _err = self.printed["demo_negative"]
        self.assertIn("No reference in this catalogue had a retained alignment.", out)
        self.assertIn("not evidence that the sample is free of viruses", out)
        self.assertNotIn("Confidence score:", out)

    def test_json_prints_the_json_and_nothing_else(self):
        code, out, err = run_cli("run", "--r1", reads("demo_negative", 1), "--db", CATALOGUE,
                                 "--out", self.work, "--json")
        self.assertEqual(code, 0)
        self.assertEqual(err, "")
        self.assertIn("run", json.loads(out))

    def test_a_failed_step_ends_the_output_and_prints_no_results(self):
        """PVDP went on after a failed search and printed an empty list of
        viruses, which reads as a clean sample. This tool stops."""

        with mock.patch.object(pipeline, "_search", side_effect=RuntimeError("blastn broke")):
            code, out, err = run_cli("run", "--r1", reads("demo_positive", 1),
                                     "--db", CATALOGUE, "--out", self.work)
        self.assertEqual(code, 1)
        self.assertEqual(out, "")
        self.assertTrue(err.endswith("\nStopped in step 3.\nerror: blastn broke\n"), err[-200:])
        self.assertNotIn("Results", err)
        self.assertNotIn("Total execution time", err)
        self.assertNotIn("Step 4", err)

    def test_a_refused_input_is_one_error_line_before_any_step(self):
        code, out, err = run_cli("run", "--r1", "no-such-file.fastq", "--db", CATALOGUE,
                                 "--out", self.work)
        self.assertEqual(code, 1)
        self.assertEqual(out, "")
        self.assertNotIn(" Step ", err)
        self.assertTrue(err.endswith("\nerror: input file not found: no-such-file.fastq\n"))
        self.assertNotIn("Traceback", err)

    def test_report_prints_the_results_part_only(self):
        folder = sorted(name for name in os.listdir(self.work)
                        if name.startswith("results-TEST-demo_positive"))[0]
        code, out, err = run_cli("report", os.path.join(self.work, folder))
        self.assertEqual(code, 0)
        self.assertEqual(out.splitlines()[:4], console.results_heading())
        self.assertNotIn(" Step ", out + err)
        self.assertNotIn("Parameters", out + err)


@unittest.skipUnless(has_blastn(), "BLAST+ not on PATH")
class OtherCommandTests(unittest.TestCase):
    def setUp(self):
        self.work = tempfile.mkdtemp(prefix="virusmapper-commands-")
        self.addCleanup(shutil.rmtree, self.work, ignore_errors=True)

    def test_db_build_is_four_steps_and_says_that_masking_was_not_chosen(self):
        out_dir = os.path.join(self.work, "mine")
        code, out, err = run_cli("db", "build", GENOMES, "--out", out_dir)
        self.assertEqual(code, 0, err)
        lines = err.splitlines()
        self.assertEqual(lines[:5], console.program_heading() + ["Parameters"])
        self.assertIn(console.row("Masking", "not chosen") + "\n", err)
        self.assertEqual([line.strip() for line in lines if line.startswith(" Step ")], [
            "Step 1 of 4: Read the sequence files",
            "Step 2 of 4: Masking",
            "Step 3 of 4: Write the catalogue",
            "Step 4 of 4: Build the index",
        ])
        self.assertIn("Masking was not chosen.\n", err)
        self.assertIn("Reading viruses_of_resolution.fasta\n", err)
        self.assertRegex(err, r"Records kept: +5\nRecords left out: +0\n")
        self.assertTrue(lines[-1].startswith("Total execution time: "))
        self.assertEqual(out.splitlines()[:4], console.results_heading())
        self.assertIn(console.row("Catalogue", "mine") + "\n", out)
        self.assertRegex(out, r"Records: +5\nBases: +[\d,]+\n")
        self.assertIn("Notes:\n  - Topology not stated for 5 record(s)", out)

    def test_db_build_without_an_index_says_how_to_build_it_later(self):
        out_dir = os.path.join(self.work, "later")
        code, out, err = run_cli("db", "build", GENOMES, "--out", out_dir, "--no-index")
        self.assertEqual(code, 0, err)
        self.assertIn("The index was not asked for (--no-index).\n", err)
        self.assertIn("virusmapper db index %s" % out_dir, err)
        self.assertFalse(os.path.exists(os.path.join(out_dir, "sequences.nsq")))
        self.assertIn("not built", out)

    def test_db_import_is_three_steps(self):
        built = os.path.join(self.work, "source")
        self.assertEqual(run_cli("db", "build", GENOMES, "--out", built)[0], 0)
        code, out, err = run_cli("db", "import", os.path.join(built, "sequences"),
                                 "--out", os.path.join(self.work, "imported"))
        self.assertEqual(code, 0, err)
        self.assertEqual([line.strip() for line in err.splitlines()
                          if line.startswith(" Step ")], [
            "Step 1 of 3: Read the source",
            "Step 2 of 3: Write the catalogue",
            "Step 3 of 3: Build the index",
        ])
        # The staging file of an import is not the importer's business.
        self.assertNotIn("import.fasta", err)
        self.assertIn(console.row("Class", "custom") + "\n", out)

    def test_a_build_that_fails_stops_and_prints_no_results(self):
        empty = os.path.join(self.work, "empty.fasta")
        with open(empty, "w", encoding="ascii") as handle:
            handle.write("")
        code, out, err = run_cli("db", "build", empty, "--out", os.path.join(self.work, "x"))
        self.assertEqual(code, 1)
        self.assertEqual(out, "")
        self.assertIn("\nStopped in step 1.\nerror: ", err)
        self.assertNotIn("Results", err)

    def test_doctor_has_the_heading_the_version_and_label_rows(self):
        import virusmapper

        code, out, _err = run_cli("doctor")
        self.assertEqual(code, 0)
        lines = out.splitlines()
        self.assertEqual(lines[:4], console.program_heading())
        self.assertEqual(lines[4], console.row("Version", "v" + virusmapper.__version__))
        self.assertRegex(out, r"\[ok  \] blastn ")
        self.assertRegex(out, r"\nInstall root: +\S")
        self.assertRegex(out, r"\nOutput folder: +\S")
        self.assertTrue(out.endswith("\nEverything a run needs is present.\n"))

    def test_short_answers_stay_short(self):
        code, out, err = run_cli("db", "index", CATALOGUE)
        self.assertEqual(code, 0)
        self.assertEqual(len(out.splitlines()), 1)
        self.assertNotIn("=" * 42, out + err)
        code, out, err = run_cli("db", "verify", CATALOGUE)
        self.assertEqual((code, len(out.splitlines())), (0, 1))
        self.assertNotIn("=" * 42, out + err)

    def test_stress_is_one_step_for_each_part_it_writes(self):
        code, out, err = run_cli("stress", "--out", os.path.join(self.work, "stress"),
                                 "--size-gb", "0.004", "--virus-only-gb", "0.002",
                                 "--background-mb", "0.2")
        self.assertEqual(code, 0, err)
        self.assertEqual([line.strip() for line in err.splitlines()
                          if line.startswith(" Step ")], [
            "Step 1 of 3: Background", "Step 2 of 3: Mixed reads",
            "Step 3 of 3: Virus-only reads"])
        self.assertIn("Writing stress_mixed_R1.fastq and stress_mixed_R2.fastq\n", err)
        self.assertEqual(out.splitlines()[:4], console.results_heading())
        self.assertIn("These reads were written by a program.", out)


class NoStrayStyleTests(unittest.TestCase):
    def test_the_command_line_module_builds_no_heading_by_hand(self):
        """One shape, from one place: a rule typed by hand would drift from it."""

        with open(os.path.join(REPO, "virusmapper", "cli.py"), encoding="utf-8") as handle:
            source = handle.read()
        self.assertIsNone(re.search(r"={8,}", source))
        self.assertNotIn("\\t", source)


if __name__ == "__main__":
    unittest.main()
