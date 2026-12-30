"""How the command line prints.

A command that works for a while prints its name, what it is going to work on,
and one line for each step: the name of the step when it starts, and what the
step did and how long it took when it ends. Then the time of the whole command,
and after that the result, which is this tool's own report.

These tests hold that form, and four things around it:

- the steps go to stderr and the result to stdout, and ``--json`` prints the
  JSON and nothing else;
- a step that fails ends its line with ``stopped``, and nothing follows but the
  error: no later step and no report over an empty list, which would read as a
  sample in which nothing was found;
- the commands that answer at once (``doctor``, ``storage``, ``report``,
  ``consolidate``, the short ``db`` answers) print no steps;
- the form is this tool's own. The idea of telling a run step by step, with
  numbers that are easy to read, is taken from PVDP (Gutierrez et al. 2021).
  None of its headings, labels or separators is printed.

The tests that run a sample need BLAST+ on PATH and skip without it.
"""

import contextlib
import io
import json
import os
import random
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)

from tests.test_constraints import claims_in  # noqa: E402
from virusmapper import DISPLAY_NAME, __version__, cli  # noqa: E402
from virusmapper.core import console, constraints, pipeline  # noqa: E402

CATALOGUE = os.path.join(REPO, "testdata", "catalogue")
READS = os.path.join(REPO, "testdata", "reads")
GENOMES = os.path.join(REPO, "testdata", "genomes", "viruses_of_resolution.fasta")

#: The two modules that decide what a command prints.
PRINTING_MODULES = (os.path.join(REPO, "virusmapper", "cli.py"),
                    os.path.join(REPO, "virusmapper", "core", "console.py"))

#: Words of PVDP's terminal output. None is printed by this tool, and none is
#: in the source of the modules that print.
PVDP_WORDS = (
    "Step 1:", "Execution time of step", "Total execution time", "Continuing with",
    "Total sequences", "Non-redundant sequences", "Redundancy", "Detected viruses",
)

#: Labels of PVDP's result that this tool does not use for a result. The notice
#: uses two of the words, in the sentences that say what the score is not, so
#: only a line that begins with one of them is a fault.
NOT_OUR_LABELS = ("detected viruses", "probability", "true positive", "infected")

#: One step line: its number, how many steps there are, its name, its result
#: and its time. Result and time are at least two spaces apart.
STEP = re.compile(r"^  \[(\d+)/(\d+)\] (.+?) \.{3,} (.+?) {2,}(\S(?:.*\S)?)$")

RUN_STEPS = ["Grouping identical reads", "Removing host reads", "Searching the catalogue",
             "Scoring each reference", "Writing the files"]


def pvdp_labels_in(text):
    """The lines that begin with a label this tool does not print."""

    return [line for line in text.splitlines()
            if line.strip().lower().startswith(NOT_OUR_LABELS)]


def pvdp_form_in(text):
    """What ``text`` has of PVDP's output: a word of it, a rule, a bare heading."""

    found = [word for word in PVDP_WORDS if word.lower() in text.lower()]
    for line in text.splitlines():
        if re.search(r"={4,}", line):
            found.append("a rule: " + line)
        if line.strip().rstrip(":") in ("Parameters", "Results"):
            found.append("a heading: " + line)
    return found


def has_blastn():
    from virusmapper.core import tools

    return tools.find("blastn").available and tools.find("makeblastdb").available


def can_mask():
    from virusmapper.core import tools

    return tools.find("dustmasker").available and tools.find("windowmasker").available


def run_cli(*argv):
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = cli.main(list(argv))
    return code, out.getvalue(), err.getvalue()


def reads(sample, mate):
    return os.path.join(READS, "%s_R%d.fastq.gz" % (sample, mate))


def steps_in(text):
    """Every step line of ``text`` as (number, of, name, result, time)."""

    found = []
    for line in text.splitlines():
        match = STEP.match(line)
        if match:
            number, of, name, result, took = match.groups()
            found.append((int(number), int(of), name, result, took))
    return found


def settings_in(text):
    """The labels of the settings block, in the order they are printed."""

    lines = text.splitlines()
    start = lines.index("") + 1
    block = lines[start:lines.index("", start)]
    return [line.split("  ")[1].strip() for line in block if line[2:3] != " "]


def read_source(path):
    with open(path, encoding="utf-8") as handle:
        return handle.read()


class Clock(object):
    """A clock that moves only when it is told to."""

    def __init__(self):
        self.now = 100.0

    def __call__(self):
        return self.now


class FormTests(unittest.TestCase):
    def test_the_title_is_the_name_and_the_version(self):
        self.assertEqual(console.title(), "%s, v%s" % (DISPLAY_NAME, __version__))
        self.assertRegex(console.title(), r"^VirusMAPPER 2\.0, v\d+\.\d+\.\d+$")

    def test_numbers_are_grouped_and_other_values_are_left_alone(self):
        self.assertEqual(console.count(1000000), "1,000,000")
        self.assertEqual(console.count(7), "7")
        self.assertEqual(console.count("?"), "?")
        self.assertEqual(console.count(None), "None")
        self.assertEqual(console.count(True), "True")

    def test_a_count_has_its_word_in_the_singular_or_the_plural(self):
        self.assertEqual(console.counted(1, "reference"), "1 reference")
        self.assertEqual(console.counted(2, "reference"), "2 references")
        self.assertEqual(console.counted(0, "read"), "0 reads")
        self.assertEqual(console.counted(1284, "record"), "1,284 records")
        self.assertEqual(console.counted(2, "entry", "entries"), "2 entries")

    def test_time_is_seconds_then_minutes_then_hours(self):
        self.assertEqual(console.duration(0), "0.00 s")
        self.assertEqual(console.duration(0.44), "0.44 s")
        self.assertEqual(console.duration(59.99), "59.99 s")
        self.assertEqual(console.duration(473.208), "7 min 53 s")
        self.assertEqual(console.duration(3840), "1 h 04 min")
        self.assertEqual(console.duration(-3), "0.00 s")

    def test_a_minute_is_never_written_as_sixty_seconds(self):
        # 59.995 would round to "60.00 s".
        self.assertEqual(console.duration(59.994), "59.99 s")
        self.assertEqual(console.duration(59.995), "1 min 00 s")
        self.assertEqual(console.duration(3599.6), "1 h 00 min")

    def test_settings_are_two_columns_and_a_list_goes_on_below(self):
        lines = console.settings([
            ("reads", ["plot7_R1.fastq.gz", "plot7_R2.fastq.gz"]),
            ("catalogue", "my-viruses"),
            ("processors", 8),
        ])
        self.assertEqual(lines, [
            "  reads        plot7_R1.fastq.gz",
            "               plot7_R2.fastq.gz",
            "  catalogue    my-viruses",
            "  processors   8",
        ])

    def test_a_setting_without_a_value_is_left_out(self):
        lines = console.settings([("catalogue", "x"), ("search", None), ("results", "out")])
        self.assertEqual(lines, ["  catalogue   x", "  results     out"])
        self.assertEqual(console.settings([]), [])
        self.assertEqual(console.settings([("search", None)]), [])


class RunSettingsTests(unittest.TestCase):
    """What a run prints before its steps. Needs no search program."""

    def settings(self, *options):
        args = cli.build_parser().parse_args(
            ["run", "--r1", "a_R1.fastq", "--db", "my-viruses"] + list(options))
        pairs = cli._run_settings(args, cli._thresholds_from(args))
        return [(label, value) for label, value in pairs if value is not None]

    def test_only_what_was_given_is_listed_when_nothing_was_changed(self):
        pairs = dict(self.settings("--out", "results"))
        self.assertEqual(list(pairs), ["reads", "catalogue", "host", "results"])
        self.assertEqual(pairs["reads"], ["a_R1.fastq"])
        self.assertEqual(pairs["host"], "none given, so no reads are removed")

    def test_both_files_of_a_pair_are_listed(self):
        pairs = dict(self.settings("--r2", "a_R2.fastq", "--out", "results"))
        self.assertEqual(pairs["reads"], ["a_R1.fastq", "a_R2.fastq"])

    def test_every_changed_setting_gets_a_line(self):
        pairs = dict(self.settings(
            "--host-db", "potato", "--aligner", "magicblast", "--threads", "8",
            "--min-reads", "5", "--min-breadth", "0.4", "--keep-intermediates",
            "--out", "results"))
        self.assertEqual(list(pairs), ["reads", "catalogue", "host", "search", "processors",
                                       "thresholds", "keeping", "results"])
        self.assertEqual(pairs["host"], "potato")
        self.assertEqual(pairs["search"], "magicblast")
        self.assertEqual(pairs["processors"], 8)
        self.assertEqual(pairs["thresholds"], "2 changed, listed below")
        self.assertEqual(pairs["keeping"], "the intermediate files")

    def test_without_out_the_results_folder_is_the_default_one_and_is_named(self):
        from virusmapper.core import paths

        self.assertEqual(dict(self.settings())["results"], paths.default_output_root())


class StoryTests(unittest.TestCase):
    def story(self, **options):
        self.clock = Clock()
        self.stream = io.StringIO()
        return console.Story(stream=self.stream, clock=self.clock, **options)

    def printed(self):
        return self.stream.getvalue()

    def lines(self):
        return self.printed().splitlines()

    def test_it_starts_with_the_name_then_what_it_will_work_on(self):
        story = self.story(steps=5)
        story.start([("reads", ["a_R1.fastq", "a_R2.fastq"]), ("catalogue", "demo"),
                     ("search", None)], subtitle="What it is, in short.")
        self.assertEqual(self.lines(), [
            console.title(),
            "What it is, in short.",
            "",
            "  reads       a_R1.fastq",
            "              a_R2.fastq",
            "  catalogue   demo",
            "",
        ])

    def test_without_settings_the_name_is_followed_by_one_blank_line(self):
        story = self.story()
        story.start()
        self.assertEqual(self.printed(), console.title() + "\n\n")

    def test_the_name_of_a_step_is_written_when_it_starts_and_the_line_stays_open(self):
        story = self.story(steps=5)
        story.begin("Grouping identical reads")
        head = "  [1/5] Grouping identical reads "
        self.assertEqual(self.printed(),
                         head + "." * (console.NAME_WIDTH - len(head)) + " ")
        self.assertTrue(story.open)

    def test_the_line_ends_with_what_the_step_did_and_its_time_at_the_right_edge(self):
        story = self.story(steps=5)
        story.begin("Grouping identical reads")
        self.clock.now += 0.03
        story.end("2,400 reads, 2,091 different")
        self.assertEqual(self.lines(), [
            "  [1/5] Grouping identical reads ....... 2,400 reads, 2,091 different    0.03 s"])
        self.assertEqual(len(self.lines()[0]), console.LINE_WIDTH)
        self.assertFalse(story.open)

    def test_the_results_of_all_steps_start_in_one_column(self):
        story = self.story(steps=3)
        for name, result in (("Grouping identical reads", "2,400 reads"),
                             ("Masking", "done"), ("Searching the catalogue", "7 kept")):
            story.begin(name)
            story.end(result)
        for line, result in zip(self.lines(), ("2,400 reads", "done", "7 kept")):
            self.assertEqual(line.index(result), console.NAME_WIDTH + 1, line)
            self.assertEqual(len(line), console.LINE_WIDTH, line)
            self.assertTrue(line.endswith("  0.00 s"), line)

    def test_a_step_without_a_result_says_done(self):
        story = self.story(steps=2)
        story.begin("Making the background")
        story.end()
        self.assertEqual(steps_in(self.printed()), [(1, 2, "Making the background", "done",
                                                     "0.00 s")])

    def test_a_step_that_was_left_out_is_still_a_line_and_says_why(self):
        story = self.story(steps=5)
        story.begin("Grouping identical reads")
        story.end()
        story.skip("Removing host reads", "no host database")
        self.assertEqual(
            self.lines()[1],
            "  [2/5] Removing host reads ............ skipped (no host database)           -")
        self.assertEqual(len(self.lines()[1]), console.LINE_WIDTH)

    def test_steps_are_numbered_in_the_order_they_begin(self):
        story = self.story(steps=3)
        for name in ("One", "Two", "Three"):
            story.begin(name)
        story.end()
        self.assertEqual([(number, of, name) for number, of, name, _result, _took
                          in steps_in(self.printed())],
                         [(1, 3, "One"), (2, 3, "Two"), (3, 3, "Three")])
        # A step that begins closes the one before it.
        self.assertEqual(len(self.lines()), 3)

    def test_a_step_is_numbered_alone_when_the_count_is_not_known(self):
        story = self.story()
        story.begin("Reading")
        self.assertTrue(self.printed().startswith("  [1] Reading ..."))

    def test_a_long_name_still_has_three_dots_and_its_result(self):
        story = self.story(steps=1)
        name = "A step whose name is a good deal longer than the column"
        story.begin(name)
        self.assertEqual(self.printed(), "  [1/1] %s ... " % name)
        self.clock.now += 2
        story.end("12 files")
        self.assertEqual(steps_in(self.printed()), [(1, 1, name, "12 files", "2.00 s")])

    def test_a_long_result_keeps_two_spaces_before_the_time(self):
        story = self.story(steps=1)
        story.begin("Grouping identical reads")
        result = "392,156,000 reads, 300,000,000 different, and more"
        story.end(result)
        self.assertTrue(self.lines()[0].endswith(result + "  0.00 s"))

    def test_a_note_inside_a_step_waits_until_the_line_is_closed(self):
        story = self.story(steps=4)
        story.begin("Masking")
        story.note("Masking low-complexity regions (DustMasker)")
        story.note("Counting repeats (WindowMasker, pass 1 of 2)")
        self.assertNotIn("\n", self.printed())
        self.assertNotIn("DustMasker", self.printed())
        story.end()
        lines = self.lines()
        self.assertEqual(steps_in(lines[0]), [(1, 4, "Masking", "done", "0.00 s")])
        self.assertEqual(lines[1:], [
            "        Masking low-complexity regions (DustMasker)",
            "        Counting repeats (WindowMasker, pass 1 of 2)"])

    def test_a_note_between_steps_is_printed_at_once(self):
        story = self.story(steps=2)
        story.note("Index built on first use.")
        self.assertEqual(self.printed(), "  Index built on first use.\n")

    def test_a_failed_step_ends_its_line_with_stopped_and_no_time(self):
        story = self.story(steps=5)
        story.begin("Grouping identical reads")
        story.end()
        story.begin("Searching the catalogue")
        story.note("Building the index on first use")
        story.stopped()
        head = "  [2/5] Searching the catalogue "
        self.assertEqual(self.lines()[1:], [
            head + "." * (console.NAME_WIDTH - len(head)) + " stopped",
            "        Building the index on first use",
            "",
        ])
        self.assertFalse(story.open)

    def test_stopping_between_steps_leaves_one_blank_line_before_the_error(self):
        story = self.story(steps=5)
        story.begin("Grouping identical reads")
        story.end()
        before = self.printed()
        story.stopped()
        self.assertEqual(self.printed(), before + "\n")

    def test_stopping_before_the_first_step_adds_nothing(self):
        # The blank line after the settings is there already.
        story = self.story(steps=5)
        story.start([("catalogue", "x")])
        before = self.printed()
        story.stopped()
        self.assertEqual(self.printed(), before)
        self.assertTrue(before.endswith("  catalogue   x\n\n"))

    def test_the_end_is_the_time_of_the_whole_command_between_two_blank_lines(self):
        story = self.story(steps=1)
        story.begin("Searching the catalogue")
        self.clock.now += 473.2
        story.finish()
        lines = self.lines()
        self.assertEqual(steps_in(lines[0]),
                         [(1, 1, "Searching the catalogue", "done", "7 min 53 s")])
        self.assertEqual(lines[1:], ["", "  Finished in 7 min 53 s", ""])
        self.assertTrue(self.printed().endswith("s\n\n"))

    def test_quiet_prints_nothing(self):
        story = self.story(steps=2, quiet=True)
        story.start([("catalogue", "x")], subtitle="In short.")
        story.begin("One")
        story.note("a note")
        story.end("done")
        story.skip("Two", "not chosen")
        story.stopped()
        story.finish()
        self.assertEqual(self.printed(), "")

    def test_the_form_is_plain_ascii_without_colour_or_tabs(self):
        story = self.story(steps=2)
        story.start([("reads", ["a", "b"]), ("catalogue", "x")], subtitle=constraints.IN_SHORT)
        story.begin("Grouping identical reads")
        story.note("a note")
        story.end("1,000,000 reads")
        story.skip("Removing host reads", "no host database")
        story.finish()
        for line in self.lines():
            self.assertTrue(all(32 <= ord(char) < 127 for char in line), line)
            self.assertLessEqual(len(line), console.LINE_WIDTH, line)


class ScopeInShortTests(unittest.TestCase):
    def test_the_line_under_the_name_is_the_title_of_the_notice_in_the_pdf(self):
        source = read_source(os.path.join(REPO, "virusmapper", "core", "pdfreport.py"))
        self.assertIn('"%s"' % constraints.IN_SHORT, source)

    def test_it_is_short_and_claims_nothing(self):
        self.assertEqual(constraints.IN_SHORT, "Screening and triage. Not a diagnosis.")
        self.assertEqual(claims_in(constraints.IN_SHORT), [])


class EngineEventTests(unittest.TestCase):
    """What the engine tells a front end, so that a step can say what it did."""

    @unittest.skipUnless(has_blastn(), "BLAST+ not on PATH")
    def test_the_events_carry_the_numbers_a_step_prints(self):
        if cli.main(["db", "index", CATALOGUE]) != 0:
            self.skipTest("could not build the demo BLAST index")
        seen, said = [], []
        work = tempfile.mkdtemp(prefix="virusmapper-events-")
        self.addCleanup(shutil.rmtree, work, ignore_errors=True)
        with contextlib.redirect_stdout(io.StringIO()):
            pipeline.run(r1=reads("demo_positive", 1), r2=reads("demo_positive", 2),
                         database=CATALOGUE, output_root=work, progress=said.append,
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
        # Scoring reports how far it is, not one line for each reference.
        scored = [message for message in said if message.startswith("scored ")]
        self.assertEqual(scored[-1], "scored 2 of 2 references")
        self.assertEqual([message for message in scored if "NC_" in message], [])


@unittest.skipUnless(has_blastn(), "BLAST+ not on PATH")
class RunTests(unittest.TestCase):
    """`virusmapper run` on the bundled samples, read as a person reads it."""

    @classmethod
    def setUpClass(cls):
        if cli.main(["db", "index", CATALOGUE]) != 0:
            raise unittest.SkipTest("could not build the demo BLAST index")
        cls.work = tempfile.mkdtemp(prefix="virusmapper-steps-")
        cls.printed, cls.folders = {}, {}
        for sample in ("demo_positive", "demo_divergent", "demo_negative"):
            before = set(os.listdir(cls.work))
            cls.printed[sample] = run_cli(
                "run", "--r1", reads(sample, 1), "--r2", reads(sample, 2),
                "--db", CATALOGUE, "--out", cls.work)
            # Other tests run the same samples again into this folder, so the
            # folder of each of these three runs is noted as soon as it exists.
            cls.folders[sample] = sorted(set(os.listdir(cls.work)) - before)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.work, ignore_errors=True)

    def folder_of(self, sample):
        self.assertEqual(len(self.folders[sample]), 1, "one results folder for one run")
        return os.path.join(self.work, self.folders[sample][0])

    def test_every_run_ends_well(self):
        for sample, (code, _out, _err) in self.printed.items():
            self.assertEqual(code, 0, sample)

    def test_it_opens_with_the_name_and_the_scope_in_one_line(self):
        for sample, (_code, _out, err) in self.printed.items():
            self.assertEqual(err.splitlines()[:3],
                             [console.title(), constraints.IN_SHORT, ""], sample)

    def test_the_settings_are_what_was_given_and_nothing_that_was_not_changed(self):
        _code, _out, err = self.printed["demo_positive"]
        self.assertEqual(settings_in(err), ["reads", "catalogue", "host", "results"])
        lines = err.splitlines()
        self.assertIn("  reads       " + reads("demo_positive", 1), lines)
        self.assertIn("              " + reads("demo_positive", 2), lines)
        self.assertIn("  catalogue   " + CATALOGUE, lines)
        self.assertIn("  host        none given, so no reads are removed", lines)
        self.assertIn("  results     " + self.work, lines)

    def test_a_run_is_five_step_lines_in_order(self):
        for sample, (_code, _out, err) in self.printed.items():
            steps = steps_in(err)
            self.assertEqual([(number, of) for number, of, *_rest in steps],
                             [(1, 5), (2, 5), (3, 5), (4, 5), (5, 5)], sample)
            self.assertEqual([name for _number, _of, name, *_rest in steps], RUN_STEPS, sample)

    def test_each_step_says_what_it_did(self):
        _code, _out, err = self.printed["demo_positive"]
        results = [result for *_head, result, _took in steps_in(err)]
        self.assertRegex(results[0], r"^4,800 reads, [\d,]+ different$")
        self.assertEqual(results[1], "skipped (no host database)")
        self.assertRegex(results[2], r"^[\d,]+ alignments kept$")
        self.assertEqual(results[3], "2 references")
        self.assertEqual(results[4],
                         "%d files" % len(os.listdir(self.folder_of("demo_positive"))))

    def test_a_step_that_ran_has_its_time_and_one_that_did_not_has_a_dash(self):
        _code, _out, err = self.printed["demo_positive"]
        times = [took for *_head, took in steps_in(err)]
        self.assertEqual(times[1], "-")
        for took in times[:1] + times[2:]:
            self.assertRegex(took, r"^\d+\.\d\d s$")

    def test_a_sample_with_nothing_found_counts_zero_and_still_writes_its_files(self):
        _code, _out, err = self.printed["demo_negative"]
        results = [result for *_head, result, _took in steps_in(err)]
        self.assertEqual(results[2], "0 alignments kept")
        self.assertEqual(results[3], "0 references")
        self.assertRegex(results[4], r"^\d+ files$")

    def test_the_step_lines_are_one_width_and_their_results_start_in_one_column(self):
        for sample, (_code, _out, err) in self.printed.items():
            for line in err.splitlines():
                if not STEP.match(line):
                    continue
                self.assertEqual(len(line), console.LINE_WIDTH, (sample, line))
                self.assertEqual(line[console.NAME_WIDTH - 1:console.NAME_WIDTH + 1], ". ", line)
                self.assertNotEqual(line[console.NAME_WIDTH + 1], " ", line)

    def test_the_steps_end_with_the_time_of_the_whole_run(self):
        for sample, (_code, _out, err) in self.printed.items():
            self.assertRegex(err, r"\n\n  Finished in \d+\.\d\d s\n\n$", sample)
            self.assertEqual(err.count("Finished in"), 1, sample)

    def test_the_steps_are_plain_ascii_without_colour(self):
        for sample, (_code, _out, err) in self.printed.items():
            self.assertNotIn("\x1b", err, sample)
            self.assertNotIn("\r", err, sample)
            # The settings carry the person's own paths. Every other line is
            # worded by the tool, and fits a terminal of 80 columns.
            lines = err.splitlines()
            own = lines[:3] + lines[lines.index("", 3):]
            self.assertEqual(len(own), 12, sample)
            for line in own:
                self.assertTrue(all(32 <= ord(char) < 127 for char in line), (sample, line))
                self.assertLessEqual(len(line), console.LINE_WIDTH, (sample, line))

    def test_the_steps_are_on_stderr_and_the_report_is_on_stdout(self):
        for sample, (_code, out, err) in self.printed.items():
            self.assertEqual(steps_in(out), [], sample)
            self.assertNotIn("Finished in", out, sample)
            self.assertNotIn(constraints.IN_SHORT, out, sample)
            self.assertNotIn("ACCESSION", err, sample)
            self.assertNotIn(constraints.banner().splitlines()[0], err, sample)
            self.assertNotIn("Your files are in", err, sample)

    def test_the_report_opens_with_the_notice_and_is_this_tools_own(self):
        for sample, (_code, out, _err) in self.printed.items():
            lines = out.splitlines()
            self.assertTrue(lines[0].startswith("! "), sample)
            self.assertIn("screening and triage tool, not a diagnostic", lines[0], sample)
            self.assertIn("EPPO PM 7/151", " ".join(lines[:6]), sample)
            self.assertIn("\n%s, run " % DISPLAY_NAME, out, sample)
            self.assertIn("\ncatalogue class: demo\n", out, sample)
            self.assertIn("\nhost subtraction: none (no --host-db given)\n", out, sample)

    def test_the_last_lines_say_where_the_files_are_and_which_to_open_first(self):
        for sample, (_code, out, _err) in self.printed.items():
            folder = self.folder_of(sample)
            self.assertTrue(out.endswith(
                "\n\nDone. The run finished without errors.\n"
                "Your files are in\n  %s\nOpen first: %s_R1_report.pdf\n" % (folder, sample)),
                out[-300:])
            # Said once, by a run that reached its end, and never by one that stopped.
            self.assertEqual(out.count(cli.RUN_DONE), 1, sample)
            self.assertTrue(os.path.isfile(os.path.join(folder, sample + "_R1_report.pdf")))

    def test_the_divergent_sample_keeps_its_warning_directly_under_its_row(self):
        _code, out, _err = self.printed["demo_divergent"]
        lines = out.splitlines()
        self.assertEqual(len([line for line in lines if line.startswith("ACCESSION")]), 1)
        row = next(i for i, line in enumerate(lines) if line.startswith("NC_001616.1"))
        self.assertIn("weak", lines[row])
        self.assertIn("NOT of Potato virus Y", lines[row + 1])
        # One row for a reference and no block of labels under the table.
        self.assertEqual(len([line for line in lines if "NC_001616.1" in line]), 1)

    def test_a_sample_without_alignments_is_not_called_free_of_viruses(self):
        _code, out, _err = self.printed["demo_negative"]
        self.assertIn("No reference in this catalogue had a retained alignment.", out)
        self.assertIn("not evidence that the sample is free of viruses", out)

    def test_the_words_are_this_tools_and_no_figure_is_claimed(self):
        for sample, (_code, out, err) in self.printed.items():
            self.assertEqual(claims_in(out + err), [], sample)
            self.assertEqual(pvdp_labels_in(out + err), [], sample)
            self.assertEqual(pvdp_form_in(out + err), [], sample)

    def test_no_progress_line_of_the_engine_leaks_between_the_steps(self):
        for sample, (_code, _out, err) in self.printed.items():
            self.assertNotRegex(err, r"(?im)^\s*scored ", sample)
            self.assertNotIn("NC_", err, sample)
            first = next(i for i, line in enumerate(err.splitlines()) if STEP.match(line))
            self.assertEqual([bool(STEP.match(line)) for line in
                              err.splitlines()[first:first + 5]], [True] * 5, sample)

    def test_json_prints_the_json_and_nothing_else(self):
        code, out, err = run_cli("run", "--r1", reads("demo_negative", 1), "--db", CATALOGUE,
                                 "--out", self.work, "--json")
        self.assertEqual(code, 0)
        self.assertEqual(err, "")
        self.assertIn("run", json.loads(out))
        self.assertNotIn("Your files are in", out)

    def test_a_failed_step_ends_the_steps_and_prints_no_report(self):
        with mock.patch.object(pipeline, "_search", side_effect=RuntimeError("blastn broke")):
            code, out, err = run_cli("run", "--r1", reads("demo_positive", 1),
                                     "--db", CATALOGUE, "--out", self.work)
        self.assertEqual(code, 1)
        self.assertEqual(out, "")
        head = "  [3/5] Searching the catalogue "
        self.assertTrue(err.endswith(
            "\n%s stopped\n\n"
            "Not done. The search stopped before it finished.\n"
            "What to do: run `virusmapper doctor`. It tests BLAST+ and says what it finds.\n"
            "Detail: blastn broke\n"
            % (head + "." * (console.NAME_WIDTH - len(head)))), err[-300:])
        self.assertNotIn(cli.RUN_DONE, out + err)
        self.assertEqual([name for _number, _of, name, *_rest in steps_in(err)], RUN_STEPS[:2])
        self.assertNotIn("[4/5]", err)
        self.assertNotIn("Finished in", err)
        self.assertNotIn("Traceback", err)

    def test_ctrl_c_ends_the_open_line_too(self):
        with mock.patch.object(pipeline, "_search", side_effect=KeyboardInterrupt()):
            code, out, err = run_cli("run", "--r1", reads("demo_positive", 1),
                                     "--db", CATALOGUE, "--out", self.work)
        self.assertEqual(code, 130)
        self.assertEqual(out, "")
        self.assertRegex(err, r"\n  \[3/5\] Searching the catalogue \.{3,} stopped\n\n+"
                              r"interrupted\n$")
        self.assertNotIn("Finished in", err)

    def test_a_refused_input_is_one_error_line_before_any_step(self):
        code, out, err = run_cli("run", "--r1", "no-such-file.fastq", "--db", CATALOGUE,
                                 "--out", self.work)
        self.assertEqual(code, 1)
        self.assertEqual(out, "")
        self.assertEqual(steps_in(err), [])
        self.assertNotIn("[1/5]", err)
        self.assertTrue(err.endswith(
            "  results     %s\n\n"
            "Not done. A file or folder that the command needs was not found.\n"
            "What to do: check the name and the folder, then run the command again.\n"
            "Detail: input file not found: no-such-file.fastq\n" % self.work),
            err[-300:])
        self.assertNotIn("stopped", err)
        self.assertNotIn("Traceback", err)

    def test_a_catalogue_that_is_not_there_gives_an_error_and_no_report(self):
        code, out, err = run_cli("run", "--r1", reads("demo_negative", 1),
                                 "--db", os.path.join(self.work, "no-catalogue"),
                                 "--out", self.work)
        self.assertEqual(code, 1)
        self.assertEqual(out, "")
        self.assertIn("\nNot done. ", err)
        self.assertIn("\nWhat to do: ", err)
        self.assertTrue(err.splitlines()[-1].startswith("Detail: "), err[-200:])
        self.assertNotIn("Finished in", err)
        self.assertNotIn("Traceback", err)
        # Either no step began, or the one that was running says that it stopped.
        for line in err.splitlines():
            if line.startswith("  [") and not STEP.match(line):
                self.assertTrue(line.endswith(" stopped"), line)

    def test_report_prints_the_report_and_no_steps(self):
        folder = self.folder_of("demo_positive")
        code, out, err = run_cli("report", folder)
        self.assertEqual(code, 0)
        self.assertEqual(err, "")
        self.assertTrue(out.startswith("! "))
        self.assertEqual(steps_in(out), [])
        self.assertNotIn(console.title(), out)
        self.assertNotIn(constraints.IN_SHORT, out)
        self.assertNotIn("Finished in", out)
        self.assertEqual(pvdp_form_in(out), [])
        # The same report that the run printed, then where the manifest is.
        _code, printed, _err = self.printed["demo_positive"]
        self.assertEqual(out.split("\n\nManifest: ")[0],
                         printed.split("\n\n" + cli.RUN_DONE + "\n")[0])

    def test_consolidate_prints_no_steps(self):
        code, out, err = run_cli(
            "consolidate", self.folder_of("demo_positive"), self.folder_of("demo_divergent"),
            "--out", os.path.join(self.work, "together"))
        self.assertEqual(code, 0, err)
        self.assertTrue(out.startswith("Consolidated report over 2 run(s) written to "), out)
        self.assertEqual(steps_in(out + err), [])
        self.assertNotIn(console.title(), out + err)
        self.assertNotIn("Finished in", out + err)
        self.assertEqual(pvdp_form_in(out + err), [])


@unittest.skipUnless(has_blastn(), "BLAST+ not on PATH")
class ChangedSettingsTests(unittest.TestCase):
    """A host database, a changed threshold and a number of processors."""

    @classmethod
    def setUpClass(cls):
        from virusmapper.core import tools

        if cli.main(["db", "index", CATALOGUE]) != 0:
            raise unittest.SkipTest("could not build the demo BLAST index")
        cls.work = tempfile.mkdtemp(prefix="virusmapper-changed-")
        rng = random.Random(20261230)
        fasta = os.path.join(cls.work, "host.fasta")
        with open(fasta, "w", encoding="ascii") as handle:
            handle.write(">HOST_1\n%s\n" % "".join(rng.choice("ACGT") for _ in range(20000)))
        cls.host = os.path.join(cls.work, "host")
        subprocess.run([tools.find("makeblastdb").path, "-in", fasta, "-dbtype", "nucl",
                        "-out", cls.host], check=True, capture_output=True)
        cls.code, cls.out, cls.err = run_cli(
            "run", "--r1", reads("demo_positive", 1), "--db", CATALOGUE,
            "--host-db", cls.host, "--min-reads", "5", "--threads", "2", "--yes",
            "--out", os.path.join(cls.work, "out"))

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.work, ignore_errors=True)

    def test_the_run_ends_well(self):
        self.assertEqual(self.code, 0, self.err)

    def test_a_changed_setting_gets_its_line(self):
        self.assertEqual(settings_in(self.err),
                         ["reads", "catalogue", "host", "processors", "thresholds", "results"])
        lines = self.err.splitlines()
        self.assertIn("  host         " + self.host, lines)
        self.assertIn("  processors   2", lines)
        self.assertIn("  thresholds   1 changed, listed below", lines)
        # One file of reads: one line, and no second line under it.
        at = lines.index("  reads        " + reads("demo_positive", 1))
        self.assertTrue(lines[at + 1].startswith("  catalogue "))

    def test_the_changed_threshold_is_named_before_the_first_step(self):
        warning = self.err.index("WARNING: non-default thresholds are in effect.")
        named = self.err.index("  min_reads = 5 (default 10)\n")
        self.assertLess(warning, named)
        self.assertLess(named, self.err.index("  [1/5] "))
        self.assertIn("recorded on the report", " ".join(self.err.split()))
        for line in self.err[warning:self.err.index("  [1/5] ")].splitlines():
            self.assertLessEqual(len(line), console.LINE_WIDTH, line)

    def test_the_host_step_says_how_many_reads_it_removed(self):
        steps = steps_in(self.err)
        self.assertEqual([name for _number, _of, name, *_rest in steps], RUN_STEPS)
        _number, _of, _name, result, took = steps[1]
        self.assertRegex(result, r"^[\d,]+ reads? removed$")
        self.assertRegex(took, r"^\d+\.\d\d s$")
        self.assertNotIn("skipped", self.err)
        self.assertNotIn("host subtraction: none", self.out)


@unittest.skipUnless(has_blastn(), "BLAST+ not on PATH")
class OtherCommandTests(unittest.TestCase):
    def setUp(self):
        self.work = tempfile.mkdtemp(prefix="virusmapper-commands-")
        self.addCleanup(shutil.rmtree, self.work, ignore_errors=True)

    def test_db_build_is_four_steps_and_says_that_masking_was_not_chosen(self):
        out_dir = os.path.join(self.work, "mine")
        code, out, err = run_cli("db", "build", GENOMES, "--out", out_dir)
        self.assertEqual(code, 0, err)
        self.assertEqual(err.splitlines()[:2], [console.title(), ""])
        self.assertNotIn(constraints.IN_SHORT, err)
        self.assertEqual(settings_in(err), ["sequences", "catalogue"])
        self.assertEqual([step[:4] for step in steps_in(err)], [
            (1, 4, "Reading the sequence files", "5 records kept, 0 left out"),
            (2, 4, "Masking", "skipped (not chosen)"),
            (3, 4, "Writing the catalogue", "5 records, 38,639 bases"),
            (4, 4, "Building the search index", "5 records indexed"),
        ])
        self.assertRegex(err, r"\n\n  Finished in \d+\.\d\d s\n\n$")
        self.assertTrue(out.startswith("built mine: 5 records, 38,639 bases\n"), out)
        self.assertIn("topology not stated for 5 record(s)", out)
        self.assertIn("\nindexed 5 records at ", out)
        self.assertEqual(steps_in(out), [])
        self.assertEqual(pvdp_form_in(out + err), [])
        self.assertTrue(os.path.isfile(os.path.join(out_dir, "sequences.nsq")))

    @unittest.skipUnless(can_mask(), "DustMasker and WindowMasker not on PATH")
    def test_db_build_with_masking_runs_the_step_and_puts_its_notes_under_it(self):
        code, _out, err = run_cli("db", "build", GENOMES, "--mask",
                                  "--out", os.path.join(self.work, "masked"))
        self.assertEqual(code, 0, err)
        steps = steps_in(err)
        self.assertEqual([name for _number, _of, name, *_rest in steps], [
            "Reading the sequence files", "Masking", "Writing the catalogue",
            "Building the search index"])
        self.assertNotIn("skipped", steps[1][3])
        self.assertRegex(steps[1][4], r"^\d+\.\d\d s$")
        lines = err.splitlines()
        masking = next(i for i, line in enumerate(lines) if "] Masking " in line)
        writing = next(i for i, line in enumerate(lines) if "] Writing the catalogue " in line)
        for line in lines[masking + 1:writing]:
            self.assertTrue(line.startswith("        ") and line.strip(), line)

    def test_db_build_without_an_index_says_how_to_build_it_later(self):
        out_dir = os.path.join(self.work, "later")
        code, out, err = run_cli("db", "build", GENOMES, "--out", out_dir, "--no-index")
        self.assertEqual(code, 0, err)
        self.assertEqual(steps_in(err)[3][:4],
                         (4, 4, "Building the search index", "skipped (--no-index)"))
        self.assertEqual(steps_in(err)[3][4], "-")
        self.assertIn("index not built; run `virusmapper db index %s`" % out_dir, out)
        self.assertFalse(os.path.exists(os.path.join(out_dir, "sequences.nsq")))

    def test_db_import_is_three_steps(self):
        built = os.path.join(self.work, "source")
        self.assertEqual(run_cli("db", "build", GENOMES, "--out", built)[0], 0)
        code, out, err = run_cli("db", "import", os.path.join(built, "sequences"),
                                 "--out", os.path.join(self.work, "imported"))
        self.assertEqual(code, 0, err)
        self.assertEqual(settings_in(err), ["source", "catalogue"])
        self.assertEqual([step[:4] for step in steps_in(err)], [
            (1, 3, "Reading the source", "5 records kept, 0 left out"),
            (2, 3, "Writing the catalogue", "5 records, 38,639 bases"),
            (3, 3, "Building the search index", "5 records indexed"),
        ])
        # The staging file of an import is not the importer's business.
        self.assertNotIn("import.fasta", err)
        self.assertTrue(
            out.startswith("imported imported: 5 records, 38,639 bases, class custom\n"), out)
        self.assertEqual(pvdp_form_in(out + err), [])

    def test_a_build_that_fails_stops_and_prints_no_result(self):
        empty = os.path.join(self.work, "empty.fasta")
        with open(empty, "w", encoding="ascii") as handle:
            handle.write("")
        code, out, err = run_cli("db", "build", empty, "--out", os.path.join(self.work, "x"))
        self.assertEqual(code, 1)
        self.assertEqual(out, "")
        self.assertRegex(
            err, r"\n  \[1/4\] Reading the sequence files \.{3,} stopped\n\nNot done\. ")
        self.assertNotIn("[2/4]", err)
        self.assertNotIn("Finished in", err)
        self.assertNotIn("Traceback", err)

    def test_stress_is_one_step_for_each_part_it_writes(self):
        code, out, err = run_cli("stress", "--out", os.path.join(self.work, "stress"),
                                 "--size-gb", "0.004", "--virus-only-gb", "0.002",
                                 "--background-mb", "0.2")
        self.assertEqual(code, 0, err)
        self.assertEqual(settings_in(err),
                         ["catalogue", "mixed reads", "virus-only", "seed", "folder"])
        self.assertEqual([step[:4] for step in steps_in(err)], [
            (1, 3, "Making the background", "done"),
            (2, 3, "Writing the mixed reads", "done"),
            (3, 3, "Writing the virus-only reads", "done"),
        ])
        self.assertTrue(out.startswith("Stress set written to "), out)
        self.assertIn("These reads were written by a program.", out)
        self.assertEqual(steps_in(out), [])
        self.assertEqual(pvdp_form_in(out + err), [])

    def test_stress_without_virus_only_reads_is_two_steps(self):
        code, _out, err = run_cli("stress", "--out", os.path.join(self.work, "stress"),
                                  "--size-gb", "0.004", "--virus-only-gb", "0",
                                  "--background-mb", "0.2")
        self.assertEqual(code, 0, err)
        self.assertEqual([step[:3] for step in steps_in(err)], [
            (1, 2, "Making the background"), (2, 2, "Writing the mixed reads")])
        self.assertIn("  virus-only    none", err.splitlines())

    def test_doctor_prints_its_checks_and_no_steps(self):
        code, out, err = run_cli("doctor")
        self.assertEqual(code, 0)
        self.assertEqual(steps_in(err), [])
        self.assertEqual(out.splitlines()[:2], [console.title(), ""])
        self.assertRegex(out, r"\n\[ok  \] blastn ")
        self.assertRegex(out, r"\n\[(ok  |FAIL)\] self-test ")
        self.assertRegex(out, r"\ninstall root : \S")
        self.assertTrue(out.endswith("\nEverything a run needs is present.\n"))
        self.assertEqual(steps_in(out), [])
        self.assertNotIn("Finished in", out)
        self.assertNotIn(constraints.IN_SHORT, out)
        self.assertEqual(pvdp_form_in(out), [])

    def test_storage_prints_its_table_and_no_steps(self):
        code, out, err = run_cli("storage")
        self.assertEqual(code, 0)
        self.assertEqual(steps_in(err), [])
        self.assertEqual(out.splitlines()[0].split(), ["size", "files"])
        self.assertEqual(steps_in(out), [])
        self.assertNotIn(console.title(), out)
        self.assertNotIn("Finished in", out)
        self.assertEqual(pvdp_form_in(out), [])

    def test_short_answers_stay_short(self):
        for arguments in (("db", "index", CATALOGUE), ("db", "verify", CATALOGUE)):
            code, out, err = run_cli(*arguments)
            self.assertEqual((code, len(out.splitlines())), (0, 1), arguments)
            self.assertEqual(steps_in(out + err), [], arguments)
            self.assertNotIn(console.title(), out + err, arguments)


class BenchmarkTests(unittest.TestCase):
    """The benchmark takes a minute or more, so its steps are tested on a stand-in."""

    MESSAGES = (
        "writing the quick workload: 0.1 GB of reads, seed 2026",
        "building a host database from the set's own background",
        "pass: one processor",
        "  33.2 s for 392,156 reads",
        "pass: all processors",
        "  18.2 s for 392,156 reads",
        "pass: all processors, host reads removed",
        "  22.7 s for 392,156 reads",
    )

    def measure(self, fail_at=None):
        from virusmapper.core import benchmark

        def stand_in(progress=None, **_options):
            for index, message in enumerate(self.MESSAGES):
                if index == fail_at:
                    raise benchmark.BenchmarkError("blastn did not start")
                progress(message)
            return {"path": "measurement.json"}

        with mock.patch.object(benchmark, "run", side_effect=stand_in), \
                mock.patch.object(benchmark, "summary", return_value="THE SUMMARY"):
            return run_cli("benchmark", "--workload", "quick", "--label", "bench 3",
                           "--out", "somewhere")

    def test_it_is_five_steps_and_each_run_says_how_many_reads(self):
        code, out, err = self.measure()
        self.assertEqual(code, 0, err)
        self.assertEqual(err.splitlines()[:2], [console.title(), ""])
        self.assertEqual(settings_in(err),
                         ["workload", "catalogue", "processors", "label", "folder"])
        self.assertIn("  catalogue    the bundled demo catalogue", err.splitlines())
        self.assertEqual([step[:4] for step in steps_in(err)], [
            (1, 5, "Writing the reads", "done"),
            (2, 5, "Building the host database", "done"),
            (3, 5, "Run: one processor", "392,156 reads"),
            (4, 5, "Run: all processors", "392,156 reads"),
            (5, 5, "Run: all processors, host reads removed", "392,156 reads"),
        ])
        self.assertRegex(err, r"\n\n  Finished in \d+\.\d\d s\n\n$")
        self.assertEqual(out, "THE SUMMARY\n\nMeasurement written to measurement.json\n")

    def test_the_results_of_its_steps_start_in_one_column_and_fit_the_line(self):
        _code, _out, err = self.measure()
        lines = [line for line in err.splitlines() if STEP.match(line)]
        self.assertEqual(len({line.index(result) for line, (*_head, result, _took)
                              in zip(lines, steps_in(err))}), 1)
        for line in lines:
            self.assertEqual(len(line), console.LINE_WIDTH, line)

    def test_a_benchmark_that_fails_stops_at_its_step(self):
        code, out, err = self.measure(fail_at=3)
        self.assertEqual(code, 1)
        self.assertEqual(out, "")
        self.assertRegex(err, r"\n  \[3/5\] Run: one processor \.{3,} stopped\n\n"
                              r"Not done\. [^\n]+\nWhat to do: [^\n]+\n"
                              r"Detail: blastn did not start\n$")
        self.assertNotIn("Finished in", err)

    def test_the_stand_in_speaks_as_the_benchmark_does(self):
        """The command reads these four messages. If the benchmark words them
        differently one day, this fails and not the step lines of a real run."""

        source = read_source(os.path.join(REPO, "virusmapper", "core", "benchmark.py"))
        for words in ('say("writing the %s workload', 'say("building a host database',
                      'progress("pass: %s"', 'progress("  %s for %s reads"'):
            self.assertIn(words, source)


class PictureTests(unittest.TestCase):
    """The terminal pictures of the README, drawn from real runs by a script.

    ``tests/test_docs_sync.py`` checks what the pictures say about a result.
    Here: that they show the form the commands print today, and that a picture
    which shows a part of the output says so itself.
    """

    PICTURES = ("terminal-run-positive.svg", "report-divergent.svg", "report-negative.svg",
                "terminal-doctor.svg")

    @classmethod
    def setUpClass(cls):
        sys.path.insert(0, os.path.join(REPO, "scripts"))
        import make_readme_images

        cls.maker = make_readme_images

    def lines(self, name):
        return self.maker.text_of(read_source(os.path.join(REPO, "docs", "images", name)))

    def test_a_part_says_at_which_end_it_was_cut(self):
        part_of = self.maker.part_of
        output = ["one", "! two", "three", "", "QC flags:", "six"]
        self.assertEqual(part_of(output), (output, False, False))
        self.assertEqual(part_of(output, since="! "), (output[1:], True, False))
        self.assertEqual(part_of(output, since="one"), (output, False, False))
        # The blank line before the cut goes with it.
        self.assertEqual(part_of(output, until="QC flags:"), (output[:3], False, True))
        self.assertEqual(part_of(output, since="! ", until="QC"), (output[1:3], True, True))

    def test_a_line_that_is_not_in_the_output_stops_the_script(self):
        for options in ({"since": "! "}, {"until": "QC flags:"}):
            with self.assertRaises(SystemExit):
                self.maker.part_of(["one", "two"], **options)

    def test_the_output_is_drawn_in_one_colour(self):
        colours = {self.maker.colour_of(line, False) for line in (
            "! a notice", "  [warn] a flag", "ACCESSION", "[FAIL] blastn", "  [1/5] A step")}
        self.assertEqual(len(colours), 1)
        self.assertNotIn(self.maker.colour_of("$ virusmapper doctor", True), colours)

    def test_the_run_picture_shows_the_steps_and_then_the_report(self):
        lines = self.lines("terminal-run-positive.svg")
        self.assertIn(constraints.IN_SHORT, lines)
        steps = steps_in("\n".join(lines))
        self.assertEqual([name for _number, _of, name, *_rest in steps], RUN_STEPS)
        self.assertEqual([(number, of) for number, of, *_rest in steps],
                         [(index, 5) for index in range(1, 6)])
        finished = next(i for i, line in enumerate(lines) if line.startswith("  Finished in "))
        notice = next(i for i, line in enumerate(lines) if line.startswith("! "))
        header = next(i for i, line in enumerate(lines) if line.startswith("ACCESSION"))
        self.assertLess(finished, notice)
        self.assertLess(notice, header)
        # It stops after the rows of the table, and says that it stops.
        self.assertEqual(lines[-1], self.maker.LEFT_OUT)
        self.assertTrue(lines[-2].startswith("NC_"), lines[-2])

    def test_the_report_pictures_start_at_the_report_and_say_what_they_leave_out(self):
        for name in ("report-divergent.svg", "report-negative.svg"):
            lines = self.lines(name)
            self.assertTrue(lines[0].startswith("$ virusmapper run "), name)
            cut = lines.index(self.maker.LEFT_OUT)
            self.assertIn("screening and triage tool, not a diagnostic", lines[cut + 1], name)
            self.assertTrue(lines[cut + 1].startswith("! "), name)
            self.assertEqual(lines[-1], self.maker.LEFT_OUT, name)
            self.assertEqual(lines.count(self.maker.LEFT_OUT), 2, name)
            self.assertEqual(steps_in("\n".join(lines)), [], name)

    def test_the_doctor_picture_is_whole(self):
        lines = self.lines("terminal-doctor.svg")
        self.assertNotIn(self.maker.LEFT_OUT, lines)
        self.assertIn(console.title(), lines)
        self.assertEqual(steps_in("\n".join(lines)), [])

    def test_no_picture_shows_pvdps_form(self):
        for name in self.PICTURES:
            text = "\n".join(self.lines(name))
            self.assertEqual(pvdp_form_in(text), [], name)
            self.assertEqual(pvdp_labels_in(text), [], name)
            self.assertEqual(claims_in(text), [], name)


class OwnFormTests(unittest.TestCase):
    """The idea of telling a run in steps is PVDP's. The form is not."""

    def test_the_printing_modules_hold_nothing_of_pvdps_output(self):
        for path in PRINTING_MODULES:
            source = read_source(path)
            for word in PVDP_WORDS:
                self.assertNotIn(word, source, path)
            self.assertIsNone(re.search(r"={4,}", source), path)
            for heading in ('"Parameters"', "'Parameters'", '"Results"', "'Results'"):
                self.assertNotIn(heading, source, path)
            self.assertNotIn("\\t", source, path)
            self.assertNotIn("\\x1b", source.lower(), path)
            self.assertNotIn("\\033", source, path)

    def test_the_check_itself_sees_pvdps_form(self):
        sample = "\n".join([
            "=" * 42, " Step 1: Removing redundant sequences", "=" * 42,
            "Total sequences:          2,400", "Execution time of step 1: 0.25 seconds",
            "Parameters", "                 Results"])
        found = pvdp_form_in(sample)
        for expected in ("Step 1:", "Total sequences", "Execution time of step"):
            self.assertIn(expected, found)
        self.assertEqual(len([entry for entry in found if entry.startswith("a rule: ")]), 2)
        self.assertEqual(len([entry for entry in found if entry.startswith("a heading: ")]), 2)
        self.assertEqual(pvdp_labels_in("Probability: 0.98\nTrue positive: yes\n  ok"),
                         ["Probability: 0.98", "True positive: yes"])


if __name__ == "__main__":
    unittest.main()
