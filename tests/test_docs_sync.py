"""The documentation is checked against the tool, so the two cannot drift.

Co-maintenance is a design requirement of this project: the tool has to stay
usable by someone other than its author. These tests are how that is enforced
rather than hoped for. A change to the command line that the walkthroughs do
not follow fails here, and so does a document that states a performance figure
nobody measured.

None of these need BLAST+.
"""

import glob
import os
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
import unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)

from tests import wording  # noqa: E402
from tests.wording import claims_in  # noqa: E402
from virusmapper.cli import build_parser  # noqa: E402
from virusmapper.core import constraints, report  # noqa: E402

WALKTHROUGHS = {
    "linux": os.path.join(REPO, "docs", "walkthrough-linux.md"),
    "macos": os.path.join(REPO, "docs", "walkthrough-macos.md"),
    "windows": os.path.join(REPO, "docs", "walkthrough-windows.md"),
}
ARGUMENTS = os.path.join(REPO, "docs", "arguments.md")
README = os.path.join(REPO, "README.md")
DECISIONS = os.path.join(REPO, "docs/project/DECISIONS.md")


def read(path):
    with open(path, encoding="utf-8") as handle:
        return handle.read()


class DocTestCase(unittest.TestCase):
    """`assertIn` against a whole document prints the whole document on failure.

    These say which document lacks what, and stop there.
    """

    def assertMentions(self, text, needle, where):
        if needle not in text:
            self.fail("%s does not mention %r" % (where, needle))

    def assertOmits(self, text, needle, where):
        if needle in text:
            self.fail("%s must not say %r" % (where, needle))


def code_blocks(markdown):
    return re.findall(r"```[a-z]*\n(.*?)```", markdown, flags=re.S)


def commands_in(markdown):
    """Every `virusmapper ...` invocation in a document's code blocks.

    Shell and PowerShell line continuations are joined, and placeholders such
    as `<version>` are left alone -- they only ever appear in file names, never
    in the option names this is checking.
    """

    commands = []
    for block in code_blocks(markdown):
        joined = re.sub(r"[\\`]\n\s*", " ", block)
        for line in joined.splitlines():
            line = line.strip()
            match = re.match(r"^(?:\./|\.\\)?virusmapper(?:\.exe)?\s+(.*)$", line)
            if match:
                commands.append(match.group(1).split("#")[0].strip())
    return commands


def parser_options(parser):
    """Option strings per subcommand path, e.g. {"run": {"--r1", ...}}."""

    import argparse

    found = {}

    def walk(current, path):
        options = set()
        for action in current._actions:
            if isinstance(action, argparse._SubParsersAction):
                for name, child in action.choices.items():
                    walk(child, path + [name])
            else:
                options.update(o for o in action.option_strings if o.startswith("--"))
        found[" ".join(path)] = options

    walk(parser, [])
    return found


class WalkthroughTests(DocTestCase):
    def test_all_three_walkthroughs_exist(self):
        for path in WALKTHROUGHS.values():
            self.assertTrue(os.path.isfile(path), path)

    def test_every_command_in_every_walkthrough_still_parses(self):
        """A renamed option breaks here, not on a new user's first morning."""

        parser = build_parser()
        for system, path in WALKTHROUGHS.items():
            commands = commands_in(read(path))
            self.assertGreaterEqual(len(commands), 6, system)
            for command in commands:
                if "<" in command and ">" in command and "--" not in command:
                    continue
                argv = shlex.split(command.replace("\\", "/"))
                if any(token in ("--help", "-h") for token in argv):
                    continue
                try:
                    parser.parse_args(argv)
                except SystemExit as error:
                    self.fail("%s walkthrough: `virusmapper %s` no longer parses (%s)"
                              % (system, command, error))

    def test_every_walkthrough_covers_the_same_steps(self):
        required = (
            "doctor",
            "db index",
            "demo_positive",
            "demo_negative",
            "demo_divergent",
            "arguments.md",
            ".sha256",
            "Installing from source",
            "fetch_blast.py",
        )
        for system, path in WALKTHROUGHS.items():
            text = read(path)
            for needle in required:
                self.assertMentions(text, needle, "the %s walkthrough" % system)
            # `virusmapper gui`, or `.\virusmapper.exe gui` on Windows.
            self.assertTrue(re.search(r"virusmapper(\.exe)? gui\b", text),
                            "the %s walkthrough does not show how to open the window" % system)

    def test_every_walkthrough_shows_the_table_the_tool_prints(self):
        """The sample output in a walkthrough is the real header, not a memory of it."""

        payload = {"run": {}, "catalogue": {}, "flags": [], "viruses": [{
            "reference": "X", "taxonomy": {"name": "x", "genus": "g"},
            "call": "detected", "reads": {"total": 1, "rpm": 1.0},
            "coverage": {"breadth_fraction": 1.0},
            "identity": {"mean_percent": 99.0}, "confidence_percent": 100.0,
        }]}
        rendered = report.render_text_report(payload)
        header = next(line for line in rendered.splitlines() if "ACCESSION" in line)
        columns = header.split()
        for system, path in WALKTHROUGHS.items():
            documented = next(
                (line for line in read(path).splitlines() if line.startswith("ACCESSION")),
                None,
            )
            self.assertIsNotNone(documented, "%s walkthrough shows no result table" % system)
            self.assertEqual(documented.split(), columns, system)

    def test_every_walkthrough_carries_the_constraints(self):
        for system, path in WALKTHROUGHS.items():
            flat = " ".join(read(path).split())
            self.assertIn("EPPO", flat, system)
            self.assertIn("not a probability", flat.lower(), system)
            self.assertIn("screening", flat.lower(), system)
            self.assertIn("NOT of Potato virus Y", flat, system)


class ArgumentReferenceTests(unittest.TestCase):
    def test_every_run_option_is_documented(self):
        documented = read(ARGUMENTS)
        for option in sorted(parser_options(build_parser())["run"]):
            if option == "--help":
                continue
            self.assertIn("`%s`" % option, documented,
                          "docs/arguments.md does not document %s" % option)

    def test_every_documented_option_exists(self):
        options = parser_options(build_parser())
        every = set().union(*options.values())
        for option in re.findall(r"`(--[a-z0-9-]+)", read(ARGUMENTS)):
            self.assertIn(option, every,
                          "docs/arguments.md documents %s, which does not exist" % option)

    def test_every_subcommand_is_documented(self):
        documented = read(ARGUMENTS)
        readme = read(README)
        for path in parser_options(build_parser()):
            if not path:
                continue
            self.assertIn(path, documented, "docs/arguments.md lacks `%s`" % path)
            self.assertIn(path.split()[-1], readme, "README lacks `%s`" % path)


class ReadmeTests(DocTestCase):
    def setUp(self):
        self.text = read(README)
        self.flat = " ".join(self.text.split())

    def test_the_scope_banner_is_near_the_top(self):
        head = " ".join(self.text.split("\n")[:40])
        self.assertMentions(head.lower(), "screening", "the top of the README")
        self.assertMentions(head.lower(), "not a diagnostic", "the top of the README")
        self.assertMentions(head, "EPPO PM 7/151", "the top of the README")

    def test_the_first_part_is_for_somebody_who_uses_the_window(self):
        """Three systems, a first result, and the start files it tells them to use."""

        first = self.text.split("\n# In detail", 1)[0]
        for needle in ("### Windows", "### Linux", "### macOS", "### Your first result",
                       "demo_positive", "docs/images/window/first-run.gif", "sh start.sh",
                       "**Start VirusMAPPER**"):
            self.assertMentions(first, needle, "the first part of the README")
        self.assertOmits(first, "--r1", "the first part of the README")
        for name in ("start.sh", "Start VirusMAPPER.bat", "packaging/start.py"):
            self.assertTrue(os.path.isfile(os.path.join(REPO, name)), name)
        with open(os.path.join(REPO, "Start VirusMAPPER.bat"), "rb") as handle:
            script = handle.read()
        self.assertEqual(script.count(b"\n"), script.count(b"\r\n"))

    def test_started_from_inside_the_zip_it_says_to_extract_first(self):
        """Windows then unpacks the start file alone, so that is what this runs."""

        source = os.path.join(REPO, "Start VirusMAPPER.bat")
        with open(source, encoding="ascii") as handle:
            script = handle.read()
        self.assertLess(script.index("Extract All"), script.index("py -3"))
        self.assertIn("MessageBox", script)
        if os.name != "nt":
            return
        with tempfile.TemporaryDirectory() as folder:
            alone = shutil.copy(source, folder)
            # With an argument it prints the message and opens no window.
            done = subprocess.run(["cmd", "/c", "call", alone, "--check"], text=True,
                                  stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                                  stderr=subprocess.STDOUT, timeout=60, check=False)
        self.assertEqual(done.returncode, 1, done.stdout)
        self.assertIn("Extract All", done.stdout)
        self.assertNotIn("Python", done.stdout)

    def test_it_excludes_performance_claims_explicitly(self):
        for term in ("sensitivity", "false positive rate", "limit of detection"):
            self.assertMentions(self.flat.lower(), term, "the README")

    def test_the_2020_snapshot_is_a_thesis_test_database(self):
        self.assertMentions(self.flat, "37,019", "the README")
        self.assertMentions(self.flat.lower(), "thesis test database", "the README")
        self.assertOmits(self.flat.lower(), "production database", "the README")
        self.assertOmits(self.flat.lower(), "production reference", "the README")

    def test_custom_databases_have_their_own_section(self):
        self.assertTrue(re.search(r"(?m)^## .*[Cc]ustom [Dd]atabases", self.text),
                        "the README has no Custom Databases section")
        for needle in ("virusmapper db build", "virusmapper db import", "--metadata"):
            self.assertMentions(self.text, needle, "the README")

    def test_interpreting_results_defines_confidence(self):
        self.assertTrue(re.search(r"(?m)^## Interpreting results", self.text),
                        "the README has no Interpreting results section")
        for needle in ("read-distribution", "twelve", "demo_divergent"):
            self.assertMentions(self.flat, needle, "the README")

    def test_maintenance_section_links_what_must_be_kept_current(self):
        self.assertTrue(re.search(r"(?m)^## Maintenance and contributions", self.text),
                        "the README has no Maintenance and contributions section")
        for link in ("docs/walkthrough-windows.md", "docs/walkthrough-linux.md",
                     "docs/walkthrough-macos.md", "docs/project/DECISIONS.md",
                     "docs/project/CONTRIBUTING.md"):
            self.assertMentions(self.text, link, "the README")

    def test_the_status_says_what_a_user_needs_to_know(self):
        """No release, no endorsement, the thesis version kept, and data goes nowhere."""

        for needle in (
            "No release has been published",
            "no laboratory has reviewed or endorsed it",
            "No installer has been published for download and no version has been tagged",
            "thesis-v1.0",
            "The program runs on your own computer and uploads nothing",
            "There is no online version",
        ):
            self.assertMentions(self.flat, needle, "the README status")
        self.assertOmits(self.text, "actuallysmart", "the README")

    def test_no_document_still_says_master_waits_or_holds_the_thesis(self):
        """master is the default branch, so its own pages must be true on it.

        Until 30 December 2026 these documents said master held the thesis
        version. ADR-025 changed the fact; a sentence left behind would be
        false on the page that carries it.
        """

        stale = (
            "This is branch `dev`", "proposal awaiting review",
            "Nothing reaches `master` without", "nothing reaches it without your approval",
            "Still holds the thesis version", "still holds the thesis version",
            "thesis version untouched on `master`", "In review, not released",
            "in review and not released", "`master` still",
        )
        for name in ("README.md", "docs/project/CONTRIBUTING.md",
                     "docs/project/CHANGELOG.md", "docs/project/release-gate.md",
                     "site/index.html", "site/README.md"):
            flat = " ".join(read(os.path.join(REPO, name)).split())
            for needle in stale:
                self.assertOmits(flat, needle, name)
        decisions = " ".join(read(DECISIONS).split())
        record = decisions.split("## ADR-025", 1)[1]
        for needle in ("Amends ADR-015", "fast-forwarded",
                       "is not a release and not an endorsement", "thesis-v1.0",
                       "no laboratory has reviewed or endorsed this version"):
            self.assertMentions(record, needle, "ADR-025")

    def test_the_licence_status_says_mit(self):
        """MIT, granted by a file, with the notice beside it."""

        status = self.flat.split("| **Licence** |", 1)[1].split("| **Validation** |", 1)[0]
        for needle in ("**MIT.**", "[`LICENSE`](LICENSE)", "copyright lines",
                       "No PVDP source file or database is included", "[`NOTICE`](NOTICE)"):
            self.assertMentions(status, needle, "the README licence status")

    def test_the_readme_says_which_parts_are_which(self):
        self.assertTrue(re.search(r"(?m)^## Licence and provenance", self.text),
                        "the README has no Licence and provenance section")
        section = self.text.split("## Licence and provenance", 1)[1].split("\n## ", 1)[0]
        flat = " ".join(section.split())
        for needle in ("The project's own code", "Reimplemented from the published PVDP paper",
                       "Taken from the PVDP pipeline", "**Numeric constants only.**",
                       "core/evidence.py",
                       "is open source under the MIT licence", "two copyright lines",
                       "[`NOTICE`](NOTICE)"):
            self.assertMentions(flat, needle, "the README's Licence and provenance section")

    def test_every_local_link_resolves(self):
        for target in re.findall(r"\]\((?!http)([^)#]+)", self.text):
            self.assertTrue(os.path.exists(os.path.join(REPO, target.lstrip("/"))),
                            "the README links %s, which does not exist" % target)


class ReadmeImageTests(DocTestCase):
    """The README's pictures show the tool as it is now.

    They are captures of real runs written by ``scripts/make_readme_images.py``.
    A picture cannot be diffed by eye in review, so the things that matter about
    each one are read back out of it here.
    """

    @classmethod
    def setUpClass(cls):
        sys.path.insert(0, os.path.join(REPO, "scripts"))
        import make_readme_images

        cls.maker = make_readme_images
        cls.readme = read(README)
        cls.images = re.findall(r"!\[[^\]]*\]\(([^)]+)\)", cls.readme)

    def lines(self, name):
        return self.maker.text_of(read(os.path.join(REPO, "docs", "images", name)))

    def test_the_readme_has_pictures_and_each_one_exists(self):
        self.assertGreaterEqual(len(self.images), 3)
        for image in self.images:
            self.assertTrue(os.path.exists(os.path.join(REPO, image.lstrip("/"))),
                            "the README shows %s, which does not exist" % image)

    def test_no_thesis_era_picture_is_shown_as_the_current_tool(self):
        for name in ("VirusMAPPER.gif", "flow_chart2.png"):
            for folder in ("images", os.path.join("docs", "images")):
                self.assertFalse(os.path.exists(os.path.join(REPO, folder, name)),
                                 "%s/%s shows the thesis version" % (folder, name))
            self.assertNotIn("images/%s)" % name, self.readme)

    def test_every_picture_comes_from_a_script(self):
        # Terminal pictures are text and are read below. Pictures of the window
        # are photographs of a run: scripts/capture_window.py takes them on each
        # system. The project page shows the same files.
        for image in self.images:
            self.assertTrue(image.startswith("docs/images/"), image)
            if image.startswith("docs/images/window/"):
                self.assertTrue(image.endswith((".png", ".gif")), image)
                self.assertLess(os.path.getsize(os.path.join(REPO, image)), 5_000_000, image)
            else:
                self.assertTrue(image.endswith(".svg"), image)
                self.assertIn("<svg", read(os.path.join(REPO, image))[:300], image)

    def test_the_run_capture_shows_the_current_report(self):
        text = "\n".join(self.lines("terminal-run-positive.svg"))
        self.assertMentions(text, "virusmapper run", "the run capture")
        # The step lines come before the report, in the form the program writes.
        self.assertMentions(text, "Grouping identical reads", "the run capture")
        self.assertMentions(text, "Finished in", "the run capture")
        self.assertMentions(text, "CLOSEST REFERENCE", "the run capture")
        self.assertMentions(text, "screening and triage tool, not a diagnostic", "the run capture")
        self.assertMentions(text, "EPPO PM 7/151", "the run capture")
        for accession in ("NC_001616.1", "NC_011620.1"):
            self.assertMentions(text, accession, "the run capture")

    def test_the_divergent_capture_shows_call_identity_score_and_flags_together(self):
        lines = self.lines("report-divergent.svg")
        # A capture wraps where a terminal would, so join without a separator.
        text = "".join(lines)
        row = [line for line in lines if line.lstrip().startswith("NC_001616.1")]
        self.assertEqual(len(row), 1, "one row for the PVY reference")
        self.assertIn("weak", row[0])
        self.assertIn("86.2", row[0])
        self.assertIn("100.0", row[0])
        self.assertMentions(text, "below the species demarcation", "the divergent capture")
        self.assertMentions(text, "NOT of Potato virus Y", "the divergent capture")
        self.assertMentions(text, "ref_below_species_demarcation", "the divergent capture")

    def test_the_negative_capture_does_not_call_the_sample_clean(self):
        text = "\n".join(self.lines("report-negative.svg"))
        self.assertMentions(text, "No reference in this catalogue had a retained alignment",
                            "the negative capture")
        for word in ("virus-free", "clean sample", "healthy"):
            self.assertOmits(text.lower(), word, "the negative capture")

    def test_the_doctor_capture_shows_tools_that_were_run(self):
        text = "\n".join(self.lines("terminal-doctor.svg"))
        self.assertMentions(text, "virusmapper doctor", "the doctor capture")
        self.assertMentions(text, "self-test", "the doctor capture")
        self.assertMentions(text, "Everything a run needs is present", "the doctor capture")


#: The five step lines of a run and the four of a build, as the command line
#: writes them.
RUN_STEPS = ("Grouping identical reads", "Removing host reads", "Searching the catalogue",
             "Scoring each reference", "Writing the files")
BUILD_STEPS = ("Reading the sequence files", "Masking", "Writing the catalogue",
               "Building the search index")

#: Lines and labels of the terminal output of another pipeline. The documents
#: show this tool's own form and none of these.
NOT_OURS = ("Execution time", "Stopped in step", "Step 2 of 5", "==========",
            "under `Parameters`", "Continuing with", "Total sequences",
            "Non-redundant sequences", "Detected viruses", "numbered story")


class TerminalFormTests(DocTestCase):
    """The documents show what a long command prints now: one line per step."""

    def test_the_step_names_are_the_ones_the_program_writes(self):
        source = read(os.path.join(REPO, "virusmapper", "cli.py"))
        for name in RUN_STEPS + BUILD_STEPS:
            self.assertMentions(source, '"%s"' % name, "virusmapper/cli.py")

    def test_every_walkthrough_shows_the_start_and_the_five_step_lines(self):
        from virusmapper.core import console

        for system, path in WALKTHROUGHS.items():
            where = "the %s walkthrough" % system
            text = read(path)
            self.assertMentions(text, console.title() + "\n" + constraints.IN_SHORT, where)
            for number, name in enumerate(RUN_STEPS, 1):
                self.assertMentions(text, "  [%d/5] %s ..." % (number, name), where)
            for needle in ("skipped (no host database)", "  Finished in ", "`stopped`",
                           "Your files are in"):
                self.assertMentions(text, needle, where)

    def test_the_readme_says_what_a_run_prints(self):
        part = read(README).split("### What a run prints", 1)[1]
        part = part.split("### What a run writes", 1)[0]
        for number, name in enumerate(RUN_STEPS, 1):
            self.assertMentions(part, "  [%d/5] %s ..." % (number, name), "the README")
        flat = " ".join(part.split())
        for needle in ("`Finished in`", "`stopped`", "error stream", "`--json` prints JSON only",
                       "`db build`", "`db import`", "`stress`", "`benchmark`"):
            self.assertMentions(flat, needle, "the README, What a run prints")

    def test_the_own_database_page_shows_the_four_step_lines_of_a_build(self):
        text = read(os.path.join(REPO, "docs", "own-database.md"))
        for number, name in enumerate(BUILD_STEPS, 1):
            self.assertMentions(text, "  [%d/4] %s ..." % (number, name), "docs/own-database.md")
        self.assertMentions(text, "skipped (not chosen)", "docs/own-database.md")

    def test_no_document_shows_the_output_of_another_pipeline(self):
        pages = ["README.md", "docs/arguments.md", "docs/own-database.md", "docs/benchmark.md",
                 "docs/stress-test.md", "docs/project/DECISIONS.md", "docs/project/CHANGELOG.md"]
        pages += [os.path.relpath(path, REPO) for path in WALKTHROUGHS.values()]
        for name in pages:
            text = read(os.path.join(REPO, name))
            for needle in NOT_OURS:
                self.assertOmits(text, needle, name)

    def test_the_record_of_the_terminal_form_says_what_is_taken_and_what_is_not(self):
        decisions = " ".join(read(DECISIONS).split())
        record = decisions.split("## ADR-034", 1)[1].split("## ADR-035", 1)[0]
        for needle in ("VirusMAPPER's own form", "Only that idea is used",
                       "No line, label or separator", "`stopped`", "error stream",
                       "`--json` prints JSON only", "tests/test_console.py"):
            self.assertMentions(record, needle, "ADR-034")


class DecisionRecordTests(DocTestCase):
    def test_decision_records_are_numbered_without_gaps(self):
        numbers = [int(n) for n in re.findall(r"(?m)^## ADR-(\d+)", read(DECISIONS))]
        self.assertEqual(numbers, list(range(1, len(numbers) + 1)))

    def test_the_guardrails_have_a_decision_record(self):
        flat = " ".join(read(DECISIONS).split())
        for needle in ("screening and triage", "thesis test database", "co-maintenance"):
            self.assertMentions(flat.lower(), needle, "docs/project/DECISIONS.md")

    def test_every_page_says_that_the_tool_uploads_nothing(self):
        """The plain fact is written where each reader will meet it."""

        for name in ("README.md", "docs/project/ROADMAP.md", "docs/project/CONTRIBUTING.md",
                     "site/index.html"):
            flat = " ".join(read(os.path.join(REPO, name)).split())
            self.assertMentions(flat, "uploads nothing", name)
        decisions = " ".join(read(DECISIONS).split())
        record = decisions.split("## ADR-024", 1)[1].split("## ADR-025", 1)[0]
        for needle in ("**The installed tool uploads nothing.**", "needs no service to work",
                       "stays on the computer where the tool runs"):
            self.assertMentions(record, needle, "ADR-024")

    def test_no_online_version_is_offered_or_left_as_an_option(self):
        for name in ("README.md", "docs/project/ROADMAP.md", "docs/project/CONTRIBUTING.md",
                     "site/index.html"):
            text = read(os.path.join(REPO, name))
            self.assertOmits(text, "actuallysmart", name)
            self.assertOmits(text, "200 dollar", name)
            self.assertOmits(text, "$200", name)
        decisions = " ".join(read(DECISIONS).split())
        record = decisions.split("## ADR-024", 1)[1].split("## ADR-025", 1)[0]
        for needle in ("Supersedes ADR-017 and ADR-021",
                       "**No online version of the tool is offered.**"):
            self.assertMentions(record, needle, "ADR-024")
        # The two records it supersedes keep their numbers and nothing else.
        for number in ("017", "021"):
            old = decisions.split("## ADR-%s" % number, 1)[1].split("## ADR-", 1)[0]
            self.assertMentions(old, "Superseded by ADR-024", "ADR-%s" % number)
            self.assertLess(len(old), 260, "ADR-%s is a line that keeps the number" % number)

    def test_computing_outside_the_users_computer_is_named_on_no_page(self):

        for name in ("README.md",
                     "docs/project/ROADMAP.md", "docs/project/CONTRIBUTING.md",
                     "site/index.html", "docs/walkthrough-windows.md",
                     "docs/walkthrough-linux.md", "docs/walkthrough-macos.md"):
            path = os.path.join(REPO, name)
            if not os.path.exists(path):
                continue
            text = read(path)
            for needle in ("LAB_CLOUD", "HOSTED_SERVICE", "aboratory-owned computing"):
                self.assertOmits(text, needle, name)
        for needle in ("LAB_CLOUD", "HOSTED_SERVICE", "aboratory-owned computing"):
            self.assertOmits(read(DECISIONS), needle, "docs/project/DECISIONS.md")

    def test_contributing_states_the_co_maintenance_rule(self):
        text = read(os.path.join(REPO, "docs/project/CONTRIBUTING.md"))
        for needle in ("co-maintained", "docs/walkthrough-windows.md", "docs/walkthrough-linux.md",
                       "docs/walkthrough-macos.md", "docs/project/DECISIONS.md", "python -m pytest",
                       "virusmapper/core/constraints.py"):
            self.assertMentions(text, needle, "docs/project/CONTRIBUTING.md")


class ReportAndSpeedDocumentTests(DocTestCase):
    """The reports, the stress set and the benchmark are documented where a user looks."""

    def test_every_walkthrough_shows_the_pdf_and_the_consolidated_report(self):
        for system, path in WALKTHROUGHS.items():
            text = read(path)
            where = "the %s walkthrough" % system
            for needle in ("_report.pdf", "consolidate", "consolidated_table.tsv",
                           "INCLUDES TEST RUNS", "--paper light"):
                self.assertMentions(text, needle, where)

    def test_the_stage_diagram_names_the_stages_the_program_names(self):
        from virusmapper.core import stages

        svg = read(os.path.join(REPO, "docs", "images", "pipeline-stages.svg"))
        for _key, title, optional, _what, _reads, _writes in stages.STAGES:
            self.assertMentions(svg, ">%s<" % title, "the stage diagram")
            if optional:
                self.assertMentions(svg, "optional", "the stage diagram")
        self.assertMentions(read(README), "docs/images/pipeline-stages.svg", "README")
        self.assertMentions(svg, "No graphics card is used", "the stage diagram")

    def test_the_stage_diagram_is_what_the_script_draws(self):
        sys.path.insert(0, os.path.join(REPO, "scripts"))
        import make_readme_images

        self.assertEqual(read(os.path.join(REPO, "docs", "images", "pipeline-stages.svg")),
                         make_readme_images.stage_diagram())

    def test_the_stress_guide_gives_the_plain_answer_about_the_graphics_card(self):
        text = " ".join(read(os.path.join(REPO, "docs", "stress-test.md")).split())
        where = "docs/stress-test.md"
        for needle in ("does not use a graphics card", "--threads", "--host-db",
                       "virusmapper.exe stress", "./virusmapper stress", "makeblastdb",
                       "measures the speed and the memory of one computer and nothing else",
                       "EPPO PM 7/151", "stress_truth.json"):
            self.assertMentions(text, needle, where)

    def test_the_benchmark_guide_says_speed_only_and_how_to_add_a_row(self):
        text = " ".join(read(os.path.join(REPO, "docs", "benchmark.md")).split())
        where = "docs/benchmark.md"
        for needle in ("Speed only", "virusmapper benchmark --label",
                       "scripts/make_benchmark_table.py", "No pass uses a graphics card",
                       "says nothing about how well viruses are found"):
            self.assertMentions(text, needle, where)

    def test_the_readme_keeps_the_2020_timings_as_a_dated_note(self):
        text = " ".join(read(README).split())
        self.assertMentions(text, "Timings of the thesis version (2020)", "README")
        self.assertMentions(text, "cannot be compared with the table above", "README")
        self.assertMentions(text, "Intel Core i5-2300", "README")

    def test_the_database_guide_offers_the_links_and_says_they_were_not_opened(self):
        from virusmapper.core import ncbi_links

        text = " ".join(read(os.path.join(REPO, "docs", "own-database.md")).split())
        where = "docs/own-database.md"
        self.assertMentions(text, "virusmapper db links", where)
        self.assertMentions(text, "have not been opened by the people who wrote them", where)
        for entry in ncbi_links.PRESETS:
            self.assertMentions(text, "`%s`" % entry["id"], where)
        for document in (text, " ".join(read(README).split())):
            self.assertNotIn('--query \'txid10239[Organism:exp] AND srcdb_refseq[PROP] AND '
                             '"Solanaceae"[Host]', document)


#: The pages a reader meets, found by asking git: a new page is read without
#: anybody adding it to a list. The window's own pages are left to its tests.
WORDING_PAGES = wording.pages()


class NoUnverifiedClaimTests(unittest.TestCase):
    """No document in the repository may state a performance figure."""

    def test_no_document_states_a_performance_figure(self):
        documents = glob.glob(os.path.join(REPO, "*.md")) + glob.glob(
            os.path.join(REPO, "docs", "**", "*.md"), recursive=True)
        self.assertGreater(len(documents), 10)
        for path in sorted(documents):
            name = os.path.relpath(path, REPO).replace(os.sep, "/")
            for term, excerpt in claims_in(read(path)):
                # The detector reads sentences, so it also finds a claim with
                # no figure. A sentence that holds a listed word and is right
                # as it is, or that is still to be corrected, is named exactly
                # in tests/wording.py.
                if wording.known("claim", name, excerpt):
                    continue
                # Figures quoted from the PVDP paper about PVDP's own search
                # are that paper's measurements on simulated reads, and are
                # labelled as such wherever they appear. Anything else fails.
                self.fail("%s makes a claim with %r: %r" % (name, term, excerpt))

    def test_the_constraint_vocabulary_is_not_empty(self):
        self.assertGreaterEqual(len(constraints.PROHIBITED_METRICS), 6)


class WordingTests(unittest.TestCase):
    """Every page a reader meets keeps the three wording rules of the tool.

    The lists of words and the exact sentences that are known are in
    ``tests/wording.py``. A finding is printed with its file, its line and
    the sentence, and nothing else of the page.
    """

    def unexpected(self, rule):
        """Return the findings of one rule in every page, as messages."""

        return [message for name in WORDING_PAGES for message in wording.unexpected(rule, name)]

    def test_the_pages_are_found_and_not_listed_by_hand(self):
        """Check that the list of pages comes from git and holds the pages a reader meets."""

        self.assertGreaterEqual(len(WORDING_PAGES), 20)
        for name in ("README.md", "NOTICE", "CITATION.cff", "site/index.html",
                     "docs/arguments.md", "docs/project/AUDIT_REPORT.md",
                     "docs/project/DATA_CONTRACT.md", "docs/walkthrough-windows.md"):
            self.assertIn(name, WORDING_PAGES)

    def test_no_page_makes_a_claim_of_performance(self):
        """Not accurate, sensitive, specific or validated: nobody has measured that."""

        self.assertEqual(self.unexpected("claim"), [])

    def test_no_page_says_that_a_plant_is_infected_healthy_or_diagnosed(self):
        """The tool reports reads that align to a reference, and no more than that."""

        self.assertEqual(self.unexpected("neutral"), [])

    def test_no_page_calls_the_score_a_probability(self):
        """The score named confidence is a read-distribution score."""

        self.assertEqual(self.unexpected("probability"), [])

    def test_the_words_that_stand_in_for_a_picture_are_read_too(self):
        """Check that the text that stands in for a picture is read like the rest of a page."""

        page = '<p>Reads.</p><img src="a.png" alt="A plant that tested positive for PVY">'
        self.assertTrue(wording.not_neutral_in(wording.html_text(page)))


if __name__ == "__main__":
    unittest.main()
