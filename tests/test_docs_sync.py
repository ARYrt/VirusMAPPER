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
import sys
import unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)

from tests.test_constraints import claims_in  # noqa: E402
from virusmapper.cli import build_parser  # noqa: E402
from virusmapper.core import constraints, report  # noqa: E402

WALKTHROUGHS = {
    "linux": os.path.join(REPO, "docs", "walkthrough-linux.md"),
    "macos": os.path.join(REPO, "docs", "walkthrough-macos.md"),
    "windows": os.path.join(REPO, "docs", "walkthrough-windows.md"),
}
ARGUMENTS = os.path.join(REPO, "docs", "arguments.md")
README = os.path.join(REPO, "README.md")
DECISIONS = os.path.join(REPO, "DECISIONS.md")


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
                       "demo_positive", "site/media/first-run.gif", "sh start.sh",
                       "**Start VirusMAPPER**"):
            self.assertMentions(first, needle, "the first part of the README")
        self.assertOmits(first, "--r1", "the first part of the README")
        for name in ("start.sh", "Start VirusMAPPER.bat", "packaging/start.py"):
            self.assertTrue(os.path.isfile(os.path.join(REPO, name)), name)
        with open(os.path.join(REPO, "Start VirusMAPPER.bat"), "rb") as handle:
            script = handle.read()
        self.assertEqual(script.count(b"\n"), script.count(b"\r\n"))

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
                     "docs/walkthrough-macos.md", "DECISIONS.md", "CONTRIBUTING.md"):
            self.assertMentions(self.text, link, "the README")

    def test_the_status_names_the_gate_and_the_data_rule(self):
        """What master holds and what still waits, and data goes nowhere."""

        for needle in (
            "No release has been published",
            "it does not mean the laboratory has reviewed or endorsed this version",
            "By Pablo Gutiérrez and Mauricio Marín, still open",
            "a licence file, anything taken from the PVDP pipeline, and laboratory-owned computing",
            "No installer has been published for download and no version has been tagged",
            "thesis-v1.0",
        ):
            self.assertMentions(self.flat, needle, "the README status")
        self.assertMentions(
            self.flat, "The laboratory's sequence data does not leave the laboratory's computers",
            "the README status")
        self.assertMentions(
            self.flat, "there is no hosted version for the laboratory outside the institution",
            "the README status")
        self.assertOmits(self.text, "actuallysmart", "the README")

    def test_no_document_still_says_master_waits_or_holds_the_thesis(self):
        """master is the default branch, so its own pages must be true on it.

        Until 30 December 2026 these documents said master held the thesis
        version and waited for the supervisors. ADR-025 changed the fact; a
        sentence left behind would be false on the page that carries it.
        """

        stale = (
            "This is branch `dev`", "proposal awaiting review",
            "Nothing reaches `master` without", "nothing reaches it without your approval",
            "Still holds the thesis version", "still holds the thesis version",
            "thesis version untouched on `master`", "In review, not released",
            "in review and not released", "`master` still",
        )
        for name in ("README.md", "PROPOSAL.md", "CONTRIBUTING.md", "CHANGELOG.md",
                     "docs/release-gate.md", "site/index.html", "site/README.md"):
            flat = " ".join(read(os.path.join(REPO, name)).split())
            for needle in stale:
                self.assertOmits(flat, needle, name)
        decisions = " ".join(read(DECISIONS).split())
        record = decisions.split("## ADR-025", 1)[1]
        for needle in ("Amends ADR-015", "fast-forwarded", "is not a review and not a release",
                       "thesis-v1.0", "a `LICENSE` file (ADR-024)"):
            self.assertMentions(record, needle, "ADR-025")

    def test_the_licence_status_is_an_intention_and_not_a_grant(self):
        """MIT is intended, the holder is unconfirmed, and nothing is granted yet."""

        status = self.flat.split("| **Licence** |", 1)[1].split("| **Validation** |", 1)[0]
        for needle in ("Intended: MIT", "Not yet granted", "copyright line",
                       "no licence is formally granted", "do not redistribute"):
            self.assertMentions(status, needle, "the README licence status")

    def test_the_readme_says_which_parts_are_which(self):
        self.assertTrue(re.search(r"(?m)^## Licence and provenance", self.text),
                        "the README has no Licence and provenance section")
        section = self.text.split("## Licence and provenance", 1)[1].split("\n## ", 1)[0]
        flat = " ".join(section.split())
        for needle in ("The project's own code", "Reimplemented from the published PVDP paper",
                       "Taken from the PVDP pipeline", "**Nothing.**", "core/evidence.py",
                       "intended to be open source under the MIT licence",
                       "No licence is formally granted yet", "for the laboratory to confirm"):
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
        return self.maker.text_of(read(os.path.join(REPO, "images", name)))

    def test_the_readme_has_pictures_and_each_one_exists(self):
        self.assertGreaterEqual(len(self.images), 3)
        for image in self.images:
            self.assertTrue(os.path.exists(os.path.join(REPO, image.lstrip("/"))),
                            "the README shows %s, which does not exist" % image)

    def test_no_thesis_era_picture_is_shown_as_the_current_tool(self):
        for name in ("VirusMAPPER.gif", "flow_chart2.png"):
            self.assertFalse(os.path.exists(os.path.join(REPO, "images", name)),
                             "images/%s shows the thesis version" % name)
            self.assertNotIn("](images/%s" % name, self.readme)
            self.assertNotIn("](/images/%s" % name, self.readme)

    def test_every_picture_comes_from_a_script(self):
        # Terminal pictures are text and are read below. Pictures of the window
        # are photographs of a run: scripts/capture_window.py takes them on each
        # system. The project page shows the same files.
        for image in self.images:
            self.assertTrue(image.startswith(("images/", "site/media/")), image)
            if image.startswith("site/media/"):
                self.assertTrue(image.endswith((".png", ".gif")), image)
                self.assertLess(os.path.getsize(os.path.join(REPO, image)), 5_000_000, image)
            else:
                self.assertTrue(image.endswith(".svg"), image)
                self.assertIn("<svg", read(os.path.join(REPO, image))[:300], image)

    def test_the_licence_caution_says_what_the_package_and_the_readme_say(self):
        """One sentence, in three places: the constant, the picture, the alt text."""

        import virusmapper

        self.assertEqual(
            virusmapper.LICENCE_NOTICE,
            "Until the file lands: read the code, try it, and do not redistribute it.")
        committed = read(os.path.join(REPO, "images", self.maker.CAUTION_NAME))
        self.assertEqual(committed, self.maker.licence_caution(),
                         "images/licence-caution.svg is not what the script draws; run "
                         "python3 scripts/make_readme_images.py --caution-only")
        drawn = self.maker.caution_text_of(committed)
        self.assertIn(virusmapper.LICENCE_STATUS, drawn)
        self.assertIn(virusmapper.LICENCE_NOTICE, drawn)
        alt = "![Caution. %s %s](images/licence-caution.svg)" % (
            virusmapper.LICENCE_STATUS, virusmapper.LICENCE_NOTICE)
        self.assertMentions(self.readme, alt, "the README")
        # At the top, before the steps that tell a beginner to download it.
        self.assertLess(self.readme.index(alt), self.readme.index("| **Licence** |"))
        self.assertLess(self.readme.index(alt), self.readme.index("## Start here"))
        # It carries its own dark background, so it reads on a light page too.
        self.assertMentions(committed, 'fill="#1e2533"', "the caution picture")
        self.assertOmits(committed.lower(), "#ffffff", "the caution picture")
        # The narrow one, for a phone, says the same words and loads nothing.
        narrow = read(os.path.join(REPO, "images", self.maker.CAUTION_NARROW_NAME))
        self.assertEqual(narrow, self.maker.licence_caution(narrow=True))
        words = " ".join(self.maker.caution_text_of(narrow))
        self.assertMentions(words, virusmapper.LICENCE_STATUS, "the narrow caution")
        self.assertMentions(words, virusmapper.LICENCE_NOTICE, "the narrow caution")
        for picture in (committed, narrow):
            self.assertOmits(picture, "href", "a caution picture")
            self.assertOmits(picture, "@import", "a caution picture")
            self.assertOmits(picture, "url(", "a caution picture")

    def test_the_run_capture_shows_the_current_report(self):
        text = "\n".join(self.lines("terminal-run-positive.svg"))
        self.assertMentions(text, "virusmapper run", "the run capture")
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


class DecisionRecordTests(DocTestCase):
    def test_decision_records_are_numbered_without_gaps(self):
        numbers = [int(n) for n in re.findall(r"(?m)^## ADR-(\d+)", read(DECISIONS))]
        self.assertEqual(numbers, list(range(1, len(numbers) + 1)))

    def test_the_guardrails_have_a_decision_record(self):
        flat = " ".join(read(DECISIONS).split())
        for needle in ("screening and triage", "thesis test database", "co-maintenance"):
            self.assertMentions(flat.lower(), needle, "DECISIONS.md")

    def test_sequence_data_stays_in_the_laboratory_in_every_document(self):
        """The rule is written where each reader will meet it, and says the same thing."""

        # The rule is about the laboratory's data, and is worded that way everywhere.
        rule = "aboratory's sequence data does not leave the laboratory's computers"
        for name in ("README.md", "PROPOSAL.md", "LAB_CLOUD.md", "ROADMAP.md", "CONTRIBUTING.md",
                     "HOSTED_SERVICE.md", "DECISIONS.md"):
            flat = " ".join(read(os.path.join(REPO, name)).split())
            self.assertMentions(flat, rule, name)

    def test_the_hosted_service_is_withdrawn_and_not_left_as_an_option(self):
        withdrawn = read(os.path.join(REPO, "HOSTED_SERVICE.md"))
        self.assertLess(len(withdrawn.split("\n")), 30, "HOSTED_SERVICE.md is a notice, not a plan")
        notice = " ".join(withdrawn.split())
        for needle in ("Withdrawn", "Nothing in it was ever built", "LAB_CLOUD.md", "ADR-024"):
            self.assertMentions(notice, needle, "HOSTED_SERVICE.md")
        # The address and the trial on a personal account are named only where
        # the record says they were dropped.
        for name in ("README.md", "PROPOSAL.md", "LAB_CLOUD.md", "ROADMAP.md", "CONTRIBUTING.md",
                     "HOSTED_SERVICE.md"):
            text = read(os.path.join(REPO, name))
            self.assertOmits(text, "actuallysmart", name)
            self.assertOmits(text, "200 dollar", name)
            self.assertOmits(text, "$200", name)
        decisions = " ".join(read(DECISIONS).split())
        record = decisions.split("## ADR-024", 1)[1]
        for needle in ("Supersedes ADR-017 and ADR-021", "withdrawn, not gated",
                       "actuallysmart.dev/virusmapper", "LAB_CLOUD.md"):
            self.assertMentions(record, needle, "ADR-024")

    def test_the_laboratory_owned_proposal_asks_and_does_not_assume(self):
        proposal = read(os.path.join(REPO, "LAB_CLOUD.md"))
        head = " ".join(proposal.split("\n")[:12])
        for needle in ("Pablo Gutiérrez and Mauricio Marín", "Nothing in it is", "built"):
            self.assertMentions(head, needle, "the top of LAB_CLOUD.md")
        flat = " ".join(proposal.split())
        for needle in ("an account the university owns", "No personal account",
                       "There is no public page", "The laboratory decides who may submit",
                       "What we do not know, and is the university's to say",
                       "has not been measured", "within two days", "$25 a month",
                       "What is asked of you"):
            self.assertMentions(flat, needle, "LAB_CLOUD.md")
        # One limit, stated once, and no promise of a deletion time it cannot keep.
        self.assertEqual(len(re.findall(r"\$\d+ a month", flat)), 1)
        self.assertOmits(flat, "after 24 hours", "LAB_CLOUD.md")
        main = " ".join(read(os.path.join(REPO, "PROPOSAL.md")).split())
        self.assertMentions(main, "LAB_CLOUD.md", "PROPOSAL.md")
        self.assertMentions(main, "Nothing in it is built", "PROPOSAL.md")

    def test_no_licence_file_names_a_holder_before_the_laboratory_confirms_one(self):
        """Decided 30 December 2026: the copyright line is a question for the supervisors.

        When they answer: add the file, rewrite the README's licence status and
        ADR-024, and replace this test with one that checks the file.
        """

        for name in ("LICENSE", "LICENSE.txt", "LICENSE.md", "LICENCE", "COPYING"):
            self.assertFalse(os.path.exists(os.path.join(REPO, name)),
                             "%s was added before the copyright holder was confirmed" % name)
        for name in ("PROPOSAL.md", "PVDP_REVIEW_QUESTIONS.md"):
            flat = " ".join(read(os.path.join(REPO, name)).split())
            for needle in ("copyright line", '__author__ = "Ary Rivillas"',
                           "Biotecnologia Microbiana Research Group", "Universidad CES",
                           "or with both" if name == "PROPOSAL.md" else "or both"):
                self.assertMentions(flat, needle, name)

    def test_contributing_states_the_co_maintenance_rule(self):
        text = read(os.path.join(REPO, "CONTRIBUTING.md"))
        for needle in ("co-maintained", "docs/walkthrough-windows.md", "docs/walkthrough-linux.md",
                       "docs/walkthrough-macos.md", "DECISIONS.md", "python -m pytest",
                       "virusmapper/core/constraints.py"):
            self.assertMentions(text, needle, "CONTRIBUTING.md")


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

        svg = read(os.path.join(REPO, "images", "pipeline-stages.svg"))
        for _key, title, optional, _what, _reads, _writes in stages.STAGES:
            self.assertMentions(svg, ">%s<" % title, "the stage diagram")
            if optional:
                self.assertMentions(svg, "optional", "the stage diagram")
        self.assertMentions(read(README), "images/pipeline-stages.svg", "README")
        self.assertMentions(svg, "No graphics card is used", "the stage diagram")

    def test_the_stage_diagram_is_what_the_script_draws(self):
        sys.path.insert(0, os.path.join(REPO, "scripts"))
        import make_readme_images

        self.assertEqual(read(os.path.join(REPO, "images", "pipeline-stages.svg")),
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


class NoUnverifiedClaimTests(unittest.TestCase):
    """No document in the repository may state a performance figure."""

    def test_no_document_states_a_performance_figure(self):
        documents = glob.glob(os.path.join(REPO, "*.md")) + glob.glob(
            os.path.join(REPO, "docs", "*.md"))
        self.assertGreater(len(documents), 10)
        for path in sorted(documents):
            for term, excerpt in claims_in(read(path)):
                # Figures quoted from the PVDP paper about PVDP's own search
                # are that paper's measurements on simulated reads, and are
                # labelled as such wherever they appear. Anything else fails.
                self.fail("%s states a figure beside %r: %r"
                          % (os.path.relpath(path, REPO), term, excerpt))

    def test_the_constraint_vocabulary_is_not_empty(self):
        self.assertGreaterEqual(len(constraints.PROHIBITED_METRICS), 6)


if __name__ == "__main__":
    unittest.main()
