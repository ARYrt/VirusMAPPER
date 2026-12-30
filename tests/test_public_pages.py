"""The pages a user reads say what the tool is and what it does.

Notes about how the project is run are not kept in them: who reviews what,
which decision is not taken yet and whose it is, and proposals that were not
accepted. Such notes are kept outside the repository. The decision records and
the change log are read too: they say what was decided and what changed, and
not who was waited for.

The pages are found by asking git, so a new page is read on the day it is
added. The words that do not belong on a page are in ``tests/wording.py``.
"""

import os
import re
import sys
import unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)

from tests import wording  # noqa: E402
from tests.wording import NOT_HERE  # noqa: E402

#: Every tracked document, the pages at the top, and the project page. The
#: window's own pages are left to its tests.
PAGES = wording.pages()

#: Files of code whose docstrings are read as pages: they are published too.
CODE = wording.tracked("tests/*.py", "scripts/*.py", "packaging/*.py") + wording.package_files()

#: Documents that were written for running the project and left the repository.
GONE = ("PROPOSAL.md", "LAB_CLOUD.md", "HOSTED_SERVICE.md")
SKIPPED = wording.SKIPPED

#: Sentences about work that waits, about who decides, or about what a working
#: session could not do. The detector catches each one.
PROCESS_NOTES = (
    "Status: draft for review.",
    "No NCBI request has been made from this session.",
    "## 7. Open items",
    "Blocked from this session",
    "The licence line is awaiting an answer.",
    "The default is to be decided.",
    "We are waiting for the group's answer.",
    "Pending approval by the laboratory.",
    "This environment cannot reach eutils.ncbi.nlm.nih.gov.",
    "TODO: write the client.",
    "The threshold is TBD.",
    "The full text is paywalled and I could not read it.",
    "I checked the repository and found no secret.",
    "This is still an open question.",
    "The mission brief asks for three walkthroughs.",
    "The owner will decide next week.",
    "Not yet agreed with the group.",
    "The maintainer has to approve this first.",
)

#: Notes of the same kind in other words. The detector does not catch them
#: today: 18 of these 22 sentences are caught.
PROCESS_NOTES_NOT_CAUGHT = (
    "We asked the laboratory and they have not replied.",
    "This could not be checked here.",
    "Left for a later meeting.",
    "Somebody should look at this again.",
)

#: Real sentences of the pages that say a plain fact, and one of a name with
#: the letter I. They were taken from the named files on 30 December 2026.
PLAIN_FACTS = (
    ("README.md",
     "No release has been published: master has held this rework since 30 December 2026, and "
     "work continues on dev."),
    ("docs/project/NCBI_CLIENT.md",
     "The client is not written yet, and no database has been built with it."),
    ("docs/project/NCBI_CLIENT.md",
     "Nothing in this design has been tested against NCBI's live service (section 6)."),
    ("docs/project/NCBI_CLIENT.md", "What has not been tested"),
    ("docs/project/PACKAGING.md", "No release has been made."),
    ("docs/project/AUDIT_REPORT.md", "Those two tests were not verified."),
    ("docs/project/AUDIT_REPORT.md",
     "S4 — No secrets are present in the repository: The audit looked for them and found "
     "none."),
    ("docs/project/AUDIT_REPORT.md",
     "The full text is behind a paywall, and the audit did not read it: ScienceDirect served "
     "the abstract, the opening of the Introduction and the \"Section snippets\" fragments "
     "only."),
    ("docs/project/AUDIT_REPORT.md", "What the audit did not settle"),
    ("docs/project/CHANGELOG.md",
     "The two scaling points the paper left open were confirmed against the group's own "
     "script."),
    ("a name with the letter I", "Group I and group II introns are not searched."),
)


def flat(name):
    """Return one page as a single line of text."""

    return " ".join(wording.read(name).split())


class PublicPageTests(unittest.TestCase):
    def test_the_list_of_pages_is_not_empty(self):
        self.assertGreaterEqual(len(PAGES), 17)
        for name in PAGES:
            self.assertTrue(os.path.isfile(os.path.join(REPO, name)), name)

    def test_every_tracked_document_is_on_the_list(self):
        """The list is not written by hand, so a new page cannot be left off it."""

        for name in wording.tracked("docs/*.md"):
            self.assertIn(name, PAGES)
        for name in ("README.md", "NOTICE", "CITATION.cff", "site/index.html", "site/README.md",
                     "docs/project/AUDIT_REPORT.md", "docs/project/CONTRIBUTING.md",
                     "docs/project/ROADMAP.md", "docs/project/release-gate.md",
                     "docs/project/DATA_CONTRACT.md", "docs/project/NCBI_CLIENT.md",
                     "docs/project/PACKAGING.md", "docs/project/DECISIONS.md",
                     "docs/project/CHANGELOG.md"):
            self.assertIn(name, PAGES)
        if os.path.isfile(os.path.join(REPO, "benchmarks", "README.md")):
            self.assertIn("benchmarks/README.md", PAGES)

    def test_no_page_carries_notes_about_how_the_project_is_run(self):
        for name in PAGES:
            text = flat(name).lower()
            for pattern in NOT_HERE:
                found = re.search(pattern, text)
                self.assertIsNone(found, "%s says %r" % (name, found and found.group(0)))

    def test_no_page_says_what_waits_or_what_a_session_could_not_do(self):
        """A page says what is and what the tool does, in plain facts."""

        found = [message for name in PAGES for message in wording.unexpected("process", name)]
        self.assertEqual(found, [])

    def test_no_docstring_carries_notes_about_how_the_project_is_run(self):
        """A docstring is published with the code, so it is held to the same words."""

        self.assertGreater(len(CODE), 60)
        found = []
        for name in CODE:
            for line, text in wording.docstrings_of(name):
                lowered = " ".join(text.split()).lower()
                for pattern in NOT_HERE:
                    match = re.search(pattern, lowered)
                    if match:
                        found.append("%s:%d says %r" % (name, line, match.group(0)))
                for at, words, sentence in wording.process_wording_in(text, lines=True):
                    found.append("%s:%d says %r: %s"
                                 % (name, line + at - 1, words, sentence[:160]))
        self.assertEqual(found, [])

    def test_the_documents_written_for_that_are_not_in_the_repository(self):
        for _folder, folders, names in os.walk(REPO):
            folders[:] = [name for name in folders if name not in SKIPPED]
            for name in GONE:
                self.assertNotIn(name, names)
        self.assertFalse(os.path.exists(os.path.join(REPO, "docs", "archive")))

    def test_the_plain_facts_a_user_needs_are_still_said(self):
        readme = flat("README.md")
        for needle in ("No release has been published",
                       "no laboratory has reviewed or endorsed it",
                       "The program runs on your own computer and uploads nothing"):
            self.assertIn(needle, readme)
        page = flat(os.path.join("site", "index.html"))
        for needle in ("No laboratory has reviewed or", "uploads nothing"):
            self.assertIn(needle, page)
        guide = flat(os.path.join("docs", "project", "CONTRIBUTING.md"))
        self.assertIn("**The tool uploads nothing.**", guide)
        self.assertIn("Notes about how the project is run are not kept in the repository", guide)

    def test_the_design_pages_still_say_what_is_not_built_and_not_tested(self):
        """The facts stayed when the notes about the work went."""

        client = flat(os.path.join("docs", "project", "NCBI_CLIENT.md"))
        for needle in ("Design only", "The client is not written yet",
                       "Nothing in this design has been run against NCBI's live service",
                       "no accession in any Phase 2 document has been verified against NCBI"):
            self.assertIn(needle, client)
        packaging = flat(os.path.join("docs", "project", "PACKAGING.md"))
        for needle in ("the plan as it was written, before anything was built",
                       "No release has been made"):
            self.assertIn(needle, packaging)
        audit = flat(os.path.join("docs", "project", "AUDIT_REPORT.md"))
        for needle in ("No secrets are present in the repository",
                       "its implementation was not read, assessed or reused",
                       "The full text is behind a paywall, and the audit did not read it",
                       "Not verified by the audit:", "require one approving review"):
            self.assertIn(needle, audit)


class ProcessWordingDetectorTests(unittest.TestCase):
    """The detector of the words about how the project is run."""

    def test_a_note_about_work_that_waits_is_caught(self):
        """Check that each listed note about the work is found."""

        for sentence in PROCESS_NOTES:
            self.assertTrue(wording.process_wording_in(sentence), "not caught: %r" % sentence)

    def test_a_denial_does_not_excuse_a_note(self):
        """A claim may be denied. A note about a session is a note, with "no" or without."""

        self.assertTrue(wording.process_wording_in("Nothing is awaiting an answer."))
        self.assertTrue(wording.process_wording_in("Not blocked from this session."))

    def test_a_plain_fact_is_not_a_note(self):
        """Check that real sentences that state a plain fact are not findings."""

        for source, sentence in PLAIN_FACTS:
            self.assertEqual(wording.process_wording_in(sentence), [], "from %s" % source)

    def test_the_notes_that_are_not_caught_are_named(self):
        """Check that the list of notes the detector misses is still true."""

        for sentence in PROCESS_NOTES_NOT_CAUGHT:
            self.assertEqual(wording.process_wording_in(sentence), [],
                             "now caught: %r" % sentence)
        self.assertEqual((len(PROCESS_NOTES), len(PROCESS_NOTES) + len(PROCESS_NOTES_NOT_CAUGHT)),
                         (18, 22))

    def test_the_first_eighteen_patterns_are_all_still_there(self):
        """Check that none of the first eighteen patterns was dropped."""

        self.assertEqual(len(NOT_HERE), 18)
        for pattern in (r"supervisors?\b", r"the reviewers\b", r"\bis asked of\b",
                        r"\bteachers?\b", r"\bprofessors?\b", r"proposal\.md", r"docs/archive"):
            self.assertIn(pattern, NOT_HERE)

    def test_the_first_person_is_read_at_the_start_of_a_sentence_only(self):
        """Check that the first person is found, and the letter I in a name is not."""

        self.assertTrue(wording.process_wording_in("The paper is long. I read the abstract."))
        self.assertEqual(wording.process_wording_in("Type I and type II errors are not named."),
                         [])


if __name__ == "__main__":
    unittest.main()
