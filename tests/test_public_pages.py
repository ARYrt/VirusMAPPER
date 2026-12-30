"""The pages a user reads say what the tool is and what it does.

Notes about how the project is run are not kept in them: who is reviewing
what, what is still to be decided and by whom, and proposals that were not
accepted. Such notes are kept outside the repository. The decision records and
the change log are read too: they say what was decided and what changed, and
not who was waited for.
"""

import glob
import os
import re
import unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

PAGES = sorted(
    ["README.md", "NOTICE", os.path.join("site", "index.html"), os.path.join("site", "README.md")]
    + [os.path.relpath(path, REPO) for path in glob.glob(os.path.join(REPO, "docs", "*.md"))]
    + [os.path.join("docs", "project", name) for name in (
        "CONTRIBUTING.md", "ROADMAP.md", "release-gate.md", "DATA_CONTRACT.md",
        "NCBI_CLIENT.md", "PACKAGING.md", "DECISIONS.md", "CHANGELOG.md")]
)

#: Words that belong to running the project, not to using the tool. Each is a
#: pattern, tried on the page in lower case.
NOT_HERE = (
    r"supervisors?\b", r"the reviewers\b", r"still open\b", r"their answer\b",
    r"until they answer", r"\bis asked of\b", r"\basked of the\b", r"\bteachers?\b",
    r"\bprofessors?\b", r"\bpablo\b", r"\bmauricio\b",
    r"proposal\.md", r"lab_cloud", r"hosted_service", r"docs/archive",
    r"personal website", r"actuallysmart", r"laboratory-owned",
)

#: Documents that were written for running the project and left the repository.
GONE = ("PROPOSAL.md", "LAB_CLOUD.md", "HOSTED_SERVICE.md")
SKIPPED = {".git", "node_modules", "_site", "build", "dist", "blast", "__pycache__"}


def flat(name):
    with open(os.path.join(REPO, name), encoding="utf-8") as handle:
        return " ".join(handle.read().split())


class PublicPageTests(unittest.TestCase):
    def test_the_list_of_pages_is_not_empty(self):
        self.assertGreaterEqual(len(PAGES), 17)
        for name in PAGES:
            self.assertTrue(os.path.isfile(os.path.join(REPO, name)), name)

    def test_no_page_carries_notes_about_how_the_project_is_run(self):
        for name in PAGES:
            text = flat(name).lower()
            for pattern in NOT_HERE:
                found = re.search(pattern, text)
                self.assertIsNone(found, "%s says %r" % (name, found and found.group(0)))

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


if __name__ == "__main__":
    unittest.main()
