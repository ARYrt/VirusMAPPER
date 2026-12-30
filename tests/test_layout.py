"""The folder a person sees after extracting the download stays short.

The README's first part tells a person to press "Download ZIP", extract it and
double-click a start file. What they see next is the top of this repository,
less what ``.gitattributes`` marks ``export-ignore``. These tests keep that
list short, keep in it everything the start files need, and keep every link
between the documents pointing at a file.
"""

import io
import os
import posixpath
import re
import subprocess
import tarfile
import unittest
import urllib.parse

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

#: What the downloaded folder holds. Adding a name here is a decision, not a
#: fix: each one is something a person who is not a programmer has to look past.
DOWNLOAD = {
    "Start VirusMAPPER.bat", "start.sh", "README.md", "LICENSE", "NOTICE",
    "pyproject.toml", "docs", "packaging", "testdata", "virusmapper",
}
#: In the repository, and left out of the download.
DEVELOPER = {
    ".github", ".gitattributes", ".gitignore", "CITATION.cff",
    "benchmarks", "scripts", "site", "tests",
}
#: On its way out of the repository. Delete a name here when its file goes.
LEAVING = {"PVDP_REVIEW_QUESTIONS.md"}

LINK = re.compile(
    r"\]\(<?([^)\s>]+)|\b(?:src|href)=\"([^\"]+)|^\[[^\]\n]+\]:[ \t]*(\S+)", re.M)
SKIPPED = {".git", "node_modules", "_site", "build", "dist", "blast", "__pycache__"}


def git(*arguments):
    # Skipped only where there is no repository, as in an unpacked download.
    # In a checkout a failing git is an error, so that the tests cannot go quiet.
    if not os.path.exists(os.path.join(REPO, ".git")):
        raise unittest.SkipTest("not a git checkout")
    return subprocess.run(("git",) + arguments, cwd=REPO, capture_output=True,
                          check=True).stdout


def tops(paths):
    return {path.split("/", 1)[0] for path in paths if path}


class TopLevelTests(unittest.TestCase):
    def test_the_top_of_the_repository_holds_only_what_is_listed(self):
        tracked = tops(git("ls-files").decode("utf-8").split("\n"))
        self.assertEqual(tracked - LEAVING, DOWNLOAD | DEVELOPER,
                         "a new name at the top of the repository: put it in a folder, "
                         "or decide that it belongs in the list")

    def test_the_licence_and_the_start_files_are_at_the_top(self):
        # The licence has to travel with every copy, and core/storage.py finds
        # the program's folder by pyproject.toml.
        for name in ("LICENSE", "NOTICE", "README.md", "pyproject.toml",
                     "Start VirusMAPPER.bat", "start.sh"):
            self.assertTrue(os.path.isfile(os.path.join(REPO, name)), name)

    def test_the_thesis_single_file_is_not_at_the_top(self):
        # It is kept, unchanged, on the branch thesis-v1.0.
        self.assertFalse(os.path.exists(os.path.join(REPO, "VirusMAPPER.py")))


class DownloadTests(unittest.TestCase):
    """What GitHub's "Download ZIP" holds: ``git archive`` of the branch."""

    @classmethod
    def setUpClass(cls):
        # The tree of what is staged, so that the answer is the same before
        # and after a commit. On a clean checkout that is the commit itself.
        tree = git("write-tree").decode("ascii").strip()
        archive = git("archive", "--format=tar", "--worktree-attributes", tree)
        with tarfile.open(fileobj=io.BytesIO(archive)) as tar:
            cls.names = [member.name for member in tar.getmembers() if member.isfile()]

    def test_the_download_holds_ten_things(self):
        self.assertEqual(tops(self.names), DOWNLOAD)

    def test_the_download_holds_what_the_start_files_need(self):
        for name in ("packaging/start.py", "packaging/fetch_blast.py",
                     "virusmapper/__main__.py", "virusmapper/gui/web/index.html",
                     "testdata/testdata.json", "docs/walkthrough-windows.md",
                     "docs/walkthrough-linux.md", "docs/walkthrough-macos.md",
                     "docs/arguments.md", "docs/own-database.md"):
            self.assertIn(name, self.names)

    def test_the_download_holds_every_picture_the_readme_shows(self):
        with open(os.path.join(REPO, "README.md"), encoding="utf-8") as handle:
            pictures = re.findall(r"!\[[^\]]*\]\(([^)]+)\)", handle.read())
        self.assertGreaterEqual(len(pictures), 3)
        for picture in pictures:
            self.assertIn(picture, self.names)

    def test_the_program_is_whole_in_the_download(self):
        tracked = [name for name in git("ls-files", "virusmapper").decode("utf-8").split("\n")
                   if name]
        self.assertGreater(len(tracked), 50)
        self.assertEqual(sorted(name for name in self.names if name.startswith("virusmapper/")),
                         sorted(tracked))


class ReadmeTests(unittest.TestCase):
    def test_the_readme_says_what_each_thing_in_the_folder_is(self):
        with open(os.path.join(REPO, "README.md"), encoding="utf-8") as handle:
            readme = handle.read()
        self.assertIn("### What is in the folder", readme)
        section = readme.split("### What is in the folder", 1)[1].split("\n# In detail", 1)[0]
        for name in sorted(DOWNLOAD):
            shown = name[:-4] if name.endswith(".bat") else name
            shown = "README" if name == "README.md" else shown
            self.assertIn("**%s**" % shown, section, name)
        self.assertIn("git clone", section)


class LinkTests(unittest.TestCase):
    def test_every_link_between_the_documents_leads_to_a_file(self):
        broken = []
        for folder, folders, names in os.walk(REPO):
            folders[:] = [name for name in folders if name not in SKIPPED]
            for name in names:
                if not name.endswith(".md"):
                    continue
                path = os.path.join(folder, name)
                with open(path, encoding="utf-8") as handle:
                    # Fenced code holds commands and examples, not links.
                    text = re.sub(r"```.*?```", "", handle.read(), flags=re.S)
                here = os.path.relpath(folder, REPO).replace(os.sep, "/")
                for match in LINK.finditer(text):
                    target = next(group for group in match.groups() if group)
                    if re.match(r"[A-Za-z][A-Za-z0-9+.\-]*:", target) or target[:1] in "#/{":
                        continue
                    relative = urllib.parse.unquote(re.split(r"[#?]", target)[0])
                    if not relative:
                        continue
                    full = posixpath.normpath(posixpath.join(here, relative))
                    if not os.path.exists(os.path.join(REPO, *full.split("/"))):
                        broken.append("%s -> %s" % (posixpath.join(here, name), target))
        self.assertEqual(broken, [])


if __name__ == "__main__":
    unittest.main()
