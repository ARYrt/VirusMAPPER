"""The program is "VirusMAPPER 2.0" where its name is a title.

Nothing that a link or a command depends on was renamed for it, and inside a
sentence the plain name is still used.
"""

import os
import re
import unittest

import virusmapper
from virusmapper import cli
from virusmapper.core import bugreport, constraints, paths, pdfreport, report

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
NAME = "VirusMAPPER 2.0"


def read(*parts):
    with open(os.path.join(REPO, *parts), encoding="utf-8") as handle:
        return handle.read()


class TitleTests(unittest.TestCase):
    def test_one_constant_holds_the_name(self):
        self.assertEqual(virusmapper.DISPLAY_NAME, NAME)
        self.assertIs(pdfreport.DISPLAY_NAME, virusmapper.DISPLAY_NAME)
        self.assertIs(report.DISPLAY_NAME, virusmapper.DISPLAY_NAME)

    def test_the_number_in_the_name_is_the_first_number_of_the_version(self):
        named = virusmapper.DISPLAY_NAME.rsplit(" ", 1)[1].split(".")[0]
        self.assertEqual(named, virusmapper.__version__.split(".")[0])

    def test_the_pages_are_titled_with_it(self):
        self.assertTrue(read("README.md").startswith("# %s\n" % NAME))
        for system in ("windows", "linux", "macos"):
            title = read("docs", "walkthrough-%s.md" % system).split("\n", 1)[0]
            self.assertTrue(title.startswith("# %s on " % NAME), title)
        page = read("site", "index.html")
        self.assertIn("<title>%s " % NAME, page)
        self.assertIn("</svg>%s</a>" % NAME, page)
        self.assertTrue(read("NOTICE").startswith(NAME + "\n"))
        self.assertRegex(read("CITATION.cff"), r'(?m)^title: "VirusMAPPER 2\.0"$')

    def test_a_text_report_starts_with_it(self):
        text = report.render_text_report({"run": {"run_id": "abc123", "sample": "s"}})
        self.assertIn("\n%s, run abc123\n" % NAME, text)

    def test_a_bug_report_carries_it_with_the_version(self):
        self.assertEqual(bugreport.SUBJECT, "%s bug report" % NAME)
        first = bugreport.facts().split("\n", 1)[0]
        self.assertTrue(first.startswith("%s, version %s, " % (NAME, virusmapper.__version__)),
                        first)

    def test_the_readme_says_which_version_has_which_name(self):
        flat = " ".join(read("README.md").split())
        self.assertIn("The thesis version of 2020 is *VirusMAPPER*. This rework is "
                      "*VirusMAPPER 2.0*", flat)


class NothingElseIsRenamedTests(unittest.TestCase):
    def test_the_command_and_the_package_keep_their_name(self):
        project = read("pyproject.toml")
        self.assertRegex(project, r'(?m)^name = "virusmapper"$')
        self.assertRegex(project, r'(?m)^virusmapper = "virusmapper\.cli:main"$')
        self.assertEqual(cli.build_parser().prog, "virusmapper")

    def test_the_folders_and_the_start_files_keep_their_names(self):
        self.assertEqual(paths.APP_NAME, "VirusMAPPER")
        for name in ("Start VirusMAPPER.bat", "start.sh", "virusmapper"):
            self.assertTrue(os.path.exists(os.path.join(REPO, name)), name)

    def test_no_address_and_no_command_carries_the_new_name(self):
        pages = ["README.md", "NOTICE", "CITATION.cff", "pyproject.toml",
                 os.path.join("site", "index.html")]
        for folder, _folders, names in os.walk(os.path.join(REPO, "docs")):
            pages += [os.path.relpath(os.path.join(folder, name), REPO)
                      for name in names if name.endswith(".md")]
        # An address or a `cd` that had taken the new name would lead nowhere.
        renamed = re.compile(r"https?://\S*VirusMAPPER(?:%20|[ _-])2|cd VirusMAPPER[ _-]2",
                             re.IGNORECASE)
        for page in pages:
            for line in read(page).split("\n"):
                self.assertIsNone(renamed.search(line), "%s: %s" % (page, line.strip()[:120]))
        self.assertIn("https://github.com/ARYrt/VirusMAPPER.git", read("README.md"))
        self.assertIn("\ncd VirusMAPPER\n", read("README.md"))
        self.assertIn('"https://github.com/ARYrt/VirusMAPPER"', read("CITATION.cff"))

    def test_inside_a_sentence_the_plain_name_is_used(self):
        self.assertTrue(constraints.SCOPE.startswith("VirusMAPPER is a screening"))
        self.assertNotIn(NAME, constraints.banner())


if __name__ == "__main__":
    unittest.main()
