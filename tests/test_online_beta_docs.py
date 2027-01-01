"""The beta's page and documents keep the project's rules.

The page has its own copy of the palette, and its own words around the notices
it takes from ``core/constraints.py``. These check both.
"""

import glob
import os
import re
import sys
import unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)

from tests import wording  # noqa: E402
from tests.test_constraints import claims_in  # noqa: E402

BETA = os.path.join(REPO, "online_beta")

#: Words about people, money and accounts that do not belong in a public folder.
PRIVATE = (r"\bfriends?\d*\b", r"\bph\.?d\b", r"\bthree invited\b", r"\bown AWS account\b",
           r"\b\d+ dollars\b", r"Laboratorio de")

#: An amount of money. In a script, "$1" is the first argument.
MONEY = r"\$\d"


def read(*parts):
    with open(os.path.join(BETA, *parts), encoding="utf-8") as handle:
        return " ".join(handle.read().split())


class BetaDocumentTests(unittest.TestCase):
    def test_no_document_or_page_states_a_performance_figure(self):
        for pattern in ("*.md", "infra/*.md", "web/*.html", "web/*.js"):
            for path in glob.glob(os.path.join(BETA, pattern)):
                with open(path, encoding="utf-8") as handle:
                    self.assertEqual(claims_in(handle.read()), [], path)

    def test_the_page_refuses_the_laboratorys_material_before_the_upload(self):
        page = read("web", "index.html")
        notice = page.index("Do not upload laboratory material")
        self.assertLess(notice, page.index('type="file"'))
        self.assertIn("must never be uploaded here", page)
        self.assertRegex(page, r'<input type="checkbox" id="own-data" required>')

    def test_the_page_loads_nothing_from_elsewhere_and_has_no_inline_code(self):
        page = read("web", "index.html")
        # A link the person may follow is not a load. There is one.
        links = re.findall(r'<a href="(https://[^"]+)" target="_blank" rel="noopener noreferrer">',
                           page)
        self.assertEqual(links, ["https://github.com/ARYrt/VirusMAPPER/tree/dev"])
        self.assertIn("Run it locally", page)
        self.assertNotRegex(re.sub(r"<a [^>]*>", "", page), r'(?:src|href)="(?:https?:)?//')
        self.assertNotRegex(page, r"<style|\sstyle=|\son[a-z]+=")

    def test_the_page_is_dark_only(self):
        self.assertIn("color-scheme: dark", read("web", "palette.css"))
        for name in ("app.css", "palette.css"):
            self.assertNotIn("prefers-color-scheme", read("web", name))

    def test_the_folder_carries_no_notes_about_how_the_project_is_run(self):
        """Money, accounts and who is invited are kept outside the repository."""

        for name in wording.tracked("online_beta/*"):
            if name.endswith((".png", ".gz")):
                continue
            text = " ".join(wording.read(name).split())
            money = () if name.endswith(".sh") else (MONEY,)
            for pattern in tuple(wording.NOT_HERE) + PRIVATE + money:
                found = re.search(pattern, text, re.I)
                self.assertIsNone(found, "%s says %r" % (name, found and found.group(0)))


if __name__ == "__main__":
    unittest.main()
