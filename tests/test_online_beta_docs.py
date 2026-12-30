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

from tests.test_constraints import claims_in  # noqa: E402
from virusmapper import LICENCE_NOTICE, LICENCE_STATUS  # noqa: E402

BETA = os.path.join(REPO, "online_beta")


def read(*parts):
    with open(os.path.join(BETA, *parts), encoding="utf-8") as handle:
        return " ".join(handle.read().split())


def drawing(svg):
    """An SVG without its embedded provenance record, which some copies carry."""

    svg = re.sub(r"<metadata>.*?</metadata>", "", svg, flags=re.S)
    return "".join(svg.replace(' xmlns:c2pa="http://c2pa.org/manifest"', "").split())


class BetaDocumentTests(unittest.TestCase):
    def test_no_document_or_page_states_a_performance_figure(self):
        for pattern in ("*.md", "infra/*.md", "web/*.html", "web/*.js"):
            for path in glob.glob(os.path.join(BETA, pattern)):
                with open(path, encoding="utf-8") as handle:
                    self.assertEqual(claims_in(handle.read()), [], path)

    def test_the_page_refuses_the_laboratorys_material_before_the_upload(self):
        page = read("web", "index.html")
        notice = page.index("Do not upload the laboratory's material")
        self.assertLess(notice, page.index('type="file"'))
        self.assertIn("must never be uploaded here", page)
        self.assertRegex(page, r'<input type="checkbox" id="own-data" required>')

    def test_the_licence_caution_is_the_repositorys_own_picture_and_words(self):
        """One picture, shown on every view. The page needs a copy to serve it."""

        page = read("web", "index.html")
        self.assertIn('alt="Caution. %s %s"' % (LICENCE_STATUS, LICENCE_NOTICE), page)
        self.assertLess(page.index("licence-caution.svg"), page.index('id="new-view"'))
        for name in ("licence-caution.svg", "licence-caution-narrow.svg"):
            self.assertIn(name, page)
            original = os.path.join(REPO, "images", name)
            if os.path.isfile(original):
                with open(original, encoding="utf-8") as handle:
                    self.assertEqual(drawing(handle.read()), drawing(read("web", name)), name)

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

    def test_the_runbook_covers_what_the_owner_has_to_do(self):
        runbook = read("RUNBOOK.md")
        for script in re.findall(r"\./(\w+\.sh)", runbook):
            self.assertTrue(os.path.isfile(os.path.join(BETA, "scripts", script)), script)
        for script in ("deploy", "people", "status", "stop", "start", "teardown"):
            self.assertIn("./%s.sh" % script, runbook)


if __name__ == "__main__":
    unittest.main()
