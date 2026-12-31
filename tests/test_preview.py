"""The report shown in the window is the PDF itself, read back and drawn.

Every drawing call of ``core/pdfcanvas.py`` is tried, so an operator added
there and not known here fails a test and not a reader's page.
"""

import os
import re
import sys
import tempfile
import unittest
import xml.dom.minidom

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)

from virusmapper.core import pdfcanvas  # noqa: E402
from virusmapper.gui import preview  # noqa: E402


class PreviewTests(unittest.TestCase):
    def drawn(self, draw, **options):
        """What ``draw`` puts on a page, as parsed SVG."""

        document = pdfcanvas.Document("A test", **options)
        draw(document.new_page(background="#101820"))
        with tempfile.TemporaryDirectory() as folder:
            report = preview.Report(document.save(os.path.join(folder, "a.pdf")))
        self.assertEqual(len(report.pages), 1)
        return xml.dom.minidom.parseString(report.svg(0).encode("utf-8"))

    def test_every_drawing_call_is_understood(self):
        def draw(page):
            page.rect(10, 20, 30, 40, fill="#ff0000", stroke="#00ff00", radius=5, alpha=0.5)
            page.rect(10, 20, 30, 40)
            page.line(0, 0, 9, 9, stroke="#0000ff", line_width=2, dash=(3, 2))
            page.polyline([(1, 1), (5, 9), (9, 1)], stroke="#ffffff", fill="#222222", close=True)
            page.circle(50, 50, 9, fill="#123456", stroke="#654321")
            page.wedge(90, 90, 30, 10, 0, 200, "#abcdef")
            page.wedge(90, 90, 30, 0, 0, 360, "#abcdef", alpha=0.3)
            for font in pdfcanvas.FONTS:
                page.text(10, 100, font, font=font)
            page.text(50, 100, "up", rotate=90, align="center")
            page.link(1, 1, 5, 5, "https://example.org")

        for compress in (True, False):
            svg = self.drawn(draw, compress=compress)
            self.assertEqual(len(svg.getElementsByTagName("text")), len(pdfcanvas.FONTS) + 1)
            self.assertGreaterEqual(len(svg.getElementsByTagName("path")), 7)

    def test_a_shape_keeps_its_place_and_colours(self):
        svg = self.drawn(lambda page: page.rect(10, 20, 30, 40, fill="#ff8000", alpha=0.25))
        shape = svg.getElementsByTagName("path")[1]
        self.assertEqual(shape.getAttribute("fill"), "#ff8000")
        self.assertEqual(shape.getAttribute("opacity"), "0.25")
        x, y, width, height = (float(one) for one in re.fullmatch(
            r"M([\d.]+) ([\d.]+)h([\d.]+)v([\d.]+)h-[\d.]+Z", shape.getAttribute("d")).groups())
        for found, wanted in zip((x, y, width, height), (10, 20, 30, 40)):
            self.assertAlmostEqual(found, wanted, places=1)

    def test_text_is_the_same_words_at_the_same_width(self):
        words = "Identity (97 %) \\ <Ñame> & “quoted”"
        svg = self.drawn(lambda page: page.text(40, 60, words, size=9, font="bold"))
        text = svg.getElementsByTagName("text")[0]
        self.assertEqual(text.firstChild.data, words)
        self.assertAlmostEqual(float(text.getAttribute("textLength")),
                               pdfcanvas.text_width(words, 9, "bold"), places=2)
        self.assertAlmostEqual(float(text.getAttribute("y")), 60, places=1)

    def test_turned_text_turns_the_same_way(self):
        svg = self.drawn(lambda page: page.text(40, 60, "up", size=9, rotate=90))
        text = svg.getElementsByTagName("text")[0]
        self.assertRegex(text.getAttribute("transform"), r"^rotate\(-90 40 ")
        self.assertAlmostEqual(float(text.getAttribute("font-size")), 9, places=1)

    def test_another_programs_pdf_is_refused_in_plain_words(self):
        with tempfile.TemporaryDirectory() as folder:
            path = os.path.join(folder, "other.pdf")
            for content in (b"", b"%PDF-1.7\nnothing", b"startxref\n0\n%%EOF"):
                with open(path, "wb") as handle:
                    handle.write(content)
                with self.assertRaisesRegex(preview.NotOurs, "Open it instead"):
                    preview.Report(path)


if __name__ == "__main__":
    unittest.main()
