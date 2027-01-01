"""Shows a report inside the window: the pages of a PDF this program wrote, as SVG.

Not every window that can show the page can show a PDF in it, and the ones that
can bring their own light frame. ``core/pdfcanvas.py`` draws with about twenty
operators, so they are read back here and drawn as SVG. Nothing is added to the
installation, and the preview is the PDF itself and not a second version of it.

It reads only files written by ``pdfcanvas``. Anything it does not know is an
error, so a page is never shown with a part missing.
"""

import math
import re
import zlib
from xml.sax.saxutils import escape

from virusmapper.core import pdfcanvas

TOKEN = re.compile(r"\((?:\\.|[^\\()])*\)|\[[^\]]*\]|/\w+|[^\s\[\]()/]+")
FACES = {
    "F1": ("regular", 'font-family="Helvetica, Arial, Liberation Sans, sans-serif"'),
    "F2": ("bold", 'font-family="Helvetica, Arial, Liberation Sans, sans-serif" '
                   'font-weight="700"'),
    "F3": ("italic", 'font-family="Helvetica, Arial, Liberation Sans, sans-serif" '
                     'font-style="italic"'),
    "F4": ("mono", 'font-family="Courier, Courier New, Liberation Mono, monospace"'),
}


class NotOurs(ValueError):
    """Raised for a PDF that this program did not write."""


class Report:
    """One PDF file, opened to be drawn page by page."""

    def __init__(self, path):
        """Find the pages of the file. They are drawn later, when asked for."""

        with open(path, "rb") as handle:
            self.data = handle.read()
        try:
            start = int(re.search(rb"startxref\n(\d+)\n%%EOF\s*$", self.data)[1])
            self.offsets = [int(line) for line in re.findall(
                rb"(\d{10}) 00000 n ", self.data[start:])]
            kids = re.search(rb"/Kids \[([^\]]*)\]", self._object(2))[1]
            self.pages = [int(one) for one in re.findall(rb"(\d+) 0 R", kids)]
        except (TypeError, IndexError, ValueError) as error:
            raise NotOurs("this PDF cannot be shown here. Open it instead") from error

    def _object(self, number):
        """Return one numbered object of the file."""

        start = self.offsets[number - 1]
        end = self.offsets[number] if number < len(self.offsets) else self.data.rindex(b"xref\n0 ")
        return self.data[start:end]

    def size(self, page):
        """Width and height of a page, in points."""

        box = re.search(rb"/MediaBox \[0 0 ([\d.]+) ([\d.]+)\]", self._object(self.pages[page]))
        return float(box[1]), float(box[2])

    def svg(self, page):
        """One page as an SVG drawing."""

        width, height = self.size(page)
        contents = re.search(rb"/Contents (\d+) 0 R", self._object(self.pages[page]))
        head, _, body = self._object(int(contents[1])).partition(b"\nstream\n")
        length = int(re.search(rb"/Length (\d+)", head)[1])
        body = body[:length]
        if b"/FlateDecode" in head:
            body = zlib.decompress(body)
        return ('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 %g %g" role="img" '
                'aria-label="Page %d">%s</svg>') % (
                    width, height, page + 1, "".join(_shapes(body.decode("ascii"), height)))


def _colour(values):
    """Three numbers from 0 to 1 as a colour of the page."""

    return "#" + "".join("%02x" % round(255 * float(value)) for value in values)


def _shapes(content, height):
    """Read the drawing operators of a page and give each shape as SVG."""

    waiting, style, path = [], {}, []
    font = size = place = None
    for token in TOKEN.findall(content):
        if token[0] in "([/" or re.fullmatch(r"-?[\d.]+", token):
            waiting.append(token)
            continue
        values, waiting = waiting, []
        if token in ("m", "l", "c"):
            points = [float(value) for value in values]
            path.append(token.upper() + " ".join(
                "%g" % (height - value if index % 2 else value)
                for index, value in enumerate(points)))
        elif token == "re":
            x, y, w, h = (float(value) for value in values)
            path.append("M%g %gh%gv%gh%gZ" % (x, height - y - h, w, h, -w))
        elif token == "h":
            path.append("Z")
        elif token in ("f", "f*", "S", "B", "B*", "s", "b"):
            yield _path(path, token, style)
            path = []
        elif token == "q":
            style = {}
        elif token == "gs":
            style["alpha"] = int(values[0][3:]) / 100.0
        elif token in ("rg", "RG"):
            style[token] = _colour(values)
        elif token in ("w", "j", "J"):
            style[token] = values[0]
        elif token == "d":
            style["d"] = values[0].strip("[]")
        elif token == "Tf":
            font, size = values[0][1:], float(values[1])
        elif token == "Td":
            place = (1.0, 0.0, 0.0, 1.0, float(values[0]), float(values[1]))
        elif token == "Tm":
            place = tuple(float(value) for value in values)
        elif token == "Tj":
            yield _text(values[0][1:-1], font, size, place, height, style)
        elif token not in ("Q", "BT", "ET"):
            raise NotOurs("this PDF cannot be shown here. Open it instead")


def _path(path, token, style):
    """One filled or outlined shape."""

    marks = ['d="%s"' % "".join(path)]
    marks.append('fill="%s"' % (style.get("rg", "#000000") if token[0] in "fBb" else "none"))
    if token.endswith("*"):
        marks.append('fill-rule="evenodd"')
    if token[0] in "SsBb":
        marks.append('stroke="%s" stroke-width="%s"' % (
            style.get("RG", "#000000"), style.get("w", "1")))
        if style.get("j") == "1":
            marks.append('stroke-linejoin="round"')
        if style.get("J") == "1":
            marks.append('stroke-linecap="round"')
        if "d" in style:
            marks.append('stroke-dasharray="%s"' % style["d"])
    if "alpha" in style:
        marks.append('opacity="%g"' % style["alpha"])
    return "<path %s/>" % " ".join(marks)


def _text(written, font, size, place, height, style):
    """One line of text, as wide as the PDF makes it whatever font is at hand."""

    codes = re.sub(r"\\(\d{3}|.)", lambda found: chr(
        int(found[1], 8)) if len(found[1]) == 3 else found[1], written)
    words = codes.encode("latin-1").decode("cp1252", "replace")
    name, face = FACES[font]
    across, up, _back, _down, x, y = place
    scale = (across * across + up * up) ** 0.5 * size
    turned = ""
    if up or across < 0:
        turned = ' transform="rotate(%g %g %g)"' % (
            -math.degrees(math.atan2(up, across)), x, height - y)
    return ('<text x="%g" y="%g" font-size="%g" %s fill="%s"%s textLength="%g" '
            'lengthAdjust="spacingAndGlyphs" xml:space="preserve"%s>%s</text>') % (
                x, height - y, scale, face, style.get("rg", "#000000"),
                ' opacity="%g"' % style["alpha"] if "alpha" in style else "",
                pdfcanvas.text_width(words, scale, name), turned, escape(words))
