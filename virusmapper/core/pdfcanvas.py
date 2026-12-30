"""A small PDF writer with vector drawing, standard library only.

The report pages (tables, a donut, a bubble chart, heat strips, stacked bars)
are drawn with this module so that a PDF report needs no third-party package:
no matplotlib, no reportlab. It writes PDF 1.4 with the four standard fonts
that every viewer carries, so nothing is embedded and the files stay small.

Conventions, which callers rely on:

* Units are PDF points (1/72 inch).
* The origin is the TOP-LEFT corner of the page and y grows DOWNWARD. PDF
  itself puts the origin at the bottom-left; the conversion happens here.
* Colours are "#rrggbb" strings.
* Angles of wedges start at 12 o'clock and increase clockwise. Text rotation
  is anticlockwise, as in mathematics.
* Text is written in cp1252 (WinAnsiEncoding). A character outside it is
  drawn as "?". Strings are normalised to NFC first, so a decomposed accent
  (as in file names read on macOS) is still drawn as one letter.

Widths are the real advance widths from Adobe's Core 14 AFM files, not an
average, because right-aligned and centred text only lines up when the width
computed here is the width the viewer uses.

With ``created=None`` a document carries no date and no identifier, so the
same calls give the same bytes.
"""

import math
import os
import re
import unicodedata
import zlib

A4 = (595.28, 841.89)
A4_LANDSCAPE = (841.89, 595.28)

#: The font names callers use, in the order of their resource names F1 to F4.
FONTS = ("regular", "bold", "italic", "mono")

_BASE_FONTS = {
    "regular": "Helvetica",
    "bold": "Helvetica-Bold",
    "italic": "Helvetica-Oblique",
    "mono": "Courier",
}
_RESOURCE = {name: "F%d" % (index + 1) for index, name in enumerate(FONTS)}

# Advance widths in 1/1000 of the font size for cp1252 codes 32 to 255, taken
# from Adobe's Core 14 AFM files (Helvetica.afm and Helvetica-Bold.afm, version
# 002.000) by glyph name. Helvetica-Oblique has the same widths as Helvetica.
# A zero marks a code cp1252 leaves undefined (127, 129, 141, 143, 144, 157);
# the encoder below never produces one.
#
# An accented letter is as wide as its base letter with one exception that
# matters for Spanish: in Helvetica the accented forms of "i" are built on the
# dotless i and are 278 wide, while "i" is 222.
_HELVETICA = (
    278, 278, 355, 556, 556, 889, 667, 191, 333, 333, 389, 584, 278, 333, 278, 278,  # 32
    556, 556, 556, 556, 556, 556, 556, 556, 556, 556, 278, 278, 584, 584, 584, 556,  # 48
    1015, 667, 667, 722, 722, 667, 611, 778, 722, 278, 500, 667, 556, 833, 722, 778,  # 64
    667, 778, 722, 667, 611, 722, 667, 944, 667, 667, 611, 278, 278, 278, 469, 556,  # 80
    333, 556, 556, 500, 556, 556, 278, 556, 556, 222, 222, 500, 222, 833, 556, 556,  # 96
    556, 556, 333, 500, 278, 556, 500, 722, 500, 500, 500, 334, 260, 334, 584, 0,  # 112
    556, 0, 222, 556, 333, 1000, 556, 556, 333, 1000, 667, 333, 1000, 0, 611, 0,  # 128
    0, 222, 222, 333, 333, 350, 556, 1000, 333, 1000, 500, 333, 944, 0, 500, 667,  # 144
    278, 333, 556, 556, 556, 556, 260, 556, 333, 737, 370, 556, 584, 333, 737, 333,  # 160
    400, 584, 333, 333, 333, 556, 537, 278, 333, 333, 365, 556, 834, 834, 834, 611,  # 176
    667, 667, 667, 667, 667, 667, 1000, 722, 667, 667, 667, 667, 278, 278, 278, 278,  # 192
    722, 722, 778, 778, 778, 778, 778, 584, 778, 722, 722, 722, 722, 667, 667, 611,  # 208
    556, 556, 556, 556, 556, 556, 889, 500, 556, 556, 556, 556, 278, 278, 278, 278,  # 224
    556, 556, 556, 556, 556, 556, 556, 584, 611, 556, 556, 556, 556, 500, 556, 500,  # 240
)
_HELVETICA_BOLD = (
    278, 333, 474, 556, 556, 889, 722, 238, 333, 333, 389, 584, 278, 333, 278, 278,  # 32
    556, 556, 556, 556, 556, 556, 556, 556, 556, 556, 333, 333, 584, 584, 584, 611,  # 48
    975, 722, 722, 722, 722, 667, 611, 778, 722, 278, 556, 722, 611, 833, 722, 778,  # 64
    667, 778, 722, 667, 611, 722, 667, 944, 667, 667, 611, 333, 278, 333, 584, 556,  # 80
    333, 556, 611, 556, 611, 556, 333, 611, 611, 278, 278, 556, 278, 889, 611, 611,  # 96
    611, 611, 389, 556, 333, 611, 556, 778, 556, 556, 500, 389, 280, 389, 584, 0,  # 112
    556, 0, 278, 556, 500, 1000, 556, 556, 333, 1000, 667, 333, 1000, 0, 611, 0,  # 128
    0, 278, 278, 500, 500, 350, 556, 1000, 333, 1000, 556, 333, 944, 0, 500, 667,  # 144
    278, 333, 556, 556, 556, 556, 280, 556, 333, 737, 370, 556, 584, 333, 737, 333,  # 160
    400, 584, 333, 333, 333, 611, 556, 278, 333, 333, 365, 556, 834, 834, 834, 611,  # 176
    722, 722, 722, 722, 722, 722, 1000, 722, 667, 667, 667, 667, 278, 278, 278, 278,  # 192
    722, 722, 778, 778, 778, 778, 778, 584, 778, 722, 722, 722, 722, 667, 667, 611,  # 208
    556, 556, 556, 556, 556, 556, 889, 556, 556, 556, 556, 556, 278, 278, 278, 278,  # 224
    611, 611, 611, 611, 611, 611, 611, 584, 611, 611, 611, 611, 611, 556, 611, 556,  # 240
)
_WIDTHS = {
    "regular": _HELVETICA,
    "bold": _HELVETICA_BOLD,
    "italic": _HELVETICA,
    "mono": (600,) * 224,
}

# Bytes that have no glyph: a tab or a line break becomes a space, any other
# control character becomes "?", like a character outside cp1252.
_PRINTABLE = bytes(
    32 if code in (9, 10, 11, 12, 13) else 63 if code < 32 or code == 127 else code
    for code in range(256)
)

_COLOUR = re.compile(r"#[0-9a-fA-F]{6}\Z")

#: Distance of a Bezier control point from the end of a quarter circle of
#: radius 1. The general form, used for arcs, is 4/3 * tan(sweep / 4).
_KAPPA = 4.0 / 3.0 * (math.sqrt(2.0) - 1.0)


def _number(value, what="coordinate"):
    """``value`` as a finite float, or ValueError.

    Every number that reaches a page goes through here. NaN and infinity have
    no spelling in PDF, so letting one through would write a file that viewers
    refuse or, worse, draw wrongly without saying so.
    """

    try:
        if isinstance(value, (str, bytes)):
            raise TypeError(value)  # float() would read "12", and hide a parsing bug
        number = float(value)
    except (TypeError, ValueError, OverflowError):
        raise ValueError("%s is not a number: %r" % (what, value)) from None
    if not math.isfinite(number):
        raise ValueError("%s must be finite, not %r" % (what, value))
    return number


def _num(value):
    """A finite number as PDF writes it: at most 2 decimals, no exponent."""

    text = "%.2f" % _number(value)
    text = text.rstrip("0").rstrip(".")
    return "0" if text in ("-0", "") else text


def _rgb(colour):
    """Return a "#rrggbb" colour as the three numbers from 0 to 1 that PDF writes for it.

    "#rrggbb" as the three operands of ``rg`` or ``RG``.
    """

    if not isinstance(colour, str) or not _COLOUR.match(colour):
        raise ValueError("colour must look like '#rrggbb', not %r" % (colour,))
    return " ".join(_num(int(colour[i:i + 2], 16) / 255.0) for i in (1, 3, 5))


def _as_text(string):
    """Whatever the caller passed, as a normalised str. None is empty."""

    if string is None:
        return ""
    return unicodedata.normalize("NFC", string if isinstance(string, str) else str(string))


def _encode(string):
    """The cp1252 bytes drawn for ``string``, one byte for each character."""

    return _as_text(string).encode("cp1252", "replace").translate(_PRINTABLE)


def _table(font):
    """Return the width table of the named font, or raise ValueError for an unknown name."""

    try:
        return _WIDTHS[font]
    except (KeyError, TypeError):
        raise ValueError("font must be one of %s, not %r" % (", ".join(FONTS), font)) from None


def _units(string, table):
    """Width of ``string`` in 1/1000 of the font size. An int, so it is exact."""

    return sum(table[code - 32] for code in _encode(string))


def _points(units, size):
    """Turn a width in 1/1000 of the font size into points."""

    # One expression for every width, so that a width compared with a width
    # computed earlier for the same text is equal and not off by one bit.
    return units * size / 1000.0


def text_width(string, size=10, font="regular"):
    """Width in points of ``string`` as :meth:`Page.text` draws it."""

    return _points(_units(string, _table(font)), _number(size, "size"))


def wrap(string, max_width, size=10, font="regular"):
    """Split ``string`` into lines no wider than ``max_width``.

    Greedy: each line takes as many words as fit. Words are separated by
    spaces and tabs; a no-break space keeps its words together. A line break
    in the string is kept as a line break, and an empty line stays empty. A
    word wider than a whole line is broken between characters, and every line
    gets at least one character however narrow ``max_width`` is, so the
    function always ends. A string with nothing to draw gives ``[]``.
    """

    table = _table(font)
    size = _number(size, "size")
    max_width = _number(max_width, "max_width")
    space = table[0]
    lines = []
    for paragraph in re.split(r"\r\n|\r|\n", _as_text(string)):
        current, used = "", 0
        for word in re.split(r"[ \t\f\v]+", paragraph):
            if not word:
                continue
            width = _units(word, table)
            if current and _points(used + space + width, size) <= max_width:
                current, used = current + " " + word, used + space + width
                continue
            if current:
                lines.append(current)
            if _points(width, size) <= max_width:
                current, used = word, width
                continue
            # A word wider than a line starts one and is cut between characters:
            # take them while they fit; when one does not, the line so far is
            # finished and the rest of the word carries on.
            current, used = "", 0
            for character in word:
                width = _units(character, table)
                if current and _points(used + width, size) > max_width:
                    lines.append(current)
                    current, used = "", 0
                current, used = current + character, used + width
        lines.append(current)
    return lines if any(lines) else []


def fit(string, max_width, size=10, font="regular", ellipsis="..."):
    """``string`` cut short so that it is no wider than ``max_width``.

    A string that fits comes back whole. Otherwise the longest beginning that
    fits together with ``ellipsis`` is returned, ending in the ellipsis. When
    not even the ellipsis fits, the result is the longest beginning that fits
    by itself, which may be empty: the result is never wider than
    ``max_width``.
    """

    table = _table(font)
    size = _number(size, "size")
    max_width = _number(max_width, "max_width")
    text = _as_text(string)
    if _points(_units(text, table), size) <= max_width:
        return text
    ellipsis = _as_text(ellipsis)
    reserved = _units(ellipsis, table)
    if _points(reserved, size) > max_width:
        ellipsis, reserved = "", 0
    kept, used = 0, reserved
    for character in text:
        used += _units(character, table)
        if _points(used, size) > max_width:
            break
        kept += 1
    return text[:kept].rstrip() + ellipsis


def _escape(data):
    """cp1252 bytes as the inside of a PDF literal string, in ASCII."""

    out = []
    for code in data:
        if code in (0x28, 0x29, 0x5C):
            out.append("\\" + chr(code))
        elif 32 <= code < 127:
            out.append(chr(code))
        else:
            out.append("\\%03o" % code)
    return "".join(out)


def _info_string(value):
    """A string of the Info dictionary: ASCII as it is, anything else UTF-16."""

    text = _as_text(value)
    if all(32 <= ord(character) < 127 for character in text):
        return "(%s)" % _escape(text.encode("ascii"))
    return "<FEFF%s>" % text.encode("utf-16-be", "replace").hex().upper()


def _pdf_date(moment):
    """A datetime as a PDF date. An aware one keeps its offset from UTC."""

    if not hasattr(moment, "strftime"):
        raise ValueError("created must be a datetime, not %r" % (moment,))
    text = "D:" + moment.strftime("%Y%m%d%H%M%S")
    offset = moment.utcoffset() if hasattr(moment, "utcoffset") else None
    if offset is None:
        return text
    minutes = int(round(offset.total_seconds() / 60.0))
    if minutes == 0:
        return text + "Z"
    return text + "%s%02d'%02d'" % ("+" if minutes > 0 else "-", abs(minutes) // 60,
                                    abs(minutes) % 60)


def _arc(cx, cy, radius, start, end):
    """Bezier ``c`` operators for a circular arc, in PDF space (y upward).

    Angles are in degrees from 12 o'clock, increasing clockwise as seen on the
    page. The arc is cut into equal pieces of at most 90 degrees, because one
    cubic Bezier stays within 0.03 % of a circle only up to a quarter turn.
    The current point must already be at the start of the arc.
    """

    sweep = end - start
    pieces = max(1, int(math.ceil(abs(sweep) / 90.0 - 1e-9)))
    step = math.radians(sweep) / pieces
    handle = 4.0 / 3.0 * math.tan(step / 4.0) * radius
    ops = []
    for index in range(pieces):
        a0 = math.radians(start) + index * step
        a1 = a0 + step
        x0, y0 = cx + radius * math.sin(a0), cy + radius * math.cos(a0)
        x3, y3 = cx + radius * math.sin(a1), cy + radius * math.cos(a1)
        ops.append("%s %s %s %s %s %s c" % (
            _num(x0 + handle * math.cos(a0)), _num(y0 - handle * math.sin(a0)),
            _num(x3 - handle * math.cos(a1)), _num(y3 + handle * math.sin(a1)),
            _num(x3), _num(y3)))
    return ops


def _ring(cx, cy, radius):
    """A full circle as a closed subpath, in PDF space."""

    return ["%s %s m" % (_num(cx), _num(cy + radius))] + _arc(cx, cy, radius, 0.0, 360.0) + ["h"]


class Page:
    """One page. Made by :meth:`Document.new_page`, not directly.

    Each drawing call is complete in itself: it saves the graphics state, sets
    what it needs and restores it, so no colour, dash or transparency leaks
    from one call into the next. A call with a bad number or colour raises
    ValueError and leaves the page as it was.

    ``alpha`` is the opacity of a call, from 0 (invisible) to 1 (opaque). A
    value outside that range is brought into it.
    """

    def __init__(self, width, height):
        """Start an empty page of the given width and height, in points."""

        self.width = width
        self.height = height
        self._ops = []
        self._fonts = set()
        self._alphas = set()
        self._links = []

    # -- shared pieces -----------------------------------------------------

    def _alpha(self, alpha):
        """Opacity as a whole percentage, which names its graphics state."""

        return int(round(min(1.0, max(0.0, _number(alpha, "alpha"))) * 100.0))

    def _style(self, percent, fill=None, stroke=None, line_width=1.0, dash=None, join=False):
        """The operators that open a drawing call: state, colours, line."""

        ops = ["q"]
        if percent < 100:
            ops.append("/GS%d gs" % percent)
        if fill is not None:
            ops.append("%s rg" % _rgb(fill))
        if stroke is not None:
            width = _number(line_width, "line_width")
            if width < 0:
                raise ValueError("line_width must not be negative, not %r" % (line_width,))
            ops.append("%s RG" % _rgb(stroke))
            ops.append("%s w" % _num(width))
            if join:
                # Round joins: the default mitre throws a spike at each sharp
                # turn of a line chart.
                ops.append("1 j")
            if dash is not None:
                lengths = [_number(length, "dash") for length in dash]
                if not lengths or min(lengths) < 0 or sum(lengths) <= 0:
                    raise ValueError("dash must be an (on, off) pair of lengths, not %r"
                                     % (dash,))
                ops.append("[%s] 0 d" % " ".join(_num(length) for length in lengths))
        return ops

    def _commit(self, ops, percent, font=None):
        """Add a finished drawing call to the page."""

        if percent < 100:
            self._alphas.add(percent)
        if font is not None:
            self._fonts.add(font)
        self._ops.extend(ops)
        self._ops.append("Q")

    @staticmethod
    def _paint(fill, stroke):
        """Return the PDF operator that fills the shape, draws its outline, or does both."""

        if fill is not None and stroke is not None:
            return "B"
        return "f" if fill is not None else "S"

    # -- shapes ------------------------------------------------------------

    def rect(self, x, y, w, h, fill=None, stroke=None, line_width=1.0, radius=0.0, alpha=1.0):
        """A rectangle with its top-left corner at (x, y).

        ``radius`` above zero rounds the corners; it is limited to half the
        shorter side. A negative ``w`` or ``h`` extends the other way, which
        suits bars below a baseline. With neither ``fill`` nor ``stroke``
        nothing is drawn.
        """

        x, y, w, h = (_number(value) for value in (x, y, w, h))
        radius = _number(radius, "radius")
        percent = self._alpha(alpha)
        ops = self._style(percent, fill, stroke, line_width)
        if fill is None and stroke is None:
            return
        if w < 0:
            x, w = x + w, -w
        if h < 0:
            y, h = y + h, -h
        left, bottom = x, self.height - y - h
        right, top = x + w, self.height - y
        r = min(max(radius, 0.0), w / 2.0, h / 2.0)
        if r <= 0:
            ops.append("%s %s %s %s re" % (_num(left), _num(bottom), _num(w), _num(h)))
        else:
            k = r * (1.0 - _KAPPA)

            def op(name, *values):
                """Add one path operator with its numbers to the list of operators."""

                ops.append(" ".join(_num(value) for value in values) + " " + name)

            op("m", left + r, bottom)
            op("l", right - r, bottom)
            op("c", right - k, bottom, right, bottom + k, right, bottom + r)
            op("l", right, top - r)
            op("c", right, top - k, right - k, top, right - r, top)
            op("l", left + r, top)
            op("c", left + k, top, left, top - k, left, top - r)
            op("l", left, bottom + r)
            op("c", left, bottom + k, left + k, bottom, left + r, bottom)
            ops.append("h")
        ops.append(self._paint(fill, stroke))
        self._commit(ops, percent)

    def line(self, x1, y1, x2, y2, stroke="#000000", line_width=1.0, dash=None, alpha=1.0):
        """A straight line. ``dash=(on, off)`` makes it dashed."""

        x1, y1, x2, y2 = (_number(value) for value in (x1, y1, x2, y2))
        percent = self._alpha(alpha)
        ops = self._style(percent, None, stroke, line_width, dash)
        if stroke is None:
            return
        ops.append("%s %s m" % (_num(x1), _num(self.height - y1)))
        ops.append("%s %s l" % (_num(x2), _num(self.height - y2)))
        ops.append("S")
        self._commit(ops, percent)

    def polyline(self, points, stroke=None, fill=None, line_width=1.0, close=False, alpha=1.0):
        """Straight segments through ``points``, a sequence of (x, y).

        ``close`` joins the last point to the first, which makes a polygon.
        A fill always covers the closed shape. Fewer than two points, or
        neither ``stroke`` nor ``fill``, draws nothing.
        """

        path = [(_number(x), _number(y)) for x, y in points]
        percent = self._alpha(alpha)
        ops = self._style(percent, fill, stroke, line_width, join=True)
        if len(path) < 2 or (fill is None and stroke is None):
            return
        for index, (x, y) in enumerate(path):
            ops.append("%s %s %s" % (_num(x), _num(self.height - y), "l" if index else "m"))
        if close:
            ops.append("h")
        ops.append(self._paint(fill, stroke))
        self._commit(ops, percent)

    def circle(self, cx, cy, r, fill=None, stroke=None, line_width=1.0, alpha=1.0):
        """A circle of radius ``r`` about (cx, cy), as four Bezier arcs."""

        cx, cy = _number(cx), _number(cy)
        r = _number(r, "radius")
        if r < 0:
            raise ValueError("radius must not be negative, not %r" % (r,))
        percent = self._alpha(alpha)
        ops = self._style(percent, fill, stroke, line_width)
        if r == 0 or (fill is None and stroke is None):
            return
        ops.extend(_ring(cx, self.height - cy, r))
        ops.append(self._paint(fill, stroke))
        self._commit(ops, percent)

    def wedge(self, cx, cy, r_outer, r_inner, start_deg, end_deg, fill, alpha=1.0):
        """A filled annular sector: a slice of a donut, or of a pie.

        Zero degrees is 12 o'clock and angles increase clockwise. The slice
        runs clockwise from ``start_deg`` to ``end_deg``; an end below the
        start wraps past 12 o'clock (350 to 10 is a slice of 20 degrees). A
        sweep of 360 or more is the whole ring, a sweep of zero is nothing.
        ``r_inner=0`` gives a pie slice.
        """

        cx, cy = _number(cx), _number(cy)
        outer, inner = _number(r_outer, "radius"), _number(r_inner, "radius")
        start, end = _number(start_deg, "angle"), _number(end_deg, "angle")
        if outer < 0 or inner < 0:
            raise ValueError("radii must not be negative, not %r and %r" % (r_outer, r_inner))
        if inner > outer:
            outer, inner = inner, outer
        percent = self._alpha(alpha)
        ops = self._style(percent, fill)
        sweep = end - start
        if abs(sweep) < 1e-9 or outer == 0 or fill is None:
            return
        if sweep < 0:
            sweep %= 360.0
            if sweep < 1e-9:
                return
        centre = self.height - cy
        if sweep >= 360.0 - 1e-9:
            ops.extend(_ring(cx, centre, outer))
            if inner > 0:
                ops.extend(_ring(cx, centre, inner))
            ops.append("f*")  # even-odd, so the inner circle is a hole
            self._commit(ops, percent)
            return
        end = start + sweep

        def at(radius, degrees):
            """Return the point at this radius and angle from the centre, as PDF text."""

            angle = math.radians(degrees)
            return "%s %s" % (_num(cx + radius * math.sin(angle)),
                              _num(centre + radius * math.cos(angle)))

        ops.append(at(outer, start) + " m")
        ops.extend(_arc(cx, centre, outer, start, end))
        if inner > 0:
            ops.append(at(inner, end) + " l")
            ops.extend(_arc(cx, centre, inner, end, start))
        else:
            ops.append("%s %s l" % (_num(cx), _num(centre)))
        ops.append("h")
        ops.append("f")
        self._commit(ops, percent)

    # -- text and links ----------------------------------------------------

    def text(self, x, y, string, size=10, font="regular", color="#000000", align="left",
             alpha=1.0, rotate=0):
        """Draw one line of text with its BASELINE at ``y``. Returns its width.

        ``align`` places the text about ``x``: "left" starts there, "right"
        ends there, "center" is centred on it. ``rotate`` turns the text
        anticlockwise about (x, y) by that many degrees, after alignment, so
        a right-aligned label turned by 90 degrees reads upward and ends at
        (x, y). A line break in the string is drawn as a space; use
        :func:`wrap` for several lines.
        """

        x, y = _number(x), _number(y)
        size = _number(size, "size")
        if size <= 0:
            raise ValueError("size must be positive, not %r" % (size,))
        table = _table(font)
        if align not in ("left", "right", "center"):
            raise ValueError("align must be 'left', 'right' or 'center', not %r" % (align,))
        angle = math.radians(_number(rotate, "rotate") % 360.0)
        percent = self._alpha(alpha)
        ops = self._style(percent, color)
        data = _encode(string)
        units = sum(table[code - 32] for code in data)
        width = _points(units, size)
        if not data or color is None:
            return width
        # The viewer advances by the size as it is written, two decimals, so
        # that is the size the text is placed with.
        drawn = _points(units, float(_num(size)))
        shift = {"left": 0.0, "right": -drawn, "center": -drawn / 2.0}[align]
        base = self.height - y
        ops.append("BT")
        if angle == 0:
            ops.append("/%s %s Tf" % (_RESOURCE[font], _num(size)))
            ops.append("%s %s Td" % (_num(x + shift), _num(base)))
        else:
            # The size goes into the matrix and the font is set at 1. Written
            # the usual way, a matrix of plain cosines and sines kept to two
            # decimals would turn 30 degrees into 29.9 and stretch the text.
            cos, sin = math.cos(angle) * size, math.sin(angle) * size
            ops.append("/%s 1 Tf" % _RESOURCE[font])
            ops.append("%s %s %s %s %s %s Tm" % (
                _num(cos), _num(sin), _num(-sin), _num(cos),
                _num(x + shift * math.cos(angle)), _num(base + shift * math.sin(angle))))
        ops.append("(%s) Tj" % _escape(data))
        ops.append("ET")
        self._commit(ops, percent, font)
        return width

    def link(self, x, y, w, h, url):
        """Make the rectangle with its top-left corner at (x, y) open ``url``.

        The link draws nothing; put text or a shape under it.
        """

        x, y, w, h = (_number(value) for value in (x, y, w, h))
        if not isinstance(url, str) or not url.strip():
            raise ValueError("url must be a non-empty string, not %r" % (url,))
        if w < 0:
            x, w = x + w, -w
        if h < 0:
            y, h = y + h, -h
        # A URI is 7-bit ASCII. Anything else goes in as UTF-8 percent escapes,
        # which is what a browser would send.
        target = "".join(
            character if 32 < ord(character) < 127
            else "".join("%%%02X" % byte for byte in character.encode("utf-8", "replace"))
            for character in url.strip())
        rect = "%s %s %s %s" % (_num(x), _num(self.height - y - h),
                                _num(x + w), _num(self.height - y))
        self._links.append((rect, _escape(target.encode("ascii"))))


class Document:
    """A PDF being built. Add pages, draw on them, then save.

    ``created`` is a datetime written as the creation date. Leave it as None
    for output that is the same every time.
    """

    def __init__(self, title, subject=None, author="VirusMAPPER", creator="VirusMAPPER",
                 created=None, page_size=A4, compress=True):
        """Start an empty document with its title, other details and page size."""

        self.title = title
        self.subject = subject
        self.author = author
        self.creator = creator
        self.created = created
        self.page_size = self._size(page_size)
        self.compress = compress
        self.pages = []

    @staticmethod
    def _size(page_size):
        """Return the page size as two positive numbers, or raise ValueError."""

        try:
            width, height = page_size
        except (TypeError, ValueError):
            raise ValueError("page_size must be (width, height), not %r" % (page_size,)) from None
        width, height = _number(width, "page width"), _number(height, "page height")
        if width <= 0 or height <= 0:
            raise ValueError("page_size must be positive, not %r" % (page_size,))
        return (width, height)

    def new_page(self, background=None, page_size=None):
        """Add a page and return it. ``background`` fills the whole page."""

        width, height = self.page_size if page_size is None else self._size(page_size)
        page = Page(width, height)
        if background is not None:
            page.rect(0, 0, width, height, fill=background)
        self.pages.append(page)
        return page

    def _info(self):
        """Return the Info dictionary of the file as PDF text: title, author and so on."""

        entries = [("Title", self.title), ("Subject", self.subject), ("Author", self.author),
                   ("Creator", self.creator)]
        parts = ["/%s %s" % (key, _info_string(value)) for key, value in entries
                 if value is not None]
        if self.created is not None:
            parts.append("/CreationDate (%s)" % _pdf_date(self.created))
        return "<< %s >>" % " ".join(parts)

    def to_bytes(self):
        """The finished file. Raises ValueError for a document with no page."""

        if not self.pages:
            raise ValueError("a PDF needs at least one page; call new_page() first")

        # Object numbers are fixed by the order of this list: catalogue, page
        # tree and info first, then the shared fonts and graphics states, then
        # each page with its content and its links.
        objects = [b"", b"", self._info().encode("ascii")]

        def add(body):
            """Add one object to the file and return its number."""

            objects.append(body if isinstance(body, bytes) else body.encode("ascii"))
            return len(objects)

        fonts = {}
        for name in FONTS:
            if any(name in page._fonts for page in self.pages):
                fonts[name] = add("<< /Type /Font /Subtype /Type1 /BaseFont /%s "
                                  "/Encoding /WinAnsiEncoding >>" % _BASE_FONTS[name])
        states = {}
        for percent in sorted(set().union(*(page._alphas for page in self.pages))):
            value = _num(percent / 100.0)
            states[percent] = add("<< /Type /ExtGState /ca %s /CA %s >>" % (value, value))

        kids = []
        for page in self.pages:
            number = len(objects) + 1
            kids.append(number)
            resources = []
            if page._fonts:
                resources.append("/Font << %s >>" % " ".join(
                    "/%s %d 0 R" % (_RESOURCE[name], fonts[name])
                    for name in FONTS if name in page._fonts))
            if page._alphas:
                resources.append("/ExtGState << %s >>" % " ".join(
                    "/GS%d %d 0 R" % (percent, states[percent])
                    for percent in sorted(page._alphas)))
            parts = ["/Type /Page", "/Parent 2 0 R",
                     "/MediaBox [0 0 %s %s]" % (_num(page.width), _num(page.height)),
                     "/Resources << %s >>" % " ".join(resources),
                     "/Contents %d 0 R" % (number + 1)]
            if page._alphas:
                # Says in which colour space overlapping transparent shapes are
                # blended. Without it some viewers blend in CMYK and the whole
                # page shifts colour.
                parts.append("/Group << /Type /Group /S /Transparency /CS /DeviceRGB >>")
            if page._links:
                parts.append("/Annots [%s]" % " ".join(
                    "%d 0 R" % (number + 2 + index) for index in range(len(page._links))))
            add("<< %s >>" % " ".join(parts))

            content = "\n".join(page._ops).encode("ascii")
            if self.compress:
                content = zlib.compress(content, 9)
                head = "<< /Length %d /Filter /FlateDecode >>" % len(content)
            else:
                head = "<< /Length %d >>" % len(content)
            add(head.encode("ascii") + b"\nstream\n" + content + b"\nendstream")

            for rect, target in page._links:
                add("<< /Type /Annot /Subtype /Link /Rect [%s] /Border [0 0 0] "
                    "/A << /S /URI /URI (%s) >> >>" % (rect, target))

        objects[0] = (b"<< /Type /Catalog /Pages 2 0 R "
                      b"/ViewerPreferences << /DisplayDocTitle true >> >>")
        objects[1] = ("<< /Type /Pages /Kids [%s] /Count %d >>" % (
            " ".join("%d 0 R" % number for number in kids), len(kids))).encode("ascii")

        # The second line is a comment of four bytes above 127, the usual way
        # to tell a transfer program that the file is binary.
        out = bytearray(b"%PDF-1.4\n%\xe2\xe3\xcf\xd3\n")
        offsets = []
        for index, body in enumerate(objects):
            offsets.append(len(out))
            out += b"%d 0 obj\n" % (index + 1) + body + b"\nendobj\n"
        xref = len(out)
        out += b"xref\n0 %d\n0000000000 65535 f \n" % (len(objects) + 1)
        for offset in offsets:
            out += b"%010d 00000 n \n" % offset
        out += b"trailer\n<< /Size %d /Root 1 0 R /Info 3 0 R >>\n" % (len(objects) + 1)
        out += b"startxref\n%d\n%%%%EOF" % xref
        return bytes(out)

    def save(self, path):
        """Write the file and return its path as a str."""

        data = self.to_bytes()  # before the file is opened, so a failure leaves no empty file
        path = os.fsdecode(path)
        with open(path, "wb") as handle:
            handle.write(data)
        return path


# -- reading back ------------------------------------------------------------

_ESCAPES = {ord("n"): 10, ord("r"): 13, ord("t"): 9, ord("b"): 8, ord("f"): 12}
_SHOW = re.compile(rb"\s*Tj")


def _literal(data, index):
    """Read a PDF literal string whose "(" is just before ``index``.

    Returns the bytes it stands for and the index after its closing ")".
    """

    out = bytearray()
    depth = 1
    while True:
        code = data[index]
        index += 1
        if code == 0x5C:  # backslash
            code = data[index]
            index += 1
            if 0x30 <= code <= 0x37:
                value = code - 0x30
                for _ in range(2):
                    if index < len(data) and 0x30 <= data[index] <= 0x37:
                        value = value * 8 + data[index] - 0x30
                        index += 1
                out.append(value & 0xFF)
            elif code in (0x0A, 0x0D):  # a backslash at a line end joins lines
                if code == 0x0D and data[index:index + 1] == b"\n":
                    index += 1
            else:
                out.append(_ESCAPES.get(code, code))
        elif code == 0x28:
            depth += 1
            out.append(code)
        elif code == 0x29:
            depth -= 1
            if depth == 0:
                return bytes(out), index
            out.append(code)
        else:
            out.append(code)


def _shown(content):
    """The strings a content stream shows with ``Tj``, in order."""

    found = []
    index = content.find(b"(")
    while index != -1:
        raw, index = _literal(content, index + 1)
        if _SHOW.match(content, index):
            found.append(raw.decode("cp1252", "replace"))
        index = content.find(b"(", index)
    return found


def text_of(source):
    """The strings drawn on each page of a PDF written by this module.

    ``source`` is a path or the bytes of the file. The result has one list
    for each page, with its strings in the order they were drawn, as they
    were drawn: a character outside cp1252 comes back as "?". It follows the
    cross-reference table of the file, so it also checks that the table is
    right. It is for this module's own files and raises ValueError for
    anything it cannot read; it is not a general PDF reader.
    """

    if isinstance(source, (bytes, bytearray, memoryview)):
        data = bytes(source)
    else:
        with open(source, "rb") as handle:
            data = handle.read()
    try:
        if not data.startswith(b"%PDF-"):
            raise ValueError("no PDF header")
        xref = int(data[data.rindex(b"startxref") + 9:].split()[0])
        table = re.compile(rb"xref\s+0\s+(\d+)\s").match(data, xref)
        first = table.end()
        offsets = {}
        for number in range(int(table.group(1))):
            entry = data[first + 20 * number:first + 20 * number + 20]
            if entry[17:18] == b"n":
                offsets[number] = int(entry[:10])
        ends = sorted(list(offsets.values()) + [xref])

        def body(number):
            """Return the content of one object, after checking it is where the table says."""

            start = offsets[number]
            chunk = data[start:ends[ends.index(start) + 1]]
            head = b"%d 0 obj" % number
            if not chunk.startswith(head):
                raise ValueError("object %d is not where the table says" % number)
            return chunk[len(head):]

        def reference(key, chunk):
            """Return the object number that ``key`` points to in a piece of the file."""

            return int(re.search(rb"/" + key + rb"\s+(\d+)\s+0\s+R", chunk).group(1))

        pages = body(reference(b"Pages", body(reference(b"Root", data[first:]))))
        result = []
        kids = re.search(rb"/Kids\s*\[([^\]]*)\]", pages).group(1)
        for kid in re.findall(rb"(\d+)\s+0\s+R", kids):
            stream = body(reference(b"Contents", body(int(kid))))
            start = stream.index(b"stream\n") + 7
            head = stream[:start]
            content = stream[start:start + int(re.search(rb"/Length\s+(\d+)", head).group(1))]
            if b"/FlateDecode" in head:
                content = zlib.decompress(content)
            result.append(_shown(content))
        return result
    except (ValueError, AttributeError, IndexError, KeyError, zlib.error) as error:
        raise ValueError("not a PDF written by pdfcanvas: %s" % error) from None
