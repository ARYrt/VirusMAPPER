"""The PDF writer produces files that open, and puts things where it says.

The report pages are built on `virusmapper.core.pdfcanvas`, which writes PDF
with nothing but the standard library. A PDF that is slightly wrong still
opens in most viewers and fails in one, so these tests read the file back
byte by byte: the cross-reference table, the page tree, the text, the font
widths that right alignment depends on.

The last class asks poppler (pdfinfo, pdffonts, pdftotext, pdftoppm) for a
second opinion and skips where a tool is not installed.
"""

import datetime
import inspect
import os
import pathlib
import re
import shutil
import subprocess
import sys
import tempfile
import unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)

from virusmapper.core import pdfcanvas  # noqa: E402
from virusmapper.core.pdfcanvas import Document, fit, text_of, text_width, wrap  # noqa: E402

NAN = float("nan")
INF = float("inf")
A4_HEIGHT = 841.89


def xref_table(data):
    """Parse the cross-reference table by hand: (object offsets, table offset).

    Independent of `text_of`, so the two cannot agree on the same mistake.
    """

    tail = data[data.rindex(b"startxref"):].split()
    start = int(tail[1])
    assert data[start:start + 5] == b"xref\n", data[start:start + 20]
    first, count = data[start + 5:data.index(b"\n", start + 5)].split()
    assert first == b"0"
    entries = data.index(b"\n", start + 5) + 1
    offsets = []
    for number in range(int(count)):
        entry = data[entries + 20 * number:entries + 20 * number + 20]
        assert re.match(rb"\d{10} \d{5} [nf] \n\Z", entry), entry
        offsets.append((int(entry[:10]), entry[17:18]))
    return offsets, start


def content_of(document, page=0):
    """The content stream of one page of an uncompressed document, as str."""

    assert not document.compress
    data = document.to_bytes()
    streams = re.findall(rb"/Length (\d+) >>\nstream\n(.*?)\nendstream", data, re.S)
    length, content = streams[page]
    assert int(length) == len(content)
    return content.decode("ascii")


def plain(**options):
    document = Document("Test", compress=False, **options)
    return document, document.new_page()


def sample(compress=True, created=None, title="Informe de prueba"):
    """Three pages that between them use every kind of object the writer has."""

    document = Document(title, subject="pdfcanvas", created=created, compress=compress)
    first = document.new_page(background="#151a25")
    first.text(40, 60, "Primera página", size=18, font="bold", color="#edf2fc")
    first.text(555, 60, "1,234", font="mono", color="#edf2fc", align="right")
    first.circle(200, 300, 50, fill="#e5677b", alpha=0.5)
    first.circle(240, 300, 50, fill="#5aa9e6", alpha=0.5)
    first.wedge(400, 300, 60, 30, 0, 200, "#4cc38a")
    first.link(40, 48, 120, 16, "https://example.org/")
    second = document.new_page()
    second.text(40, 60, "Second page", font="italic")
    second.rect(40, 80, 200, 50, fill="#eeeeee", stroke="#333333", radius=6, alpha=0.25)
    second.line(40, 150, 240, 150, dash=(4, 2))
    second.polyline([(40, 200), (80, 170), (120, 190)], stroke="#000000")
    second.link(40, 48, 100, 16, "https://example.org/two")
    second.link(40, 148, 100, 16, "https://example.org/three")
    third = document.new_page(page_size=pdfcanvas.A4_LANDSCAPE)
    third.text(40, 60, "Third page")
    return document


class Contract(unittest.TestCase):
    """The report pages are written against these names and defaults."""

    def signature(self, function):
        return str(inspect.signature(function))

    def test_module_names(self):
        self.assertEqual(pdfcanvas.A4, (595.28, 841.89))
        self.assertEqual(pdfcanvas.A4_LANDSCAPE, (841.89, 595.28))
        self.assertEqual(pdfcanvas.FONTS, ("regular", "bold", "italic", "mono"))

    def test_functions(self):
        self.assertEqual(self.signature(pdfcanvas.text_width),
                         "(string, size=10, font='regular')")
        self.assertEqual(self.signature(pdfcanvas.wrap),
                         "(string, max_width, size=10, font='regular')")
        self.assertEqual(self.signature(pdfcanvas.fit),
                         "(string, max_width, size=10, font='regular', ellipsis='...')")
        self.assertEqual(self.signature(pdfcanvas.text_of), "(source)")

    def test_document(self):
        self.assertEqual(self.signature(pdfcanvas.Document),
                         "(title, subject=None, author='VirusMAPPER', creator='VirusMAPPER', "
                         "created=None, page_size=(595.28, 841.89), compress=True)")
        document = pdfcanvas.Document("T")
        self.assertEqual(self.signature(document.new_page), "(background=None, page_size=None)")
        self.assertEqual(self.signature(document.to_bytes), "()")
        self.assertEqual(self.signature(document.save), "(path)")
        self.assertEqual(document.pages, [])

    def test_page(self):
        page = pdfcanvas.Document("T").new_page()
        self.assertIsInstance(page, pdfcanvas.Page)
        self.assertEqual((page.width, page.height), (595.28, 841.89))
        expected = {
            "rect": "(x, y, w, h, fill=None, stroke=None, line_width=1.0, radius=0.0, alpha=1.0)",
            "line": "(x1, y1, x2, y2, stroke='#000000', line_width=1.0, dash=None, alpha=1.0)",
            "polyline": "(points, stroke=None, fill=None, line_width=1.0, close=False, alpha=1.0)",
            "circle": "(cx, cy, r, fill=None, stroke=None, line_width=1.0, alpha=1.0)",
            "wedge": "(cx, cy, r_outer, r_inner, start_deg, end_deg, fill, alpha=1.0)",
            "text": "(x, y, string, size=10, font='regular', color='#000000', align='left', "
                    "alpha=1.0, rotate=0)",
            "link": "(x, y, w, h, url)",
        }
        for name, signature in expected.items():
            self.assertEqual(self.signature(getattr(page, name)), signature, name)


class FileStructure(unittest.TestCase):
    def test_starts_with_the_header_and_ends_with_the_end_marker(self):
        for compress in (True, False):
            data = sample(compress).to_bytes()
            self.assertIsInstance(data, bytes)
            self.assertTrue(data.startswith(b"%PDF-1.4\n"), data[:20])
            self.assertTrue(data.endswith(b"%%EOF"), data[-20:])

    def test_xref_offsets_point_at_their_objects(self):
        for compress in (True, False):
            data = sample(compress).to_bytes()
            offsets, start = xref_table(data)
            self.assertEqual(offsets[0], (0, b"f"))
            self.assertGreater(len(offsets), 10)
            for number, (offset, kind) in enumerate(offsets[1:], 1):
                self.assertEqual(kind, b"n")
                head = b"%d 0 obj\n" % number
                self.assertEqual(data[offset:offset + len(head)], head,
                                 "object %d is not at offset %d" % (number, offset))
            trailer = data[start:]
            self.assertIn(b"/Size %d " % len(offsets), trailer)
            self.assertIn(b"/Root 1 0 R", trailer)
            self.assertIn(b"/Info 3 0 R", trailer)

    def test_every_object_is_in_the_xref_table(self):
        data = sample(compress=False).to_bytes()
        offsets, _ = xref_table(data)
        written = [int(number) for number in re.findall(rb"^(\d+) 0 obj$", data, re.M)]
        self.assertEqual(written, list(range(1, len(offsets))))
        self.assertEqual(data.count(b"\nendobj\n"), len(written))

    def test_every_reference_leads_to_an_object(self):
        data = sample(compress=False).to_bytes()
        offsets, _ = xref_table(data)
        references = re.findall(rb"(\d+) 0 R\b", data)
        self.assertGreater(len(references), 15)
        for number in references:
            self.assertTrue(1 <= int(number) < len(offsets), number)

    def test_stream_lengths_are_right(self):
        for compress in (True, False):
            data = sample(compress).to_bytes()
            found = 0
            for match in re.finditer(rb"/Length (\d+)[^\n]*>>\nstream\n", data):
                end = match.end() + int(match.group(1))
                self.assertEqual(data[end:end + 11], b"\nendstream\n")
                found += 1
            self.assertEqual(found, 3)

    def test_page_count(self):
        document = sample(compress=False)
        data = document.to_bytes()
        self.assertEqual(len(document.pages), 3)
        self.assertIn(b"/Count 3 ", data)
        self.assertEqual(len(re.findall(rb"/Type /Page\b", data)), 3)
        kids = re.search(rb"/Kids \[([^\]]*)\]", data).group(1)
        self.assertEqual(len(re.findall(rb"\d+ 0 R", kids)), 3)
        self.assertEqual(len(text_of(data)), 3)

    def test_one_page(self):
        document = Document("One")
        page = document.new_page()
        self.assertIs(document.pages[0], page)
        self.assertEqual(text_of(document.to_bytes()), [[]])

    def test_a_document_without_pages_is_refused(self):
        with self.assertRaises(ValueError):
            Document("Empty").to_bytes()

    def test_identical_input_gives_identical_bytes(self):
        for compress in (True, False):
            first = sample(compress)
            self.assertEqual(first.to_bytes(), sample(compress).to_bytes())
            self.assertEqual(first.to_bytes(), first.to_bytes())

    def test_nothing_in_the_file_depends_on_the_clock(self):
        data = sample(compress=False).to_bytes()
        self.assertNotIn(b"Date", data)
        self.assertNotIn(b"/ID", data)
        info = re.search(rb"3 0 obj\n<< (.*?) >>\nendobj", data, re.S).group(1)
        self.assertEqual(re.findall(rb"/([A-Za-z]+) ", info),
                         [b"Title", b"Subject", b"Author", b"Creator"])

    def test_info_dictionary(self):
        data = Document("A title", subject="A subject", compress=False)
        data.new_page()
        data = data.to_bytes()
        info = re.search(rb"3 0 obj\n(.*?)\nendobj", data, re.S).group(1)
        self.assertIn(b"/Title (A title)", info)
        self.assertIn(b"/Subject (A subject)", info)
        self.assertIn(b"/Author (VirusMAPPER)", info)
        self.assertIn(b"/Creator (VirusMAPPER)", info)
        self.assertNotIn(b"/CreationDate", info)

    def test_info_without_subject_and_with_other_names(self):
        document = Document("T", author="Ana (lab)", creator="Tool \\ 2", compress=False)
        document.new_page()
        data = document.to_bytes()
        self.assertNotIn(b"/Subject", data)
        self.assertIn(b"/Author (Ana \\(lab\\))", data)
        self.assertIn(b"/Creator (Tool \\\\ 2)", data)
        self.assertEqual(text_of(data), [[]])

    def test_creation_date_only_when_given(self):
        naive = datetime.datetime(2026, 12, 30, 17, 5, 9)
        self.assertIn(b"/CreationDate (D:20261230170509)", sample(created=naive).to_bytes())
        utc = naive.replace(tzinfo=datetime.timezone.utc)
        self.assertIn(b"/CreationDate (D:20261230170509Z)", sample(created=utc).to_bytes())
        bogota = naive.replace(tzinfo=datetime.timezone(datetime.timedelta(hours=-5)))
        self.assertIn(b"/CreationDate (D:20261230170509-05'00')",
                      sample(created=bogota).to_bytes())
        india = naive.replace(tzinfo=datetime.timezone(datetime.timedelta(hours=5, minutes=30)))
        self.assertIn(b"/CreationDate (D:20261230170509+05'30')",
                      sample(created=india).to_bytes())
        self.assertEqual(sample(created=naive).to_bytes(), sample(created=naive).to_bytes())
        with self.assertRaises(ValueError):
            sample(created="2026-12-30").to_bytes()

    def test_a_title_with_accents_is_written_as_utf16(self):
        document = Document("Informe de Medellín", compress=False)
        document.new_page()
        data = document.to_bytes()
        expected = "Informe de Medellín".encode("utf-16-be").hex().upper().encode("ascii")
        self.assertIn(b"/Title <FEFF" + expected + b">", data)

    def test_page_sizes(self):
        document = Document("Sizes", compress=False)
        portrait = document.new_page()
        landscape = document.new_page(page_size=pdfcanvas.A4_LANDSCAPE)
        custom = document.new_page(page_size=(300, 200.5))
        self.assertEqual(pdfcanvas.A4, (595.28, 841.89))
        self.assertEqual(pdfcanvas.A4_LANDSCAPE, (841.89, 595.28))
        self.assertEqual((portrait.width, portrait.height), pdfcanvas.A4)
        self.assertEqual((landscape.width, landscape.height), pdfcanvas.A4_LANDSCAPE)
        self.assertEqual((custom.width, custom.height), (300, 200.5))
        boxes = re.findall(rb"/MediaBox \[([^\]]*)\]", document.to_bytes())
        self.assertEqual(boxes, [b"0 0 595.28 841.89", b"0 0 841.89 595.28", b"0 0 300 200.5"])

    def test_default_page_size_of_the_document(self):
        document = Document("Wide", page_size=pdfcanvas.A4_LANDSCAPE, compress=False)
        page = document.new_page()
        self.assertEqual((page.width, page.height), pdfcanvas.A4_LANDSCAPE)
        self.assertIn(b"/MediaBox [0 0 841.89 595.28]", document.to_bytes())

    def test_a_bad_page_size_is_refused(self):
        for size in ((NAN, 100), (100, INF), (0, 100), (100, -5), 100, None, (1, 2, 3)):
            with self.assertRaises(ValueError, msg=repr(size)):
                Document("Bad", page_size=size)
            with self.assertRaises(ValueError, msg=repr(size)):
                Document("Bad").new_page(page_size=size or (0, 0))

    def test_compressed_and_plain_hold_the_same_text(self):
        packed, loose = sample(True).to_bytes(), sample(False).to_bytes()
        self.assertIn(b"/Filter /FlateDecode", packed)
        self.assertNotIn(b"/FlateDecode", loose)
        self.assertIn(b"(Second page) Tj", loose)
        self.assertNotIn(b"(Second page) Tj", packed)
        self.assertEqual(text_of(packed), text_of(loose))
        self.assertEqual(text_of(loose)[1], ["Second page"])

    def test_compression_makes_a_long_page_smaller(self):
        sizes = []
        for compress in (True, False):
            document = Document("Long", compress=compress)
            page = document.new_page()
            for row in range(60):
                page.text(40, 40 + 12 * row, "row %d of the table" % row)
            sizes.append(len(document.to_bytes()))
        self.assertLess(sizes[0], sizes[1] / 2)

    def test_save_writes_the_file_and_returns_its_path(self):
        document = sample()
        with tempfile.TemporaryDirectory() as folder:
            target = os.path.join(folder, "report.pdf")
            self.assertEqual(document.save(target), target)
            with open(target, "rb") as handle:
                self.assertEqual(handle.read(), document.to_bytes())
            self.assertEqual(text_of(target), text_of(document.to_bytes()))
            other = pathlib.Path(folder) / "other.pdf"
            saved = document.save(other)
            self.assertIsInstance(saved, str)
            self.assertEqual(saved, str(other))
            self.assertEqual(text_of(other), text_of(target))

    def test_only_the_fonts_used_are_declared_and_none_is_embedded(self):
        data = sample(compress=False).to_bytes()
        fonts = re.findall(rb"/BaseFont /([A-Za-z-]+) /Encoding /WinAnsiEncoding", data)
        self.assertEqual(fonts, [b"Helvetica", b"Helvetica-Bold", b"Helvetica-Oblique", b"Courier"])
        self.assertEqual(data.count(b"/Subtype /Type1"), 4)
        self.assertNotIn(b"/FontFile", data)
        document, page = plain()
        page.text(10, 10, "only bold", font="bold")
        data = document.to_bytes()
        self.assertEqual(re.findall(rb"/BaseFont /([A-Za-z-]+)", data), [b"Helvetica-Bold"])
        self.assertIn(b"/Font << /F2 4 0 R >>", data)
        self.assertIn("/F2 10 Tf", content_of(document))


class Metrics(unittest.TestCase):
    def units(self, string, font="regular"):
        return round(text_width(string, 1000, font), 6)

    def test_fonts(self):
        self.assertEqual(pdfcanvas.FONTS, ("regular", "bold", "italic", "mono"))

    def test_helvetica_widths(self):
        known = {"A": 667, "i": 222, " ": 278, "W": 944, "M": 833, "m": 833, "l": 222,
                 ".": 278, ",": 278, "%": 889, "@": 1015, "-": 333, "(": 333, "'": 191,
                 "e": 556, "f": 278, "r": 333, "t": 278, "J": 500, "|": 260, "~": 584}
        for character, width in known.items():
            self.assertEqual(self.units(character), width, character)
        for digit in "0123456789":
            self.assertEqual(self.units(digit), 556, digit)

    def test_helvetica_bold_widths(self):
        known = {"A": 722, "i": 278, " ": 278, "a": 556, "b": 611, "r": 389, "!": 333,
                 "'": 238, "?": 611, "@": 975, "J": 556, "W": 944, "|": 280}
        for character, width in known.items():
            self.assertEqual(self.units(character, "bold"), width, character)
        for digit in "0123456789":
            self.assertEqual(self.units(digit, "bold"), 556, digit)

    def test_oblique_is_as_wide_as_regular(self):
        for code in range(32, 256):
            character = bytes([code]).decode("cp1252", "replace")
            self.assertEqual(self.units(character, "italic"), self.units(character), character)

    def test_courier_is_600_for_every_glyph(self):
        for character in "Ai 0.@Wñé€—…?":
            self.assertEqual(self.units(character, "mono"), 600, character)
        self.assertEqual(text_width("12345", 10, "mono"), 30.0)

    def test_accented_letters(self):
        for accented, base in (("á", "a"), ("é", "e"), ("ó", "o"), ("ú", "u"), ("ü", "u"),
                               ("ñ", "n"), ("Á", "A"), ("É", "E"), ("Í", "I"), ("Ó", "O"),
                               ("Ú", "U"), ("Ñ", "N"), ("ç", "c"), ("Ü", "U")):
            for font in ("regular", "bold", "italic", "mono"):
                self.assertEqual(self.units(accented, font), self.units(base, font),
                                 accented + " " + font)

    def test_accented_i_is_the_width_the_afm_gives(self):
        # Helvetica builds its accented i on the dotless i, which is 278 wide,
        # not on the 222 of "i". Viewers use 278, so a right-aligned "Medellín"
        # only ends where it should if this module uses 278 too.
        for character in "íìîï":
            self.assertEqual(self.units(character), 278, character)
            self.assertEqual(self.units(character, "bold"), 278, character)
        self.assertEqual(self.units("Medellín"), 833 + 556 * 3 + 222 * 2 + 278 + 556)
        self.assertEqual(text_width("Medellín", 10), 37.79)
        self.assertEqual(self.units("Gutiérrez"), 778 + 556 + 278 + 222 + 556 + 333 * 2 + 556 + 500)

    def test_other_cp1252_characters(self):
        for character, width in (("€", 556), ("—", 1000), ("–", 556), ("…", 1000), ("°", 400),
                                 ("±", 584), ("µ", 556), ("·", 278), ("×", 584), ("¿", 611),
                                 ("¡", 333), ("“", 333), ("•", 350), ("\u00a0", 278)):
            self.assertEqual(self.units(character), width, character)

    def test_every_cp1252_character_has_a_width(self):
        for code in list(range(32, 127)) + list(range(128, 256)):
            try:
                character = bytes([code]).decode("cp1252")
            except UnicodeDecodeError:
                continue  # the five codes cp1252 leaves empty
            for font in pdfcanvas.FONTS:
                self.assertGreater(self.units(character, font), 0, "%d %s" % (code, font))

    def test_width_is_a_sum_and_scales_with_the_size(self):
        self.assertEqual(text_width(""), 0)
        self.assertEqual(self.units("Ai 1"), 667 + 222 + 278 + 556)
        self.assertAlmostEqual(text_width("Ai 1", 10), 17.23, places=9)
        self.assertAlmostEqual(text_width("Ai 1", 20), 2 * text_width("Ai 1", 10), places=9)
        self.assertAlmostEqual(text_width("Ai 1"), text_width("Ai 1", 10), places=9)

    def test_a_character_outside_cp1252_is_measured_as_the_question_mark_drawn(self):
        for font in pdfcanvas.FONTS:
            self.assertEqual(self.units("→", font), self.units("?", font))
            self.assertEqual(self.units("a→b\U0001F600", font), self.units("a?b?", font))

    def test_a_decomposed_accent_is_one_letter(self):
        self.assertEqual(self.units("Medelli\u0301n"), self.units("Medellín"))

    def test_an_unknown_font_is_refused(self):
        for font in ("Helvetica", "", None, 3, ["regular"]):
            with self.assertRaises(ValueError, msg=repr(font)):
                text_width("a", 10, font)
        with self.assertRaises(ValueError):
            text_width("a", NAN)


class WrapAndFit(unittest.TestCase):
    # In Courier every character is 6 points wide at size 10, so the mono
    # cases can be counted on fingers.

    def test_wrap_of_nothing_is_no_lines(self):
        self.assertEqual(wrap("", 100), [])
        self.assertEqual(wrap("   ", 100), [])
        self.assertEqual(wrap("\n", 100), [])
        self.assertEqual(wrap(None, 100), [])

    def test_wrap_leaves_a_line_that_fits(self):
        self.assertEqual(wrap("Tomato mosaic virus", 500), ["Tomato mosaic virus"])
        self.assertEqual(wrap("  Tomato   mosaic\tvirus ", 500), ["Tomato mosaic virus"])

    def test_wrap_is_greedy(self):
        self.assertEqual(wrap("aaa bbb ccc", 42, 10, "mono"), ["aaa bbb", "ccc"])
        self.assertEqual(wrap("aaa bbb ccc", 41.9, 10, "mono"), ["aaa", "bbb", "ccc"])
        self.assertEqual(wrap("aaa bbb ccc", 66, 10, "mono"), ["aaa bbb ccc"])
        self.assertEqual(wrap("a b c d e f", 18, 10, "mono"), ["a b", "c d", "e f"])

    def test_wrap_respects_the_width_with_real_metrics(self):
        text = ("Los virus de plantas detectados en Medellín por el grupo de Gutiérrez se "
                "listan en la tabla, con su cobertura y su identidad.")
        for font in pdfcanvas.FONTS:
            for width in (60, 120, 200.5, 333):
                lines = wrap(text, width, 9, font)
                self.assertEqual(" ".join(lines), text)
                for line in lines:
                    self.assertLessEqual(text_width(line, 9, font), width, line)
                for line, following in zip(lines, lines[1:]):
                    word = following.split(" ")[0]
                    self.assertGreater(text_width(line + " " + word, 9, font), width,
                                       "%r had room for %r" % (line, word))

    def test_wrap_at_exactly_the_width_of_the_text(self):
        for text in ("Medellín", "Potato virus Y, aislado Gutiérrez", "0.1 + 0.2"):
            for size in (7, 9, 10, 11.5):
                for font in pdfcanvas.FONTS:
                    self.assertEqual(wrap(text, text_width(text, size, font), size, font), [text])

    def test_wrap_breaks_one_very_long_word(self):
        word = "x" * 50
        lines = wrap(word, 60, 10, "mono")
        self.assertEqual(lines, ["x" * 10] * 5)
        lines = wrap("Unapalabramuylargaquenocabeenlalinea", 40, 10)
        self.assertEqual("".join(lines), "Unapalabramuylargaquenocabeenlalinea")
        self.assertGreater(len(lines), 2)
        for line in lines:
            self.assertLessEqual(text_width(line, 10), 40)

    def test_wrap_puts_a_long_word_on_its_own_line_and_carries_on(self):
        self.assertEqual(wrap("ab " + "x" * 25 + " yz", 60, 10, "mono"),
                         ["ab", "x" * 10, "x" * 10, "xxxxx yz"])

    def test_wrap_always_moves_forward(self):
        for width in (5.9, 0, -10):
            self.assertEqual(wrap("abc de", width, 10, "mono"), ["a", "b", "c", "d", "e"])

    def test_wrap_keeps_line_breaks(self):
        self.assertEqual(wrap("a\n\nb", 100), ["a", "", "b"])
        self.assertEqual(wrap("one two\r\nthree", 500), ["one two", "three"])

    def test_wrap_does_not_break_at_a_no_break_space(self):
        self.assertEqual(wrap("12\u00a0345 reads", 40, 10, "mono"), ["12\u00a0345", "reads"])

    def test_wrap_refuses_what_it_cannot_measure(self):
        with self.assertRaises(ValueError):
            wrap("a b", NAN)
        with self.assertRaises(ValueError):
            wrap("a b", 100, INF)
        with self.assertRaises(ValueError):
            wrap("a b", 100, 10, "serif")

    def test_fit_leaves_a_string_that_fits(self):
        self.assertEqual(fit("", 100), "")
        self.assertEqual(fit("", 0), "")
        self.assertEqual(fit(None, 100), "")
        self.assertEqual(fit("Medellín", 100), "Medellín")
        self.assertEqual(fit("abcdef", 36, 10, "mono"), "abcdef")

    def test_fit_at_exactly_the_width_of_the_text(self):
        for text in ("Medellín", "Potato virus Y, aislado Gutiérrez", "0.1 + 0.2"):
            for size in (7, 9, 10, 11.5):
                for font in pdfcanvas.FONTS:
                    self.assertEqual(fit(text, text_width(text, size, font), size, font), text)

    def test_fit_cuts_and_adds_the_ellipsis(self):
        self.assertEqual(fit("abcdefghij", 36, 10, "mono"), "abc...")
        self.assertEqual(fit("abcdefghij", 59.9, 10, "mono"), "abcdef...")
        self.assertEqual(fit("abcdefghij", 60, 10, "mono"), "abcdefghij")
        self.assertEqual(fit("abcdefghij", 36, 10, "mono", ellipsis="~"), "abcde~")
        self.assertEqual(fit("abcdefghij", 36, 10, "mono", ellipsis=""), "abcdef")

    def test_fit_drops_the_space_before_the_ellipsis(self):
        self.assertEqual(fit("ab cdefghi", 36, 10, "mono"), "ab...")

    def test_fit_one_very_long_word(self):
        word = "Unapalabramuylargaquenocabeenlalinea"
        for font in pdfcanvas.FONTS:
            for width in (20, 45.5, 80, 150):
                short = fit(word, width, 10, font)
                self.assertTrue(short.endswith("..."), short)
                self.assertTrue(word.startswith(short[:-3]))
                self.assertLessEqual(text_width(short, 10, font), width)
                longer = short[:-3] + word[len(short) - 3] + "..."
                self.assertGreater(text_width(longer, 10, font), width)

    def test_fit_never_returns_more_than_fits(self):
        self.assertEqual(fit("abcdef", 18, 10, "mono"), "...")
        self.assertEqual(fit("abcdef", 12, 10, "mono"), "ab")
        self.assertEqual(fit("abcdef", 5, 10, "mono"), "")
        self.assertEqual(fit("abcdef", 0, 10, "mono"), "")
        self.assertEqual(fit("abcdef", -3, 10, "mono"), "")

    def test_fit_refuses_what_it_cannot_measure(self):
        with self.assertRaises(ValueError):
            fit("abc", NAN)
        with self.assertRaises(ValueError):
            fit("abc", 10, 10, "serif")


class Drawing(unittest.TestCase):
    def test_text_of_returns_what_was_drawn_in_order(self):
        document = Document("Text")
        first = document.new_page(background="#151a25")
        strings = ["Medellín", "Gutiérrez", "ñandú (pequeño)", "a) b( c\\d \\( \\051", "((()))",
                   "100 % · 25 °C ± 2 — “comillas” €", "¿Qué? ¡Sí!", " leading and trailing "]
        for index, string in enumerate(strings):
            first.rect(40, 40 + 20 * index, 100, 12, fill="#333333")
            first.text(40, 50 + 20 * index, string, font=pdfcanvas.FONTS[index % 4])
        second = document.new_page()
        second.text(300, 300, "turned", rotate=90, align="center", alpha=0.5)
        second.text(300, 320, "last")
        document.new_page()
        for compress in (True, False):
            document.compress = compress
            self.assertEqual(text_of(document.to_bytes()), [strings, ["turned", "last"], []])

    def test_text_of_reads_a_path_or_bytes(self):
        data = sample().to_bytes()
        expected = [["Primera página", "1,234"], ["Second page"], ["Third page"]]
        self.assertEqual(text_of(data), expected)
        self.assertEqual(text_of(bytearray(data)), expected)
        with tempfile.TemporaryDirectory() as folder:
            target = os.path.join(folder, "a.pdf")
            with open(target, "wb") as handle:
                handle.write(data)
            self.assertEqual(text_of(target), expected)

    def test_text_of_refuses_what_is_not_a_pdf(self):
        data = sample().to_bytes()
        for broken in (b"", b"not a pdf", data[:200], data.replace(b"startxref", b"startxxxx")):
            with self.assertRaises(ValueError):
                text_of(broken)

    def test_text_of_follows_the_xref_table(self):
        # It reads objects where the table says they are, so a table that is
        # one byte out is an error and not something it quietly works around.
        data = sample().to_bytes()
        offsets, _ = xref_table(data)
        for number in (1, 2, len(offsets) - 1):
            entry = b"%010d 00000 n \n" % offsets[number][0]
            self.assertEqual(data.count(entry), 1)
            shifted = data.replace(entry, b"%010d 00000 n \n" % (offsets[number][0] + 1))
            with self.assertRaises(ValueError, msg="object %d" % number):
                text_of(shifted)

    def test_text_is_written_in_cp1252_with_the_awkward_bytes_escaped(self):
        document, page = plain()
        page.text(10, 10, "Medellín (a\\b) €")
        content = content_of(document)
        self.assertIn("(Medell\\355n \\(a\\\\b\\) \\200) Tj", content)
        self.assertEqual(text_of(document.to_bytes()), [["Medellín (a\\b) €"]])

    def test_a_character_outside_cp1252_is_drawn_as_a_question_mark(self):
        document, page = plain()
        page.text(10, 10, "a → b \U0001F600 Ω")
        page.text(10, 30, "Medelli\u0301n")  # decomposed, as macOS file names are
        page.text(10, 50, "one\ntwo\tthree")
        page.text(10, 70, 1234)
        self.assertEqual(text_of(document.to_bytes()),
                         [["a ? b ? ?", "Medellín", "one two three", "1234"]])

    def test_empty_text_draws_nothing(self):
        document, page = plain()
        self.assertEqual(page.text(10, 10, ""), 0)
        self.assertEqual(page.text(10, 10, None), 0)
        self.assertEqual(content_of(document), "")
        self.assertEqual(text_of(document.to_bytes()), [[]])

    def test_text_returns_its_width(self):
        _, page = plain()
        self.assertEqual(page.text(10, 10, "Medellín"), text_width("Medellín"))
        self.assertEqual(page.text(10, 10, "Medellín", size=14, font="bold", align="right"),
                         text_width("Medellín", 14, "bold"))
        self.assertEqual(page.text(10, 10, "abc", font="mono", rotate=45), 18.0)

    def start_of(self, content):
        x, y = re.search(r"^(\S+) (\S+) Td$", content, re.M).groups()
        return float(x), float(y)

    def test_alignment_places_the_text_about_x(self):
        for string in ("1,234,567", "Medellín", "Gutiérrez (aislado)", "99.80", "i", "W"):
            for font in pdfcanvas.FONTS:
                for size in (7, 9, 10.5):
                    width = text_width(string, size, font)
                    for align, part in (("left", 0.0), ("center", 0.5), ("right", 1.0)):
                        document, page = plain()
                        page.text(400, 100, string, size=size, font=font, align=align)
                        start, _ = self.start_of(content_of(document))
                        self.assertAlmostEqual(start + part * width, 400, delta=0.0051,
                                               msg="%s %s %s" % (string, font, align))

    def test_alignment_uses_the_size_as_it_is_written(self):
        # 8.126 is written as 8.13, and that is the size the viewer advances
        # by, so the start has to be worked out with 8.13 as well.
        document, page = plain()
        string = "Potato virus Y, aislado Gutiérrez (Medellín) " * 4
        returned = page.text(550, 100, string, size=8.126, align="right")
        self.assertEqual(returned, text_width(string, 8.126))
        content = content_of(document)
        self.assertIn("/F1 8.13 Tf", content)
        start, _ = self.start_of(content)
        self.assertAlmostEqual(start + text_width(string, 8.13), 550, delta=0.0051)
        self.assertGreater(abs(start + text_width(string, 8.126) - 550), 0.2)

    def test_right_aligned_rows_end_at_the_same_x(self):
        document, page = plain()
        cells = ["1,234,567", "88,104", "911", "7"]
        for row, cell in enumerate(cells):
            page.text(300, 100 + 12 * row, cell, size=9, align="right")
        starts = re.findall(r"^(\S+) \S+ Td$", content_of(document), re.M)
        self.assertEqual(len(starts), 4)
        self.assertEqual(len(set(starts)), 4)
        for start, cell in zip(starts, cells):
            self.assertAlmostEqual(float(start) + text_width(cell, 9), 300, delta=0.0051)

    def test_y_is_measured_from_the_top_and_is_the_baseline(self):
        document, page = plain()
        page.text(40, 100, "baseline")
        self.assertEqual(self.start_of(content_of(document)), (40.0, 741.89))
        document, page = plain()
        page.rect(10, 20, 30, 40, fill="#ff0000")
        self.assertIn("\n10 781.89 30 40 re\nf\n", content_of(document))
        document, page = plain()
        page.line(0, 0, 595.28, 841.89)
        self.assertIn("\n0 841.89 m\n595.28 0 l\nS\n", content_of(document))

    def test_rotation_is_anticlockwise_about_the_anchor(self):
        document, page = plain()
        page.text(100, 200, "up", size=10, rotate=90)
        self.assertIn("\n/F1 1 Tf\n0 10 -10 0 100 641.89 Tm\n(up) Tj\n", content_of(document))
        document, page = plain()
        page.text(100, 200, "down", size=10, rotate=-90)
        self.assertIn("\n0 -10 10 0 100 641.89 Tm\n", content_of(document))
        document, page = plain()
        page.text(100, 200, "slope", size=20, rotate=30)
        self.assertIn("\n17.32 10 -10 17.32 100 641.89 Tm\n", content_of(document))
        # A full turn is no turn.
        document, page = plain()
        page.text(100, 200, "flat", rotate=360)
        self.assertIn("\n/F1 10 Tf\n100 641.89 Td\n", content_of(document))

    def test_rotated_text_is_aligned_along_its_own_baseline(self):
        document, page = plain()
        width = page.text(100, 200, "abcde", font="mono", rotate=90, align="right")
        self.assertEqual(width, 30)
        # It reads upward and ends at the anchor, so it starts 30 points below.
        self.assertIn("\n0 10 -10 0 100 611.89 Tm\n", content_of(document))
        document, page = plain()
        page.text(100, 200, "abcde", font="mono", rotate=180, align="center")
        self.assertIn("\n-10 0 0 -10 115 641.89 Tm\n", content_of(document))

    def test_text_colour(self):
        document, page = plain()
        page.text(10, 10, "red", color="#ff0000")
        self.assertIn("\n1 0 0 rg\nBT\n", content_of(document))
        document, page = plain()
        page.text(10, 10, "black")
        self.assertIn("\n0 0 0 rg\nBT\n", content_of(document))

    def test_bad_arguments_to_text_are_refused(self):
        _, page = plain()
        for options in ({"align": "middle"}, {"font": "Courier"}, {"size": 0}, {"size": -4},
                        {"color": "red"}, {"color": "#12345"}, {"color": "#gggggg"},
                        {"color": (1, 0, 0)}):
            with self.assertRaises(ValueError, msg=repr(options)):
                page.text(10, 10, "x", **options)

    def calls(self, page, bad):
        """Every drawing call, with ``bad`` in each numeric position in turn."""

        cases = [
            (page.rect, [10, 10, 50, 20], {"fill": "#000000", "stroke": "#000000"}),
            (page.line, [10, 10, 50, 20], {}),
            (page.circle, [10, 10, 5], {"fill": "#000000"}),
            (page.wedge, [10, 10, 20, 5, 0, 90, "#000000"], {}),
            (page.text, [10, 10, "text"], {}),
            (page.link, [10, 10, 50, 20, "https://example.org/"], {}),
        ]
        for function, arguments, options in cases:
            for position, value in enumerate(arguments):
                if isinstance(value, str):
                    continue
                broken = list(arguments)
                broken[position] = bad
                yield function, broken, options
        yield page.rect, [10, 10, 50, 20], {"fill": "#000000", "radius": bad}
        yield page.rect, [10, 10, 50, 20], {"fill": "#000000", "alpha": bad}
        yield page.rect, [10, 10, 50, 20], {"stroke": "#000000", "line_width": bad}
        yield page.line, [10, 10, 50, 20], {"line_width": bad}
        yield page.line, [10, 10, 50, 20], {"alpha": bad}
        yield page.line, [10, 10, 50, 20], {"dash": (bad, 2)}
        yield page.line, [10, 10, 50, 20], {"dash": (2, bad)}
        yield page.polyline, [[(0, 0), (bad, 5), (9, 9)]], {"stroke": "#000000"}
        yield page.polyline, [[(0, 0), (5, bad), (9, 9)]], {"fill": "#000000"}
        yield page.polyline, [[(0, 0), (5, 5)]], {"stroke": "#000000", "line_width": bad}
        yield page.polyline, [[(0, 0), (5, 5)]], {"stroke": "#000000", "alpha": bad}
        yield page.circle, [10, 10, 5], {"stroke": "#000000", "line_width": bad}
        yield page.circle, [10, 10, 5], {"fill": "#000000", "alpha": bad}
        yield page.wedge, [10, 10, 20, 5, 0, 90, "#000000"], {"alpha": bad}
        yield page.text, [10, 10, "text"], {"size": bad}
        yield page.text, [10, 10, "text"], {"alpha": bad}
        yield page.text, [10, 10, "text"], {"rotate": bad}

    def test_nan_and_infinity_are_refused_everywhere(self):
        document, page = plain()
        page.text(10, 10, "before")
        page.link(10, 10, 50, 10, "https://example.org/")
        before = document.to_bytes()
        tried = 0
        for bad in (NAN, INF, -INF):
            for function, arguments, options in self.calls(page, bad):
                with self.assertRaises(ValueError,
                                       msg="%s%r %r" % (function.__name__, arguments, options)):
                    function(*arguments, **options)
                tried += 1
        self.assertGreater(tried, 100)
        # A refused call leaves nothing behind: no half-drawn shape, no state.
        self.assertEqual(document.to_bytes(), before)
        self.assertEqual(content_of(document),
                         "q\n0 0 0 rg\nBT\n/F1 10 Tf\n10 831.89 Td\n(before) Tj\nET\nQ")
        self.assertEqual(before.count(b"/Subtype /Link"), 1)

    def test_what_is_not_a_number_is_refused(self):
        document, page = plain()
        for bad in (None, "wide", "12", b"12", [1], {}):
            for function, arguments, options in self.calls(page, bad):
                with self.assertRaises((ValueError, TypeError)):
                    function(*arguments, **options)
        self.assertEqual(content_of(document), "")

    def test_bad_colours_and_sizes_are_refused(self):
        document, page = plain()
        with self.assertRaises(ValueError):
            page.rect(0, 0, 10, 10, fill="blue")
        with self.assertRaises(ValueError):
            page.rect(0, 0, 10, 10, stroke="#fff")
        with self.assertRaises(ValueError):
            page.line(0, 0, 10, 10, stroke="000000")
        with self.assertRaises(ValueError):
            page.line(0, 0, 10, 10, line_width=-1)
        with self.assertRaises(ValueError):
            page.line(0, 0, 10, 10, dash=(0, 0))
        with self.assertRaises(ValueError):
            page.line(0, 0, 10, 10, dash=(3, -1))
        with self.assertRaises(ValueError):
            page.circle(0, 0, -1, fill="#000000")
        with self.assertRaises(ValueError):
            page.wedge(0, 0, -5, 0, 0, 90, "#000000")
        with self.assertRaises(ValueError):
            page.link(0, 0, 10, 10, "")
        with self.assertRaises(ValueError):
            Document("Bad").new_page(background="navy")
        self.assertEqual(content_of(document), "")

    def test_numbers_in_the_stream_have_at_most_two_decimals(self):
        document, page = plain()
        third, tiny = 1 / 3.0, 1e-9
        page.rect(third, 2 * third, 100 * third, 7 * third, fill="#123456", stroke="#abcdef",
                  line_width=third, radius=third * 10, alpha=third)
        page.line(tiny, -tiny, 1e7 + third, 123456.789, line_width=0.125, dash=(third, 2.005))
        page.polyline([(third, third), (2.71828, 3.14159), (1e-5, 1e5)], stroke="#000000")
        page.circle(100.004, 100.005, 33.3333, fill="#fedcba", alpha=0.123)
        page.wedge(300, 300, 99.999, 33.333, 12.3456, 234.5678, "#0f0f0f")
        page.text(third, third, "0.123456 1e-9", size=9.3333, rotate=33.3333, align="center")
        page.text(third, third, "text", size=9.3333, align="right")
        content = re.sub(r"\(.*\) Tj", "", content_of(document))
        self.assertNotIn("e-", content)
        self.assertNotIn("E", content.replace("ET", ""))
        numbers = re.findall(r"-?\d*\.?\d+", content)
        self.assertGreater(len(numbers), 100)
        for number in numbers:
            self.assertLessEqual(len(number.partition(".")[2]), 2, number)
        self.assertNotIn("-0 ", " " + content.replace("\n", " "))
        self.assertIn("\n0 841.89 m\n10000000.33 -122614.9 l\n", content)

    def test_alpha_makes_one_graphics_state_for_each_distinct_alpha(self):
        document, page = plain()
        page.circle(100, 100, 40, fill="#ff0000", alpha=0.5)
        page.circle(130, 100, 40, fill="#0000ff", alpha=0.5)
        page.rect(10, 10, 20, 20, stroke="#000000", alpha=0.25)
        page.text(10, 200, "faint", alpha=0.5)
        page.line(0, 0, 10, 10, alpha=1.0)
        other = document.new_page()
        other.wedge(100, 100, 50, 0, 0, 90, "#00ff00", alpha=0.25)
        data = document.to_bytes()
        states = re.findall(rb"<< /Type /ExtGState /ca (\S+) /CA (\S+) >>", data)
        self.assertEqual(states, [(b"0.25", b"0.25"), (b"0.5", b"0.5")])
        self.assertEqual(data.count(b"/Type /ExtGState"), 2)
        first, second = re.findall(rb"/ExtGState << ([^>]*) >>", data)
        self.assertEqual(re.sub(rb"\d+ 0 R", b"R", first), b"/GS25 R /GS50 R")
        self.assertEqual(re.sub(rb"\d+ 0 R", b"R", second), b"/GS25 R")
        offsets, _ = xref_table(data)
        for number in re.findall(rb"/GS\d+ (\d+) 0 R", data):
            offset = offsets[int(number)][0]
            self.assertIn(b"/Type /ExtGState", data[offset:offset + 60])
        content = content_of(document)
        self.assertEqual(content.count("/GS50 gs"), 3)
        self.assertEqual(content.count("/GS25 gs"), 1)
        self.assertEqual(content_of(document, 1).count("/GS25 gs"), 1)
        self.assertEqual(data.count(b"/S /Transparency"), 2)

    def test_an_opaque_document_has_no_graphics_state(self):
        data = Document("Opaque", compress=False)
        page = data.new_page(background="#ffffff")
        page.circle(100, 100, 40, fill="#ff0000")
        page.rect(0, 0, 10, 10, fill="#000000", alpha=1)
        data = data.to_bytes()
        self.assertNotIn(b"ExtGState", data)
        self.assertNotIn(b" gs", data)
        self.assertNotIn(b"/Transparency", data)

    def test_alpha_is_kept_between_zero_and_one(self):
        document, page = plain()
        page.rect(0, 0, 10, 10, fill="#000000", alpha=1.5)
        page.rect(0, 0, 10, 10, fill="#000000", alpha=-0.5)
        data = document.to_bytes()
        self.assertEqual(re.findall(rb"/ca (\S+) /CA (\S+)", data), [(b"0", b"0")])

    def test_every_call_restores_the_graphics_state(self):
        for index in range(2):
            content = content_of(sample(compress=False), index)
            self.assertEqual(content.count("\nq\n") + 1, content.count("\nQ\n") + 1)
            self.assertTrue(content.startswith("q\n"))
            self.assertTrue(content.endswith("\nQ"))
            self.assertEqual(len(re.findall(r"^q$", content, re.M)),
                             len(re.findall(r"^Q$", content, re.M)))
            self.assertEqual(len(re.findall(r"^BT$", content, re.M)),
                             len(re.findall(r"^ET$", content, re.M)))

    def test_background_fills_the_whole_page(self):
        document = Document("Dark", compress=False)
        document.new_page(background="#ff8000")
        document.new_page(background="#000000", page_size=(200, 100))
        self.assertEqual(content_of(document, 0), "q\n1 0.5 0 rg\n0 0 595.28 841.89 re\nf\nQ")
        self.assertEqual(content_of(document, 1), "q\n0 0 0 rg\n0 0 200 100 re\nf\nQ")

    def test_fill_and_stroke_choose_the_painting_operator(self):
        for options, operator in (({"fill": "#000000"}, "f"), ({"stroke": "#000000"}, "S"),
                                  ({"fill": "#000000", "stroke": "#ffffff"}, "B")):
            document, page = plain()
            page.rect(10, 10, 50, 20, **options)
            self.assertTrue(content_of(document).endswith(" re\n%s\nQ" % operator), options)
            document, page = plain()
            page.circle(50, 50, 20, **options)
            self.assertTrue(content_of(document).endswith(" c\nh\n%s\nQ" % operator), options)

    def test_a_shape_with_nothing_to_paint_draws_nothing(self):
        document, page = plain()
        page.rect(10, 10, 50, 20)
        page.circle(10, 10, 5)
        page.circle(10, 10, 0, fill="#000000")
        page.polyline([(0, 0), (5, 5)])
        page.polyline([(0, 0)], stroke="#000000")
        page.polyline([], fill="#000000")
        page.line(0, 0, 5, 5, stroke=None)
        page.wedge(10, 10, 20, 5, 45, 45, "#000000")
        page.wedge(10, 10, 0, 0, 0, 90, "#000000")
        self.assertEqual(content_of(document), "")

    def test_a_negative_size_extends_the_other_way(self):
        document, page = plain()
        page.rect(100, 200, -30, -40, fill="#000000")
        self.assertIn("\n70 641.89 30 40 re\n", content_of(document))

    def test_a_dash_pair_makes_a_dashed_line(self):
        document, page = plain()
        page.line(10, 10, 200, 10, stroke="#336699", line_width=0.5, dash=(4, 2))
        self.assertEqual(content_of(document),
                         "q\n0.2 0.4 0.6 RG\n0.5 w\n[4 2] 0 d\n10 831.89 m\n200 831.89 l\nS\nQ")
        document, page = plain()
        page.line(10, 10, 200, 10)
        self.assertEqual(content_of(document), "q\n0 0 0 RG\n1 w\n10 831.89 m\n200 831.89 l\nS\nQ")

    def test_polyline(self):
        document, page = plain()
        page.polyline([(10, 10), (20, 30), (40, 10)], stroke="#000000", line_width=2)
        self.assertIn("\n2 w\n1 j\n10 831.89 m\n20 811.89 l\n40 831.89 l\nS\nQ",
                      content_of(document))
        document, page = plain()
        page.polyline(iter([(10, 10), (20, 30), (40, 10)]), stroke="#000000", fill="#ff0000",
                      close=True)
        self.assertTrue(content_of(document).endswith("\n40 831.89 l\nh\nB\nQ"))
        document, page = plain()
        page.polyline([(10, 10), (20, 30), (40, 10)], fill="#ff0000")
        self.assertTrue(content_of(document).endswith("\n40 831.89 l\nf\nQ"))

    def curves(self, content):
        return [[float(value) for value in line.split()[:6]]
                for line in content.split("\n") if line.endswith(" c")]

    def beziers(self, content):
        """Each curve of a path as its four points, the first being where it starts."""

        here, found = None, []
        for line in content.split("\n"):
            values = line.split()
            if values[-1] in ("m", "l"):
                here = (float(values[0]), float(values[1]))
            elif values[-1] == "c":
                found.append([here] + [(float(values[i]), float(values[i + 1]))
                                       for i in (0, 2, 4)])
                here = found[-1][3]
        return found

    def assert_on_circle(self, bezier, centre, radius, delta, message):
        # End points on the circle are not enough: with a wrong control point
        # the curve bulges or cuts the corner in between. So walk along it.
        for t in (0, 0.25, 0.5, 0.75, 1):
            weights = ((1 - t) ** 3, 3 * t * (1 - t) ** 2, 3 * t * t * (1 - t), t ** 3)
            x = sum(weight * point[0] for weight, point in zip(weights, bezier))
            y = sum(weight * point[1] for weight, point in zip(weights, bezier))
            distance = ((x - centre[0]) ** 2 + (y - centre[1]) ** 2) ** 0.5
            self.assertAlmostEqual(distance, radius, delta=delta, msg="%s at %s" % (message, t))

    def test_a_rounded_rectangle_has_four_curved_corners(self):
        document, page = plain()
        page.rect(100, 100, 200, 80, fill="#000000", radius=10)
        content = content_of(document)
        self.assertNotIn(" re", content)
        self.assertEqual(len(self.curves(content)), 4)
        self.assertIn("\n110 661.89 m\n290 661.89 l\n", content)
        xs = [float(line.split()[0]) for line in content.split("\n") if line[-1] in "ml"]
        self.assertEqual((min(xs), max(xs)), (100, 300))
        # Each corner is a quarter circle of radius 10 about a point 10 in
        # from both sides.
        corners = [(x, A4_HEIGHT - y) for x in (110, 290) for y in (110, 170)]
        seen = set()
        for bezier in self.beziers(content):
            centre = min(corners, key=lambda corner: abs(corner[0] - bezier[0][0])
                         + abs(corner[1] - bezier[0][1]))
            seen.add(centre)
            self.assert_on_circle(bezier, centre, 10, 0.02, str(bezier))
        self.assertEqual(seen, set(corners))
        document, page = plain()
        page.rect(100, 100, 200, 80, fill="#000000", radius=0)
        self.assertIn("\n100 661.89 200 80 re\n", content_of(document))

    def test_the_radius_is_limited_to_half_the_shorter_side(self):
        document, page = plain()
        page.rect(100, 100, 200, 20, fill="#000000", radius=500)
        content = content_of(document)
        self.assertIn("\n110 721.89 m\n290 721.89 l\n", content)
        ys = [value for curve in self.curves(content) for value in curve[1::2]]
        self.assertGreaterEqual(min(ys), 721.89)
        self.assertLessEqual(max(ys), 741.89)

    def test_a_circle_is_four_bezier_arcs_on_the_circle(self):
        document, page = plain()
        page.circle(200, 300, 50, stroke="#000000")
        content = content_of(document)
        self.assertIn("\n200 591.89 m\n", content)  # starts at 12 o'clock
        curves = self.curves(content)
        self.assertEqual(len(curves), 4)
        ends = [(curve[4], curve[5]) for curve in curves]
        # Clockwise on the page: right, bottom, left, and back to the top.
        self.assertEqual(ends, [(250, 541.89), (200, 491.89), (150, 541.89), (200, 591.89)])
        # The first control point leaves the top going right, by 0.5523 r.
        self.assertEqual(curves[0][:4], [227.61, 591.89, 250, 569.5])

    def test_a_wedge_starts_at_twelve_o_clock_and_goes_clockwise(self):
        document, page = plain()
        page.wedge(200, 300, 50, 0, 0, 90, "#00ff00")
        content = content_of(document)
        centre = A4_HEIGHT - 300
        # Up from the centre, clockwise to the right of it, back to the centre.
        self.assertIn("\n200 591.89 m\n", content)
        curves = self.curves(content)
        self.assertEqual(len(curves), 1)
        self.assertEqual(curves[0][4:], [250, centre])
        self.assertTrue(content.endswith("\n200 541.89 l\nh\nf\nQ"))
        # 90 to 180 is the lower right quarter: below the centre on the page.
        document, page = plain()
        page.wedge(200, 300, 50, 0, 90, 180, "#00ff00")
        content = content_of(document)
        self.assertIn("\n250 541.89 m\n", content)
        self.assertEqual(self.curves(content)[0][4:], [200, centre - 50])

    def test_arcs_are_split_into_pieces_of_at_most_90_degrees(self):
        for sweep, pieces in ((30, 1), (90, 1), (90.5, 2), (180, 2), (200, 3), (270, 3),
                              (359, 4)):
            document, page = plain()
            page.wedge(200, 300, 50, 0, 10, 10 + sweep, "#00ff00")
            self.assertEqual(len(self.curves(content_of(document))), pieces, sweep)
            document, page = plain()
            page.wedge(200, 300, 50, 20, 10, 10 + sweep, "#00ff00")
            self.assertEqual(len(self.curves(content_of(document))), 2 * pieces, sweep)

    def test_the_points_of_a_wedge_lie_on_its_two_circles(self):
        document, page = plain()
        page.wedge(200, 300, 80, 40, 30, 250, "#00ff00")
        content = content_of(document)
        centre = A4_HEIGHT - 300
        radii = []
        for line in content.split("\n"):
            if line[-1:] in ("m", "l", "c"):
                x, y = [float(value) for value in line.split()[-3:-1]]
                radii.append(round(((x - 200) ** 2 + (y - centre) ** 2) ** 0.5, 1))
        self.assertEqual(radii, [80, 80, 80, 80, 40, 40, 40, 40])
        self.assertIn("\n240 611.17 m\n", content)  # 30 degrees: right of 12 o'clock, above

    def test_bezier_arcs_stay_on_the_circle(self):
        shapes = [lambda page: page.circle(200, 300, 50, fill="#000000"),
                  lambda page: page.wedge(200, 300, 80, 40, 30, 250, "#000000"),
                  lambda page: page.wedge(200, 300, 120, 0, 300, 20, "#000000"),
                  lambda page: page.wedge(200, 300, 60, 59, 0, 360, "#000000"),
                  lambda page: page.wedge(200, 300, 70, 20, -45, 44.5, "#000000")]
        centre = (200, A4_HEIGHT - 300)
        for number, shape in enumerate(shapes):
            document, page = plain()
            shape(page)
            beziers = self.beziers(content_of(document))
            self.assertEqual(len(beziers), (4, 6, 1, 8, 2)[number], number)
            for bezier in beziers:
                start = bezier[0]
                radius = ((start[0] - centre[0]) ** 2 + (start[1] - centre[1]) ** 2) ** 0.5
                self.assert_on_circle(bezier, centre, radius, 0.06,
                                      "shape %d: %s" % (number, bezier))

    def test_a_full_turn_is_a_ring_with_a_hole(self):
        document, page = plain()
        page.wedge(200, 300, 50, 20, 0, 360, "#00ff00")
        content = content_of(document)
        self.assertEqual(len(self.curves(content)), 8)
        self.assertEqual(content.count("\nh\n"), 2)
        self.assertTrue(content.endswith("\nf*\nQ"))
        document, page = plain()
        page.wedge(200, 300, 50, 0, 90, 90 + 720, "#00ff00")
        content = content_of(document)
        self.assertEqual(len(self.curves(content)), 4)

    def test_an_end_below_the_start_wraps_past_twelve_o_clock(self):
        wrapped, page = plain()
        page.wedge(200, 300, 50, 20, 350, 10, "#00ff00")
        same, page = plain()
        page.wedge(200, 300, 50, 20, 350, 370, "#00ff00")
        self.assertEqual(content_of(wrapped), content_of(same))
        self.assertEqual(len(self.curves(content_of(wrapped))), 2)

    def test_inner_and_outer_radius_in_either_order(self):
        one, page = plain()
        page.wedge(200, 300, 50, 20, 0, 90, "#00ff00")
        other, page = plain()
        page.wedge(200, 300, 20, 50, 0, 90, "#00ff00")
        self.assertEqual(content_of(one), content_of(other))

    def test_a_link_is_a_uri_annotation_over_the_rectangle(self):
        document, page = plain()
        page.text(40, 110, "NCBI")
        page.link(40, 100, 60, 12, "https://www.ncbi.nlm.nih.gov/nuccore/NC_002692.1")
        page.link(40, 200, 60, 12, "https://example.org/a (b)?q=Medellín&x=1 2")
        data = document.to_bytes()
        self.assertIn(b"/Annots [7 0 R 8 0 R]", data)
        links = re.findall(rb"<< /Type /Annot /Subtype /Link /Rect \[([^\]]*)\] /Border "
                           rb"\[0 0 0\] /A << /S /URI /URI \((.*)\) >> >>", data)
        self.assertEqual(links, [
            (b"40 729.89 100 741.89", b"https://www.ncbi.nlm.nih.gov/nuccore/NC_002692.1"),
            (b"40 629.89 100 641.89",
             b"https://example.org/a%20\\(b\\)?q=Medell%C3%ADn&x=1%202"),
        ])
        offsets, _ = xref_table(data)
        for number in (7, 8):
            offset = offsets[number][0]
            self.assertIn(b"/Subtype /Link", data[offset:offset + 60])
        # A link draws nothing, and a page without one has no annotations.
        self.assertEqual(text_of(data), [["NCBI"]])
        self.assertNotIn(b"/Annots", sample(compress=False).to_bytes().split(b"/Type /Page")[-1])


def poppler(name):
    """The path of a poppler tool, or None when it is absent or is another program.

    A file called ``pdftotext`` is not always poppler's. Xpdf ships tools with
    the same names, different options and a different text layout, and one of
    them is on the PATH of GitHub's Windows machines. These tests are a second
    opinion from poppler specifically, so anything else is treated as absent.
    """

    path = shutil.which(name)
    if not path:
        return None
    try:
        done = subprocess.run([path, "-v"], stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                              timeout=30)
    except (OSError, subprocess.SubprocessError):
        return None
    banner = (done.stdout + done.stderr).decode("utf-8", "replace").lower()
    return path if "poppler" in banner else None


def run(*command):
    """Run a poppler tool: (exit code, stdout, what it complained about).

    poppler repairs a damaged file as well as it can and only says so on
    stderr, so the complaints matter as much as the exit code. Lines from
    fontconfig are about the machine, not about the file, and are left out.
    """

    done = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=120)
    complaints = [line for line in done.stderr.decode("utf-8", "replace").splitlines()
                  if line.strip() and not line.startswith("Fontconfig")]
    return done.returncode, done.stdout, "\n".join(complaints)


class Poppler(unittest.TestCase):
    """A second opinion from another PDF reader, where one is installed."""

    def setUp(self):
        self.folder = tempfile.mkdtemp(prefix="pdfcanvas-test-")
        self.addCleanup(shutil.rmtree, self.folder, True)

    def saved(self, document, name="test.pdf"):
        return document.save(os.path.join(self.folder, name))

    @unittest.skipUnless(poppler("pdfinfo"), "pdfinfo from poppler is not installed")
    def test_pdfinfo_accepts_the_file(self):
        created = datetime.datetime(2026, 12, 30, 17, 0, 0, tzinfo=datetime.timezone.utc)
        for compress in (True, False):
            document = sample(compress, created, "Informe de Medellín (prueba)")
            code, out, errors = run("pdfinfo", "-enc", "UTF-8", self.saved(document))
            self.assertEqual(code, 0, errors)
            # poppler repairs a file with a bad xref table and says so here.
            self.assertEqual(errors, "")
            fields = dict(line.split(":", 1) for line in out.decode("utf-8").splitlines()
                          if ":" in line)
            fields = {key: value.strip() for key, value in fields.items()}
            self.assertEqual(fields["Pages"], "3")
            self.assertEqual(fields["Title"], "Informe de Medellín (prueba)")
            self.assertEqual(fields["Subject"], "pdfcanvas")
            self.assertEqual(fields["Author"], "VirusMAPPER")
            self.assertEqual(fields["Creator"], "VirusMAPPER")
            self.assertEqual(fields["PDF version"], "1.4")
            self.assertEqual(fields["Encrypted"], "no")
            self.assertIn("2026", fields["CreationDate"])
            self.assertTrue(fields["Page size"].startswith("595.28 x 841.89 pts"), fields)

    @unittest.skipUnless(poppler("pdfinfo"), "pdfinfo from poppler is not installed")
    def test_pdfinfo_reads_each_page_size(self):
        code, out, errors = run("pdfinfo", "-f", "1", "-l", "3", self.saved(sample()))
        self.assertEqual((code, errors), (0, ""))
        sizes = re.findall(r"Page\s+\d+ size:\s+([\d.]+) x ([\d.]+) pts", out.decode("utf-8"))
        self.assertEqual(sizes, [("595.28", "841.89"), ("595.28", "841.89"),
                                 ("841.89", "595.28")])

    @unittest.skipUnless(poppler("pdffonts"), "pdffonts from poppler is not installed")
    def test_pdffonts_sees_four_standard_fonts_not_embedded(self):
        code, out, errors = run("pdffonts", self.saved(sample()))
        self.assertEqual((code, errors), (0, ""))
        rows = [line.split() for line in out.decode("utf-8").splitlines()[2:]]
        self.assertEqual(sorted(row[0] for row in rows),
                         ["Courier", "Helvetica", "Helvetica-Bold", "Helvetica-Oblique"])
        for row in rows:
            self.assertEqual(row[1:6], ["Type", "1", "WinAnsi", "no", "no"], row)

    @unittest.skipUnless(poppler("pdftotext"), "pdftotext from poppler is not installed")
    def test_pdftotext_reads_the_accents(self):
        document = Document("Accents")
        page = document.new_page()
        lines = ["Medellín y Gutiérrez", "ñandú (pequeño) ¿sí?", "100 € — 25 °C ± 2"]
        for row, line in enumerate(lines):
            page.text(40, 60 + 20 * row, line, font=pdfcanvas.FONTS[row])
        code, out, errors = run("pdftotext", "-enc", "UTF-8", self.saved(document), "-")
        self.assertEqual((code, errors), (0, ""))
        self.assertEqual([line for line in out.decode("utf-8").splitlines() if line.strip()],
                         lines)

    @unittest.skipUnless(poppler("pdftotext"), "pdftotext from poppler is not installed")
    def test_poppler_agrees_on_where_aligned_text_ends(self):
        # poppler measures with its own copy of the font metrics, so this fails
        # if a width in this module's tables is wrong.
        document = Document("Alignment")
        page = document.new_page()
        words = ["1,234,567", "Medellín", "Gutiérrez", "WAVE@fjord.%", "illíï", "ÁÉÍÓÚÑ"]
        placed = {}
        row = 0
        for font in pdfcanvas.FONTS:
            for word in words:
                row += 1
                tag = "%s%d" % (word, row)  # one word, and different in every row
                page.text(400, 30 + 14 * row, tag, size=11, font=font, align="right")
                placed[tag] = (400 - text_width(tag, 11, font), 400)
                row += 1
                tag = "%s%d" % (word, row)
                page.text(200, 30 + 14 * row, tag, size=11, font=font, align="center")
                half = text_width(tag, 11, font) / 2
                placed[tag] = (200 - half, 200 + half)
        code, out, errors = run("pdftotext", "-enc", "UTF-8", "-bbox", self.saved(document), "-")
        self.assertEqual((code, errors), (0, ""))
        boxes = re.findall(r'<word xMin="([\d.]+)" yMin="[\d.]+" xMax="([\d.]+)" '
                           r'yMax="[\d.]+">([^<]*)</word>', out.decode("utf-8"))
        self.assertEqual(len(boxes), len(placed))
        for left, right, word in boxes:
            expected = placed[word.replace("&amp;", "&")]
            self.assertAlmostEqual(float(left), expected[0], delta=0.02, msg=word)
            self.assertAlmostEqual(float(right), expected[1], delta=0.02, msg=word)

    def pixels(self, document, dpi=36):
        """Render page 1 with pdftoppm and return (width, height, pixel(x, y))."""

        prefix = os.path.join(self.folder, "render")
        code, _, errors = run("pdftoppm", "-r", str(dpi), "-f", "1", "-l", "1", "-singlefile",
                              self.saved(document), prefix)
        if "font" in errors.lower():
            # The file is not at fault when the machine has no font to stand
            # in for Helvetica; there is just nothing to look at.
            self.skipTest("pdftoppm has no font to draw with: %s" % errors)
        self.assertEqual((code, errors), (0, ""))
        with open(prefix + ".ppm", "rb") as handle:
            data = handle.read()
        magic, width, height, depth = data.split(None, 4)[:4]
        self.assertEqual((magic, depth), (b"P6", b"255"))
        width, height = int(width), int(height)
        raster = data[len(data) - 3 * width * height:]
        scale = dpi / 72.0

        def pixel(x, y):
            """The colour at a point given in page coordinates, from the top-left."""

            at = 3 * (int(y * scale) * width + int(x * scale))
            return tuple(raster[at:at + 3])

        return width, height, pixel

    def assert_colour(self, pixel, expected, where=None):
        # Within a few levels: a build of poppler with colour management does
        # not hand back the exact value it was given.
        for got, wanted in zip(pixel, expected):
            self.assertAlmostEqual(got, wanted, delta=6, msg="%r is not %r at %r"
                                   % (pixel, expected, where))

    @unittest.skipUnless(poppler("pdftoppm"), "pdftoppm from poppler is not installed")
    def test_rendered_page_has_y_downward_and_wedges_clockwise(self):
        document = Document("Orientation")
        page = document.new_page(background="#000000", page_size=(400, 600))
        page.rect(20, 20, 100, 60, fill="#ff0000")              # near the top-left corner
        page.wedge(200, 300, 100, 0, 0, 90, "#00ff00")          # 12 to 3 o'clock
        page.wedge(200, 300, 100, 60, 180, 270, "#0000ff")      # 6 to 9 o'clock, a ring
        page.circle(330, 530, 40, fill="#ffffff")               # near the bottom-right corner
        page.line(20, 580, 120, 580, stroke="#ffff00", line_width=10)
        width, height, pixel = self.pixels(document)
        self.assertEqual((width, height), (200, 300))
        black = (0, 0, 0)
        expected = [
            ((70, 50), (255, 0, 0)),         # the rectangle is at the top
            ((70, 550), black),              # and not at the bottom
            ((70, 90), black),               # and ends where it should
            ((240, 260), (0, 255, 0)),       # the slice is upper right of the centre
            ((160, 260), black),             # not upper left
            ((240, 340), black),             # not lower right
            ((140, 360), (0, 0, 255)),       # the ring slice is lower left
            ((180, 320), black),             # with its hole
            ((330, 530), (255, 255, 255)),   # the circle is at the bottom right
            ((330, 70), black),              # and not at the top right
            ((70, 580), (255, 255, 0)),      # the line is at the bottom
        ]
        for (x, y), colour in expected:
            self.assert_colour(pixel(x, y), colour, (x, y))

    @unittest.skipUnless(poppler("pdftoppm"), "pdftoppm from poppler is not installed")
    def test_rendered_text_is_upright_and_alpha_blends(self):
        document = Document("Text and alpha")
        page = document.new_page(background="#ffffff", page_size=(400, 600))
        # A capital L is a stem on the left and a foot at the bottom. Upside
        # down or mirrored, the ink would be somewhere else.
        page.text(100, 300, "L", size=200, font="bold")
        page.rect(250, 400, 100, 100, fill="#000000", alpha=0.5)
        _, _, pixel = self.pixels(document)
        black, white = (0, 0, 0), (255, 255, 255)
        width = text_width("L", 200, "bold")
        expected = [
            ((100 + 0.25 * width, 200), black),   # the stem
            ((100 + 0.60 * width, 292), black),   # the foot
            ((100 + 0.60 * width, 200), white),   # right of the stem
            ((100 + 0.60 * width, 330), white),   # below the baseline
            ((100 - 0.25 * width, 200), white),   # left of where the text starts
        ]
        for (x, y), colour in expected:
            self.assert_colour(pixel(x, y), colour, (x, y))
        # Black at half opacity over white is mid grey.
        self.assert_colour(pixel(300, 450), (128, 128, 128), "the square")
        self.assert_colour(pixel(300, 380), white, "above the square")

if __name__ == "__main__":
    unittest.main()
