"""The project page says what the tool says, and does not get ahead of it.

The page at aryrt.github.io/VirusMAPPER is public while the project has no
release. So it must say so, offer nothing that
does not exist yet, make no claim the tool does not make, and show commands
that work.

None of these need BLAST+.
"""

import html
import os
import re
import shutil
import sys
import tempfile
import unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)
sys.path.insert(0, os.path.join(REPO, "scripts"))

import build_site  # noqa: E402

from tests import wording  # noqa: E402
from tests.wording import claims_in  # noqa: E402
from virusmapper.cli import build_parser  # noqa: E402
from virusmapper.core import constraints  # noqa: E402


def visible_text(page):
    """The words a visitor reads: no tags, no scripts, no styles, no comments."""

    page = re.sub(r"<!--.*?-->", " ", page, flags=re.S)
    page = re.sub(r"<(script|style)\b.*?</\1>", " ", page, flags=re.S)
    return " ".join(html.unescape(re.sub(r"<[^>]+>", " ", page)).split())


class BuiltSite(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.out = tempfile.mkdtemp(prefix="virusmapper-site-")
        cls.files = build_site.build(cls.out)
        with open(os.path.join(cls.out, "index.html"), encoding="utf-8") as handle:
            cls.page = handle.read()
        cls.text = visible_text(cls.page)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.out, ignore_errors=True)


class StatusTests(BuiltSite):
    """The page is public before the project is released, so it says so first."""

    def test_the_first_thing_on_the_page_is_that_there_is_no_release(self):
        body = self.page.split("<body>", 1)[1]
        first = visible_text(body)[:260]
        self.assertIn("Development version, no release yet", first)
        self.assertIn("no download yet", first)

    def test_it_claims_no_endorsement(self):
        """The code is on the main branch; that must not read as an approval."""

        self.assertIn("No laboratory has reviewed or endorsed it", self.text)
        self.assertIn("No installer has been published and no version has been tagged",
                      self.text)
        self.assertNotIn("Nothing reaches the release branch without their approval",
                         self.text)

    def test_it_offers_no_download_and_links_no_release(self):
        for link in re.findall(r'href="([^"]+)"', self.page):
            self.assertNotIn("/releases", link, "a release does not exist yet")
            self.assertNotRegex(link, r"\.(zip|tar\.gz|tgz|exe|dmg|msi|pkg)$")
        self.assertNotRegex(self.text, r"(?i)\bdownload (now|here|for (windows|linux|macos))\b")

    def test_it_says_there_is_no_online_version_and_what_the_licence_is(self):
        self.assertIn("This page runs nothing and accepts no data", self.text)
        self.assertIn("The program runs on your own computer and uploads nothing", self.text)
        self.assertIn("MIT. The licence file and a notice", self.text)
        self.assertNotIn("Not yet granted", self.text)
        self.assertNotIn("redistribut", self.text)

    def test_it_does_not_mention_the_hosted_proposal_as_if_it_existed(self):
        self.assertNotIn("actuallysmart", self.page)

    def test_search_engines_are_asked_not_to_index_it_before_a_release(self):
        self.assertIn('<meta name="robots" content="noindex">', self.page)


class GuardrailTests(BuiltSite):
    def test_the_constraint_statements_are_the_tools_own_words(self):
        for statement in (constraints.SCOPE, constraints.DETECTION_MEANING,
                          constraints.CONFIRMATION, constraints.NO_PERFORMANCE_CLAIM,
                          constraints.CONFIDENCE_IS):
            self.assertIn(" ".join(statement.split()), self.text)

    def test_every_placeholder_was_filled(self):
        self.assertNotIn("{{", self.page)
        self.assertNotIn("}}", self.page)

    def test_an_unknown_placeholder_stops_the_build(self):
        with self.assertRaises(SystemExit):
            build_site.fill_placeholders("<p>{{accuracy}}</p>")

    def test_the_page_states_no_performance_figure(self):
        self.assertEqual(claims_in(self.text), [])

    def test_the_wording_is_about_reads_and_not_about_plants(self):
        lowered = self.text.lower()
        for phrase in ("detects infection", "diagnoses", "infected plants", "virus-free",
                       "validated", "clinically", "accurate detection"):
            self.assertNotIn(phrase, lowered)
        self.assertIn("not a diagnostic", lowered)
        self.assertIn("EPPO PM 7/151", self.text)

    def blocks(self):
        """Return the built page as text, one block for each heading, paragraph or picture."""

        text = wording.html_text(self.page)
        self.assertGreater(len(text.split("\n\n")), 60)
        return text

    def test_no_block_of_the_page_makes_a_claim_of_performance(self):
        """A heading or a list item is read alone, so a denial elsewhere does not cover it."""

        self.assertEqual(wording.unexpected("claim", "site/index.html", self.blocks()), [])

    def test_no_block_of_the_page_says_that_a_plant_is_infected_healthy_or_diagnosed(self):
        """Check each block of the built page for wording about an infected or healthy plant."""

        self.assertEqual(wording.unexpected("neutral", "site/index.html", self.blocks()), [])

    def test_no_block_of_the_page_calls_the_score_a_probability(self):
        """Check each block of the built page for wording that calls the score a probability."""

        self.assertEqual(wording.unexpected("probability", "site/index.html", self.blocks()), [])
        self.assertIn("NOT a probability of infection", self.text)

    def test_the_page_carries_no_note_about_how_the_project_is_run(self):
        """Check the built page for notes about how the project is run."""

        self.assertEqual(wording.unexpected("process", "site/index.html", self.blocks()), [])
        lowered = self.text.lower()
        for pattern in wording.NOT_HERE:
            self.assertNotRegex(lowered, pattern)

    def test_the_2020_database_is_a_thesis_test_database(self):
        self.assertIn("37,019", self.text)
        self.assertIn("thesis test database", self.text)
        self.assertIn("not a validation", self.text)

    def test_no_email_address_is_published(self):
        self.assertNotRegex(self.page, r"[\w.+-]+@[\w-]+\.[\w.]+")

    def test_the_page_calls_no_other_site(self):
        """Links may leave the page. Nothing is loaded from anywhere else."""

        loaded = re.findall(
            r'<(?:script|img|link|iframe|video|source)\b[^>]*?(?:src|href)="([^"]+)"', self.page)
        for source in loaded:
            self.assertFalse(source.startswith(("http:", "https:", "//")), source)


class ContentTests(BuiltSite):
    def test_it_links_all_three_walkthroughs_on_the_development_branch(self):
        for system in ("windows", "linux", "macos"):
            self.assertIn(
                "https://github.com/ARYrt/VirusMAPPER/blob/dev/docs/walkthrough-%s.md" % system,
                self.page,
            )

    def test_every_document_it_links_exists_in_the_repository(self):
        prefix = "https://github.com/ARYrt/VirusMAPPER/blob/dev/"
        linked = [link[len(prefix):] for link in re.findall(r'href="([^"]+)"', self.page)
                  if link.startswith(prefix)]
        self.assertGreater(len(linked), 6)
        for path in linked:
            self.assertTrue(os.path.isfile(os.path.join(REPO, path)), path)

    def test_every_command_it_shows_parses_against_the_real_command_line(self):
        parser = build_parser()
        blocks = re.findall(r"<pre><code>(.*?)</code></pre>", self.page, flags=re.S)
        self.assertGreaterEqual(len(blocks), 4)
        commands = []
        for block in blocks:
            joined = re.sub(r"[\\`]\n\s*", " ", html.unescape(block))
            for line in joined.splitlines():
                match = re.match(r"^virusmapper\s+(.*)$", line.strip())
                if match:
                    commands.append(match.group(1))
        self.assertGreaterEqual(len(commands), 8)
        import shlex

        for command in commands:
            try:
                parser.parse_args(shlex.split(command, posix=False))
            except SystemExit as error:
                self.fail("the page shows `virusmapper %s`, which does not parse (%s)"
                          % (command, error))

    def test_each_system_has_its_own_install_steps(self):
        for system in ("windows", "linux", "macos"):
            self.assertIn('data-os="%s"' % system, self.page)
        self.assertIn("py -m venv .venv", self.text)
        self.assertIn("sudo apt install ncbi-blast+", self.text)
        self.assertIn("brew install blast", self.text)
        self.assertIn("git checkout dev", self.text)

    def test_every_file_the_page_refers_to_was_built(self):
        for source in re.findall(r'(?:src|href)="((?:images|media)/[^"]+|style\.css)"', self.page):
            self.assertTrue(os.path.isfile(os.path.join(self.out, source)), source)
        self.assertIn(".nojekyll", self.files)

    def test_the_credits_are_kept(self):
        for credit in ("Ary Rivillas", "Biotecnología Microbiana", "COL0001119",
                       "Universidad Nacional de Colombia", "MinCiencias",
                       "4600007658-779", "1101-805-62787", "10.1016/j.pmpp.2021.101604"):
            self.assertIn(credit, self.text)

    def test_every_picture_has_alternative_text(self):
        for tag in re.findall(r"<img\b[^>]*>", self.page):
            self.assertRegex(tag, r'alt="[^"]{20,}"', tag)


def luminance(colour):
    """WCAG relative luminance of ``#rrggbb``."""

    channels = []
    for index in (1, 3, 5):
        value = int(colour[index:index + 2], 16) / 255.0
        channels.append(value / 12.92 if value <= 0.03928 else ((value + 0.055) / 1.055) ** 2.4)
    return 0.2126 * channels[0] + 0.7152 * channels[1] + 0.0722 * channels[2]


def contrast(foreground, background):
    lighter, darker = sorted((luminance(foreground), luminance(background)), reverse=True)
    return (lighter + 0.05) / (darker + 0.05)


class ThemeTests(BuiltSite):
    """One theme, and it is dark. Decided by the thesis author, 30 December 2026.

    There is no light variant to fall back to, so the one palette has to be
    readable by itself: every pairing of text and background the page uses is
    measured here.
    """

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        with open(os.path.join(cls.out, "style.css"), encoding="utf-8") as handle:
            cls.css = handle.read()
        cls.colours = dict(re.findall(r"--([\w-]+):\s*(#[0-9a-fA-F]{6});", cls.css))

    def test_there_is_one_theme_and_it_does_not_follow_the_system(self):
        self.assertNotIn("prefers-color-scheme", self.css)
        self.assertNotIn("prefers-color-scheme", self.page)
        self.assertEqual(len(re.findall(r"(?m)^:root\s*\{", self.css)), 1)

    def test_the_browser_is_told_the_page_is_dark(self):
        self.assertIn("color-scheme: dark;", self.css)
        self.assertIn('<meta name="color-scheme" content="dark">', self.page)

    def test_every_surface_is_dark(self):
        for name in ("bg", "surface", "raised", "code-bg", "accent-soft", "warn-bg"):
            self.assertLess(luminance(self.colours[name]), 0.06, name)

    def test_no_white_or_near_white_background_is_declared(self):
        for declaration in re.findall(r"background(?:-color)?:\s*([^;]+);", self.css):
            for colour in re.findall(r"#[0-9a-fA-F]{6}\b", declaration):
                self.assertLess(luminance(colour), 0.25, declaration)
            self.assertNotRegex(declaration, r"(?i)\b(white|#fff)\b", declaration)

    def test_text_is_readable_on_every_surface_it_sits_on(self):
        pairs = [
            ("text", "bg", 7.0), ("text", "surface", 7.0), ("text", "accent-soft", 7.0),
            ("text", "raised", 7.0),
            ("muted", "bg", 4.5), ("muted", "surface", 4.5),
            ("link", "bg", 4.5), ("link", "surface", 4.5), ("link", "accent-soft", 4.5),
            ("code-text", "code-bg", 7.0),
            ("warn-text", "warn-bg", 4.5),
            ("on-accent", "accent-deep", 4.5), ("on-accent", "accent-deeper", 4.5),
        ]
        for foreground, background, floor in pairs:
            ratio = contrast(self.colours[foreground], self.colours[background])
            self.assertGreaterEqual(
                ratio, floor,
                "%s on %s is %.2f:1, below %.1f:1" % (foreground, background, ratio, floor))

    def test_the_page_and_the_window_share_one_palette(self):
        """The program's window keeps its colours in one file. Where the page
        uses the same colour for the same job, the two must not drift apart."""

        palette = os.path.join(REPO, "virusmapper", "gui", "web", "palette.css")
        if not os.path.isfile(palette):
            self.skipTest("the window's palette file is not on this branch yet")
        with open(palette, encoding="utf-8") as handle:
            window = dict(re.findall(r"--([\w-]+):\s*(#[0-9a-fA-F]{6});", handle.read()))
        shared = {"bg": "window", "surface": "card", "raised": "field", "text": "ink",
                  "muted": "ink-2", "border": "line", "border-soft": "line-soft",
                  "accent": "accent", "accent-deep": "accent-deep", "link": "accent-text",
                  "accent-soft": "accent-soft", "warn-text": "weak", "warn-bg": "weak-soft",
                  "warn-border": "weak-line", "unal": "unal"}
        for page_name, window_name in shared.items():
            self.assertEqual(self.colours[page_name].lower(), window[window_name].lower(),
                             "--%s on the page and --%s in the window differ"
                             % (page_name, window_name))

    def test_the_pictures_are_dark_too(self):
        import make_readme_images as captures

        self.assertLess(luminance(captures.BACKGROUND), 0.06)
        self.assertLess(luminance(captures.TITLE_BACKGROUND), 0.06)
        self.assertGreaterEqual(contrast(captures.TEXT, captures.BACKGROUND), 7.0)
        for name in ("DIM", "PROMPT", "WARN", "HEAD"):
            colour = getattr(captures, name)
            self.assertGreaterEqual(contrast(colour, captures.BACKGROUND), 4.5, name)
        for name in os.listdir(os.path.join(self.out, "images")):
            with open(os.path.join(self.out, "images", name), encoding="utf-8") as handle:
                svg = handle.read()
            # Every drawn picture sits on the terminal's dark background.
            self.assertIn('fill="%s"' % captures.BACKGROUND, svg, name)
            self.assertNotRegex(svg, r'(?i)fill="(#fff(fff)?|white)"', name)


class SlotTests(unittest.TestCase):
    """The pictures of the window are put in docs/images/window and appear."""

    def build_with(self, *media):
        work = tempfile.mkdtemp(prefix="virusmapper-site-")
        self.addCleanup(shutil.rmtree, work, ignore_errors=True)
        site = os.path.join(work, "site")
        # Without the real pictures, so that each test chooses which exist.
        shutil.copytree(build_site.SITE, site)
        pictures = os.path.join(work, "window")
        os.makedirs(pictures)
        for name in media:
            with open(os.path.join(pictures, name), "wb") as handle:
                handle.write(b"GIF89a")
        out = os.path.join(work, "out")
        build_site.build(out, site=site, media=pictures)
        with open(os.path.join(out, "index.html"), encoding="utf-8") as handle:
            return out, handle.read()

    def test_without_media_the_fallbacks_are_shown(self):
        _out, page = self.build_with()
        self.assertIn('src="images/terminal-run-positive.svg"', page)
        self.assertIn("The window is being redesigned", page)
        self.assertNotIn("media/teaser.gif\"", page)

    def test_a_teaser_replaces_the_terminal_capture_in_the_hero(self):
        out, page = self.build_with("teaser.gif")
        self.assertIn('<img src="media/teaser.gif" alt="VirusMAPPER on the command line', page)
        self.assertTrue(os.path.isfile(os.path.join(out, "media", "teaser.gif")))
        hero = page.split('class="hero-figure"', 1)[1].split("</figure>", 1)[0]
        self.assertNotIn("terminal-run-positive.svg", hero)

    def test_interface_pictures_replace_the_note_one_system_at_a_time(self):
        _out, page = self.build_with("interface-macos.png")
        self.assertNotIn("The window is being redesigned", page)
        self.assertIn('src="media/interface-macos.png"', page)
        self.assertNotIn("interface-windows.png\"", page)

    def test_no_slot_marker_reaches_a_visitor_unfilled(self):
        _out, page = self.build_with("teaser.gif", "interface-linux.png")
        self.assertNotIn("<!-- slot:", page)
        self.assertNotIn("<!-- gallery:", page)


if __name__ == "__main__":
    unittest.main()
