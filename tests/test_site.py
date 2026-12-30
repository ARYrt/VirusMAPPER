"""The project page says what the tool says, and does not get ahead of it.

The page at aryrt.github.io/VirusMAPPER is public while the project is still in
review. So it must say that it is in review, offer nothing that does not exist
yet, make no claim the tool does not make, and show commands that work.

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

from tests.test_constraints import claims_in  # noqa: E402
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

    def test_the_first_thing_on_the_page_is_that_it_is_in_review(self):
        body = self.page.split("<body>", 1)[1]
        first = visible_text(body)[:260]
        self.assertIn("In review, not released", first)
        self.assertIn("no download yet", first)

    def test_it_names_the_reviewers_and_the_gate(self):
        self.assertIn("Pablo Gutiérrez and Mauricio Marín", self.text)
        self.assertIn("Nothing reaches the release branch without their approval", self.text)

    def test_it_offers_no_download_and_links_no_release(self):
        for link in re.findall(r'href="([^"]+)"', self.page):
            self.assertNotIn("/releases", link, "a release does not exist yet")
            self.assertNotRegex(link, r"\.(zip|tar\.gz|tgz|exe|dmg|msi|pkg)$")
        self.assertNotRegex(self.text, r"(?i)\bdownload (now|here|for (windows|linux|macos))\b")

    def test_it_says_there_is_no_online_version_and_no_licence(self):
        self.assertIn("This page runs nothing and accepts no data", self.text)
        self.assertIn("Nothing here is licensed for redistribution", self.text)

    def test_it_does_not_mention_the_hosted_proposal_as_if_it_existed(self):
        self.assertNotIn("actuallysmart", self.page)

    def test_search_engines_are_asked_not_to_index_it_while_in_review(self):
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


class SlotTests(unittest.TestCase):
    """The interface's pictures are dropped into site/media and appear."""

    def build_with(self, *media):
        work = tempfile.mkdtemp(prefix="virusmapper-site-")
        self.addCleanup(shutil.rmtree, work, ignore_errors=True)
        site = os.path.join(work, "site")
        shutil.copytree(build_site.SITE, site)
        for name in media:
            with open(os.path.join(site, "media", name), "wb") as handle:
                handle.write(b"GIF89a")
        out = os.path.join(work, "out")
        build_site.build(out, site=site)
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
