"""The code is open source under the MIT licence, and every copy says so.

Decided by the author on 30 December 2026, without waiting for the answer on
the copyright line. The file names two holders. The first line is the thesis
source's own declaration, word for word, and whether it should read
differently is still asked of the group's two supervisors. So these tests
hold three things together: what the licence file says, what travels with a
copy, and that no page claims the question is closed.

None of these need BLAST+.
"""

import os
import re
import sys
import unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)

import virusmapper  # noqa: E402

LICENSE = os.path.join(REPO, "LICENSE")
NOTICE = os.path.join(REPO, "NOTICE")
CITATION = os.path.join(REPO, "CITATION.cff")
README = os.path.join(REPO, "README.md")

GROUP_LINE = ("Copyright (c) 2020 Biotecnologia Microbiana Research Group, "
              "Universidad Nacional de Colombia - Sede Medellín")
AUTHOR_LINE = "Copyright (c) 2026 Ary Rivillas"
ARTICLE_DOI = "10.1016/j.pmpp.2021.101604"
PIPELINE = "https://github.com/ARYrt/Plant-Virus-Detection-Pipeline"
ARTICLE_AUTHORS = ("Gutiérrez", "Rivillas", "Tejada", "Giraldo", "Restrepo", "Ospina",
                   "Cadavid", "Gallo", "Marín")

#: Pages a reader meets. The change log and the decision records are history
#: and keep the words they had on the day.
READER_PAGES = ("README.md", "docs/project/PROPOSAL.md", "PVDP_REVIEW_QUESTIONS.md",
                "docs/project/CONTRIBUTING.md",
                "docs/project/ROADMAP.md", "NOTICE", "docs/walkthrough-windows.md",
                "docs/walkthrough-linux.md", "docs/walkthrough-macos.md", "site/index.html",
                "site/README.md")


def read(path):
    with open(path, encoding="utf-8") as handle:
        return handle.read()


def flat(path):
    return " ".join(read(path).split())


class Case(unittest.TestCase):
    """`assertIn` against a whole document prints the whole document when it fails.

    These say which page lacks or holds what, and stop there.
    """

    def has(self, text, needle, where):
        if needle not in text:
            self.fail("%s does not say %r" % (where, needle))

    def lacks(self, text, needle, where):
        if needle in text:
            self.fail("%s says %r" % (where, needle))


class LicenceFileTests(Case):
    def test_it_is_the_mit_text_with_both_copyright_lines(self):
        text = read(LICENSE)
        lines = text.split("\n")
        self.assertEqual(lines[0], "MIT License")
        self.assertEqual([line for line in lines if line.startswith("Copyright")],
                         [GROUP_LINE, AUTHOR_LINE])
        words = " ".join(text.split())
        for needle in (
            "Permission is hereby granted, free of charge, to any person obtaining a copy",
            "The above copyright notice and this permission notice shall be included in all "
            "copies or substantial portions of the Software.",
            'THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND',
        ):
            self.has(words, needle, "LICENSE")

    def test_there_is_one_licence_file_and_it_is_at_the_top(self):
        for name in ("LICENSE.txt", "LICENSE.md", "LICENCE", "COPYING"):
            self.assertFalse(os.path.exists(os.path.join(REPO, name)), name)

    def test_the_first_copyright_line_is_what_the_source_has_always_declared(self):
        # ``__copyright__`` is carried over from the thesis version unchanged.
        year, holder = re.match(r"Copyright (\d{4}), (.+)$", virusmapper.__copyright__).groups()
        self.assertEqual("Copyright (c) %s %s" % (year, holder), GROUP_LINE)
        self.assertEqual(virusmapper.__license__, "MIT")
        self.assertEqual(virusmapper.__author__, "Ary Rivillas")


class EveryCopyTests(Case):
    """The MIT text asks that it travel with every copy. These are the copies."""

    def test_the_package_says_mit_in_words_a_window_can_show(self):
        self.assertEqual(virusmapper.LICENCE_STATUS, "Licence: MIT.")
        self.assertIn("LICENSE", virusmapper.LICENCE_NOTICE)
        shown = (virusmapper.LICENCE_STATUS + " " + virusmapper.LICENCE_NOTICE).lower()
        for stale in ("not yet", "intended", "redistribute"):
            self.lacks(shown, stale, "the licence line of the package")

    def test_a_wheel_and_a_bundle_carry_the_licence_and_the_notice(self):
        project = read(os.path.join(REPO, "pyproject.toml"))
        self.has(project, '\nlicense = "MIT"\n', "pyproject.toml")
        self.has(project, '\nlicense-files = ["LICENSE", "NOTICE"]\n', "pyproject.toml")
        # Older setuptools reject both keys.
        self.has(project, 'requires = ["setuptools>=77"]', "pyproject.toml")
        spec = read(os.path.join(REPO, "packaging", "virusmapper.spec"))
        self.has(spec, '"LICENSE", "NOTICE"', "the bundle's build file")


class NoticeTests(Case):
    def setUp(self):
        self.text = flat(NOTICE)

    def test_it_repeats_the_copyright_lines_of_the_licence(self):
        self.has(self.text, GROUP_LINE, "NOTICE")
        self.has(self.text, AUTHOR_LINE, "NOTICE")

    def test_it_says_where_each_part_comes_from(self):
        for needle in ("thesis-v1.0", "ARYrt/Reads-Simulator", "ARYrt/Genbank-Info-Extractor",
                       ARTICLE_DOI, PIPELINE,
                       "No source file of the pipeline and no database of the pipeline is included",
                       "only to settle numeric constants",
                       "Copyright (c) 2020 Universidad Nacional de Colombia sede Medellín",
                       "Universidad CES", "public domain", "NCBI RefSeq",
                       "SIL Open Font License 1.1"):
            self.has(self.text, needle, "NOTICE")

    def test_the_pipeline_is_referenced_and_not_said_to_be_used(self):
        self.has(self.text, "The pipeline is referenced here. It is not redistributed here.",
                 "NOTICE")
        self.lacks(self.text, "used under", "NOTICE")

    def test_it_says_what_the_licence_does_not_cover(self):
        self.has(self.text, "It does not replace or change the rights in the published article",
                 "NOTICE")

    def test_every_typeface_the_window_ships_has_its_licence_beside_it(self):
        fonts = os.path.join(REPO, "virusmapper", "gui", "web", "fonts")
        shipped = [name for name in os.listdir(fonts) if name.endswith((".woff", ".woff2"))]
        self.assertTrue(shipped)
        self.has(read(os.path.join(fonts, "OFL.txt")), "SIL Open Font License",
                 "the licence beside the fonts")


class CitationTests(Case):
    """GitHub's "Cite this repository" reads this file and shows nothing if it is wrong.

    The whole file was checked once against the format's published schema.
    These keep the parts that can drift: the version, the licence and the two
    references.
    """

    def setUp(self):
        self.text = read(CITATION)
        self.head, self.references = self.text.split("\nreferences:\n", 1)

    def test_it_is_citation_file_format_1_2_0(self):
        for pattern in (r"(?m)^cff-version: 1\.2\.0$", r"(?m)^type: software$", r"(?m)^message: ",
                        r'(?m)^title: "VirusMAPPER 2\.0"$', r"(?m)^authors:$",
                        r"(?m)^license: MIT$",
                        r'(?m)^repository-code: "https://github\.com/ARYrt/VirusMAPPER"$'):
            self.assertRegex(self.head, pattern)

    def test_it_is_plain_yaml_with_nothing_left_to_fill_in(self):
        self.lacks(self.text, "\t", "CITATION.cff")
        self.assertNotRegex(self.text, r"<[^>\n]+>", "a placeholder was left in")
        for number, line in enumerate(self.text.split("\n"), start=1):
            if line.strip() and not line.lstrip().startswith("#"):
                self.assertEqual((len(line) - len(line.lstrip(" "))) % 2, 0, "line %d" % number)

    def test_its_version_is_the_version_of_the_package(self):
        self.assertRegex(self.head, r'(?m)^version: "%s"$' % re.escape(virusmapper.__version__))

    def test_the_author_is_the_author_of_the_package(self):
        family, given = virusmapper.__author__.split()[-1], virusmapper.__author__.split()[0]
        self.has(self.head, 'family-names: "%s"' % family, "CITATION.cff")
        self.has(self.head, 'given-names: "%s"' % given, "CITATION.cff")

    def test_it_references_the_article_and_the_pipelines_repository(self):
        first, second = self.references.split("\n  - type: ", 1)
        self.has(first, "- type: article", "the first reference")
        for needle in ('doi: "%s"' % ARTICLE_DOI, "volume: 113", "start: 101604", "year: 2021",
                       'journal: "Physiological and Molecular Plant Pathology"'):
            self.has(first, needle, "the first reference")
        self.assertTrue(second.startswith("software\n"))
        self.has(second, 'repository-code: "%s"' % PIPELINE, "the second reference")
        for where, entry in (("the first reference", first), ("the second reference", second)):
            for family in ARTICLE_AUTHORS:
                self.has(entry, 'family-names: "%s"' % family, where)

    def test_the_readme_cites_the_same_article(self):
        readme = flat(README)
        self.has(readme, ARTICLE_DOI, "the README")
        self.has(readme, "**113**:101604", "the README")
        for family in ARTICLE_AUTHORS:
            self.has(readme, family, "the README")


class ReadmeTests(Case):
    def setUp(self):
        text = read(README)
        self.assertRegex(text, r"(?m)^## Acknowledgements and references$")
        self.section = " ".join(text.split("\n## Acknowledgements and references\n", 1)[1].split())

    def test_it_is_the_last_section_and_holds_both_lists(self):
        self.assertNotRegex(self.section, r"(^| )## ")
        self.has(self.section, "### References", "the README's last section")
        self.has(self.section, "### Acknowledgements", "the README's last section")

    def test_it_says_this_is_the_degree_work_and_its_current_update(self):
        for needle in ("degree work", "version 1.0, of 2020", "thesis-v1.0",
                       "its current update", "a rework by the same author"):
            self.has(self.section, needle, "the README's last section")

    def test_it_cites_the_article_and_links_the_pipeline_as_referenced(self):
        for needle in (ARTICLE_DOI, "](%s)" % PIPELINE, "It is referenced here.",
                       "**No PVDP source code is used in this repository**",
                       "no PVDP database is included"):
            self.has(self.section, needle, "the README's last section")
        self.lacks(self.section, "under its MIT licence", "the README's last section")

    def test_it_says_what_the_licence_covers_and_what_it_does_not(self):
        for needle in ("[`LICENSE`](LICENSE)", "applies to the source code in this repository",
                       "It does not replace or change the rights in the published article",
                       "[`NOTICE`](NOTICE)", "[`CITATION.cff`](CITATION.cff)"):
            self.has(self.section, needle, "the README's last section")


class NoStaleWordingTests(Case):
    def test_no_page_a_reader_meets_still_says_the_licence_is_not_granted(self):
        stale = ("not yet granted", "no licence has been granted", "no licence is formally",
                 "do not redistribute", "redistributing it is not", "until the file lands",
                 "intended: mit", "intended to be open source")
        for name in READER_PAGES:
            text = flat(os.path.join(REPO, *name.split("/"))).lower()
            for needle in stale:
                self.lacks(text, needle, name)

    def test_the_caution_picture_is_gone(self):
        for folder in ("images", os.path.join("docs", "images")):
            for name in ("licence-caution.svg", "licence-caution-narrow.svg"):
                self.assertFalse(os.path.exists(os.path.join(REPO, folder, name)), name)
        self.lacks(read(README), "licence-caution", "the README")

    def test_the_question_about_the_copyright_line_is_still_put_to_the_supervisors(self):
        """The file was added before they answered, and the pages must not hide that."""

        asked = (("docs/project/PROPOSAL.md", "or with both"),
                 ("PVDP_REVIEW_QUESTIONS.md", "or both"))
        for name, both in asked:
            text = flat(os.path.join(REPO, name))
            for needle in ("copyright line", '__author__ = "Ary Rivillas"', both,
                           "Biotecnologia Microbiana Research Group", "Universidad CES",
                           AUTHOR_LINE, "the file will be corrected", "30 December 2026"):
                self.has(text, needle, name)
        for name in READER_PAGES:
            text = flat(os.path.join(REPO, *name.split("/"))).lower()
            for claim in ("supervisors have approved", "supervisors approved",
                          "approved by the supervisors", "the laboratory has approved",
                          "confirmed by the laboratory", "confirmed by the supervisors"):
                self.lacks(text, claim, name)


if __name__ == "__main__":
    unittest.main()
