"""The ready-made NCBI searches and the steps printed with them.

No test here opens a link: nothing in VirusMAPPER contacts NCBI, and the place
these were written could not reach it. What is tested is that every link says
so, that the links are well formed and point only at NCBI, and that the steps
end in a command ``db build`` really accepts.
"""

import contextlib
import io
import os
import sys
import tempfile
import unittest
from urllib.parse import unquote, urlsplit

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)

from virusmapper import cli  # noqa: E402
from virusmapper.core import build, ncbi_links  # noqa: E402


def run_cli(*argv):
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = cli.main(list(argv))
    return code, out.getvalue(), err.getvalue()


class PresetTests(unittest.TestCase):
    def test_every_preset_has_the_same_fields(self):
        for entry in ncbi_links.PRESETS:
            with self.subTest(preset=entry.get("id")):
                self.assertEqual(sorted(entry), ["by_hand", "id", "note", "query", "site",
                                                 "tested", "title", "url"])
                for key in ("by_hand", "id", "note", "query", "site", "title", "url"):
                    self.assertTrue(entry[key].strip(), key)

    def test_no_preset_claims_to_have_been_opened(self):
        """Nobody opened them. The day one is opened, this test is changed on purpose."""

        for entry in ncbi_links.PRESETS:
            self.assertIs(entry["tested"], False, entry["id"])
        self.assertIn("check that the filters on the page", ncbi_links.UNTESTED)

    def test_every_link_goes_to_ncbi_over_https_and_nowhere_else(self):
        for entry in ncbi_links.PRESETS:
            parts = urlsplit(entry["url"])
            with self.subTest(preset=entry["id"]):
                self.assertEqual(parts.scheme, "https")
                self.assertEqual(parts.netloc, "www.ncbi.nlm.nih.gov")
                self.assertNotIn(" ", entry["url"])
                self.assertNotIn("api_key", entry["url"].lower())
                self.assertNotIn("email", entry["url"].lower())

    def test_the_ids_are_unique_and_the_default_is_the_first(self):
        ids = [entry["id"] for entry in ncbi_links.PRESETS]
        self.assertEqual(len(ids), len(set(ids)))
        self.assertEqual(ncbi_links.DEFAULT, ids[0])
        self.assertEqual(ids[0], "solanaceae")

    def test_the_host_presets_name_the_taxon_they_filter_on(self):
        expected = {"solanaceae": "4070", "potato": "4113", "plants": "33090"}
        for preset_id, taxid in expected.items():
            entry = ncbi_links.preset(preset_id)
            self.assertIn("HostLineage_ss=taxid:%s" % taxid, entry["url"])
            self.assertIn("taxid:10239", unquote(entry["url"]))
            self.assertIn("taxid %s" % taxid, entry["query"])
            self.assertIn("taxid:%s" % taxid, entry["by_hand"])

    def test_the_host_field_that_nucleotide_does_not_have_is_not_used(self):
        """``[Host]`` is not a documented Nucleotide search field."""

        for entry in ncbi_links.PRESETS:
            self.assertNotIn("[Host]", entry["query"])
            self.assertNotIn("%5BHost%5D", entry["url"])

    def test_an_unknown_preset_names_the_ones_that_exist(self):
        with self.assertRaises(KeyError) as caught:
            ncbi_links.preset("tomato")
        for entry in ncbi_links.PRESETS:
            self.assertIn(entry["id"], str(caught.exception))


class StepsTests(unittest.TestCase):
    def test_the_steps_start_at_the_link_and_end_at_a_run(self):
        for entry in ncbi_links.PRESETS:
            lines = ncbi_links.steps(entry["id"])
            with self.subTest(preset=entry["id"]):
                self.assertIn(entry["url"], lines[0])
                self.assertIn("by hand", lines[1])
                self.assertTrue(any(line.startswith("Build the catalogue: virusmapper db build")
                                    for line in lines))
                self.assertTrue(lines[-1].startswith("Use it: virusmapper run"))

    def test_the_build_command_is_one_the_parser_accepts(self):
        parser = cli.build_parser()
        for entry in ncbi_links.PRESETS:
            command = [line for line in ncbi_links.steps(entry["id"])
                       if line.startswith("Build the catalogue: ")][0]
            import shlex

            argv = shlex.split(command[len("Build the catalogue: virusmapper "):])
            args = parser.parse_args(argv)
            with self.subTest(preset=entry["id"]):
                self.assertEqual(args.db_command, "build")
                self.assertEqual(args.query, entry["query"])
                self.assertEqual(args.out, "my_catalogue")

    def test_a_path_with_a_space_is_quoted(self):
        command = ncbi_links.command_for(["my files/sequence.gb"], "out dir", query='a "b" c')
        self.assertIn('"my files/sequence.gb"', command)
        self.assertIn('--out "out dir"', command)
        self.assertIn("--query \"a 'b' c\"", command)

    def test_the_printed_list_says_the_links_were_not_tested(self):
        code, out, _err = run_cli("db", "links")
        self.assertEqual(code, 0)
        self.assertIn(ncbi_links.UNTESTED, out)
        for entry in ncbi_links.PRESETS:
            self.assertIn(entry["id"], out)
            self.assertIn(entry["url"], out)
        self.assertIn("No NCBI account and no API key", out)

    def test_one_preset_prints_numbered_steps(self):
        code, out, _err = run_cli("db", "links", "refseq-viruses")
        self.assertEqual(code, 0)
        self.assertIn(" 1. Open this link in your browser", out)
        self.assertIn("Send to", out)
        self.assertIn("GenBank (full)", out)
        self.assertIn(ncbi_links.UNTESTED, out)

    def test_an_unknown_name_is_an_error_not_a_traceback(self):
        code, _out, err = run_cli("db", "links", "tomato")
        self.assertEqual(code, 1)
        self.assertIn("solanaceae", err)

    def test_db_build_help_points_at_the_links(self):
        out = io.StringIO()
        with contextlib.redirect_stdout(out), self.assertRaises(SystemExit):
            cli.main(["db", "build", "--help"])
        self.assertIn("virusmapper db links", " ".join(out.getvalue().split()))


class NcbiVirusFastaTests(unittest.TestCase):
    """The FASTA NCBI Virus writes has a bar in its title line."""

    def test_the_three_spellings_give_the_same_accession(self):
        cases = {
            "NC_001616.1 |Potato virus Y, complete genome":
                ("NC_001616.1", "Potato virus Y, complete genome"),
            "NC_001616.1|Potato virus Y, complete genome":
                ("NC_001616.1", "Potato virus Y, complete genome"),
            "ref|NC_001616.1| Potato virus Y": ("NC_001616.1", "Potato virus Y"),
            "NC_001616.1 Potato virus Y": ("NC_001616.1", "Potato virus Y"),
            "NC_001616.1": ("NC_001616.1", None),
        }
        for header, expected in cases.items():
            self.assertEqual(build.split_fasta_header(header), expected, header)

    def test_a_download_in_that_spelling_builds_a_catalogue(self):
        from virusmapper.core.catalogue import Catalogue

        with tempfile.TemporaryDirectory() as work:
            fasta = os.path.join(work, "sequences.fasta")
            with open(fasta, "w", encoding="utf-8") as handle:
                handle.write(">OK000001.1 |Potato virus Y isolate A, complete genome\n")
                handle.write("ACGTTGCA" * 40 + "\n")
                handle.write(">OK000002.1 |Potato virus X isolate B, complete genome\n")
                handle.write("TTGACCGA" * 40 + "\n")
            out = os.path.join(work, "catalogue")
            metadata = build.build([fasta], out, query=ncbi_links.preset("potato")["query"])
            self.assertEqual(metadata["record_count"], 2)
            catalogue = Catalogue.load(out)
            names = sorted(reference.accession for reference in catalogue)
            self.assertEqual(names, ["OK000001.1", "OK000002.1"])
            for reference in catalogue:
                self.assertNotIn("|", reference.name)
            self.assertEqual(catalogue.metadata["selection_query"],
                             ncbi_links.preset("potato")["query"])


if __name__ == "__main__":
    unittest.main()
