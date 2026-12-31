"""The GenBank reader and the catalogue builder.

The fixture is written here rather than committed, so the test states exactly
which GenBank shapes it covers. The cases that matter are the ones the
predecessor (ARYrt/Genbank-Info-Extractor) got wrong: a repeated qualifier
outside the `source` feature, a lineage longer than two lines, a circular
topology, and an uppercase ORIGIN block.
"""

import json
import os
import sys
import tempfile
import unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)

from virusmapper.core import build, genbank  # noqa: E402

RECORD = """\
LOCUS       TEST000001              12 bp    ss-RNA  linear   VRL 01-JAN-2020
DEFINITION  Test virus one, complete
            genome.
ACCESSION   TEST000001
VERSION     TEST000001.1
KEYWORDS    RefSeq.
SOURCE      Test virus one
  ORGANISM  Test virus one
            Viruses; Riboviria; Orthornavirae; Pisuviricota; Stelpaviricetes;
            Patatavirales; Potyviridae; Potyvirus.
REFERENCE   1
  AUTHORS   Nobody.
  JOURNAL   Nowhere
   PUBMED   12345678
FEATURES             Location/Qualifiers
     source          1..12
                     /organism="Test virus one"
                     /host="Solanum tuberosum"
                     /country="Colombia: Antioquia"
                     /isolate="ANT-1"
     CDS             1..12
                     /host="this must be ignored"
                     /country="this must be ignored too"
ORIGIN
        1 acgtacgtac gt
//
LOCUS       TEST000002              12 bp    DNA     circular VRL 01-JAN-2020
DEFINITION  Test virus two.
VERSION     TEST000002.1
KEYWORDS    UNVERIFIED.
SOURCE      Test virus two
  ORGANISM  Test virus two
            Viruses; Monodnaviria; Shotokuvirae; Cressdnaviricota;
            Repensiviricetes; Geplafuvirales; Geminiviridae; Begomovirus.
FEATURES             Location/Qualifiers
     source          1..12
                     /segment="DNA-A"
ORIGIN
        1 GGGGCCCCAA TT
//
"""


class GenBankReaderTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        handle = tempfile.NamedTemporaryFile(
            "w", suffix=".gb", delete=False, encoding="utf-8")
        handle.write(RECORD)
        handle.close()
        cls.path = handle.name
        cls.records = list(genbank.parse(cls.path))

    @classmethod
    def tearDownClass(cls):
        os.remove(cls.path)

    def test_both_records_are_read(self):
        self.assertEqual([r["accession"] for r in self.records],
                         ["TEST000001.1", "TEST000002.1"])

    def test_a_qualifier_outside_source_is_ignored(self):
        """The predecessor read /host from every feature, which shifted the
        whole table by one from that record onwards."""

        self.assertEqual(self.records[0]["host"], "Solanum tuberosum")
        self.assertEqual(self.records[0]["country"], "Colombia: Antioquia")

    def test_a_lineage_longer_than_two_lines_still_gives_family_and_genus(self):
        self.assertEqual(self.records[0]["family"], "Potyviridae")
        self.assertEqual(self.records[0]["genus"], "Potyvirus")

    def test_topology_is_read(self):
        self.assertEqual(self.records[0]["topology"], "linear")
        self.assertEqual(self.records[1]["topology"], "circular")

    def test_a_wrapped_definition_is_joined(self):
        self.assertEqual(self.records[0]["definition"],
                         "Test virus one, complete genome")

    def test_keywords_classify_the_record(self):
        self.assertTrue(self.records[0]["is_refseq"])
        self.assertFalse(self.records[0]["is_unverified"])
        self.assertTrue(self.records[1]["is_unverified"])

    def test_pubmed_is_read_and_absence_is_none_not_nd(self):
        self.assertEqual(self.records[0]["pubmed"], "12345678")
        self.assertIsNone(self.records[1]["pubmed"])

    def test_the_sequence_matches_the_stated_length(self):
        for record in self.records:
            self.assertEqual(len(record["sequence"]), record["length"])

    def test_gc_is_case_insensitive(self):
        """The predecessor counted lowercase acgt only, so an uppercase
        ORIGIN gave zero and then divided by zero."""

        # acgtacgtacgt: 3 G + 3 C of 12.
        self.assertEqual(self.records[0]["gc_percent"], 50.0)
        # GGGGCCCCAATT, uppercase: 4 G + 4 C of 12.
        self.assertEqual(self.records[1]["gc_percent"], 66.67)

    def test_gc_of_nothing_is_none_not_a_crash(self):
        self.assertIsNone(genbank.gc_percent(""))
        self.assertIsNone(genbank.gc_percent("nnnn"))

    def test_a_truncated_file_is_an_error(self):
        handle = tempfile.NamedTemporaryFile(
            "w", suffix=".gb", delete=False, encoding="utf-8")
        handle.write(RECORD[:RECORD.index("//")])
        handle.close()
        try:
            with self.assertRaises(genbank.GenBankError):
                list(genbank.parse(handle.name))
        finally:
            os.remove(handle.name)


class BuildTests(unittest.TestCase):
    def setUp(self):
        self.source = tempfile.NamedTemporaryFile(
            "w", suffix=".gb", delete=False, encoding="utf-8")
        self.source.write(RECORD)
        self.source.close()
        self.directory = tempfile.mkdtemp(prefix="virusmapper-build-")

    def tearDown(self):
        import shutil

        os.remove(self.source.name)
        shutil.rmtree(self.directory, ignore_errors=True)

    def _build(self, **kwargs):
        return build.build([self.source.name], self.directory, **kwargs)

    def test_unverified_records_are_excluded_and_named(self):
        metadata = self._build()
        self.assertEqual(metadata["record_count"], 1)
        self.assertEqual(metadata["excluded"]["unverified"], ["TEST000002.1"])

    def test_the_template_of_a_file_builds_though_a_record_is_left_out(self):
        table = os.path.join(self.directory, "table.csv")
        self.assertEqual(build.write_metadata_template(table, [self.source.name]), 2)
        self.assertEqual(self._build(metadata_path=table)["record_count"], 1)

    def test_unverified_records_can_be_kept_on_request(self):
        metadata = self._build(exclude_unverified=False)
        self.assertEqual(metadata["record_count"], 2)

    def test_the_catalogue_loads_back_through_the_normal_loader(self):
        from virusmapper.core.catalogue import Catalogue

        self._build(exclude_unverified=False)
        catalogue = Catalogue.load(self.directory)
        self.assertEqual(len(catalogue), 2)
        reference = catalogue.get("TEST000002.1")
        self.assertTrue(reference.is_circular)
        self.assertEqual(reference.genus, "Begomovirus")
        self.assertEqual(len(reference.sequence), reference.length)
        self.assertEqual(catalogue.verify_lengths(), [])

    def test_a_duplicate_accession_is_reported_not_silently_dropped(self):
        doubled = self.source.name + ".2.gb"
        with open(doubled, "w", encoding="utf-8") as handle:
            handle.write(RECORD)
        try:
            metadata = build.build(
                [self.source.name, doubled], self.directory,
                exclude_unverified=False)
            self.assertEqual(metadata["record_count"], 2)
            self.assertEqual(
                metadata["excluded"]["duplicate_accessions"],
                ["TEST000001.1", "TEST000002.1"],
            )
        finally:
            os.remove(doubled)

    def test_header_text_cannot_inject_a_fasta_record(self):
        hostile = RECORD.replace(
            '/organism="Test virus one"',
            '/organism="Evil\\n>INJECTED\\nACGT"',
        ).replace("Test virus one\n  ORGANISM  Test virus one",
                  "Test virus one\n  ORGANISM  Evil>INJECTED")
        path = self.source.name + ".hostile.gb"
        with open(path, "w", encoding="utf-8") as handle:
            handle.write(hostile)
        try:
            build.build([path], self.directory, exclude_unverified=False)
            with open(os.path.join(self.directory, "catalogue.json"),
                      encoding="utf-8") as handle:
                document = json.load(handle)
            for record in document["records"]:
                self.assertNotIn(">", record["taxonomy"]["name"] or "")
            with open(os.path.join(self.directory, "sequences.fasta"),
                      encoding="utf-8") as handle:
                headers = [line for line in handle if line.startswith(">")]
            self.assertEqual(len(headers), 2)
        finally:
            os.remove(path)

    def test_a_file_with_no_usable_record_is_an_error(self):
        empty = self.source.name + ".empty.gb"
        with open(empty, "w", encoding="utf-8") as handle:
            handle.write("")
        try:
            with self.assertRaises(build.BuildError):
                build.build([empty], self.directory)
        finally:
            os.remove(empty)


if __name__ == "__main__":
    unittest.main()
