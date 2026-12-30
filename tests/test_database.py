"""Bringing your own database, and saying what kind of database it is.

The April 2020 snapshot is a thesis test database, not an audited reference
catalogue, so the supported path is a catalogue the user builds or imports and
that records what it is. These tests pin that path: FASTA and GenBank input, a
metadata table that cannot be silently ignored, importing a database that
already exists, the class stamped on every catalogue, and the index that a run
builds for itself.

The build and class tests need nothing. The import-from-BLAST and run tests
need BLAST+ and skip without it.
"""

import contextlib
import io
import json
import os
import shutil
import sys
import tempfile
import unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)

from tests.test_constraints import claims_in  # noqa: E402
from virusmapper.core import build, index, report, tools  # noqa: E402
from virusmapper.core.catalogue import Catalogue  # noqa: E402

DEMO = os.path.join(REPO, "testdata", "catalogue")
GENOMES = os.path.join(DEMO, "sequences.fasta")
THESIS_DEMO = os.path.join(REPO, "tests", "thesis_demo")
LEGACY_TABLE = os.path.join(THESIS_DEMO, "Databases", "database_viral.tsv")
LEGACY_FASTA = os.path.join(THESIS_DEMO, "Databases", "viral_refseqs.fasta")
READS = os.path.join(REPO, "testdata", "reads")

HAS_BLAST = all(tools.find(name).available for name in ("blastn", "makeblastdb"))
HAS_BLASTDBCMD = HAS_BLAST and tools.find("blastdbcmd").available


def write(path, text):
    with open(path, "w", encoding="utf-8", newline="\n") as handle:
        handle.write(text)
    return path


def load(directory):
    with open(os.path.join(directory, "catalogue.json"), encoding="utf-8") as handle:
        return json.load(handle)


class FastaBuildTests(unittest.TestCase):
    def setUp(self):
        self.work = tempfile.mkdtemp(prefix="vm-db-")
        self.fasta = write(os.path.join(self.work, "mine.fasta"), (
            ">ISO_A.1 Potato virus Y isolate A\nACGTACGTACGTACGTACGTACGTACGTACGT\n"
            ">ISO_B.1 Tomato yellow leaf curl virus isolate B\nGGGGCCCCAAAATTTTGGGGCCCCAAAATTTT\n"
        ))

    def test_input_is_told_apart_by_content_not_by_extension(self):
        disguised = write(os.path.join(self.work, "really-fasta.gb"), ">X.1 y\nACGT\n")
        self.assertEqual(build.sniff(disguised), "fasta")
        with self.assertRaises(build.BuildError):
            build.sniff(write(os.path.join(self.work, "neither.txt"), "hello\n"))

    def test_a_fasta_alone_builds_and_says_what_it_had_to_assume(self):
        out = os.path.join(self.work, "out")
        metadata = build.build([self.fasta], out, catalogue_id="mine")
        self.assertEqual(metadata["record_count"], 2)
        document = load(out)
        self.assertEqual(document["catalogue_class"], "custom")
        # FASTA does not state topology. It is assumed, and the assumption is
        # recorded by accession rather than being indistinguishable from a fact.
        self.assertEqual(sorted(document["topology_assumed_linear"]), ["ISO_A.1", "ISO_B.1"])
        for record in document["records"]:
            self.assertTrue(record["curation"]["topology_assumed"])

    def test_a_metadata_table_states_what_the_fasta_cannot(self):
        table = write(os.path.join(self.work, "meta.tsv"), (
            "accession\tname\tfamily\tgenus\ttopology\thost\tcountry\n"
            "ISO_A.1\tPotato virus Y\tPotyviridae\tPotyvirus\tlinear\tSolanum tuberosum\tColombia\n"
            "ISO_B.1\tTomato yellow leaf curl virus\tGeminiviridae\tBegomovirus\tcircular\t\t\n"
        ))
        out = os.path.join(self.work, "out")
        build.build([self.fasta], out, catalogue_id="mine", metadata_path=table,
                    description="Potato viruses, Antioquia, 2026",
                    query="txid10239[Organism:exp] AND srcdb_refseq[PROP]")
        document = load(out)
        self.assertEqual(document["topology_assumed_linear"], [])
        self.assertEqual(document["description"], "Potato viruses, Antioquia, 2026")
        self.assertIn("txid10239", document["selection_query"])
        self.assertEqual(document["metadata_table"], "meta.tsv")
        catalogue = Catalogue.load(out)
        self.assertEqual(catalogue.get("ISO_B.1").topology, "circular")
        self.assertEqual(catalogue.get("ISO_B.1").genus, "Begomovirus")
        self.assertEqual(catalogue.get("ISO_A.1").family, "Potyviridae")

    def test_the_template_comes_back_filled_in_from_any_spreadsheet(self):
        """Excel saves commas or semicolons, UTF-8 or Windows text, by language."""

        table = os.path.join(self.work, "template.csv")
        self.assertEqual(build.write_metadata_template(table, [self.fasta]), 2)
        self.assertEqual(sorted(build.read_metadata(table)), ["ISO_A.1", "ISO_B.1"])
        with self.assertRaises(FileExistsError):
            build.write_metadata_template(table)
        blank = os.path.join(self.work, "blank.csv")
        self.assertEqual(build.write_metadata_template(blank), 0)
        self.assertEqual(build.read_metadata(blank), {})
        for delimiter, encoding in ((",", "utf-8-sig"), (";", "cp1252"), ("\t", "utf-16")):
            lines = ['"# a note, with a comma; and more"' + delimiter * 2,
                     delimiter.join(("accession", "topology", "country")),
                     delimiter.join(("ISO_B.1", "circular", "Medell\u00edn")), delimiter * 2]
            with open(table, "w", encoding=encoding, newline="") as handle:
                handle.write("\r\n".join(lines))
            self.assertEqual(build.read_metadata(table), {
                "ISO_B.1": {"topology": "circular", "country": "Medell\u00edn"}}, encoding)
        with open(table, "wb") as handle:
            handle.write(b"PK\x03\x04")
        with self.assertRaisesRegex(build.BuildError, "Save as, CSV"):
            build.read_metadata(table)

    def test_the_template_carries_no_formula(self):
        fasta = write(os.path.join(self.work, "f.fasta"), ">X.1 =HYPERLINK(1)\nACGT\n")
        table = os.path.join(self.work, "t.csv")
        build.write_metadata_template(table, [fasta])
        self.assertEqual(build.read_metadata(table)["X.1"]["name"], "HYPERLINK(1)")

    def test_a_misspelt_column_is_an_error_not_a_silent_no_op(self):
        """`topolgy` doing nothing would leave a circular genome linear."""

        table = write(os.path.join(self.work, "meta.tsv"),
                      "accession\ttopolgy\nISO_B.1\tcircular\n")
        with self.assertRaises(build.BuildError) as caught:
            build.read_metadata(table)
        self.assertIn("topolgy", str(caught.exception))

    def test_a_topology_that_is_neither_linear_nor_circular_is_refused(self):
        table = write(os.path.join(self.work, "meta.tsv"),
                      "accession\ttopology\nISO_B.1\tround\n")
        with self.assertRaises(build.BuildError):
            build.read_metadata(table)

    def test_a_table_row_for_a_sequence_that_is_not_there_is_an_error(self):
        table = write(os.path.join(self.work, "meta.tsv"),
                      "accession\tgenus\nNOT_THERE.1\tPotyvirus\n")
        with self.assertRaises(build.BuildError) as caught:
            build.build([self.fasta], os.path.join(self.work, "out"), metadata_path=table)
        self.assertIn("NOT_THERE.1", str(caught.exception))

    def test_the_same_accession_twice_in_the_table_is_an_error(self):
        table = write(os.path.join(self.work, "meta.tsv"),
                      "accession\tgenus\nISO_A.1\tPotyvirus\nISO_A.1\tPotexvirus\n")
        with self.assertRaises(build.BuildError):
            build.read_metadata(table)


class CatalogueClassTests(unittest.TestCase):
    def test_every_class_has_a_description(self):
        for name in (build.CLASS_CUSTOM, build.CLASS_DEMO, build.CLASS_THESIS_TEST,
                     build.CLASS_LEGACY_TABLE):
            self.assertTrue(build.CLASS_DESCRIPTIONS[name])

    def test_the_shipped_demo_catalogue_says_it_is_a_demo(self):
        document = load(DEMO)
        self.assertEqual(document["catalogue_class"], "demo")
        self.assertIn("Not a screening database", document["catalogue_class_description"])

    def test_a_legacy_table_read_directly_is_classed_as_one(self):
        metadata = Catalogue.load(LEGACY_TABLE).metadata
        self.assertEqual(metadata["catalogue_class"], "legacy_table")
        self.assertIn("virusmapper db import", metadata["catalogue_class_description"])

    def test_the_thesis_statement_claims_use_not_performance(self):
        """It records that the database was used on real runs. Nothing more."""

        text = build.THESIS_PROVENANCE
        self.assertIn("thesis author", text)
        self.assertIn("not a validation", text)
        self.assertIn("no performance figure", text)
        self.assertIn("not an audited reference catalogue", text)
        self.assertIn("no build script survives", text)
        self.assertEqual(claims_in(text), [])
        self.assertNotIn("validated", text.lower().replace("not a validation", ""))

    def test_the_documented_snapshot_is_the_one_the_documents_describe(self):
        self.assertEqual(build.THESIS_SNAPSHOT["sequences"], 37019)
        self.assertEqual(build.THESIS_SNAPSHOT["bases"], 112542625)
        self.assertEqual(build.THESIS_SNAPSHOT["built"], "2020-04-27")

    def test_the_class_and_its_warning_are_printed_on_the_report(self):
        payload = {"run": {}, "flags": [], "viruses": [], "catalogue": {
            "catalogue_id": "pvdp-2020", "version": "1", "record_count": 3,
            "catalogue_class": "thesis_test",
            "catalogue_class_description": build.CLASS_DESCRIPTIONS["thesis_test"],
        }}
        flat = " ".join(report.render_text_report(payload).replace("!", " ").split())
        self.assertIn("catalogue class: thesis_test", flat)
        self.assertIn("not an audited reference catalogue", flat)

    def test_a_custom_catalogue_is_not_lectured(self):
        payload = {"run": {}, "flags": [], "viruses": [], "catalogue": {
            "catalogue_id": "mine", "catalogue_class": "custom",
            "catalogue_class_description": build.CLASS_DESCRIPTIONS["custom"],
        }}
        rendered = report.render_text_report(payload)
        self.assertIn("catalogue class: custom", rendered)
        self.assertNotIn("Its scope and curation", rendered)


class ImportTests(unittest.TestCase):
    def setUp(self):
        self.work = tempfile.mkdtemp(prefix="vm-import-")

    def test_a_legacy_table_becomes_a_catalogue_with_a_manifest(self):
        out = os.path.join(self.work, "out")
        build.import_database(LEGACY_TABLE, out, catalogue_id="old-demo")
        document = load(out)
        self.assertEqual(document["catalogue_class"], "custom")
        self.assertEqual(document["built_by"], "virusmapper db import")
        self.assertEqual(document["imported_from"]["kind"], "legacy 13-column table")
        self.assertEqual(document["record_count"], 2)
        self.assertIsNone(document["metadata_table"])
        catalogue = Catalogue.load(out)
        self.assertTrue(catalogue.metadata["catalogue_sha256"].startswith("sha256:"))
        self.assertTrue(catalogue.metadata["sequence_sha256"].startswith("sha256:"))
        self.assertEqual(catalogue.verify_lengths(), [])
        # The legacy table's family column carried a leading space on every row.
        for reference in catalogue:
            if reference.family:
                self.assertEqual(reference.family, reference.family.strip())

    def test_the_users_table_overrides_what_the_source_states(self):
        accession = next(iter(Catalogue.load(LEGACY_TABLE))).accession
        table = write(os.path.join(self.work, "fix.tsv"),
                      "accession\ttopology\n%s\tcircular\n" % accession)
        out = os.path.join(self.work, "out")
        build.import_database(LEGACY_TABLE, out, metadata_path=table)
        self.assertEqual(Catalogue.load(out).get(accession).topology, "circular")
        self.assertEqual(load(out)["metadata_table"], "fix.tsv")

    def test_a_thesis_import_is_stamped_and_its_size_is_checked_not_assumed(self):
        out = os.path.join(self.work, "out")
        build.import_database(LEGACY_TABLE, out, thesis_test=True)
        document = load(out)
        self.assertEqual(document["catalogue_class"], "thesis_test")
        self.assertEqual(document["description"], build.THESIS_PROVENANCE)
        self.assertIn("unknown", document["curation_provenance"])
        snapshot = document["thesis_snapshot"]
        # Two records are not the 37,019-sequence snapshot, and it says so.
        self.assertIs(snapshot["matches_documented_snapshot"], False)
        self.assertEqual(snapshot["sequences"], 37019)
        self.assertEqual(snapshot["bases"], 112542625)
        self.assertEqual(snapshot["imported_sequences"], 2)

    def test_something_that_is_not_a_database_is_refused(self):
        with self.assertRaises(build.BuildError):
            build.import_database(os.path.join(self.work, "nothing-here"),
                                  os.path.join(self.work, "out"))

    @unittest.skipUnless(HAS_BLASTDBCMD, "blastdbcmd is not installed")
    def test_an_existing_blast_database_is_imported_by_its_stem(self):
        import subprocess

        stem = os.path.join(self.work, "viral")
        subprocess.run(
            [tools.find("makeblastdb").path, "-in", GENOMES, "-dbtype", "nucl",
             "-out", stem, "-parse_seqids"],
            check=True, capture_output=True,
        )
        out = os.path.join(self.work, "out")
        build.import_database(stem, out, catalogue_id="from-blast")
        document = load(out)
        self.assertEqual(document["imported_from"]["kind"], "BLAST database")
        self.assertEqual(document["record_count"], 5)
        original = Catalogue.load(DEMO)
        imported = Catalogue.load(out)
        for reference in original:
            self.assertEqual(imported.get(reference.accession).sequence.upper(),
                             reference.sequence.upper())


class CommandLineTests(unittest.TestCase):
    """The same path through `virusmapper db ...`, as a user types it."""

    def setUp(self):
        self.work = tempfile.mkdtemp(prefix="vm-dbcli-")

    def run_cli(self, *argv):
        from virusmapper.cli import main

        out, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            status = main(list(argv))
        return status, out.getvalue() + err.getvalue()

    def test_db_build_from_fasta_with_metadata(self):
        fasta = write(os.path.join(self.work, "a.fasta"), ">ISO_A.1 Some virus\nACGTACGTACGTACGT\n")
        table = write(os.path.join(self.work, "a.tsv"),
                      "accession\tgenus\ttopology\nISO_A.1\tPotyvirus\tlinear\n")
        out = os.path.join(self.work, "out")
        status, text = self.run_cli(
            "db", "build", fasta, "--out", out, "--name", "mine", "--metadata", table,
            "--description", "one isolate", "--query", "by hand", "--no-index")
        self.assertEqual(status, 0, text)
        document = load(out)
        self.assertEqual(document["catalogue_id"], "mine")
        self.assertEqual(document["selection_query"], "by hand")

    def test_db_import_with_the_thesis_flag_says_what_it_is(self):
        out = os.path.join(self.work, "out")
        status, text = self.run_cli(
            "db", "import", LEGACY_TABLE, "--out", out, "--thesis-test-db", "--no-index")
        self.assertEqual(status, 0, text)
        self.assertIn("thesis test database", text)
        self.assertIn("not an audited reference", text)
        self.assertIn("does not match", text)

    def test_db_info_shows_the_class(self):
        status, text = self.run_cli("db", "info", DEMO)
        self.assertEqual(status, 0)
        self.assertEqual(json.loads(text)["metadata"]["catalogue_class"], "demo")


@unittest.skipUnless(HAS_BLAST, "BLAST+ is not installed")
class IndexTests(unittest.TestCase):
    def setUp(self):
        self.work = tempfile.mkdtemp(prefix="vm-index-")
        self.catalogue = os.path.join(self.work, "catalogue")
        shutil.copytree(DEMO, self.catalogue, ignore=shutil.ignore_patterns("sequences.n*"))

    def test_a_run_builds_a_missing_index_for_itself(self):
        """No separate step before a first run, from the window or the terminal."""

        from virusmapper.core import pipeline

        _catalogue, _directory, _sequences, stem = index.locate(self.catalogue)
        self.assertFalse(index.exists(stem))
        messages = []
        result = pipeline.run(
            r1=os.path.join(READS, "demo_positive_R1.fastq.gz"),
            r2=os.path.join(READS, "demo_positive_R2.fastq.gz"),
            database=self.catalogue, output_root=os.path.join(self.work, "out"),
            progress=messages.append)
        self.assertTrue(index.exists(stem))
        self.assertTrue(any("preparing the catalogue for its first search" in m for m in messages))
        self.assertEqual(
            {v["reference"]: v["call"] for v in result.payload["viruses"]},
            {"NC_001616.1": "detected", "NC_011620.1": "detected"})

    def test_the_run_manifest_records_which_catalogue_was_searched(self):
        """Id, version, class and the checksums of both files, on every run."""

        from virusmapper.core import catalogue as catalogue_module
        from virusmapper.core import pipeline

        result = pipeline.run(
            r1=os.path.join(READS, "demo_negative_R1.fastq.gz"),
            database=self.catalogue, output_root=os.path.join(self.work, "out"))
        with open(os.path.join(result.directory, "run_manifest.json"),
                  encoding="utf-8") as handle:
            recorded = json.load(handle)["catalogue"]
        self.assertEqual(recorded["catalogue_id"], "virusmapper-demo")
        self.assertEqual(recorded["catalogue_class"], "demo")
        self.assertEqual(
            recorded["catalogue_sha256"],
            catalogue_module.file_sha256(os.path.join(self.catalogue, "catalogue.json")))
        self.assertEqual(
            recorded["sequence_sha256"],
            catalogue_module.file_sha256(os.path.join(self.catalogue, "sequences.fasta")))

    def test_an_index_that_is_current_is_not_rebuilt(self):
        _stem, records, built = index.build(self.catalogue)
        self.assertTrue(built)
        self.assertEqual(records, 5)
        _stem, _records, built_again = index.build(self.catalogue)
        self.assertFalse(built_again)
        _stem, _records, forced = index.build(self.catalogue, force=True)
        self.assertTrue(forced)

    def test_the_catalogue_file_and_its_folder_resolve_to_the_same_index(self):
        by_folder = index.locate(self.catalogue)[3]
        by_file = index.locate(os.path.join(self.catalogue, "catalogue.json"))[3]
        self.assertEqual(os.path.abspath(by_folder), os.path.abspath(by_file))

    def test_an_unreadable_index_tells_the_user_how_to_rebuild_it(self):
        """What macOS printed: "File is not an LMDB file", and nothing else."""

        from virusmapper.core import pipeline

        index.build(self.catalogue)
        stem = index.locate(self.catalogue)[3]
        if not os.path.isfile(stem + ".ndb"):
            self.skipTest("this BLAST+ writes no LMDB file to damage")
        with open(stem + ".ndb", "wb") as handle:
            handle.write(b"this is not an LMDB file" * 64)
        with self.assertRaises(RuntimeError) as caught:
            pipeline.run(
                r1=os.path.join(READS, "demo_positive_R1.fastq.gz"),
                database=self.catalogue, output_root=os.path.join(self.work, "out"))
        self.assertIn("db index --force", str(caught.exception))


if __name__ == "__main__":
    unittest.main()
