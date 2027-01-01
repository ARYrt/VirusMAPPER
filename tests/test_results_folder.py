"""The folder a run writes into, and what a run records about itself.

A run used to write into ``run_<12 hex>``, which told a person looking at a
directory listing nothing: not the sample, not the database, not the day. The
folder is now named ``results-{kind}-{sample}-{database}-{date}-{time}-{id}``,
and the same facts are in the results JSON and the run manifest so that a
program does not have to take a name apart to learn them.

The naming rules need nothing but Python. The tests that run a sample need
BLAST+ on PATH and skip without it.
"""

import contextlib
import datetime
import io
import json
import os
import re
import shutil
import sys
import tempfile
import unittest
from unittest import mock

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)

from virusmapper.core import evidence, manifest, paths, pileup, pipeline, sam  # noqa: E402
from virusmapper.core.catalogue import Catalogue, Reference  # noqa: E402
from virusmapper.core.evidence import Thresholds  # noqa: E402

CATALOGUE = os.path.join(REPO, "testdata", "catalogue")
READS = os.path.join(REPO, "testdata", "reads")

WHEN = datetime.datetime(2026, 12, 30, 9, 45, 1)
RUN_ID = "a1b2c3d4e5f6"

#: Everything Windows refuses in a file name, plus the two path separators.
WINDOWS_FORBIDDEN = '<>:"/\\|?*'


def has_blastn():
    from virusmapper.core import tools

    return tools.find("blastn").available and tools.find("makeblastdb").available


def load(path):
    with open(path, encoding="utf-8") as handle:
        return json.load(handle)


def folders_in(directory):
    return sorted(name for name in os.listdir(directory)
                  if os.path.isdir(os.path.join(directory, name)))


class FolderFieldTests(unittest.TestCase):
    """One field of the name. The hyphen separates fields, so none may hold one."""

    def test_a_hyphen_inside_a_name_becomes_an_underscore(self):
        self.assertEqual(paths.folder_field("plot-7-leaf", 40), "plot_7_leaf")
        self.assertEqual(paths.folder_field("vm-solanaceae-co", 30), "vm_solanaceae_co")

    def test_letters_digits_dots_and_underscores_are_kept(self):
        self.assertEqual(paths.folder_field("Sample_01.v2", 40), "Sample_01.v2")

    def test_every_other_character_becomes_an_underscore(self):
        self.assertEqual(paths.folder_field("my sample (leaf) #3", 40), "my_sample_leaf_3")
        self.assertEqual(paths.folder_field("a/b\\c:d", 40), "a_b_c_d")
        self.assertEqual(paths.folder_field('x<y>z|q?r*s"t', 40), "x_y_z_q_r_s_t")
        self.assertEqual(paths.folder_field("tab\there\nnewline", 40), "tab_here_newline")

    def test_characters_outside_ascii_are_replaced_not_kept(self):
        """A name that survives on one file system and not another is no use."""

        self.assertEqual(paths.folder_field("Antioquia_ñame_01", 40), "Antioquia_ame_01")
        self.assertEqual(paths.folder_field("población", 40), "poblaci_n")

    def test_repeated_underscores_collapse(self):
        self.assertEqual(paths.folder_field("a__b___c", 40), "a_b_c")
        self.assertEqual(paths.folder_field("a - b", 40), "a_b")

    def test_dots_and_underscores_are_stripped_from_both_ends(self):
        self.assertEqual(paths.folder_field("..hidden", 40), "hidden")
        self.assertEqual(paths.folder_field("_sample_.", 40), "sample")
        self.assertEqual(paths.folder_field("-sample-", 40), "sample")

    def test_a_long_name_is_cut_to_the_limit(self):
        self.assertEqual(paths.folder_field("s" * 60, 40), "s" * 40)
        self.assertEqual(paths.folder_field("d" * 60, 30), "d" * 30)
        self.assertEqual(paths.SAMPLE_FIELD_LIMIT, 40)
        self.assertEqual(paths.DATABASE_FIELD_LIMIT, 30)

    def test_cutting_does_not_leave_a_separator_at_the_end(self):
        self.assertEqual(paths.folder_field("a" * 39 + "-tail", 40), "a" * 39)
        self.assertEqual(paths.folder_field("a" * 39 + ".fastq", 40), "a" * 39)

    def test_a_field_with_nothing_usable_in_it_is_called_unnamed(self):
        for empty in ("", None, "...", "---", "___", " ", "ñ", "/", ".."):
            self.assertEqual(paths.folder_field(empty, 40), "unnamed", repr(empty))

    def test_a_field_cannot_walk_out_of_the_output_directory(self):
        self.assertEqual(paths.folder_field("../../etc/passwd", 40), "etc_passwd")
        self.assertEqual(paths.folder_field("C:\\Windows\\System32", 40), "C_Windows_System32")


class FolderNameTests(unittest.TestCase):
    """The whole name, and reading it back."""

    def test_the_pattern_is_the_documented_one(self):
        self.assertEqual(paths.FOLDER_PATTERN,
                         "results-{kind}-{sample}-{database}-{date}-{time}-{id}")

    def test_only_the_demo_catalogue_is_a_test(self):
        self.assertEqual(paths.kind_for("demo"), "TEST")
        for other in ("custom", "thesis_test", "legacy_table", None, "", "DEMO"):
            self.assertEqual(paths.kind_for(other), "RUN", repr(other))

    def test_the_name_follows_the_pattern(self):
        self.assertEqual(
            paths.results_folder_name("TEST", "demo_positive_R1", "virusmapper-demo",
                                      WHEN, RUN_ID),
            "results-TEST-demo_positive_R1-virusmapper_demo-20261230-094501-a1b2c3")

    def test_the_date_and_time_are_zero_padded(self):
        early = datetime.datetime(2027, 1, 2, 3, 4, 5)
        name = paths.results_folder_name("RUN", "s", "d", early, RUN_ID)
        self.assertEqual(name, "results-RUN-s-d-20270102-030405-a1b2c3")

    def test_the_id_is_the_first_six_characters_of_the_run_id(self):
        name = paths.results_folder_name("RUN", "s", "d", WHEN, "0123456789ab")
        self.assertTrue(name.endswith("-012345"))

    def test_a_name_reads_back_into_its_six_fields(self):
        name = paths.results_folder_name("RUN", "plot-7 leaf", "vm-solanaceae-co",
                                         WHEN, RUN_ID)
        self.assertEqual(paths.parse_results_folder(name), {
            "kind": "RUN", "sample": "plot_7_leaf", "database": "vm_solanaceae_co",
            "date": "20261230", "time": "094501", "id": "a1b2c3",
        })

    def test_hyphens_in_the_names_never_add_a_field(self):
        """Six hyphen-separated fields after `results`, whatever went in."""

        for sample, database in (("a-b-c-d", "e-f-g"), ("--", "-"), ("x" * 90, "y-" * 40),
                                 ("s.a.m-p.l.e", "db.v1-final")):
            name = paths.results_folder_name("RUN", sample, database, WHEN, RUN_ID)
            self.assertEqual(len(name.split("-")), 7, name)
            fields = paths.parse_results_folder(name)
            self.assertIsNotNone(fields, name)
            self.assertEqual(fields["sample"], paths.folder_field(sample, 40))
            self.assertEqual(fields["database"], paths.folder_field(database, 30))
            self.assertEqual(
                paths.FOLDER_PATTERN.format(**fields), name)

    def test_the_name_is_safe_on_windows_whatever_went_in(self):
        """No reserved character, no trailing dot or space, and not too long."""

        hostile = ('CON', 'a<b>c:d"e/f\\g|h?i*j', "trailing dot.", "trailing space ",
                   "..\\..\\up", "x" * 300, "ñ", "", "COM1.fastq")
        for sample in hostile:
            for database in hostile:
                name = paths.results_folder_name("TEST", sample, database, WHEN, RUN_ID)
                self.assertRegex(name, r"\A[A-Za-z0-9._-]+\Z")
                for character in WINDOWS_FORBIDDEN:
                    self.assertNotIn(character, name)
                self.assertFalse(name.endswith((".", " ")))
                # A device name such as CON is reserved only as a whole name;
                # every folder starts with `results-`, so it never is one.
                self.assertTrue(name.startswith("results-TEST-"))
                self.assertLessEqual(len(name), 107)
                self.assertIsNotNone(paths.parse_results_folder(name), name)

    def test_a_kind_that_is_not_test_or_run_is_refused(self):
        with self.assertRaises(ValueError):
            paths.results_folder_name("DEMO", "s", "d", WHEN, RUN_ID)

    def test_a_run_id_that_is_not_hexadecimal_is_refused(self):
        with self.assertRaises(ValueError):
            paths.results_folder_name("RUN", "s", "d", WHEN, "not-hex-at-all")

    def test_the_old_run_folders_are_not_mistaken_for_the_new_ones(self):
        self.assertIsNone(paths.parse_results_folder("run_31a6a6739bea"))
        self.assertIsNone(paths.parse_results_folder("run_a1b2c3d4e5f6"))

    def test_any_other_name_gives_none(self):
        good = "results-RUN-sample-database-20261230-094501-a1b2c3"
        self.assertIsNotNone(paths.parse_results_folder(good))
        for name in (
            "",
            "results",
            "Results",
            "my-first-run",
            "results-RUN-sample-database-20261230-094501",          # no id
            "results-RUN-sample-20261230-094501-a1b2c3",            # no database
            "results-DEMO-sample-database-20261230-094501-a1b2c3",  # not a kind
            "results-run-sample-database-20261230-094501-a1b2c3",   # kind is upper case
            "results-RUN-sample-database-20261330-094501-a1b2c3",   # month 13
            "results-RUN-sample-database-20261230-246060-a1b2c3",   # not a time
            "results-RUN-sample-database-2026123-094501-a1b2c3",    # short date
            "results-RUN-sample-database-20261230-094501-A1B2C3",   # id is lower case
            "results-RUN-sample-database-20261230-094501-a1b2c3d4",  # id is six
            "results-RUN-sample-database-20261230-094501-a1b2c3-x",  # a seventh field
            "results-RUN-_sample-database-20261230-094501-a1b2c3",  # never written so
            "results-RUN-sam__ple-database-20261230-094501-a1b2c3",
            "results-RUN-%s-database-20261230-094501-a1b2c3" % ("s" * 41),
            good + "\n",
            " " + good,
            os.path.join("out", good),                              # a path, not a name
        ):
            self.assertIsNone(paths.parse_results_folder(name), repr(name))
        self.assertIsNone(paths.parse_results_folder(None))
        self.assertIsNone(paths.parse_results_folder(42))


class DocumentedFolderTests(unittest.TestCase):
    """The documents show the pattern the tool uses, and a name it would write."""

    WALKTHROUGHS = ("docs/walkthrough-linux.md", "docs/walkthrough-macos.md",
                    "docs/walkthrough-windows.md")
    DOCUMENTS = ("README.md", "docs/project/DATA_CONTRACT.md", "docs/project/CHANGELOG.md",
                 "docs/arguments.md") \
        + WALKTHROUGHS
    EXAMPLE = "results-TEST-demo_positive_R1-virusmapper_demo-20261230-094501-a1b2c3"

    def read(self, name):
        with open(os.path.join(REPO, *name.split("/")), encoding="utf-8") as handle:
            return handle.read()

    def test_every_document_shows_the_pattern_in_use(self):
        for name in self.DOCUMENTS:
            self.assertIn(paths.FOLDER_PATTERN, self.read(name), name)

    def test_the_example_is_what_the_tool_writes_for_the_bundled_sample(self):
        """Sample `demo_positive_R1`, catalogue `virusmapper-demo`: not a made-up name."""

        self.assertEqual(
            paths.results_folder_name("TEST", "demo_positive_R1", "virusmapper-demo",
                                      WHEN, RUN_ID),
            self.EXAMPLE)
        for name in ("README.md", "docs/project/DATA_CONTRACT.md",
                     "docs/project/CHANGELOG.md") + self.WALKTHROUGHS:
            self.assertIn(self.EXAMPLE, self.read(name), name)

    def test_every_folder_name_written_in_a_document_is_one_the_tool_could_write(self):
        for name in self.DOCUMENTS:
            shown = re.findall(r"results-(?:TEST|RUN)-[A-Za-z0-9._-]+", self.read(name))
            for folder in shown:
                self.assertIsNotNone(paths.parse_results_folder(folder.rstrip(".")),
                                     "%s shows %s" % (name, folder))

    def test_no_document_still_sends_the_reader_to_a_run_folder(self):
        for name in ("README.md",) + self.WALKTHROUGHS:
            text = self.read(name)
            for stale in ("/run_<id>", "\\run_<id>", "run_<12 hex>"):
                self.assertNotIn(stale, text, name)

    def test_the_three_walkthroughs_describe_the_folder_in_the_same_words(self):
        described = []
        for name in self.WALKTHROUGHS:
            flat = " ".join(self.read(name).split())
            # A run ends with two things: the folder, under "Your files are in",
            # and then the file to open first. So the folder is no longer the
            # last line, and the walkthroughs name the line it is under.
            start = flat.index("Look in the folder the output names under `Your files are in`.")
            sentence = flat[start:flat.index("In it:", start)]
            described.append(sentence.replace(".\\my-first-run\\", "./my-first-run/"))
        self.assertEqual(described[0], described[1])
        self.assertEqual(described[0], described[2])

    def test_the_data_contract_states_the_manifest_version_in_use(self):
        self.assertIn('"manifest_version": "%s"' % manifest.MANIFEST_VERSION,
                      self.read("docs/project/DATA_CONTRACT.md"))


class ReadCountTests(unittest.TestCase):
    """`reads_aligned` counts reads, not alignments."""

    class Hit:
        def __init__(self, query_id, multiplicity=1):
            self.query_id = query_id
            self.multiplicity = multiplicity

    def test_a_read_aligned_to_five_references_counts_once(self):
        hits = [self.Hit("SEQ_1") for _reference in range(5)]
        self.assertEqual(pipeline._reads_aligned(hits, {"SEQ_1": 1}), 1)

    def test_a_collapsed_sequence_counts_for_every_read_it_stands_for(self):
        hits = [self.Hit("SEQ_1"), self.Hit("SEQ_1"), self.Hit("SEQ_2")]
        self.assertEqual(pipeline._reads_aligned(hits, {"SEQ_1": 12, "SEQ_2": 3}), 15)

    def test_the_hit_s_own_multiplicity_is_used_when_the_table_lacks_the_read(self):
        self.assertEqual(pipeline._reads_aligned([self.Hit("SEQ_9", 4)], {}), 4)

    def test_no_hits_is_no_reads(self):
        self.assertEqual(pipeline._reads_aligned([], {"SEQ_1": 7}), 0)

    def test_unaligned_is_the_total_less_host_reads_and_aligned_reads(self):
        self.assertEqual(pipeline._reads_unaligned(1000, 600, 150), 250)
        self.assertEqual(pipeline._reads_unaligned(1000, 0, 1000), 0)

    def test_unaligned_is_never_below_zero(self):
        self.assertEqual(pipeline._reads_unaligned(10, 8, 5), 0)


class EvidenceRecordTests(unittest.TestCase):
    """`position_bins` and `source`, on a record built by hand."""

    def record(self, **stated):
        reference = Reference("REF", "test virus", 200, "A" * 200, **stated)
        column = pileup.Pileup(reference)
        # Three alignments: two near the start, one in the second half. The
        # second stands for five reads.
        for start, multiplicity in ((1, 1), (3, 5), (121, 1)):
            column.add(sam.Alignment("q", multiplicity, 40.0, 0, "REF", start, 60,
                                     "20M", "A" * 20))
        consensus, ties = column.consensus()
        return evidence.build_record(reference, column, consensus, ties, [100.0] * 3,
                                     [1e-30] * 3, 1000, Thresholds())

    def test_position_bins_is_the_histogram_the_statistics_come_from(self):
        record = self.record()
        bins = record["position_bins"]
        self.assertEqual(len(bins), evidence.BIN_COUNT)
        self.assertEqual(len(bins), 100)
        self.assertTrue(all(isinstance(value, int) for value in bins))
        # The bins sum to reads.unique: one count per retained alignment of a
        # non-redundant sequence, placed by the midpoint of the alignment.
        # They do NOT sum to reads.total, because a sequence that stands for
        # five collapsed reads is still one alignment at one position.
        self.assertEqual(sum(bins), record["reads"]["unique"])
        self.assertEqual(sum(bins), 3)
        self.assertEqual(record["reads"]["total"], 7)
        self.assertEqual(record["evenness"], round(evidence.evenness(bins), 4))
        self.assertEqual(record["dispersion"], round(evidence.dispersion(bins), 4))

    def test_position_bins_survives_json(self):
        bins = self.record()["position_bins"]
        self.assertEqual(json.loads(json.dumps(bins)), bins)

    def test_source_is_what_the_reference_record_states(self):
        record = self.record(host="Solanum tuberosum", country="Colombia", segment="RNA1")
        self.assertEqual(record["source"], {
            "host": "Solanum tuberosum", "country": "Colombia", "segment": "RNA1"})

    def test_source_is_null_where_the_reference_record_says_nothing(self):
        self.assertEqual(self.record()["source"],
                         {"host": None, "country": None, "segment": None})

    def test_a_built_catalogue_s_specimen_reaches_the_reference(self):
        """`db build` writes host and country under `specimen`; they are read back."""

        directory = tempfile.mkdtemp(prefix="vm-specimen-")
        self.addCleanup(shutil.rmtree, directory, ignore_errors=True)
        with open(os.path.join(directory, "sequences.fasta"), "w", encoding="utf-8") as handle:
            handle.write(">REF.1\nACGTACGTAC\n")
        with open(os.path.join(directory, "catalogue.json"), "w", encoding="utf-8") as handle:
            json.dump({"catalogue_id": "specimen-test", "records": [
                {"accession": "REF.1", "molecule": {"length": 10, "segment": "RNA2"},
                 "taxonomy": {"name": "test virus"},
                 "specimen": {"host": "Solanum phureja", "country": "Colombia: Antioquia"}},
                {"accession": "REF.2", "molecule": {"length": 10},
                 "taxonomy": {"name": "another"}},
            ]}, handle)
        catalogue = Catalogue.load(directory)
        stated = catalogue.get("REF.1")
        self.assertEqual((stated.host, stated.country, stated.segment),
                         ("Solanum phureja", "Colombia: Antioquia", "RNA2"))
        silent = catalogue.get("REF.2")
        self.assertEqual((silent.host, silent.country, silent.segment), (None, None, None))


class PeakMemoryTests(unittest.TestCase):
    """The memory figures are a courtesy. They may be missing; they may not raise."""

    def assertFigure(self, value):
        if value is not None:
            self.assertIsInstance(value, float)
            self.assertGreater(value, 0.0)

    def test_it_reports_both_figures_and_nothing_else(self):
        measured = manifest.peak_memory_mb()
        self.assertEqual(sorted(measured), ["search_programs", "virusmapper"])
        self.assertFigure(measured["virusmapper"])
        self.assertFigure(measured["search_programs"])

    @unittest.skipIf(os.name == "nt", "Windows is measured another way")
    def test_this_process_is_measured_on_unix(self):
        measured = manifest.peak_memory_mb()["virusmapper"]
        self.assertIsInstance(measured, float)
        # A Python that has imported this package is more than a megabyte and
        # less than a terabyte, which is all that is known in advance. A wrong
        # unit, kilobytes read as bytes or the reverse, lands outside it.
        self.assertGreater(measured, 1.0)
        self.assertLess(measured, 1024.0 * 1024.0)

    @unittest.skipIf(os.name == "nt", "the resource module is Unix only")
    def test_linux_counts_kilobytes_and_macos_counts_bytes(self):
        import resource

        class Usage:
            ru_maxrss = 2048

        with mock.patch.object(resource, "getrusage", return_value=Usage()):
            with mock.patch.object(manifest.sys, "platform", "linux"):
                self.assertEqual(manifest._unix_peak_bytes(resource.RUSAGE_SELF), 2048 * 1024)
                self.assertEqual(
                    manifest._measured(manifest._unix_peak_bytes, resource.RUSAGE_SELF), 2.0)
            with mock.patch.object(manifest.sys, "platform", "darwin"):
                self.assertEqual(manifest._unix_peak_bytes(resource.RUSAGE_SELF), 2048)

    def test_megabytes_are_1024_squared_bytes_to_one_decimal(self):
        self.assertEqual(manifest._megabytes(1024 * 1024), 1.0)
        self.assertEqual(manifest._megabytes(1536 * 1024), 1.5)
        self.assertEqual(manifest._megabytes(100 * 1024 * 1024 + 60000), 100.1)

    def test_nothing_measured_is_none_and_never_zero(self):
        """No program has been waited for yet reads as 0, which is not a size."""

        self.assertIsNone(manifest._megabytes(0))
        self.assertIsNone(manifest._megabytes(None))
        self.assertIsNone(manifest._megabytes(-1))

    def test_a_measurement_that_fails_is_none(self):
        def broken(*_arguments):
            raise OSError("no such counter")

        self.assertIsNone(manifest._measured(broken))
        with mock.patch.object(manifest, "_unix_peak_bytes", broken), \
                mock.patch.object(manifest, "_windows_peak_bytes", broken):
            self.assertEqual(manifest.peak_memory_mb(),
                             {"virusmapper": None, "search_programs": None})

    def test_windows_gives_no_figure_for_the_search_programs(self):
        """And a Windows call that cannot be made, as here on Unix, is None."""

        with mock.patch.object(manifest.platform, "system", return_value="Windows"):
            measured = manifest.peak_memory_mb()
        self.assertIsNone(measured["search_programs"])
        self.assertFigure(measured["virusmapper"])
        if os.name != "nt":
            self.assertIsNone(measured["virusmapper"])

    def test_the_windows_counters_have_the_field_that_is_read(self):
        counters = manifest._windows_counters_type()()
        self.assertEqual(counters.PeakWorkingSetSize, 0)
        self.assertEqual([name for name, _kind in counters._fields_][:3],
                         ["cb", "PageFaultCount", "PeakWorkingSetSize"])

    def test_finishing_a_manifest_fills_the_figures_even_if_measuring_breaks(self):
        document = manifest.RunManifest("a1b2c3d4e5f6")
        self.assertEqual(document["resources"], {
            "threads_requested": None,
            "threads_shared": None,
            "threads_shared_host": None,
            "peak_memory_mb": {"virusmapper": None, "search_programs": None}})

        def broken(*_arguments):
            raise RuntimeError("boom")

        with mock.patch.object(manifest, "_unix_peak_bytes", broken), \
                mock.patch.object(manifest, "_windows_peak_bytes", broken):
            finished = document.finish("failed", error=ValueError("the run's own error"))
        self.assertEqual(finished["status"], "failed")
        self.assertEqual(finished["error"], "the run's own error")
        self.assertEqual(finished["resources"]["peak_memory_mb"],
                         {"virusmapper": None, "search_programs": None})


class FailedRunFolderTests(unittest.TestCase):
    """A catalogue that cannot be read still leaves a manifest, in a named folder.

    The folder is named before the catalogue is known to be readable, so that
    the failure has somewhere to be recorded. Needs no BLAST+: the run stops
    before any search.
    """

    def setUp(self):
        self.out = tempfile.mkdtemp(prefix="vm-failed-")
        self.addCleanup(shutil.rmtree, self.out, ignore_errors=True)
        self.reads = os.path.join(self.out, "field-sample 12.fastq")
        with open(self.reads, "w", encoding="utf-8") as handle:
            handle.write("@r0\nACGTACGTAC\n+\nIIIIIIIIII\n")
        self.results = os.path.join(self.out, "results")

    def failed_run(self, database, error=(FileNotFoundError,)):
        with self.assertRaises(error) as caught:
            pipeline.run(r1=self.reads, database=database, output_root=self.results,
                         threads=3)
        (folder,) = folders_in(self.results)
        return folder, load(os.path.join(self.results, folder, "run_manifest.json")), \
            caught.exception

    def test_a_missing_database_falls_back_to_run_and_the_name_on_the_command(self):
        folder, recorded, error = self.failed_run(
            os.path.join(self.out, "nowhere", "my-potato-db.v2"))
        fields = paths.parse_results_folder(folder)
        self.assertIsNotNone(fields, folder)
        self.assertEqual(fields["kind"], "RUN")
        self.assertEqual(fields["database"], "my_potato_db.v2")
        self.assertEqual(fields["sample"], "field_sample_12")
        self.assertEqual(fields["id"], recorded["run_id"][:6])
        # The manifest in that folder says the run failed, and why.
        self.assertEqual(recorded["status"], "failed")
        self.assertEqual(recorded["error"], str(error))
        self.assertIn("no catalogue found", recorded["error"])
        self.assertEqual(recorded["manifest_version"], "1.3")
        self.assertEqual(recorded["results_folder"], {
            "name": folder, "pattern": paths.FOLDER_PATTERN, "kind": "RUN", "fields": fields})
        self.assertEqual(recorded["catalogue"], {})
        self.assertEqual(recorded["inputs"][0]["role"], "R1")
        self.assertIs(recorded["constraints"]["confirmation_required"], True)
        # Resources are filled on a failed run as on a completed one.
        self.assertEqual(recorded["resources"]["threads_requested"], 3)
        self.assertEqual(sorted(recorded["resources"]["peak_memory_mb"]),
                         ["search_programs", "virusmapper"])

    def test_a_trailing_separator_does_not_empty_the_database_field(self):
        folder, _recorded, _error = self.failed_run(
            os.path.join(self.out, "nowhere", "potato-db") + os.sep)
        self.assertEqual(paths.parse_results_folder(folder)["database"], "potato_db")

    def test_a_catalogue_that_is_not_json_falls_back_to_its_directory_name(self):
        broken = os.path.join(self.out, "broken-catalogue")
        os.makedirs(broken)
        with open(os.path.join(broken, "catalogue.json"), "w", encoding="utf-8") as handle:
            handle.write("{ this is not json")
        folder, recorded, _error = self.failed_run(broken, error=(ValueError,))
        fields = paths.parse_results_folder(folder)
        self.assertEqual((fields["kind"], fields["database"]), ("RUN", "broken_catalogue"))
        self.assertEqual(recorded["status"], "failed")

    def test_a_directory_with_no_catalogue_in_it_is_reported_as_before(self):
        empty = os.path.join(self.out, "empty.dir")
        os.makedirs(empty)
        folder, recorded, _error = self.failed_run(empty)
        self.assertEqual(paths.parse_results_folder(folder)["database"], "empty.dir")
        self.assertIn("no catalogue.json", recorded["error"])

    def test_a_failure_after_the_catalogue_loaded_is_named_for_the_catalogue(self):
        """The fallback is only for a catalogue that could not be read at all."""

        def refuse(*_arguments, **_keywords):
            raise RuntimeError("index refused")

        with mock.patch.object(pipeline.index_module, "ensure", refuse):
            folder, recorded, _error = self.failed_run(CATALOGUE, error=(RuntimeError,))
        fields = paths.parse_results_folder(folder)
        self.assertEqual((fields["kind"], fields["database"]), ("TEST", "virusmapper_demo"))
        self.assertEqual(recorded["status"], "failed")
        self.assertEqual(recorded["error"], "index refused")
        self.assertEqual(recorded["catalogue"]["catalogue_id"], "virusmapper-demo")


@unittest.skipUnless(has_blastn(), "BLAST+ not on PATH")
class RunFolderTests(unittest.TestCase):
    """A run on the bundled samples: the folder, the JSON and the manifest agree."""

    @classmethod
    def setUpClass(cls):
        from virusmapper.cli import main

        with contextlib.redirect_stdout(io.StringIO()):
            indexed = main(["db", "index", CATALOGUE])
        if indexed != 0:
            raise unittest.SkipTest("could not build the demo BLAST index")
        cls.out = tempfile.mkdtemp(prefix="vm-results-folder-")
        cls.results = {}
        for name, threads in (("demo_positive", None), ("demo_negative", 2)):
            cls.results[name] = pipeline.run(
                r1=os.path.join(READS, name + "_R1.fastq.gz"),
                r2=os.path.join(READS, name + "_R2.fastq.gz"),
                database=CATALOGUE, output_root=os.path.join(cls.out, name),
                threads=threads,
            )

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.out, ignore_errors=True)

    def on_disk(self, name):
        directory = self.results[name].directory
        (results,) = [entry for entry in os.listdir(directory)
                      if entry.endswith("_results.json")]
        return (os.path.basename(directory), load(os.path.join(directory, results)),
                load(os.path.join(directory, "run_manifest.json")))

    # --- the folder ---------------------------------------------------------

    def test_a_run_on_the_demo_catalogue_writes_into_a_test_folder(self):
        for name in self.results:
            folder, _payload, _manifest = self.on_disk(name)
            self.assertTrue(folder.startswith("results-TEST-" + name), folder)
            self.assertEqual(folders_in(os.path.join(self.out, name)), [folder])
            self.assertFalse(folder.startswith("run_"))

    def test_the_parsed_folder_name_matches_the_json_and_the_manifest(self):
        for name in self.results:
            folder, payload, recorded = self.on_disk(name)
            fields = paths.parse_results_folder(folder)
            self.assertIsNotNone(fields, folder)
            run = payload["run"]

            self.assertEqual(run["results_folder"], folder)
            self.assertEqual(recorded["results_folder"]["name"], folder)
            self.assertEqual(recorded["results_folder"]["pattern"], paths.FOLDER_PATTERN)
            self.assertEqual(recorded["results_folder"]["fields"], fields)

            self.assertEqual(fields["kind"], "TEST")
            self.assertEqual(run["kind"], "TEST")
            self.assertEqual(recorded["results_folder"]["kind"], "TEST")
            self.assertEqual(payload["catalogue"]["catalogue_class"], "demo")

            self.assertEqual(fields["sample"], paths.folder_field(run["sample"], 40))
            self.assertEqual(fields["sample"], name + "_R1")
            self.assertEqual(fields["database"],
                             paths.folder_field(payload["catalogue"]["catalogue_id"], 30))
            self.assertEqual(fields["database"], "virusmapper_demo")
            self.assertEqual(recorded["catalogue"]["catalogue_id"], "virusmapper-demo")

    def test_the_date_and_time_in_the_name_are_the_manifest_s_start(self):
        for name in self.results:
            folder, payload, recorded = self.on_disk(name)
            fields = paths.parse_results_folder(folder)
            self.assertEqual(payload["run"]["started_at"], recorded["started_at"])
            started = datetime.datetime.fromisoformat(recorded["started_at"])
            # An explicit offset, per the data contract, and local wall time.
            self.assertIsNotNone(started.utcoffset())
            self.assertEqual(fields["date"], started.strftime("%Y%m%d"))
            self.assertEqual(fields["time"], started.strftime("%H%M%S"))

    def test_the_run_id_is_unchanged_and_the_name_carries_its_first_six(self):
        for name in self.results:
            folder, payload, recorded = self.on_disk(name)
            run_id = payload["run"]["run_id"]
            self.assertRegex(run_id, r"\A[0-9a-f]{12}\Z")
            self.assertEqual(recorded["run_id"], run_id)
            self.assertEqual(self.results[name].run_id, run_id)
            self.assertEqual(paths.parse_results_folder(folder)["id"], run_id[:6])

    def test_two_runs_of_one_sample_get_two_folders(self):
        again = pipeline.run(
            r1=os.path.join(READS, "demo_negative_R1.fastq.gz"),
            database=CATALOGUE, output_root=os.path.join(self.out, "demo_negative"))
        self.addCleanup(shutil.rmtree, again.directory, ignore_errors=True)
        self.assertNotEqual(again.directory, self.results["demo_negative"].directory)
        self.assertEqual(len(folders_in(os.path.join(self.out, "demo_negative"))), 2)

    # --- the results JSON ---------------------------------------------------

    def test_the_payload_returned_is_the_payload_written(self):
        for name in self.results:
            _folder, payload, _manifest = self.on_disk(name)
            self.assertEqual(payload["run"], self.results[name].payload["run"])

    def test_reads_aligned_is_at_most_the_total(self):
        _folder, payload, _manifest = self.on_disk("demo_positive")
        run = payload["run"]
        self.assertIsInstance(run["reads_aligned"], int)
        self.assertGreater(run["reads_aligned"], 0)
        self.assertLessEqual(run["reads_aligned"], run["total_reads"])
        # No read is counted once per reference: the per-reference totals may
        # add up to more than this, never to less.
        self.assertLessEqual(
            run["reads_aligned"],
            sum(record["reads"]["total"] for record in payload["viruses"]))

    def test_reads_unaligned_is_what_is_left(self):
        for name in self.results:
            run = self.on_disk(name)[1]["run"]
            # No host database in these runs, so nothing was removed as host.
            self.assertIsNone(run["host_subtraction"])
            self.assertEqual(run["reads_unaligned"],
                             run["total_reads"] - run["reads_aligned"])
            self.assertGreaterEqual(run["reads_unaligned"], 0)

    def test_reads_removed_as_host_are_neither_aligned_nor_unaligned(self):
        """total = removed as host + aligned to a reference + unaligned.

        Potato virus X is cast as the host, a device borrowed from
        tests/test_hostfilter.py: half the positive sample is then known to
        be host and never reaches the search.
        """

        import subprocess

        from virusmapper.core import seqio, tools

        work = tempfile.mkdtemp(prefix="vm-host-", dir=self.out)
        fasta = os.path.join(work, "pvx-as-host.fasta")
        with open(fasta, "w", encoding="utf-8") as handle:
            for header, sequence in seqio.read_fasta(os.path.join(CATALOGUE, "sequences.fasta")):
                if header.split()[0] == "NC_011620.1":
                    handle.write(">%s\n%s\n" % (header.split()[0], sequence))
        stem = os.path.join(work, "pvx-as-host")
        subprocess.run([tools.find("makeblastdb").path, "-in", fasta, "-dbtype", "nucl",
                        "-out", stem], check=True, capture_output=True)
        result = pipeline.run(
            r1=os.path.join(READS, "demo_positive_R1.fastq.gz"),
            r2=os.path.join(READS, "demo_positive_R2.fastq.gz"),
            database=CATALOGUE, output_root=os.path.join(work, "out"), host_db=stem,
        )
        run = result.payload["run"]
        # The record says how each of the two searches was shared between
        # processors; no --threads was given, so each had one.
        with open(os.path.join(result.directory, "run_manifest.json"),
                  encoding="utf-8") as handle:
            resources = json.load(handle)["resources"]
        self.assertEqual(resources["threads_shared"], "one processor")
        self.assertEqual(resources["threads_shared_host"], "one processor")
        removed = run["host_subtraction"]["reads_removed"]
        self.assertGreater(removed, 0)
        self.assertEqual(run["reads_unaligned"],
                         run["total_reads"] - removed - run["reads_aligned"])
        self.assertGreaterEqual(run["reads_unaligned"], 0)
        self.assertLessEqual(run["reads_aligned"] + removed, run["total_reads"])
        self.assertLess(run["reads_aligned"],
                        self.results["demo_positive"].payload["run"]["reads_aligned"])

    def test_the_negative_control_has_no_reads_aligned(self):
        run = self.on_disk("demo_negative")[1]["run"]
        self.assertEqual(run["reads_aligned"], 0)
        self.assertEqual(run["reads_unaligned"], run["total_reads"])
        self.assertGreater(run["total_reads"], 0)

    def test_every_record_carries_its_position_bins(self):
        _folder, payload, _manifest = self.on_disk("demo_positive")
        self.assertEqual(len(payload["viruses"]), 2)
        for record in payload["viruses"]:
            bins = record["position_bins"]
            self.assertEqual(len(bins), 100)
            self.assertTrue(all(isinstance(value, int) and value >= 0 for value in bins))
            # The hundred bins sum to reads.unique, the number of retained
            # alignments on this reference (one per non-redundant sequence),
            # not to reads.total, which weights each by its collapsed copies.
            self.assertEqual(sum(bins), record["reads"]["unique"])
            self.assertLessEqual(sum(bins), record["reads"]["total"])
            self.assertEqual(record["evenness"], round(evidence.evenness(bins), 4))

    def test_every_record_carries_what_its_reference_states(self):
        _folder, payload, _manifest = self.on_disk("demo_positive")
        for record in payload["viruses"]:
            self.assertEqual(sorted(record["source"]), ["country", "host", "segment"])
            # The demo catalogue states none of the three for its references.
            self.assertEqual(record["source"],
                             {"host": None, "country": None, "segment": None})

    # --- the manifest -------------------------------------------------------

    def test_the_manifest_is_version_1_3(self):
        for name in self.results:
            recorded = self.on_disk(name)[2]
            self.assertEqual(recorded["manifest_version"], "1.3")
            self.assertEqual(recorded["manifest_version"], manifest.MANIFEST_VERSION)
            self.assertEqual(sorted(recorded["results_folder"]),
                             ["fields", "kind", "name", "pattern"])
            self.assertEqual(sorted(recorded["results_folder"]["fields"]),
                             ["database", "date", "id", "kind", "sample", "time"])

    def test_what_1_1_recorded_is_still_there(self):
        """1.2 and 1.3 add keys: nothing a 1.1 reader used has moved or gone."""

        recorded = self.on_disk("demo_positive")[2]
        for key in ("run_id", "started_at", "finished_at", "status", "virusmapper",
                    "platform", "external_tools", "catalogue", "host_database", "inputs",
                    "parameters", "stages", "ncbi", "outputs", "flags", "error",
                    "constraints"):
            self.assertIn(key, recorded)
        self.assertEqual(recorded["status"], "completed")

    def test_the_manifest_records_the_threads_asked_for(self):
        self.assertIsNone(
            self.on_disk("demo_positive")[2]["resources"]["threads_requested"])
        self.assertEqual(
            self.on_disk("demo_negative")[2]["resources"]["threads_requested"], 2)

    def test_the_manifest_records_peak_memory(self):
        for name in self.results:
            peaks = self.on_disk(name)[2]["resources"]["peak_memory_mb"]
            self.assertEqual(sorted(peaks), ["search_programs", "virusmapper"])
            for value in peaks.values():
                if value is not None:
                    self.assertIsInstance(value, float)
                    self.assertGreater(value, 0.0)
            if os.name == "nt":
                self.assertIsNone(peaks["search_programs"])
            else:
                # blastn ran and was waited for, so there is a figure for it.
                self.assertIsNotNone(peaks["virusmapper"])
                self.assertIsNotNone(peaks["search_programs"])

    # --- the old folders ----------------------------------------------------

    def test_an_old_run_folder_is_still_read_by_report(self):
        """`virusmapper report` reads what a folder holds, not what it is called."""

        from virusmapper.cli import main

        old = os.path.join(self.out, "old", "run_31a6a6739bea")
        shutil.copytree(self.results["demo_positive"].directory, old)
        self.addCleanup(shutil.rmtree, os.path.dirname(old), ignore_errors=True)
        # Put the files back as a build before this change wrote them.
        (results,) = [entry for entry in os.listdir(old) if entry.endswith("_results.json")]
        payload = load(os.path.join(old, results))
        for key in ("results_folder", "kind", "started_at", "reads_aligned",
                    "reads_unaligned"):
            del payload["run"][key]
        for record in payload["viruses"]:
            del record["position_bins"]
            del record["source"]
        with open(os.path.join(old, results), "w", encoding="utf-8") as handle:
            json.dump(payload, handle)
        recorded = load(os.path.join(old, "run_manifest.json"))
        recorded["manifest_version"] = "1.1"
        del recorded["results_folder"]
        del recorded["resources"]
        with open(os.path.join(old, "run_manifest.json"), "w", encoding="utf-8") as handle:
            json.dump(recorded, handle)

        self.assertIsNone(paths.parse_results_folder(os.path.basename(old)))
        printed = io.StringIO()
        with contextlib.redirect_stdout(printed):
            self.assertEqual(main(["report", old]), 0)
        text = printed.getvalue()
        self.assertIn("CLOSEST REFERENCE", text)
        self.assertIn("NC_001616.1", text)
        self.assertIn("run_manifest.json", text)
        as_json = io.StringIO()
        with contextlib.redirect_stdout(as_json):
            self.assertEqual(main(["report", old, "--json"]), 0)
        self.assertEqual(json.loads(as_json.getvalue())["run"]["run_id"],
                         payload["run"]["run_id"])

    def test_a_new_folder_is_read_by_report_too(self):
        from virusmapper.cli import main

        printed = io.StringIO()
        with contextlib.redirect_stdout(printed):
            self.assertEqual(main(["report", self.results["demo_positive"].directory]), 0)
        self.assertIn("NC_011620.1", printed.getvalue())

    def test_the_new_field_names_are_neutral(self):
        """A field says what was counted, never what it means for the plant."""

        _folder, payload, recorded = self.on_disk("demo_positive")
        names = (list(payload["run"]) + list(recorded["resources"])
                 + list(recorded["resources"]["peak_memory_mb"])
                 + list(recorded["results_folder"]) + ["position_bins", "source"])
        for name in names:
            for forbidden in ("infect", "diseas", "positive", "negative", "detect"):
                self.assertNotIn(forbidden, name.lower())


if __name__ == "__main__":
    unittest.main()
