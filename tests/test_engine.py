"""Biology-first tests.

These replace ``tests/test_refactor.py``, which asserted that the Phase 1 split
changed nothing -- including behaviour the audit found to be wrong, such as
``test_complement_does_not_reverse``. Each test here names the defect it pins
shut, so the suite argues for correct behaviour instead of the legacy
behaviour.
"""

import json
import os
import subprocess
import sys
import tempfile
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from virusmapper.core import blast, dedup, evidence, paths, pileup, report, sam, seqio
from virusmapper.core.catalogue import Catalogue, Reference
from virusmapper.core.flags import FlagSet

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
THESIS_DEMO = os.path.join(REPO, "tests", "thesis_demo")
DEMO_FASTA = os.path.join(THESIS_DEMO, "Databases", "viral_refseqs.fasta")
DEMO_TABLE = os.path.join(THESIS_DEMO, "Databases", "database_viral.tsv")
DEMO_R1 = os.path.join(THESIS_DEMO, "testfile_1.fastq")
DEMO_R2 = os.path.join(THESIS_DEMO, "testfile_2.fastq")


def has_blastn():
    from virusmapper.core import tools

    return tools.find("blastn").available and tools.find("makeblastdb").available


def build_demo_database(directory):
    """Index the thesis demonstration set in ``directory`` and return its stem.

    The index is built here, by the BLAST+ on this machine, rather than read
    from the repository. A committed index was read fine by the BLAST+ that
    wrote it and failed on macOS with "File is not an LMDB file": Homebrew's
    BLAST+ links a newer LMDB whose files NCBI's own binaries cannot open, and
    the reverse. An index is derived data and does not travel.
    """

    import shutil

    from virusmapper.core import tools

    shutil.copy(DEMO_FASTA, os.path.join(directory, "viral_refseqs.fasta"))
    shutil.copy(DEMO_TABLE, os.path.join(directory, "database_viral.tsv"))
    stem = os.path.join(directory, "viral_refseqs")
    completed = subprocess.run(
        [tools.find("makeblastdb").path, "-in", stem + ".fasta", "-dbtype", "nucl",
         "-out", stem, "-parse_seqids"],
        capture_output=True, text=True, check=False,
    )
    if completed.returncode != 0:
        raise RuntimeError("makeblastdb failed: " + completed.stderr)
    return stem


class ReverseComplementTests(unittest.TestCase):
    """The legacy collapse used the plain complement, not the reverse complement."""

    def test_reverse_complement_reverses(self):
        self.assertEqual(seqio.reverse_complement("AAGG"), "CCTT")
        self.assertEqual(seqio.reverse_complement("ACGT"), "ACGT")

    def test_opposite_strands_collapse_together(self):
        forward = "AAGGTTCC"
        self.assertEqual(
            seqio.canonical(forward),
            seqio.canonical(seqio.reverse_complement(forward)),
        )

    def test_iupac_codes_do_not_raise(self):
        for sequence in ("ACGTRYSWKMBVDHN", "acgtn", "NNNN"):
            seqio.reverse_complement(sequence)
            seqio.canonical(sequence)

    def test_ambiguity_is_counted(self):
        self.assertEqual(seqio.count_ambiguous("ACGTRYN"), 3)
        self.assertEqual(seqio.count_ambiguous("ACGT"), 0)


class CigarTests(unittest.TestCase):
    """The legacy painter advanced reference and query together on every base."""

    def test_reference_span_excludes_insertions_and_clips(self):
        self.assertEqual(sam.reference_span("10M"), 10)
        self.assertEqual(sam.reference_span("5M2I5M"), 10)
        self.assertEqual(sam.reference_span("5M2D5M"), 12)
        self.assertEqual(sam.reference_span("3S10M2H"), 10)
        self.assertEqual(sam.reference_span("*"), 0)

    def test_insertion_does_not_shift_the_reference_frame(self):
        pairs = list(sam.aligned_pairs("3M2I3M", 1, "AAAGGTTT"))
        self.assertEqual(
            pairs, [(1, "A"), (2, "A"), (3, "A"), (4, "T"), (5, "T"), (6, "T")]
        )

    def test_deletion_advances_the_reference_only(self):
        pairs = list(sam.aligned_pairs("3M2D3M", 1, "AAATTT"))
        self.assertEqual([position for position, _ in pairs], [1, 2, 3, 6, 7, 8])

    def test_soft_clip_consumes_the_query_only(self):
        pairs = list(sam.aligned_pairs("2S3M", 10, "GGAAA"))
        self.assertEqual(pairs, [(10, "A"), (11, "A"), (12, "A")])

    def test_unparsable_cigar_raises(self):
        with self.assertRaises(ValueError):
            sam.parse_cigar("10Z")


class FlagTests(unittest.TestCase):
    """The legacy filter compared the FLAG field to the string "256"."""

    def _sam(self, lines):
        handle = tempfile.NamedTemporaryFile("w", suffix=".sam", delete=False)
        handle.write("@HD\tVN:1.6\n")
        for line in lines:
            handle.write(line + "\n")
        handle.close()
        return handle.name

    def test_combined_secondary_flag_is_excluded(self):
        path = self._sam([
            "SEQ_1\t5\t36.0\t272\tNC_1\t1\t60\t10M\t*\t0\t0\tAAAAAAAAAA\t*",
            "SEQ_2\t5\t36.0\t0\tNC_1\t1\t60\t10M\t*\t0\t0\tAAAAAAAAAA\t*",
        ])
        flags = FlagSet()
        kept = list(sam.read_sam(path, flags=flags))
        os.unlink(path)
        self.assertEqual([alignment.query_id for alignment in kept], ["SEQ_2"])
        self.assertIn("secondary_alignments_excluded", flags)

    def test_supplementary_flag_is_excluded_and_counted(self):
        path = self._sam(["SEQ_1\t1\t36.0\t2048\tNC_1\t1\t60\t10M\t*\t0\t0\tAAAAAAAAAA\t*"])
        flags = FlagSet()
        self.assertEqual(list(sam.read_sam(path, flags=flags)), [])
        os.unlink(path)
        self.assertIn("supplementary_alignments_excluded", flags)

    def test_multiplicity_and_phred_come_off_the_query_name(self):
        path = self._sam(["SEQ_3\t17\t34.5\t0\tNC_1\t4\t60\t5M\t*\t0\t0\tAAAAA\t*"])
        alignment = list(sam.read_sam(path))[0]
        os.unlink(path)
        self.assertEqual(alignment.query_id, "SEQ_3")
        self.assertEqual(alignment.multiplicity, 17)
        self.assertAlmostEqual(alignment.mean_phred, 34.5)
        self.assertEqual(alignment.ref_start, 4)
        self.assertEqual(alignment.ref_end, 8)


class ConsensusTests(unittest.TestCase):
    """A tie used to delete a position and frame-shift everything after it."""

    def _reference(self, sequence="AAAAAAAAAA", topology="linear"):
        return Reference("REF", "test virus", len(sequence), sequence, topology=topology)

    def _hit(self, start, sequence, multiplicity=1):
        return sam.Alignment("q", multiplicity, 40.0, 0, "REF", start, 60,
                             "%dM" % len(sequence), sequence)

    def test_consensus_is_always_reference_length(self):
        column = pileup.Pileup(self._reference())
        column.add(self._hit(1, "AAA"))
        column.add(self._hit(1, "GAA"))
        sequence, ties = column.consensus()
        self.assertEqual(len(sequence), 10)
        self.assertEqual(ties, [1])

    def test_a_tie_becomes_an_iupac_code_not_a_gap(self):
        column = pileup.Pileup(self._reference())
        column.add(self._hit(1, "A"))
        column.add(self._hit(1, "G"))
        sequence, ties = column.consensus()
        self.assertEqual(sequence[0].upper(), "R")
        self.assertEqual(ties, [1])

    def test_many_ties_never_shorten_the_consensus(self):
        column = pileup.Pileup(self._reference())
        column.add(self._hit(1, "AAAAAAAAAA"))
        column.add(self._hit(1, "GGGGGGGGGG"))
        sequence, ties = column.consensus()
        self.assertEqual(len(sequence), 10)
        self.assertEqual(len(ties), 10)

    def test_uncovered_positions_are_n(self):
        column = pileup.Pileup(self._reference())
        column.add(self._hit(1, "AAA", multiplicity=5))
        sequence, _ties = column.consensus()
        self.assertEqual(sequence[3:], "n" * 7)

    def test_breadth_uses_the_reference_length(self):
        column = pileup.Pileup(self._reference())
        column.add(self._hit(1, "AAAAA"))
        self.assertAlmostEqual(column.breadth(), 0.5)

    def test_multiplicity_weights_the_vote(self):
        column = pileup.Pileup(self._reference())
        column.add(self._hit(1, "G", multiplicity=9))
        column.add(self._hit(1, "A", multiplicity=1))
        sequence, ties = column.consensus()
        self.assertEqual(ties, [])
        self.assertEqual(sequence[0], "g")

    def test_reads_past_a_linear_end_are_counted_not_dropped_silently(self):
        column = pileup.Pileup(self._reference())
        column.add(self._hit(9, "AAAAA"))
        self.assertEqual(column.clipped_at_end, 3)

    def test_circular_reference_wraps(self):
        column = pileup.Pileup(self._reference(topology="circular"))
        column.add(self._hit(9, "AAAAA"))
        self.assertEqual(column.clipped_at_end, 0)
        self.assertEqual(column.wrapped, 3)
        self.assertGreater(column.depth[0], 0)


class MetricsTests(unittest.TestCase):
    """The legacy metrics divided by zero on an empty or fully ambiguous scaffold."""

    def test_empty_sequence_does_not_raise(self):
        metrics = pileup.consensus_metrics("")
        self.assertEqual(metrics["length"], 0)
        self.assertIsNone(metrics["identity_percent"])

    def test_all_ambiguous_does_not_raise(self):
        self.assertIsNone(pileup.consensus_metrics("nnnn")["identity_percent"])

    def test_identity_is_over_covered_positions_and_says_so(self):
        metrics = pileup.consensus_metrics("AAaa")
        self.assertEqual(metrics["identity_percent"], 50.0)
        self.assertEqual(metrics["identity_basis"], "covered_positions")

    def test_an_n_is_never_a_match_so_identity_cannot_pass_100(self):
        # "N" stands where the reference itself holds an N. It was counted as
        # a match and not as covered, which gave 150 percent here.
        metrics = pileup.consensus_metrics("AANn")
        self.assertEqual(metrics["covered"], 2)
        self.assertEqual(metrics["identity_percent"], 100.0)


class UnevenCoverageFlagTests(unittest.TestCase):
    """The flag and the check use the same floor, the one the run was given."""

    def flags_at(self, **overrides):
        from virusmapper.core import sam
        from virusmapper.core.catalogue import Reference
        from virusmapper.core.flags import FlagSet

        reference = Reference("REF", "test virus", 200, "A" * 200)
        column = pileup.Pileup(reference)
        for start, multiplicity in ((1, 1), (3, 5), (121, 1)):
            column.add(sam.Alignment("q", multiplicity, 40.0, 0, "REF", start, 60,
                                     "20M", "A" * 20))
        consensus, ties = column.consensus()
        raised = FlagSet()
        record = evidence.build_record(reference, column, consensus, ties, [100.0] * 3,
                                       [1e-30] * 3, 1000,
                                       evidence.Thresholds(**overrides), raised)
        return record["evenness"], "ref_uneven_coverage" in raised

    def test_the_default_floor_raises_it_for_coverage_in_two_places(self):
        evenness_value, flagged = self.flags_at()
        self.assertLess(evenness_value, 0.5)
        self.assertTrue(flagged)

    def test_a_lower_floor_that_the_record_meets_does_not_raise_it(self):
        evenness_value, flagged = self.flags_at(min_evenness=0.2)
        self.assertGreater(evenness_value, 0.2)
        self.assertFalse(flagged)

    def test_a_higher_floor_that_the_record_misses_raises_it(self):
        _evenness, flagged = self.flags_at(min_evenness=0.9)
        self.assertTrue(flagged)

    def test_trim_removes_only_terminal_ambiguity(self):
        self.assertEqual(pileup.trim_terminal_ambiguous("nnAGCnnTnn"), "AGCnnT")


class EvidenceTests(unittest.TestCase):
    """The published statistics, Gutierrez et al. 2021 section 2.4."""

    def test_uniform_coverage_gives_evenness_one_and_no_dispersion(self):
        counts = [10] * evidence.BIN_COUNT
        self.assertAlmostEqual(evidence.evenness(counts), 1.0, places=9)
        self.assertLess(evidence.dispersion(counts), 1.5)

    def test_a_single_spike_gives_evenness_zero(self):
        counts = [0] * evidence.BIN_COUNT
        counts[0] = 1000
        self.assertAlmostEqual(evidence.evenness(counts), 0.0, places=9)
        self.assertGreater(evidence.dispersion(counts), 10.0)

    def test_confidence_saturates_for_uniform_and_vanishes_for_a_spike(self):
        counts = [10] * evidence.BIN_COUNT
        self.assertGreater(
            evidence.confidence_percent(evidence.evenness(counts),
                                        evidence.dispersion(counts)), 99.0)
        spike = [0] * evidence.BIN_COUNT
        spike[0] = 1000
        self.assertLess(
            evidence.confidence_percent(evidence.evenness(spike),
                                        evidence.dispersion(spike)), 1.0)

    def test_empty_input_is_zero_not_an_error(self):
        self.assertEqual(evidence.evenness([0] * evidence.BIN_COUNT), 0.0)
        self.assertEqual(evidence.dispersion([0] * evidence.BIN_COUNT), 0.0)

    def test_the_statistic_is_never_named_probability(self):
        self.assertIn("logistic", evidence.CONFIDENCE_BASIS)
        self.assertNotIn("probability", evidence.CONFIDENCE_BASIS)

    def test_bins_follow_the_published_relative_position(self):
        self.assertEqual(evidence.position_bins([500.0], 1000)[50], 1)
        self.assertEqual(
            evidence.position_bins([1000.0], 1000)[evidence.BIN_COUNT - 1], 1
        )


class ThresholdTests(unittest.TestCase):
    def test_defaults_are_not_recorded_as_overrides(self):
        thresholds = evidence.Thresholds(
            min_breadth=evidence.Thresholds.DEFAULTS["min_breadth"]
        )
        self.assertEqual(thresholds.overridden, [])

    def test_an_override_is_recorded_for_the_report(self):
        thresholds = evidence.Thresholds(min_breadth=0.2)
        self.assertEqual(len(thresholds.overridden), 1)
        self.assertEqual(thresholds["min_breadth"], 0.2)
        self.assertIn("min_breadth", thresholds.warning()[0])

    def test_unknown_threshold_is_rejected(self):
        with self.assertRaises(KeyError):
            evidence.Thresholds(nonsense=1)


class CatalogueTests(unittest.TestCase):
    """The legacy table returned None for an unknown accession, which crashed."""

    def test_unknown_accession_raises_a_useful_error(self):
        catalogue = Catalogue([Reference("A", "a", 3, "ACG")])
        with self.assertRaises(KeyError) as caught:
            catalogue.get("B")
        self.assertIn("out of step", str(caught.exception))

    def test_reconcile_names_the_missing_accessions(self):
        catalogue = Catalogue([Reference("A", "a", 3, "ACG")])
        self.assertEqual(catalogue.reconcile(["A", "B", "C"]), ["B", "C"])

    def test_legacy_table_loads_and_is_marked_unversioned(self):
        catalogue = Catalogue.load_legacy_tsv(DEMO_TABLE)
        self.assertEqual(len(catalogue), 2)
        self.assertIsNone(catalogue.metadata["version"])
        self.assertIsNone(catalogue.metadata["ictv_msl"])
        self.assertEqual(catalogue.verify_lengths(), [])

    def test_partial_records_are_marked_as_demo_slices(self):
        catalogue = Catalogue.load_legacy_tsv(DEMO_TABLE)
        self.assertTrue(catalogue.get("NC_001616.1").is_demo_slice)

    def test_a_short_row_is_rejected(self):
        handle = tempfile.NamedTemporaryFile("w", suffix=".tsv", delete=False)
        handle.write("A\tonly\ttwo\n")
        handle.close()
        with self.assertRaises(ValueError):
            Catalogue.load_legacy_tsv(handle.name)
        os.unlink(handle.name)


class BlastTests(unittest.TestCase):
    def test_accession_prefixes_are_stripped(self):
        self.assertEqual(blast.normalize_accession("ref|NC_001616.1|"), "NC_001616.1")
        self.assertEqual(blast.normalize_accession("NC_001616.1"), "NC_001616.1")

    def test_a_plain_identifier_is_untouched(self):
        self.assertEqual(blast.normalize_accession("my_contig_7"), "my_contig_7")

    def test_subject_gap_does_not_advance_the_reference(self):
        hit = blast.BlastHit(subject_start=5, subject_end=10, multiplicity=1,
                             query_aligned="AC-GTT", subject_aligned="ACGGTT")
        self.assertEqual([p for p, _b in hit.aligned_pairs()], [5, 6, 7, 8, 9, 10])

    def test_minus_strand_bases_are_expressed_on_the_reference_strand(self):
        # BLAST reports sstart > send for a reverse hit and writes both aligned
        # strings in the query's orientation, so sseq is the reverse complement
        # of the reference region. Without complementing the query base, every
        # read from the reverse strand is painted as its own complement.
        hit = blast.BlastHit(subject_start=4, subject_end=1, multiplicity=1,
                             query_aligned="ACGT", subject_aligned="ACGT")
        self.assertEqual(list(hit.aligned_pairs()),
                         [(4, "T"), (3, "G"), (2, "C"), (1, "A")])

    def test_plus_strand_bases_are_left_alone(self):
        hit = blast.BlastHit(subject_start=1, subject_end=4, multiplicity=1,
                             query_aligned="ACGT", subject_aligned="ACGT")
        self.assertEqual(list(hit.aligned_pairs()),
                         [(1, "A"), (2, "C"), (3, "G"), (4, "T")])

    def test_both_strands_of_one_locus_agree_on_the_consensus(self):
        # The regression the read simulator exposed: a plus hit and the matching
        # minus hit must vote for the same base, not for complementary bases.
        reference = Reference("REF", "r", 4, "ACGT")
        column = pileup.Pileup(reference)
        column.add(blast.BlastHit(subject_start=1, subject_end=4, multiplicity=1,
                                  query_aligned="ACGT", subject_aligned="ACGT"))
        column.add(blast.BlastHit(subject_start=4, subject_end=1, multiplicity=1,
                                  query_aligned="ACGT", subject_aligned="ACGT"))
        sequence, ties = column.consensus()
        self.assertEqual(ties, [])
        self.assertEqual(sequence, "ACGT")

    def test_query_gap_yields_a_deletion_at_that_reference_base(self):
        hit = blast.BlastHit(subject_start=1, subject_end=4, multiplicity=1,
                             query_aligned="A-GT", subject_aligned="ACGT")
        self.assertEqual(list(hit.aligned_pairs())[1], (2, "-"))

    def test_the_search_uses_the_calibrated_dc_megablast_parameters(self):
        argv = blast.DiscontiguousMegablast("db").argv("q.fa", "out.tsv")
        self.assertIn("dc-megablast", argv)
        self.assertIn("coding_and_optimal", argv)
        # 21, matching the group's own virusBLAST, so a run stays comparable
        # with the published results. The paper gives the range 18-21.
        self.assertEqual(argv[argv.index("-template_length") + 1], "21")


class DedupTests(unittest.TestCase):
    def _fastq(self, records):
        handle = tempfile.NamedTemporaryFile("w", suffix=".fastq", delete=False)
        for index, (sequence, quality) in enumerate(records):
            handle.write("@r%d\n%s\n+\n%s\n" % (index, sequence, quality))
        handle.close()
        return handle.name

    def test_output_is_overwritten_not_appended(self):
        path = self._fastq([("ACGTACGTAC", "IIIIIIIIII")])
        out = os.path.join(tempfile.mkdtemp(), "nr.fasta")
        dedup.collapse([path], out)
        dedup.collapse([path], out)
        with open(out) as handle:
            self.assertEqual(handle.read().count(">"), 1)
        os.unlink(path)

    def test_reverse_complement_duplicates_collapse(self):
        forward = "AAGGTTCCAA"
        path = self._fastq([(forward, "I" * 10),
                            (seqio.reverse_complement(forward), "I" * 10)])
        out = os.path.join(tempfile.mkdtemp(), "nr.fasta")
        collapsed, written = dedup.collapse([path], out)
        os.unlink(path)
        self.assertEqual(collapsed.total_reads, 2)
        self.assertEqual(written, 1)

    def test_mate_count_mismatch_is_flagged(self):
        one = self._fastq([("ACGTACGTAC", "IIIIIIIIII")])
        two = self._fastq([("ACGTACGTAC", "IIIIIIIIII"), ("TTTTTTTTTT", "IIIIIIIIII")])
        flags = FlagSet()
        out = os.path.join(tempfile.mkdtemp(), "nr.fasta")
        dedup.collapse([one, two], out, flags=flags)
        os.unlink(one)
        os.unlink(two)
        self.assertIn("input_mate_mismatch", flags)

    def test_ranking_is_deterministic(self):
        path = self._fastq([("AAAAAAAAAA", "I" * 10)] * 3 + [("CCCCCCCCCC", "I" * 10)] * 3)
        out = os.path.join(tempfile.mkdtemp(), "nr.fasta")
        first, _ = dedup.collapse([path], out)
        second, _ = dedup.collapse([path], out)
        os.unlink(path)
        self.assertEqual(first.ranked(), second.ranked())

    def test_truncated_record_raises(self):
        handle = tempfile.NamedTemporaryFile("w", suffix=".fastq", delete=False)
        handle.write("@r0\nACGT\n+\n")
        handle.close()
        with self.assertRaises(ValueError):
            list(seqio.read_fastq(handle.name))
        os.unlink(handle.name)


class ReportTests(unittest.TestCase):
    def test_header_fields_are_sanitized(self):
        self.assertEqual(report.sanitize_header_field("Potato virus Y"), "Potato_virus_Y")
        self.assertEqual(report.sanitize_header_field("a\tb\nc"), "a_b_c")
        self.assertEqual(report.sanitize_header_field(None), "NA")

    def test_filenames_are_sanitized(self):
        self.assertEqual(report.sanitize_filename("../../etc/passwd"), "etc_passwd")


class PathTests(unittest.TestCase):
    """The install directory is no longer the output directory."""

    def test_output_root_is_not_inside_the_install_root(self):
        install = os.path.abspath(paths.install_root())
        output = os.path.abspath(paths.default_output_root())
        self.assertFalse(output.startswith(install + os.sep))

    def test_unwritable_directory_gives_an_actionable_error(self):
        # A directory cannot be created underneath a regular file on any
        # operating system. The first version of this test used /proc, which on
        # Windows is simply C:\proc: the call succeeded, the test failed, and it
        # left an empty folder behind on the machine it ran on.
        with tempfile.TemporaryDirectory(prefix="vm-unwritable-") as work:
            blocker = os.path.join(work, "a-file-not-a-folder")
            with open(blocker, "w") as handle:
                handle.write("x")
            with self.assertRaises(OSError) as caught:
                paths.ensure_writable(os.path.join(blocker, "results"))
            self.assertIn("--out", str(caught.exception))
            self.assertEqual(os.listdir(work), ["a-file-not-a-folder"])


class CliTests(unittest.TestCase):
    def test_help_lists_run_and_doctor(self):
        from virusmapper.cli import build_parser

        text = build_parser().format_help()
        self.assertIn("run", text)
        self.assertIn("doctor", text)

    def test_doctor_runs(self):
        from virusmapper.cli import main

        self.assertIn(main(["doctor", "--json"]), (0, 1))

    def test_module_entry_point(self):
        completed = subprocess.run(
            [sys.executable, "-m", "virusmapper", "--version"],
            cwd=REPO, capture_output=True, text=True,
        )
        self.assertEqual(completed.returncode, 0)
        # The version line that opens every command: "VirusMAPPER 2.0, v2.0.0".
        from virusmapper import DISPLAY_NAME, __version__

        self.assertEqual(completed.stdout.strip(), "%s, v%s" % (DISPLAY_NAME, __version__))


class EngineHasNoUiImportTests(unittest.TestCase):
    """The engine must stay importable without tkinter."""

    def test_core_imports_no_ui_toolkit(self):
        completed = subprocess.run(
            [sys.executable, "-c",
             "import sys;"
             "sys.modules['tkinter']=None;"
             "import virusmapper.core.pipeline;"
             "assert 'tkinter' not in [m for m in sys.modules if m and 'tkinter' in m "
             "and sys.modules[m] is not None];"
             "print('clean')"],
            cwd=REPO, capture_output=True, text=True,
        )
        self.assertEqual(completed.returncode, 0, completed.stderr)
        self.assertIn("clean", completed.stdout)


@unittest.skipUnless(has_blastn() and os.path.isfile(DEMO_R1),
                     "blastn or the demo data is unavailable")
class IntegrationTests(unittest.TestCase):
    """End to end over the demo files shipped with the repository."""

    @classmethod
    def setUpClass(cls):
        from virusmapper.core import pipeline

        cls.directory = tempfile.mkdtemp(prefix="vm-integration-")
        cls.database = build_demo_database(tempfile.mkdtemp(prefix="vm-demo-db-"))
        cls.result = pipeline.run(
            r1=DEMO_R1, r2=DEMO_R2, database=cls.database, output_root=cls.directory,
        )

    def test_both_demo_viruses_are_reported(self):
        found = {record["reference"] for record in self.result.payload["viruses"]}
        self.assertEqual(found, {"NC_001616.1", "NC_011620.1"})

    def test_nothing_is_called_detected_on_thirteen_reads(self):
        # The demo set is far below the depth and read floors. Calling it
        # "detected" would be the false confidence the audit found.
        for record in self.result.payload["viruses"]:
            self.assertEqual(record["call"], "weak")
            self.assertIn("ref_low_depth", record["flags"])

    def test_consensus_matches_the_reference_length(self):
        for record in self.result.payload["viruses"]:
            self.assertEqual(record["consensus"]["called_positions"],
                             record["consensus"]["reference_length"])

    def test_manifest_records_tools_catalogue_and_parameters(self):
        with open(os.path.join(self.result.directory, "run_manifest.json")) as handle:
            manifest = json.load(handle)
        self.assertEqual(manifest["status"], "completed")
        self.assertTrue(manifest["external_tools"])
        self.assertTrue(manifest["catalogue"])
        self.assertEqual(manifest["parameters"]["overridden"], [])
        self.assertTrue(manifest["outputs"])

    def test_every_output_is_checksummed(self):
        for output in self.result.manifest["outputs"]:
            self.assertTrue(output["sha256"].startswith("sha256:"))

    def test_confirmation_is_required_and_cannot_be_absent(self):
        self.assertTrue(self.result.payload["confirmation_required"])
        for record in self.result.payload["viruses"]:
            self.assertTrue(record["confirmation_required"])

    def test_demo_slices_are_marked_as_such(self):
        for record in self.result.payload["viruses"]:
            self.assertTrue(record["is_demo_slice"])

    def test_a_failed_run_still_writes_a_manifest(self):
        from virusmapper.core import pipeline

        with self.assertRaises((FileNotFoundError, KeyError, ValueError, OSError)):
            pipeline.run(r1=DEMO_R1, database="/nonexistent/db",
                         output_root=self.directory)
        statuses = []
        for root, _dirs, files in os.walk(self.directory):
            if "run_manifest.json" in files:
                with open(os.path.join(root, "run_manifest.json")) as handle:
                    statuses.append(json.load(handle)["status"])
        self.assertIn("failed", statuses)


if __name__ == "__main__":
    unittest.main()
