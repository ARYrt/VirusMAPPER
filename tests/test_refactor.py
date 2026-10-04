"""Behavior checks for the split VirusMAPPER pipeline."""

import gzip
import os
import tempfile
import unittest
from unittest import mock

os.environ.setdefault("MPLBACKEND", "Agg")

from virusmapper.alignment import AlignmentMonitor, BlastnAligner
from virusmapper.config import AppConfig
from virusmapper.fastq import FastqInput
from virusmapper.references import ReferenceCatalog
from virusmapper.scaffold import ScaffoldCoder, ScaffoldSequence
from virusmapper.sequences import (
    NonRedundantSequenceBuilder,
    complement,
    group_by_key,
)
from virusmapper.state import PipelineState


class SilentProgress:
    def __init__(self):
        self.messages = []

    def status(self, text):
        self.messages.append(text)

    def pump(self):
        pass

    def pump_idle(self):
        pass


def _write(path, text, gz=False):
    if gz:
        with gzip.open(path, "wt") as handle:
            handle.write(text)
    else:
        with open(path, "w") as handle:
            handle.write(text)


class SequenceTests(unittest.TestCase):
    def test_complement_does_not_reverse(self):
        self.assertEqual(complement("ACGTN"), "TGCAN")

    def test_group_by_key_keeps_insertion_order(self):
        grouped = {}
        group_by_key([("AC", 2), ("CC", 1)], grouped)
        self.assertEqual(list(grouped), ["AC", "CC"])
        self.assertEqual(grouped["AC"], [2])

    def test_collapse_complements_and_ranks_by_multiplicity(self):
        fastq = "@r1\nAC\n+\nII\n@r2\nTG\n+\nII\n@r3\nGG\n+\nKK\n"
        with tempfile.TemporaryDirectory() as tmp:
            config = AppConfig(tmp)
            config.ensure_results_dir()
            source = os.path.join(tmp, "sample.fastq")
            _write(source, fastq)
            state = PipelineState()
            fasta = NonRedundantSequenceBuilder(config, state).build(
                source, "", SilentProgress()
            )
            self.assertEqual(state.name_main, "sample")
            self.assertTrue(state.path_to_sr.endswith("Results_sample"))
            with open(fasta) as handle:
                self.assertEqual(
                    handle.read(),
                    ">SEQ_1\t2\t40.0\nAC\n\n>SEQ_2\t1\t42.0\nCC\n\n",
                )

    def test_paired_and_gzip_reads_share_one_collapse(self):
        with tempfile.TemporaryDirectory() as tmp:
            config = AppConfig(tmp)
            config.ensure_results_dir()
            first = os.path.join(tmp, "sample.fastq.gz")
            second = os.path.join(tmp, "sample_2.fastq.gz")
            _write(first, "@r1\nAC\n+\nII\n", gz=True)
            _write(second, "@r2\nTG\n+\nII\n", gz=True)
            state = PipelineState()
            fasta = NonRedundantSequenceBuilder(config, state).build(
                first, second, SilentProgress()
            )
            with open(fasta) as handle:
                self.assertEqual(handle.read(), ">SEQ_1\t2\t40.0\nAC\n\n")


class FastqInputTests(unittest.TestCase):
    def test_gzip_flag_follows_the_primary_file_only(self):
        source = FastqInput("/data/sample.fastq.gz", "/data/mate.fastq")
        self.assertTrue(source.gzipped)
        self.assertEqual(source.paths, ["/data/sample.fastq.gz", "/data/mate.fastq"])
        self.assertEqual(source.sample_name, "sample")

    def test_single_end_skips_an_empty_mate(self):
        source = FastqInput("/data/reads.fq", "")
        self.assertFalse(source.gzipped)
        self.assertEqual(source.paths, ["/data/reads.fq"])


class ConfigTests(unittest.TestCase):
    def test_install_root_is_the_repository(self):
        config = AppConfig.from_install()
        self.assertEqual(config.root, os.path.dirname(os.path.dirname(os.path.realpath(__file__))))
        self.assertTrue(config.magicblast_sam.endswith(os.path.join("Results", "magicblast_out.sam")))
        self.assertEqual(config.COVERAGE_FRACTION, 0.1)

    def test_absolute_sample_directory_drops_the_results_prefix(self):
        config = AppConfig("/opt/virusmapper")
        sample = "/opt/virusmapper/Results/Results_sample"
        path = config.under_results(sample, "sample_nr.fasta")
        self.assertEqual(path, sample + "/sample_nr.fasta")


class ScaffoldTests(unittest.TestCase):
    def test_translate_uses_uppercase_reference_bases_for_matches(self):
        encoded = ScaffoldCoder.translate([1, 2, 3, 0, 9], "acgt")
        self.assertEqual(encoded, "Aatn-")

    def test_trim_and_metrics(self):
        self.assertEqual(ScaffoldSequence.trim_terminal_ambiguous("nnACTnn"), "ACT")
        self.assertEqual(ScaffoldSequence.trim_terminal_ambiguous("ACT"), "ACT")
        metrics = ScaffoldSequence.metrics("ACgtn")
        self.assertEqual(metrics["length"], 5)
        self.assertEqual(metrics["coverage"], 80)
        self.assertEqual(metrics["identity"], 50)


class AlignmentHelperTests(unittest.TestCase):
    def test_blast_table_parser_keeps_the_earliest_subject_start(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "blast.txt")
            _write(
                path,
                "Query_1 1 ACGT 4\n"
                "Subject_1 10 ACGT 13\n"
                "Query_1 5 TT 6\n"
                "Subject_1 20 .. 21\n",
            )
            subject, query, start = BlastnAligner._parse(path)
            self.assertEqual(query, "ACGTTT")
            self.assertEqual(subject, "ACGT..")
            self.assertEqual(start, 10)

    def test_monitor_marks_a_quiet_sam_file_finished(self):
        with tempfile.TemporaryDirectory() as tmp:
            config = AppConfig(tmp)
            config.ensure_results_dir()
            with open(config.magicblast_sam, "w") as handle:
                handle.write("@HD\n")
            state = PipelineState()
            monitor = AlignmentMonitor(config, state)
            for _ in range(41):
                monitor.poll()
            self.assertEqual(state.check_mb_proc, 3)
            self.assertEqual(state.ver, 3)

    def test_monitor_finishes_when_magicblast_exits(self):
        with tempfile.TemporaryDirectory() as tmp:
            config = AppConfig(tmp)
            config.ensure_results_dir()
            with open(config.magicblast_sam, "w") as handle:
                handle.write("@HD\n")
            state = PipelineState()
            state.ver = 1

            class Finished:
                def poll(self):
                    return 0

            state.magicblast_process = Finished()
            AlignmentMonitor(config, state).poll()
            self.assertEqual(state.ver, 3)


class ReferenceCatalogTests(unittest.TestCase):
    def test_load_indexes_accession_columns(self):
        row = "\t".join(
            [
                "NC_1",
                "Potato virus",
                "Potyviridae",
                "Potyvirus",
                "123",
                "6",
                "plant",
                "iso",
                "Colombia",
                "RNA",
                "complete",
                "45",
                "ACGTAA",
            ]
        )
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "database_viral.tsv")
            _write(path, row + "\n")
            catalog = ReferenceCatalog.load(path)
        self.assertEqual(catalog.sequence["NC_1"], "ACGTAA")
        self.assertEqual(catalog.length["NC_1"], 6)
        self.assertEqual(catalog.family["NC_1"], "Potyviridae")
        self.assertEqual(catalog.country["NC_1"], "Colombia")


class ShortSamAndAssemblyTests(unittest.TestCase):
    def _catalog(self, directory, length, sequence):
        row = "\t".join(
            [
                "NC_1",
                "Virus X",
                "Fam",
                "Genus",
                "1",
                str(length),
                "plant",
                "iso",
                "Colombia",
                "RNA",
                "complete",
                "50",
                sequence,
            ]
        )
        path = os.path.join(directory, "database_viral.tsv")
        _write(path, row + "\n")
        return path

    def _sam_row(self, read_id, multiplicity, phred, flag, position, read):
        fields = ["x"] * 12
        fields[0] = read_id
        fields[1] = str(multiplicity)
        fields[2] = str(phred)
        fields[3] = str(flag)
        fields[4] = "NC_1"
        fields[5] = str(position)
        fields[11] = read
        return "\t".join(fields)

    def test_filter_drops_headers_secondary_hits_and_low_phred(self):
        from virusmapper.sam import ShortSamFilter

        with tempfile.TemporaryDirectory() as tmp:
            magic = os.path.join(tmp, "magicblast_out.sam")
            short = os.path.join(tmp, "short_sam.tsv")
            _write(
                magic,
                "\n".join(
                    [
                        "@HD\tVN:1.0",
                        self._sam_row("keep", 2, 31, 0, 1, "AC"),
                        self._sam_row("secondary", 2, 40, 256, 1, "AC"),
                        self._sam_row("low", 2, 30, 0, 1, "AC"),
                    ]
                )
                + "\n",
            )
            ShortSamFilter().write(magic, short)
            with open(short) as handle:
                self.assertEqual(handle.read(), "keep\t2\t31\tNC_1\t1\tAC\n")

    def test_consensus_writes_scaffold_when_coverage_clears_the_threshold(self):
        from virusmapper.sam import SamProcessor

        with tempfile.TemporaryDirectory() as tmp:
            config = AppConfig(tmp)
            config.ensure_results_dir()
            length = 30
            config.database_table = self._catalog(tmp, length, "A" * length)
            sample_dir = os.path.join(config.results_dir, "Results_sample")
            os.mkdir(sample_dir)
            _write(
                config.magicblast_sam,
                "@HD\tVN:1.0\n"
                + self._sam_row("r1", 2, 40, 0, 1, "A" * 25)
                + "\n"
                + self._sam_row("r2", 3, 36, 0, 1, "A" * 25)
                + "\n",
            )
            state = PipelineState()
            state.name_main = "sample"
            state.path_to_sr = sample_dir
            notes = []
            processor = SamProcessor(config, state, SilentProgress(), notes.append)
            processor.blast.align = lambda subject_id, subject_seq, read: (
                "." * 25,
                "A" * 25,
                1,
            )
            with mock.patch("virusmapper.sam.time.sleep"):
                processor.process()
                processor.process()

            self.assertEqual(notes, [])
            self.assertEqual(state.pros, 3)
            consensus, summary = (
                os.path.join(sample_dir, "sample_mapping_assembly.fasta"),
                os.path.join(sample_dir, "sample_summary.tsv"),
            )
            with open(consensus) as handle:
                text = handle.read()
            self.assertIn("#Reads: 5", text)
            self.assertIn("Phred: 38.0", text)
            self.assertIn("Scaffold length(Coverage): 25(100%)", text)
            self.assertIn("Avg. Identity: 100%", text)
            self.assertIn("A" * 25, text)
            self.assertEqual(text.count(">NC_1"), 1)
            with open(summary) as handle:
                self.assertEqual(
                    handle.read().strip(),
                    "Virus X [NC_1]\t30\t25 (100%)\t100%\t5",
                )
            self.assertTrue(os.path.isfile(os.path.join(sample_dir, "sample_NC_1.png")))
            self.assertTrue(os.path.isfile(os.path.join(sample_dir, "sample_summary.png")))

    def test_header_only_alignment_reports_no_similarity(self):
        from virusmapper.sam import SamProcessor

        with tempfile.TemporaryDirectory() as tmp:
            config = AppConfig(tmp)
            config.ensure_results_dir()
            config.database_table = self._catalog(tmp, 4, "AAAA")
            _write(config.magicblast_sam, "@HD\tVN:1.0\n")
            state = PipelineState()
            state.name_main = "sample"
            state.path_to_sr = config.results_dir
            notes = []
            processor = SamProcessor(
                config, state, SilentProgress(), lambda: notes.append("called")
            )
            processor.process()
            self.assertEqual(notes, ["called"])
            self.assertEqual(state.pros, 0)


class WorkflowTests(unittest.TestCase):
    def test_start_collapses_reads_then_launches_magicblast(self):
        from virusmapper.workflow import AnalysisWorkflow

        with tempfile.TemporaryDirectory() as tmp:
            config = AppConfig(tmp)
            config.ensure_results_dir()
            fastq = os.path.join(tmp, "sample.fastq")
            _write(fastq, "@r1\nAC\n+\nII\n")
            state = PipelineState()

            class FakeRoot:
                def update_idletasks(self):
                    self.updated = True

            class FakeUI:
                root = FakeRoot()
                route_file1 = fastq
                route_file2 = ""

                def warn_no_similarity(self):
                    pass

            ui = FakeUI()
            workflow = AnalysisWorkflow(ui, config, state, SilentProgress())
            with mock.patch("virusmapper.alignment.subprocess.Popen") as popen:
                with mock.patch("virusmapper.alignment.time.sleep"):
                    workflow.start()
            self.assertTrue(ui.root.updated)
            self.assertEqual(state.ver, 1)
            self.assertEqual(state.name_main, "sample")
            popen.assert_called_once()
            argv = popen.call_args.args[0]
            self.assertEqual(argv[0], "magicblast")
            query = argv[argv.index("-query") + 1]
            self.assertTrue(
                query.endswith(os.path.join("Results_sample", "sample_nr.fasta"))
            )
            self.assertFalse(popen.call_args.kwargs.get("shell", True))


class InterfaceTests(unittest.TestCase):
    def test_tabs_read_layout_and_file_selection(self):
        from tkinter import Tk

        from virusmapper.ui import VirusMapperUI

        with tempfile.TemporaryDirectory() as tmp:
            root = Tk()
            try:
                ui = VirusMapperUI(root, AppConfig(tmp), PipelineState())
                self.assertEqual(root.title(), "VirusMAPPER")
                tabs = [ui.tab_control.tab(index, "text") for index in range(3)]
                self.assertEqual(tabs, ["Home", "RNA-seq aligner", "About us"])
                self.assertEqual(str(ui.btn_1.cget("state")), "disabled")
                self.assertEqual(str(ui.btn_3.cget("state")), "disabled")

                ui.select_layout(1)
                self.assertEqual(str(ui.btn_1.cget("state")), "normal")
                self.assertEqual(str(ui.btn_2.cget("state")), "disabled")
                ui.select_layout(2)
                self.assertEqual(str(ui.btn_1.cget("state")), "normal")
                self.assertEqual(str(ui.btn_2.cget("state")), "normal")

                with mock.patch(
                    "virusmapper.ui.filedialog.askopenfilename",
                    return_value="/data/sample.fastq",
                ):
                    ui.open_query()
                self.assertEqual(ui.lbl1.cget("text"), "sample.fastq")
                self.assertEqual(str(ui.btn_3.cget("state")), "normal")

                ui.lbl1.config(text="")
                with mock.patch("tkinter.messagebox.showerror") as show_error:
                    ui.process()
                show_error.assert_called_once_with("Error", "No files")

                ui.lbl1.config(text="sample.fastq")
                ui.value = 2
                ui.route_file2 = ""
                with mock.patch("tkinter.messagebox.showerror") as show_error:
                    ui.process()
                show_error.assert_called_once_with("Error", "Select both files")
                self.assertFalse(hasattr(ui, "progress"))
            finally:
                root.destroy()


class EntryPointTests(unittest.TestCase):
    def test_script_exposes_package_main(self):
        import VirusMAPPER
        import virusmapper.app as app

        self.assertIs(VirusMAPPER.main, app.main)


if __name__ == "__main__":
    unittest.main()
