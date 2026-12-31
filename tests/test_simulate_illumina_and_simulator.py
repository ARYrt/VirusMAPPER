from __future__ import annotations

import io
import random
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from virusmapper.simulate.config import SimulationConfig
from virusmapper.simulate.illumina import FastqRecord, FastqWriter, HeaderFactory, PairedReadBuilder
from virusmapper.simulate.quality_model import QualityModel
from virusmapper.simulate.sampler import ReadPair
from virusmapper.simulate.simulator import ReadSimulator


class FastqWriterTests(unittest.TestCase):
    """Writer emits four lines per record and opens the file once."""

    def test_n_pairs_write_4n_lines_per_file_opened_once(self) -> None:
        records = [
            FastqRecord("h1", "ACGT", "IIII"),
            FastqRecord("h2", "TGCA", "JJJJ"),
        ]
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "out.fastq"
            real_open = Path.open
            calls: list[str] = []

            def spy(self, mode="r", *args, **kwargs):
                calls.append(mode)
                return real_open(self, mode, *args, **kwargs)

            with patch.object(Path, "open", spy):
                with FastqWriter(path) as writer:
                    for rec in records:
                        writer.write(rec)
            text = path.read_text().splitlines()
            self.assertEqual(8, len(text))
            self.assertEqual("@h1", text[0])
            self.assertEqual("ACGT", text[1])
            self.assertEqual(["w"], [mode for mode in calls if mode == "w"])


class PairedBuilderTests(unittest.TestCase):
    """R1 and R2 share coordinates but get independent quality strings."""

    def test_r1_and_r2_have_independent_quality(self) -> None:
        builder = PairedReadBuilder(QualityModel(), HeaderFactory())
        pair = ReadPair(forward="A" * 101, reverse="T" * 101, insert_length=225, start=0)
        r1, r2 = builder.build(pair, random.Random(5))
        self.assertNotEqual(r1.quality, r2.quality)
        self.assertTrue(r1.header.endswith("1:N:0:ACGTAC"))
        self.assertTrue(r2.header.endswith("2:N:0:ACGTAC"))
        self.assertEqual(r1.header.split()[0], r2.header.split()[0])

    def test_the_run_named_in_a_header_is_openly_invented(self) -> None:
        r1, _ = HeaderFactory().pair_headers(random.Random(5))
        self.assertTrue(r1.startswith("VMSIM:1:SIMULATED:1:"), r1)


class SimulatorIntegrationTests(unittest.TestCase):
    """End-to-end: skip invalid FASTA, write per-accession R1/R2 files."""

    def test_per_accession_output_and_seed(self) -> None:
        fasta = ">NC_000001.1 toy\n" + ("ACGT" * 80) + "\n>skip_me\nACGNACGT\n"
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            fasta_path = tmp_path / "in.fasta"
            fasta_path.write_text(fasta)
            config = SimulationConfig(
                fasta_path=fasta_path,
                out_dir=tmp_path,
                reads_per_sequence=4,
                start_identity=95,
                end_identity=96,
                seed=42,
            )
            stderr = io.StringIO()
            with patch("sys.stderr", stderr):
                paths = ReadSimulator(config).run()
            self.assertIn("Skipping skip_me", stderr.getvalue())
            names = sorted(p.name for p in paths)
            self.assertEqual(
                ["reads_NC_000001.1_95_R1.fastq", "reads_NC_000001.1_95_R2.fastq"],
                names,
            )
            r1 = paths[0].read_text().splitlines()
            r2 = paths[1].read_text().splitlines()
            self.assertEqual(16, len(r1))
            self.assertEqual(16, len(r2))
            self.assertNotEqual(r1[3], r2[3])
