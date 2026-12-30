from __future__ import annotations

import random
import sys
from pathlib import Path

from virusmapper.simulate.config import SimulationConfig
from virusmapper.simulate.fasta import FastaReader, FastaRecord
from virusmapper.simulate.illumina import (
    FastqWriter,
    HeaderFactory,
    PairedReadBuilder,
    accession_filename_token,
)
from virusmapper.simulate.insert_model import InsertSizeModel
from virusmapper.simulate.mutator import IdentityMutator
from virusmapper.simulate.quality_model import QualityModel
from virusmapper.simulate.sampler import ReadPairSampler
from virusmapper.simulate.sequence import Sequence


class ReadSimulator:
    """Run the steps in order: parse → mutate → sample pairs → write per-accession FASTQ."""

    def __init__(self, config: SimulationConfig) -> None:
        """Check the settings and build the parts the simulation uses."""
        config.validate()
        self.config = config
        self.rng = random.Random(config.seed)
        self.reader = FastaReader()
        self.mutator = IdentityMutator()
        self.sampler = ReadPairSampler(config.read_length, InsertSizeModel())
        self.builder = PairedReadBuilder(QualityModel(), HeaderFactory())

    def run(self) -> list[Path]:
        """Write the simulated FASTQ files and return their paths."""
        parsed = self.reader.parse(self.config.fasta_path)
        for skipped in parsed.skipped:
            print(
                f"Skipping {skipped.identifier}: {skipped.reason}",
                file=sys.stderr,
            )

        usable = [
            record
            for record in parsed.records
            if self._keep_record(record)
        ]
        if not usable:
            raise ValueError("no usable FASTA records after filtering")

        written: list[Path] = []
        for identity in self.config.identities():
            if self.config.pool:
                written.extend(self._write_pooled(usable, identity))
            else:
                for record in usable:
                    written.extend(self._write_record(record, identity))
        return written

    def _keep_record(self, record: FastaRecord) -> bool:
        """Tell whether the record is at least one read long, and print a note if it is not."""
        if len(record.sequence) < self.config.read_length:
            print(
                f"Skipping {record.identifier}: sequence shorter than read_length",
                file=sys.stderr,
            )
            return False
        return True

    def _write_record(self, record: FastaRecord, identity: int) -> list[Path]:
        """Write the R1 and R2 files of one genome at one identity and return their paths."""
        token = accession_filename_token(record.identifier)
        r1_path = self.config.out_dir / f"reads_{token}_{identity}_R1.fastq"
        r2_path = self.config.out_dir / f"reads_{token}_{identity}_R2.fastq"
        mutated = self.mutator.mutate(record.sequence, identity, self.rng)
        with FastqWriter(r1_path) as r1, FastqWriter(r2_path) as r2:
            self._emit_pairs(mutated, r1, r2)
        return [r1_path, r2_path]

    def _write_pooled(self, records: list[FastaRecord], identity: int) -> list[Path]:
        """Write the reads of all genomes at one identity into one R1 and one R2 file."""
        r1_path = self.config.out_dir / f"reads_{identity}_R1.fastq"
        r2_path = self.config.out_dir / f"reads_{identity}_R2.fastq"
        with FastqWriter(r1_path) as r1, FastqWriter(r2_path) as r2:
            for record in records:
                mutated = self.mutator.mutate(record.sequence, identity, self.rng)
                self._emit_pairs(mutated, r1, r2)
        return [r1_path, r2_path]

    def _emit_pairs(self, sequence: Sequence, r1: FastqWriter, r2: FastqWriter) -> None:
        """Write ``reads_per_sequence`` read pairs cut from the sequence to the two files."""
        for _ in range(self.config.reads_per_sequence):
            geometry = self.sampler.sample(sequence, self.rng)
            rec1, rec2 = self.builder.build(geometry, self.rng)
            r1.write(rec1)
            r2.write(rec2)
