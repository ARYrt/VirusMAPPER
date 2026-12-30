from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class SimulationConfig:
    """The settings of one simulation: input FASTA, output dir, read count, identity range, seed."""

    fasta_path: Path
    out_dir: Path
    reads_per_sequence: int = 20000
    start_identity: int = 95
    end_identity: int = 96
    read_length: int = 101
    seed: int | None = None
    pool: bool = False

    def identities(self) -> range:
        """Return the identity percentages to simulate, as a range.

        Exclusive end, matching range(start_identity, end_identity).
        """
        return range(self.start_identity, self.end_identity)

    def validate(self) -> None:
        """Raise ValueError when a setting has a value that cannot be used."""
        if self.reads_per_sequence < 1:
            raise ValueError("reads_per_sequence must be >= 1")
        if not 0 <= self.start_identity <= 100:
            raise ValueError("start_identity must be in 0..100")
        if not 0 <= self.end_identity <= 101:
            raise ValueError("end_identity must be in 0..101")
        if self.start_identity >= self.end_identity:
            raise ValueError("start_identity must be < end_identity (end is exclusive)")
        if self.read_length < 1:
            raise ValueError("read_length must be >= 1")
