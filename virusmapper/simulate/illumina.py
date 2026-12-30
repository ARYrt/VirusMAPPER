from __future__ import annotations

import random
import re
from dataclasses import dataclass
from pathlib import Path

from virusmapper.simulate.quality_model import QualityModel
from virusmapper.simulate.sampler import ReadPair


@dataclass(frozen=True)
class FastqRecord:
    """One FASTQ entry: header, bases, and quality string."""

    header: str
    sequence: str
    quality: str


class HeaderFactory:
    """Build Illumina-style headers; a pair shares coordinates, R1 vs R2 differs.

    The instrument, run and flow cell are invented and say so, so that a
    simulated read can never be taken for one from a real sequencing run.
    """

    def __init__(
        self,
        instrument: str = "VMSIM",
        run: str = "1",
        flowcell: str = "SIMULATED",
        lane: str = "1",
        index: str = "ACGTAC",
    ) -> None:
        self.instrument = instrument
        self.run = run
        self.flowcell = flowcell
        self.lane = lane
        self.index = index

    def pair_headers(self, rng: random.Random) -> tuple[str, str]:
        tile = rng.randint(0, 9999)
        x = rng.randint(0, 99999)
        y = rng.randint(0, 99999)
        stem = (
            f"{self.instrument}:{self.run}:{self.flowcell}:{self.lane}:"
            f"{tile}:{x}:{y}"
        )
        r1 = f"{stem} 1:N:0:{self.index}"
        r2 = f"{stem} 2:N:0:{self.index}"
        return r1, r2


class PairedReadBuilder:
    """Attach independent quality strings and headers to a sampled read pair."""

    def __init__(
        self,
        quality_model: QualityModel,
        header_factory: HeaderFactory,
    ) -> None:
        self.quality_model = quality_model
        self.header_factory = header_factory

    def build(self, pair: ReadPair, rng: random.Random) -> tuple[FastqRecord, FastqRecord]:
        h1, h2 = self.header_factory.pair_headers(rng)
        q1 = self.quality_model.sample_encoded(rng, len(pair.forward))
        q2 = self.quality_model.sample_encoded(rng, len(pair.reverse))
        return (
            FastqRecord(h1, pair.forward, q1),
            FastqRecord(h2, pair.reverse, q2),
        )


class FastqWriter:
    """Write FASTQ records; opens the file once for the whole run."""

    def __init__(self, path: Path) -> None:
        self.path = path
        self._handle = None

    def __enter__(self) -> FastqWriter:
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self._handle = self.path.open("w")
        return self

    def write(self, record: FastqRecord) -> None:
        if self._handle is None:
            raise RuntimeError("FastqWriter is not open")
        self._handle.write(
            f"@{record.header}\n{record.sequence}\n+\n{record.quality}\n"
        )

    def __exit__(self, exc_type, exc, tb) -> None:
        if self._handle is not None:
            self._handle.close()
            self._handle = None


def accession_filename_token(identifier: str) -> str:
    token = re.sub(r"[^A-Za-z0-9._-]+", "_", identifier).strip("._-")
    return token or "unknown"
