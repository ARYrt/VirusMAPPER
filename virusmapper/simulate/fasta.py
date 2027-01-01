from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, TextIO

from virusmapper.simulate.sequence import Sequence

_VALID_BASES = set("ACGT")


@dataclass(frozen=True)
class FastaRecord:
    """One valid FASTA entry after parsing."""

    identifier: str
    description: str
    sequence: Sequence


@dataclass(frozen=True)
class SkippedRecord:
    """FASTA entry dropped (empty or non-ACGT) plus why."""

    identifier: str
    reason: str


@dataclass(frozen=True)
class FastaParseResult:
    """Kept records and the ones skipped during parse."""

    records: list[FastaRecord]
    skipped: list[SkippedRecord]


class FastaReader:
    """Parse FASTA; skip empty or non-ACGT records instead of failing."""

    def parse(self, source: Path | str | TextIO) -> FastaParseResult:
        """Read FASTA from a path or an open file and return the kept and the skipped records."""
        lines = self._read_lines(source)
        return self._parse_lines(lines)

    def _read_lines(self, source: Path | str | TextIO) -> list[str]:
        """Return the lines of the source, which is a path or an open file."""
        if isinstance(source, (str, Path)):
            return Path(source).read_text().splitlines()
        return source.read().splitlines()

    def _parse_lines(self, lines: Iterable[str]) -> FastaParseResult:
        """Build records from FASTA lines and return the kept ones and the skipped ones."""
        records: list[FastaRecord] = []
        skipped: list[SkippedRecord] = []
        identifier: str | None = None
        description = ""
        chunks: list[str] = []

        def flush() -> None:
            """Finish the entry read so far: keep it if valid, or note why it is skipped."""
            if identifier is None:
                return
            bases = "".join(chunks).replace(" ", "").upper()
            if not bases:
                skipped.append(SkippedRecord(identifier, "empty sequence"))
                return
            invalid = sorted({b for b in bases if b not in _VALID_BASES})
            if invalid:
                skipped.append(
                    SkippedRecord(
                        identifier,
                        "non-ACGT bases: " + ",".join(invalid),
                    )
                )
                return
            records.append(
                FastaRecord(
                    identifier=identifier,
                    description=description,
                    sequence=Sequence(bases),
                )
            )

        for raw in lines:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                flush()
                header = line[1:].strip()
                parts = header.split(None, 1)
                identifier = parts[0] if parts else "unknown"
                description = parts[1] if len(parts) > 1 else ""
                chunks = []
            else:
                chunks.append(line)

        flush()
        return FastaParseResult(records=records, skipped=skipped)
