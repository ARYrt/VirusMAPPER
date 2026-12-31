from __future__ import annotations

from dataclasses import dataclass

_COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")


@dataclass(frozen=True)
class Sequence:
    """A DNA sequence, kept as a string of upper-case bases."""

    bases: str

    def __post_init__(self) -> None:
        """Change the bases to upper case."""
        object.__setattr__(self, "bases", self.bases.upper())

    def __len__(self) -> int:
        """Return the number of bases."""
        return len(self.bases)

    def __getitem__(self, key: int | slice) -> str | Sequence:
        """Return one base as text, or a slice as a new Sequence."""
        result = self.bases[key]
        if isinstance(key, slice):
            return Sequence(result)
        return result

    def reverse_complement(self) -> Sequence:
        """Return the reverse complement: each base swapped for its partner, in reverse order."""
        return Sequence(self.bases.translate(_COMPLEMENT)[::-1])

    def with_substitutions(self, replacements: dict[int, str]) -> Sequence:
        """Return a copy with the bases at the given positions replaced."""
        chars = list(self.bases)
        for index, base in replacements.items():
            chars[index] = base
        return Sequence("".join(chars))

    def hamming_distance(self, other: Sequence) -> int:
        """Count the positions where this sequence and another of the same length differ."""
        if len(self) != len(other):
            raise ValueError("Hamming distance requires equal lengths")
        return sum(a != b for a, b in zip(self.bases, other.bases))
