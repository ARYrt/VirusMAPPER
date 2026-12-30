from __future__ import annotations

from dataclasses import dataclass

_COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")


@dataclass(frozen=True)
class Sequence:
    bases: str

    def __post_init__(self) -> None:
        object.__setattr__(self, "bases", self.bases.upper())

    def __len__(self) -> int:
        return len(self.bases)

    def __getitem__(self, key: int | slice) -> str | Sequence:
        result = self.bases[key]
        if isinstance(key, slice):
            return Sequence(result)
        return result

    def reverse_complement(self) -> Sequence:
        return Sequence(self.bases.translate(_COMPLEMENT)[::-1])

    def with_substitutions(self, replacements: dict[int, str]) -> Sequence:
        chars = list(self.bases)
        for index, base in replacements.items():
            chars[index] = base
        return Sequence("".join(chars))

    def hamming_distance(self, other: Sequence) -> int:
        if len(self) != len(other):
            raise ValueError("Hamming distance requires equal lengths")
        return sum(a != b for a, b in zip(self.bases, other.bases))
