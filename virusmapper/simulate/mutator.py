from __future__ import annotations

import random

from virusmapper.simulate.sequence import Sequence

_BASES = ("A", "C", "G", "T")


class IdentityMutator:
    """Change unique sites so genome Hamming identity matches the target percent."""

    def mutate(
        self,
        sequence: Sequence,
        identity_percent: int,
        rng: random.Random,
    ) -> Sequence:
        """Return a copy in which identity_percent percent of the bases are left as they were."""
        length = len(sequence)
        n_mut = round(((100 - identity_percent) * length) / 100)
        n_mut = max(0, min(n_mut, length))
        if n_mut == 0:
            return Sequence(sequence.bases)

        positions = rng.sample(range(length), n_mut)
        replacements: dict[int, str] = {}
        for pos in positions:
            original = sequence.bases[pos]
            alternatives = tuple(base for base in _BASES if base != original)
            replacements[pos] = rng.choice(alternatives)
        return sequence.with_substitutions(replacements)
