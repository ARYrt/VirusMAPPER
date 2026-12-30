from __future__ import annotations

import random

DEFAULT_INSERT_LENGTHS = (
    225, 250, 275, 300, 325, 350, 375, 400, 425, 450, 475, 500,
)
DEFAULT_INSERT_WEIGHTS = (
    0.01, 0.02, 0.03, 0.06, 0.12, 0.26, 0.26, 0.12, 0.06, 0.03, 0.02, 0.01,
)


def _normalize(weights: tuple[float, ...]) -> tuple[float, ...]:
    """Return the weights divided by their sum, so that they add up to 1."""
    total = sum(weights)
    if total <= 0:
        raise ValueError("weights must sum to a positive value")
    return tuple(w / total for w in weights)


class InsertSizeModel:
    """Sample fragment/insert length from a discrete weighted table."""

    def __init__(
        self,
        lengths: tuple[int, ...] = DEFAULT_INSERT_LENGTHS,
        weights: tuple[float, ...] = DEFAULT_INSERT_WEIGHTS,
    ) -> None:
        """Store the fragment lengths and how likely each one is."""
        if len(lengths) != len(weights):
            raise ValueError("lengths and weights must have the same size")
        self.lengths = lengths
        self.weights = _normalize(weights)

    def sample(self, rng: random.Random) -> int:
        """Pick one fragment length at random, using the weights."""
        return rng.choices(self.lengths, weights=self.weights, k=1)[0]
