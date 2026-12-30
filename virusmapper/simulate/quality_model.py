from __future__ import annotations

import random

# Phred quality scores (Q), encoded later as chr(Q + 33). Higher Q is more likely.
DEFAULT_PHRED_SCORES = tuple(range(2, 41))
DEFAULT_PHRED_WEIGHTS = tuple((q / 40) ** 2 + 0.05 for q in DEFAULT_PHRED_SCORES)


def _normalize(weights: tuple[float, ...]) -> tuple[float, ...]:
    """Return the weights divided by their sum, so that they add up to 1."""
    total = sum(weights)
    if total <= 0:
        raise ValueError("weights must sum to a positive value")
    return tuple(w / total for w in weights)


class QualityModel:
    """Sample Phred Q scores and encode them as FASTQ Phred+33 characters."""

    def __init__(
        self,
        scores: tuple[int, ...] = DEFAULT_PHRED_SCORES,
        weights: tuple[float, ...] = DEFAULT_PHRED_WEIGHTS,
    ) -> None:
        """Store the quality scores and how likely each one is."""
        if len(scores) != len(weights):
            raise ValueError("scores and weights must have the same size")
        if any(q < 0 or q > 93 for q in scores):
            raise ValueError("Phred scores must be in 0..93")
        self.scores = scores
        self.weights = _normalize(weights)

    def sample_scores(self, rng: random.Random, length: int) -> list[int]:
        """Return ``length`` quality scores picked at random, using the weights."""
        return rng.choices(self.scores, weights=self.weights, k=length)

    def encode(self, scores: list[int]) -> str:
        """Turn a list of quality scores into the text a FASTQ file uses for them."""
        return "".join(chr(q + 33) for q in scores)

    def sample_encoded(self, rng: random.Random, length: int) -> str:
        """Return a random quality string of the given length, ready for a FASTQ file."""
        return self.encode(self.sample_scores(rng, length))
