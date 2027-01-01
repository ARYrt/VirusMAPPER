from __future__ import annotations

import random
from dataclasses import dataclass

from virusmapper.simulate.insert_model import InsertSizeModel
from virusmapper.simulate.sequence import Sequence


@dataclass(frozen=True)
class ReadPair:
    """One insert: R1 from the 5' end, R2 from the reverse-complement 3' end."""

    forward: str
    reverse: str
    insert_length: int
    start: int


class ReadPairSampler:
    """Pick a valid insert start and cut paired reads of the configured length."""

    def __init__(self, read_length: int, insert_model: InsertSizeModel) -> None:
        """Store the read length and the model that gives fragment lengths."""
        self.read_length = read_length
        self.insert_model = insert_model

    def sample(self, sequence: Sequence, rng: random.Random) -> ReadPair:
        """Cut one random fragment from the sequence and return its two reads."""
        if len(sequence) < self.read_length:
            raise ValueError("sequence shorter than read_length")

        insert_length = self._choose_insert(len(sequence), rng)
        max_start = len(sequence) - insert_length
        start = rng.randint(0, max_start)
        fragment = sequence[start : start + insert_length]
        assert isinstance(fragment, Sequence)
        forward = fragment.bases[: self.read_length]
        reverse = fragment.reverse_complement().bases[: self.read_length]
        return ReadPair(
            forward=forward,
            reverse=reverse,
            insert_length=insert_length,
            start=start,
        )

    def _choose_insert(self, seq_len: int, rng: random.Random) -> int:
        """Pick a fragment length no longer than the sequence and no shorter than one read."""
        insert_length = self.insert_model.sample(rng)
        if insert_length > seq_len:
            insert_length = seq_len
        if insert_length < self.read_length:
            insert_length = self.read_length
        return insert_length
