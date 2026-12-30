from __future__ import annotations

import random
import unittest

from virusmapper.simulate.mutator import IdentityMutator
from virusmapper.simulate.sequence import Sequence


class IdentityMutatorTests(unittest.TestCase):
    """Mutations hit unique sites, never keep the original base, identity 100 is a no-op."""

    def test_exact_hamming_distance_unique_sites(self) -> None:
        seq = Sequence("A" * 100)
        mutated = IdentityMutator().mutate(seq, 90, random.Random(7))
        self.assertEqual(10, seq.hamming_distance(mutated))
        self.assertEqual(100, len(mutated))
        changed = [mutated.bases[i] for i, base in enumerate(seq.bases) if base != mutated.bases[i]]
        self.assertEqual(10, len(changed))
        self.assertTrue(all(base != "A" for base in changed))

    def test_never_keeps_original_base_at_mutated_site(self) -> None:
        seq = Sequence("ACGT" * 25)
        mutated = IdentityMutator().mutate(seq, 80, random.Random(3))
        diffs = [
            (orig, new)
            for orig, new in zip(seq.bases, mutated.bases)
            if orig != new
        ]
        self.assertEqual(20, len(diffs))
        for orig, new in diffs:
            self.assertNotEqual(orig, new)
            self.assertIn(new, "ACGT")

    def test_identity_100_is_unchanged(self) -> None:
        seq = Sequence("ACGTACGT")
        mutated = IdentityMutator().mutate(seq, 100, random.Random(1))
        self.assertEqual(seq.bases, mutated.bases)
