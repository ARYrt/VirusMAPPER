from __future__ import annotations

import math
import random
import unittest

from virusmapper.simulate.insert_model import InsertSizeModel
from virusmapper.simulate.quality_model import QualityModel
from virusmapper.simulate.sampler import ReadPairSampler
from virusmapper.simulate.sequence import Sequence


class QualityModelTests(unittest.TestCase):
    """Quality weights sum to 1; encoded Q stays in Phred+33 range."""

    def test_weights_normalized(self) -> None:
        model = QualityModel()
        self.assertAlmostEqual(1.0, sum(model.weights), places=12)

    def test_phred33_range_and_independent_draws(self) -> None:
        model = QualityModel()
        rng = random.Random(11)
        q1 = model.sample_encoded(rng, 101)
        q2 = model.sample_encoded(rng, 101)
        self.assertEqual(101, len(q1))
        self.assertEqual(101, len(q2))
        self.assertNotEqual(q1, q2)
        for char in q1 + q2:
            score = ord(char) - 33
            self.assertGreaterEqual(score, 2)
            self.assertLessEqual(score, 40)


class InsertAndSamplerTests(unittest.TestCase):
    """Insert table is normalized; R1/R2 match 5' and RC 3' of the fragment."""

    def test_paired_geometry(self) -> None:
        insert_model = InsertSizeModel(lengths=(225,), weights=(1.0,))
        sampler = ReadPairSampler(read_length=101, insert_model=insert_model)
        seq = Sequence("A" * 100 + "C" * 125)
        pair = sampler.sample(seq, random.Random(0))
        self.assertEqual(101, len(pair.forward))
        self.assertEqual(101, len(pair.reverse))
        self.assertEqual(0, pair.start)
        self.assertEqual(225, pair.insert_length)
        fragment = seq[pair.start : pair.start + pair.insert_length]
        self.assertEqual(pair.forward, fragment.bases[:101])
        self.assertEqual(
            pair.reverse,
            fragment.reverse_complement().bases[:101],
        )
        self.assertEqual("G" * 101, pair.reverse)

    def test_insert_weights_normalized(self) -> None:
        self.assertTrue(math.isclose(sum(InsertSizeModel().weights), 1.0))
