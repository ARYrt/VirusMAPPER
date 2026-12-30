from __future__ import annotations

import unittest
from pathlib import Path

from virusmapper.simulate.config import SimulationConfig


class SimulationConfigTests(unittest.TestCase):
    """Identity range is exclusive at the end; inverted ranges are rejected."""

    def test_exclusive_identity_range(self) -> None:
        config = SimulationConfig(
            fasta_path=Path("x.fa"),
            out_dir=Path("."),
            start_identity=95,
            end_identity=96,
        )
        self.assertEqual([95], list(config.identities()))

    def test_rejects_inverted_range(self) -> None:
        config = SimulationConfig(
            fasta_path=Path("x.fa"),
            out_dir=Path("."),
            start_identity=96,
            end_identity=96,
        )
        with self.assertRaises(ValueError):
            config.validate()
