from __future__ import annotations

import io
import unittest

from virusmapper.simulate.fasta import FastaReader
from virusmapper.simulate.sequence import Sequence


class FastaReaderTests(unittest.TestCase):
    """Parser keeps multiline records and skips empty or non-ACGT entries."""

    def test_multiline_and_last_record(self) -> None:
        text = (
            ">one desc\nACGT\nACGT\n"
            ">two\nTTTT\n"
        )
        result = FastaReader().parse(io.StringIO(text))
        self.assertEqual([], result.skipped)
        self.assertEqual(2, len(result.records))
        self.assertEqual("one", result.records[0].identifier)
        self.assertEqual("desc", result.records[0].description)
        self.assertEqual("ACGTACGT", result.records[0].sequence.bases)
        self.assertEqual("TTTT", result.records[1].sequence.bases)

    def test_skips_empty_sequence(self) -> None:
        result = FastaReader().parse(io.StringIO(">empty\n>ok\nAAAA\n"))
        self.assertEqual(1, len(result.skipped))
        self.assertEqual("empty", result.skipped[0].identifier)
        self.assertEqual(1, len(result.records))
        self.assertEqual("ok", result.records[0].identifier)

    def test_skips_non_acgt_record(self) -> None:
        result = FastaReader().parse(io.StringIO(">ambig\nACGN\n>ok\nGGGG\n"))
        self.assertEqual(1, len(result.skipped))
        self.assertIn("N", result.skipped[0].reason)
        self.assertEqual(["ok"], [r.identifier for r in result.records])


class SequenceTests(unittest.TestCase):
    """Reverse-complement is involutive and maps ACGT to ACGT."""

    def test_reverse_complement_roundtrip(self) -> None:
        seq = Sequence("ACGT")
        self.assertEqual("ACGT", seq.reverse_complement().reverse_complement().bases)

    def test_reverse_complement_values(self) -> None:
        self.assertEqual("ACGT", Sequence("ACGT").reverse_complement().bases)
