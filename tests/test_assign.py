"""Each sequence is counted for one reference, and a tie is named, not decided.

The rule is ``virusmapper/core/assign.py``. A search keeps up to 50 references
for one sequence. Before this rule a read was counted for each of them, so a
catalogue with two records of one virus gave two findings for the same reads.

These tests use made-up alignments, so they need no BLAST+. A whole run on a
catalogue with one genome under two names is in ``tests/test_contract.py``.
"""

import itertools
import os
import sys
import unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)

from virusmapper.core import assign, pdfreport, report  # noqa: E402
from virusmapper.core.flags import VOCABULARY  # noqa: E402


class Hit:
    """An alignment with only what the rule reads."""

    def __init__(self, query_id, reference, bitscore, multiplicity=1):
        """Keep the four values."""

        self.query_id = query_id
        self.reference = reference
        self.bitscore = bitscore
        self.multiplicity = multiplicity

    def __repr__(self):
        """Show the alignment the way a failed test should print it."""

        return "Hit(%s, %s, %s, x%s)" % (
            self.query_id, self.reference, self.bitscore, self.multiplicity)


def placed(assignment):
    """Return {sequence: reference} for the counted alignments."""

    return {hit.query_id: hit.reference for hit in assignment.counted}


class BestReferenceTests(unittest.TestCase):
    """Rule 1: a sequence goes to the reference of its highest score."""

    def test_the_highest_score_wins_and_nothing_is_tied(self):
        hits = [Hit("s1", "A", 180.0), Hit("s1", "B", 120.0),
                Hit("s2", "B", 150.0, 3), Hit("s2", "A", 90.0, 3)]
        result = assign.one_reference_each(hits)
        self.assertEqual(placed(result), {"s1": "A", "s2": "B"})
        self.assertEqual(result.tied_reads, {})
        self.assertEqual(result.tied_with, {})
        self.assertEqual((result.found, result.not_counted), (4, 2))

    def test_a_sequence_with_one_alignment_is_counted_as_before(self):
        hits = [Hit("s1", "A", 50.0), Hit("s2", "A", 60.0), Hit("s3", "B", 70.0)]
        result = assign.one_reference_each(hits)
        self.assertEqual(result.counted, hits)
        self.assertEqual(result.not_counted, 0)

    def test_every_sequence_is_counted_exactly_once(self):
        hits = [Hit("s%d" % number, reference, 100.0 - gap, 1 + number % 3)
                for number in range(40) for gap, reference in enumerate("ABCDE")]
        result = assign.one_reference_each(hits)
        self.assertEqual(sorted(hit.query_id for hit in result.counted),
                         sorted({hit.query_id for hit in hits}))
        self.assertEqual(sum(hit.multiplicity for hit in result.counted),
                         sum(1 + number % 3 for number in range(40)))

    def test_a_better_alignment_is_never_given_up_for_a_tie(self):
        # s9 fits B best. A takes everything it ties for, and still not s9.
        hits = [Hit("s%d" % number, name, 100.0) for number in range(8) for name in "AB"]
        hits += [Hit("s9", "B", 100.0), Hit("s9", "A", 99.0)]
        result = assign.one_reference_each(hits)
        self.assertEqual(placed(result)["s9"], "B")

    def test_a_program_that_gives_no_score_has_one_alignment_for_a_sequence(self):
        class Plain:
            """An alignment as Magic-BLAST's reader gives it: no bit score."""

            def __init__(self, query_id, reference):
                """Keep the two names."""

                self.query_id, self.reference, self.multiplicity = query_id, reference, 2

        hits = [Plain("s1", "A"), Plain("s2", "B")]
        result = assign.one_reference_each(hits)
        self.assertEqual(result.counted, hits)
        self.assertEqual(result.tied_reads, {})


class TieTests(unittest.TestCase):
    """Rules 2 and 3: what happens when several references share the highest score."""

    def test_the_same_genome_under_two_names_gives_one_record_that_names_the_other(self):
        hits = [Hit("s%d" % number, name, 200.0, 2) for number in range(5) for name in "BA"]
        result = assign.one_reference_each(hits)
        self.assertEqual(set(placed(result).values()), {"A"})
        self.assertEqual(result.tied_reads, {"A": 10})
        self.assertEqual(result.tied_with, {"A": ["B"]})
        self.assertEqual(result.not_counted, 5)

    def test_tied_reads_go_to_the_reference_that_most_reads_fit_best(self):
        # Ten reads fit only A. Three fit A and B equally well: A takes them.
        hits = [Hit("a%d" % number, "A", 150.0) for number in range(10)]
        hits += [Hit("t%d" % number, name, 150.0) for number in range(3) for name in "BA"]
        hits += [Hit("b1", "B", 150.0)]
        result = assign.one_reference_each(hits)
        self.assertEqual({placed(result)["t%d" % number] for number in range(3)}, {"A"})
        self.assertEqual(placed(result)["b1"], "B")
        self.assertEqual(result.tied_reads, {"A": 3})
        self.assertEqual(result.tied_with, {"A": ["B"]})

    def test_twins_do_not_lose_their_reads_to_a_third_record(self):
        # A and B are the same genome, C is a close isolate. Nine reads fit
        # all three, one read fits C alone. A rule that looked only at reads
        # without a tie would give the nine to C, which has the one such read.
        hits = [Hit("t%d" % number, name, 150.0) for number in range(9) for name in "CBA"]
        hits += [Hit("c1", "C", 150.0), Hit("c1", "A", 140.0), Hit("c1", "B", 140.0)]
        hits += [Hit("ab%d" % number, name, 150.0) for number in range(4) for name in "AB"]
        result = assign.one_reference_each(hits)
        where = placed(result)
        self.assertEqual({where["t%d" % number] for number in range(9)}, {"A"})
        self.assertEqual(where["c1"], "C")
        self.assertEqual(result.tied_reads, {"A": 13})
        self.assertEqual(result.tied_with["A"], ["B", "C"])

    def test_reads_count_by_how_many_they_stand_for(self):
        # One sequence that stands for 50 reads outweighs three that stand for one each.
        hits = [Hit("big", name, 100.0, 50) for name in "ZY"]
        hits += [Hit("t1", name, 100.0) for name in "YX"]
        hits += [Hit("x%d" % number, "X", 100.0) for number in range(3)]
        result = assign.one_reference_each(hits)
        where = placed(result)
        self.assertEqual(where["big"], "Y")
        self.assertEqual(where["t1"], "Y")
        self.assertEqual(result.tied_reads, {"Y": 51})

    def test_an_equal_number_goes_to_the_accession_that_sorts_first(self):
        hits = [Hit("s1", "NC_2.1", 99.0), Hit("s1", "NC_1.1", 99.0)]
        result = assign.one_reference_each(hits)
        self.assertEqual(placed(result), {"s1": "NC_1.1"})
        self.assertEqual(result.tied_with, {"NC_1.1": ["NC_2.1"]})

    def test_the_answer_does_not_depend_on_the_order_of_the_alignments(self):
        hits = [Hit("t%d" % number, name, 150.0, 1 + number) for number in range(3)
                for name in "ABC"]
        hits += [Hit("c1", "C", 150.0), Hit("b1", "B", 150.0, 2), Hit("b1", "A", 149.0, 2)]
        answers = set()
        for order in itertools.islice(itertools.permutations(hits), 0, 40000, 997):
            result = assign.one_reference_each(order)
            answers.add((tuple(sorted(placed(result).items())),
                         tuple(sorted(result.tied_reads.items())),
                         tuple(sorted((name, tuple(others))
                                      for name, others in result.tied_with.items()))))
        self.assertEqual(len(answers), 1)

    def test_no_alignment_gives_an_empty_answer(self):
        result = assign.one_reference_each([])
        self.assertEqual((result.counted, result.found, result.not_counted), ([], 0, 0))


class WhatAPersonReadsTests(unittest.TestCase):
    """The tie reaches the reports in one wording, and decides nothing."""

    RECORD = {"reads": {"unique": 40, "total": 2397, "rpm": 499375.0, "tied": 279},
              "tied_with": ["ISO_98.1", "ISO_97.1"]}

    def test_the_note_says_how_many_reads_and_names_the_other_references(self):
        note = report.tied_note(self.RECORD)
        self.assertEqual(
            note,
            "279 of its 2,397 reads fit other references equally well (ISO_98.1, ISO_97.1). "
            "Which of these references is in the sample is not decided here.")

    def test_one_other_reference_is_said_in_the_singular(self):
        record = {"reads": {"total": 10, "tied": 10}, "tied_with": ["TWIN.1"]}
        self.assertIn("fit another reference equally well (TWIN.1).", report.tied_note(record))

    def test_no_tie_and_an_older_record_give_no_note(self):
        self.assertIsNone(report.tied_note({"reads": {"total": 5, "tied": 0}, "tied_with": []}))
        self.assertIsNone(report.tied_note({"reads": {"unique": 5, "total": 5, "rpm": 1.0}}))

    def test_the_flag_is_in_the_vocabulary_as_a_warning(self):
        stage, severity, text = VOCABULARY["ref_reads_tied"]
        self.assertEqual((stage, severity), ("call", "warn"))
        self.assertIn("fit another reference equally well", text)

    def test_the_names_in_a_record_are_cut_and_the_count_is_not(self):
        self.assertEqual(assign.TIED_WITH_LIMIT, 5)


class JoinedRunsTests(unittest.TestCase):
    """A report over several runs says when they were counted in two ways."""

    @staticmethod
    def run_of(version=None, reads=None):
        """Return a run as ``pdfreport.load_run`` gives it, with only what is read here."""

        return {"manifest": {"manifest_version": version} if version else None,
                "payload": {"catalogue": {"catalogue_id": "c"}, "thresholds": {}, "run": {},
                            "viruses": [{"reads": reads}] if reads else []}}

    def test_an_older_run_beside_a_newer_one_is_said(self):
        runs = [self.run_of("1.2", {"total": 5}), self.run_of("1.3", {"total": 5, "tied": 0})]
        (warning,) = [line for line in pdfreport.comparability_warnings(runs)
                      if "counted a read" in line]
        self.assertIn("are not like for like", warning)

    def test_runs_counted_the_same_way_get_no_such_line(self):
        for version, reads in (("1.3", {"total": 5, "tied": 0}), ("1.2", {"total": 5})):
            runs = [self.run_of(version, reads), self.run_of(version, reads)]
            self.assertFalse([line for line in pdfreport.comparability_warnings(runs)
                              if "counted a read" in line])

    def test_a_run_without_a_manifest_is_read_by_its_records(self):
        runs = [self.run_of(None, {"total": 5}), self.run_of(None, {"total": 5, "tied": 1})]
        self.assertTrue([line for line in pdfreport.comparability_warnings(runs)
                         if "counted a read" in line])

    def test_a_run_with_no_record_and_no_manifest_tells_nothing(self):
        runs = [self.run_of(None), self.run_of("1.3", {"total": 5, "tied": 0})]
        self.assertFalse([line for line in pdfreport.comparability_warnings(runs)
                          if "counted a read" in line])


if __name__ == "__main__":
    unittest.main()
