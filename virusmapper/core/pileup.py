"""Per-position base counts and the consensus call.

The legacy ``_majority`` appended a call only when one base was strictly
greater than all others, or when all six counters were exactly equal. A
two-way tie satisfied neither, so nothing was appended and the call list grew
shorter than the genome -- and ``ScaffoldCoder.translate`` indexed the
reference by position *in that list*, so one tie frame-shifted every base
after it. Breadth of coverage was then computed from the same short list, which
overstated it.

The invariant here is that ``len(calls) == reference length``, always. A tie
is resolved to an explicit IUPAC ambiguity code and counted, never dropped.
"""


#: Tie of two or three bases -> the IUPAC code that means exactly that set.
IUPAC_AMBIGUITY = {
    frozenset("AG"): "R", frozenset("CT"): "Y", frozenset("GC"): "S",
    frozenset("AT"): "W", frozenset("GT"): "K", frozenset("AC"): "M",
    frozenset("CGT"): "B", frozenset("ACG"): "V",
    frozenset("AGT"): "D", frozenset("ACT"): "H",
    frozenset("ACGT"): "N",
}


class Pileup:
    """Weighted base counts along one reference."""

    BASES = ("A", "C", "G", "T")

    def __init__(self, reference):
        """Start empty counts for every position of one reference."""

        self.reference = reference
        self.length = reference.length
        self.counts = [dict.fromkeys(self.BASES, 0) for _ in range(self.length)]
        self.deletions = [0] * self.length
        self.depth = [0] * self.length
        self.alignments = 0
        self.reads = 0
        self.clipped_at_end = 0
        self.wrapped = 0
        self.hit_midpoints = []

    def add(self, alignment):
        """Fold one alignment in, weighted by its collapsed multiplicity.

        ``alignment`` is anything exposing ``aligned_pairs()``,
        ``multiplicity``, ``ref_start`` and ``ref_end`` -- a SAM record or a
        BLAST tabular hit.
        """

        weight = max(1, int(alignment.multiplicity))
        placed = 0
        for position, base in alignment.aligned_pairs():
            index = position - 1
            if index >= self.length or index < 0:
                if self.reference.is_circular and self.length:
                    index = index % self.length
                    self.wrapped += 1
                else:
                    # Counted, not silently discarded: the legacy code dropped
                    # every read overlapping the 3' end with no record at all.
                    self.clipped_at_end += 1
                    continue
            base = base.upper()
            if base in self.counts[index]:
                self.counts[index][base] += weight
            elif base == "-":
                self.deletions[index] += weight
            self.depth[index] += weight
            placed += 1

        if placed:
            self.alignments += 1
            self.reads += weight
            start, end = alignment.ref_start, alignment.ref_end
            self.hit_midpoints.append((start + end) / 2.0)
        return placed

    def consensus(self):
        """Return the consensus sequence and the positions where the vote was a tie.

        ``(sequence, tie_positions)``, one character per reference base.

        Upper case means the call matches the reference, lower case means it
        differs, ``n`` means no coverage, and an ambiguity code means a tie.
        """

        reference_sequence = self.reference.sequence
        characters = []
        ties = []
        for index in range(self.length):
            counts = self.counts[index]
            best = max(counts.values()) if counts else 0
            deletion = self.deletions[index]

            if best == 0 and deletion == 0:
                characters.append("n")
                continue
            if deletion > best:
                characters.append("-")
                continue

            winners = [base for base in self.BASES if counts[base] == best]
            if len(winners) == 1 and deletion < best:
                call = winners[0]
            else:
                if deletion == best:
                    winners = winners + ["-"]
                ties.append(index + 1)
                nucleotides = frozenset(base for base in winners if base != "-")
                call = IUPAC_AMBIGUITY.get(nucleotides, "N") if nucleotides else "N"

            reference_base = (
                reference_sequence[index].upper()
                if index < len(reference_sequence)
                else ""
            )
            characters.append(call if call == reference_base else call.lower())
        return "".join(characters), ties

    def breadth(self):
        """Fraction of the reference with any coverage.

        Computed from the reference length, never from the length of the call
        list, which is what the legacy code got wrong.
        """

        if not self.length:
            return 0.0
        return sum(1 for value in self.depth if value > 0) / self.length

    def depth_stats(self):
        """Return depth figures for the covered positions and the number of uncovered ones."""

        covered = [value for value in self.depth if value > 0]
        if not covered:
            return {"mean": 0.0, "median": 0, "max": 0, "uncovered": self.length}
        ordered = sorted(covered)
        middle = len(ordered) // 2
        median = (
            ordered[middle]
            if len(ordered) % 2
            else (ordered[middle - 1] + ordered[middle]) / 2
        )
        return {
            "mean": sum(covered) / len(covered),
            "median": median,
            "max": max(covered),
            "uncovered": self.length - len(covered),
        }


def trim_terminal_ambiguous(sequence):
    """Strip leading and trailing ``n``.

    ``str.strip`` instead of the legacy ``replace(match, "", 1)``, which
    replaced the first occurrence anywhere in the string.
    """

    return sequence.strip("n")


def consensus_metrics(sequence):
    """Length, covered fraction and identity over the covered part.

    Both divisions are guarded. The legacy version divided by ``length`` and by
    ``covered`` with no guard, so an empty or fully ambiguous scaffold raised
    ``ZeroDivisionError``. ``identity`` is explicitly the fraction of *covered*
    positions matching the reference, which is what the old "Avg. Identity"
    actually measured without saying so.
    """

    length = len(sequence)
    if length == 0:
        return {"length": 0, "covered": 0, "coverage_percent": 0.0,
                "identity_percent": None, "identity_basis": "covered_positions"}
    ambiguous = sum(1 for base in sequence if base in "nN")
    covered = length - ambiguous
    # An N is not covered, in either case. An upper-case N (a reference that
    # holds an N itself) was counted as a match and not as covered, so the
    # identity could be more than 100 percent.
    matches = sum(1 for base in sequence if base.isupper() and base != "N")
    return {
        "length": length,
        "covered": covered,
        "coverage_percent": round(100.0 * covered / length, 2),
        "identity_percent": round(100.0 * matches / covered, 2) if covered else None,
        "identity_basis": "covered_positions",
    }
