"""Each sequence is counted for one reference: the one it fits best.

The search keeps up to 50 references for one sequence. Counting the sequence
for all of them counts the same reads several times: a catalogue with two
records of one virus reported two findings, and the RPM of a run added up to
more than a million. Here every sequence is given to one reference.

The rule:

1. A sequence can only go to a reference of its alignment with the highest bit
   score. When one reference has that score, the sequence goes there.
2. When several references share that score, the sequence is *tied*. The
   references are then taken in turn: each time the one that the most of the
   remaining reads fit best, and it takes all of those reads. So a virus that
   the catalogue holds under several records comes back as few of them, not as
   all of them.
3. When two references are equal in that number, the one whose accession sorts
   first is taken.

A tie is never hidden. The record of a reference says how many of its reads
fit another reference equally well, and names those references. Which of them
is in the sample is not decided by this rule, and the tool does not say that
it is.
"""

import heapq

#: The most references named in ``tied_with`` of one record. The count of
#: tied reads is always whole; only the list of names is cut.
TIED_WITH_LIMIT = 5


class Assignment:
    """What was counted, and what the choice found on the way."""

    def __init__(self, counted, found, tied_reads, tied_with):
        """Keep the counted alignments, the number found, and the ties by reference."""

        #: The alignments that are counted, in the order they were found.
        self.counted = counted
        #: The number of alignments the search found, counted or not.
        self.found = found
        #: Reference -> reads placed there by the tie rule.
        self.tied_reads = tied_reads
        #: Reference -> the other references those reads fit equally well, the
        #: one with the most such reads first.
        self.tied_with = tied_with
        self._counted = frozenset(id(hit) for hit in counted)

    @property
    def not_counted(self):
        """Return the number of alignments that are found and not counted."""

        return self.found - len(self.counted)

    def is_counted(self, hit):
        """Return True if this alignment is one of the counted ones."""

        return id(hit) in self._counted


def _score(hit):
    """Return the bit score of an alignment, or 0 for a program that gives none."""

    score = getattr(hit, "bitscore", None)
    return score if score is not None else 0.0


def _reads(hit):
    """Return the number of reads that an alignment stands for."""

    return getattr(hit, "multiplicity", 1) or 1


def one_reference_each(hits):
    """Give each sequence to one reference, and return the :class:`Assignment`.

    ``hits`` is every alignment of a search. The answer does not depend on
    their order.
    """

    hits = list(hits)
    by_query = {}
    for hit in hits:
        by_query.setdefault(hit.query_id, []).append(hit)

    # For each sequence, its best alignment for each reference that has the
    # highest score; and for each reference, the sequences it is best for.
    best = {}
    fits = {}
    waiting = {}
    for query, alignments in by_query.items():
        top = max(_score(hit) for hit in alignments)
        chosen = {}
        for hit in alignments:
            if _score(hit) == top:
                # One alignment for a reference: the first that was found.
                chosen.setdefault(hit.reference, hit)
        best[query] = chosen
        for reference, hit in chosen.items():
            fits.setdefault(reference, []).append(query)
            waiting[reference] = waiting.get(reference, 0) + _reads(hit)

    # The reference that the most waiting reads fit best takes them all, then
    # the next one among the reads that are left. A number in the heap can be
    # out of date, so it is compared with the true one when it comes out.
    heap = [(-reads, reference) for reference, reads in waiting.items()]
    heapq.heapify(heap)
    placed = {}
    tied_reads = {}
    shared = {}
    while heap:
        reads, reference = heapq.heappop(heap)
        if -reads != waiting[reference]:
            if waiting[reference]:
                heapq.heappush(heap, (-waiting[reference], reference))
            continue
        if not waiting[reference]:
            continue
        for query in fits[reference]:
            if query in placed:
                continue
            chosen = best[query]
            hit = chosen[reference]
            placed[query] = hit
            for name, other in chosen.items():
                waiting[name] -= _reads(other)
            if len(chosen) > 1:
                tied_reads[reference] = tied_reads.get(reference, 0) + _reads(hit)
                others = shared.setdefault(reference, {})
                for name in chosen:
                    if name != reference:
                        others[name] = others.get(name, 0) + _reads(hit)

    tied_with = {
        reference: [name for name, _count in
                    sorted(others.items(), key=lambda item: (-item[1], item[0]))]
        for reference, others in shared.items()
    }
    kept = {id(hit) for hit in placed.values()}
    counted = [hit for hit in hits if id(hit) in kept]
    return Assignment(counted, len(hits), tied_reads, tied_with)
