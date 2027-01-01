"""Collapse reads to a non-redundant FASTA.

Two things change from ``virusmapper/sequences.py``:

1. The canonical key is the lexicographically first of the read and its
   **reverse** complement. The legacy code used the plain complement, which is
   a different molecule, so opposite-strand reads were never collapsed and
   every multiplicity -- and therefore every depth and read count reported --
   was wrong in a strand-dependent way. PVDP keys reads correctly
   (Gutierrez et al. 2021, section 2.3); this matches it.
2. The output file is opened once, in ``w`` mode. The legacy writer reopened
   it in ``a+`` once per record, so a second run over the same sample appended
   to the first run's output.
"""

import os

from virusmapper.core import seqio
from virusmapper.core.flags import FlagSet


class CollapsedReads:
    """The non-redundant set, with per-sequence multiplicity and quality."""

    def __init__(self):
        """Start an empty set with all counts at zero."""

        self.multiplicity = {}
        self.phred_total = {}
        self.min_phred = {}
        self.total_reads = 0
        self.ambiguous_reads = 0

    def add(self, sequence, quality, min_base_phred):
        """Add one read to the set and return the key it is stored under."""

        self.total_reads += 1
        key = seqio.canonical(sequence)
        scores = seqio.phred_scores(quality) if quality else []
        mean = sum(scores) / len(scores) if scores else 0.0
        lowest = min(scores) if scores else 0
        if seqio.count_ambiguous(sequence):
            self.ambiguous_reads += 1
        self.multiplicity[key] = self.multiplicity.get(key, 0) + 1
        self.phred_total[key] = self.phred_total.get(key, 0.0) + mean
        if key in self.min_phred:
            self.min_phred[key] = min(self.min_phred[key], lowest)
        else:
            self.min_phred[key] = lowest
        return key

    def mean_phred(self, key):
        """Return the mean quality score of the reads stored under a key."""

        return self.phred_total[key] / self.multiplicity[key]

    def ranked(self):
        """Distinct sequences, most abundant first, ties broken by sequence.

        Sorting on the sequence as a tiebreak keeps the output and therefore
        the read identifiers deterministic between runs on the same input.
        """

        return sorted(self.multiplicity, key=lambda key: (-self.multiplicity[key], key))

    def __len__(self):
        """Return the number of distinct sequences in the set."""

        return len(self.multiplicity)


def collapse(paths, out_fasta, min_base_phred=20, progress=None, flags=None,
             on_fraction=None):
    """Read every FASTQ in ``paths`` and write one FASTA record per sequence.

    Returns ``(CollapsedReads, record_count)``. Record names are ``SEQ_<rank>``
    and the description carries the multiplicity and mean Phred, which is how
    the aligner stage recovers them from the SAM query name.
    """

    flags = flags if flags is not None else FlagSet()
    collapsed = CollapsedReads()
    counts_per_file = []

    sizes = [os.path.getsize(path) for path in paths]
    total_bytes = sum(sizes) or 1

    done = 0
    for path, size in zip(paths, sizes):
        before = collapsed.total_reads
        on_bytes = None
        if on_fraction is not None:
            def on_bytes(position, done=done):
                """Report how much of the input has been read, and the read count."""

                on_fraction(min(1.0, (done + position) / total_bytes), collapsed.total_reads)
        for _name, sequence, quality in seqio.read_fastq(path, on_bytes=on_bytes):
            collapsed.add(sequence, quality, min_base_phred)
            if progress is not None and collapsed.total_reads % 100000 == 0:
                progress("collapsed %d reads" % collapsed.total_reads)
        done += size
        counts_per_file.append(collapsed.total_reads - before)

    if len(counts_per_file) == 2 and counts_per_file[0] != counts_per_file[1]:
        flags.raise_flag(
            "input_mate_mismatch",
            detail={"r1_reads": counts_per_file[0], "r2_reads": counts_per_file[1]},
        )
    if collapsed.ambiguous_reads:
        flags.raise_flag("input_ambiguous_bases", count=collapsed.ambiguous_reads)
    if collapsed.total_reads and len(collapsed) < collapsed.total_reads:
        flags.raise_flag(
            "dedup_strand_collapsed",
            count=collapsed.total_reads - len(collapsed),
        )

    # Counted on the mean, not the minimum. Essentially every 101 nt read has
    # one base under Q20, so the minimum raised this flag on 100 percent of
    # reads in every run, which told the reader nothing. The floor is advisory
    # on the dc-megablast path either way: BLAST takes no qualities, so no base
    # is masked by it. See CHANGELOG.
    low_quality = sum(
        1 for key in collapsed.multiplicity
        if collapsed.mean_phred(key) < min_base_phred
    )
    if low_quality:
        flags.raise_flag("input_quality_low", count=low_quality)

    os.makedirs(os.path.dirname(os.path.abspath(out_fasta)), exist_ok=True)
    written = 0
    with open(out_fasta, "w") as handle:
        for rank, key in enumerate(collapsed.ranked(), start=1):
            written += 1
            handle.write(
                ">SEQ_%d\t%d\t%.2f\n%s\n"
                % (rank, collapsed.multiplicity[key], collapsed.mean_phred(key), key)
            )
    return collapsed, written
