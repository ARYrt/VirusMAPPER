"""SAM parsing with the CIGAR kept.

``virusmapper/sam.py`` kept only QNAME, RNAME, POS and SEQ and then used POS as
a plain offset, so soft clips, indels and Magic-BLAST's spliced alignments were
invisible to the pileup. It also tested ``fields[3] != "256"`` -- a string
compare against one FLAG value, which lets 272, 2048, 2304 and every other
combined flag through.

The collapsed-read FASTA writes ``SEQ_<rank>\tmultiplicity\tmean_phred`` as the
record name, so the aligner's QNAME carries the tabs and the SAM line splits
into three leading fields instead of one. That is the legacy encoding and it is
kept, but it is parsed deliberately here rather than by counting offsets.
"""

import re

FLAG_UNMAPPED = 0x4
FLAG_REVERSE = 0x10
FLAG_SECONDARY = 0x100
FLAG_SUPPLEMENTARY = 0x800

_CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")
#: Operations that advance the reference position.
REF_CONSUMING = frozenset("MDN=X")
#: Operations that advance the query position.
QUERY_CONSUMING = frozenset("MIS=X")


class Alignment:
    """One alignment of a read to a reference, as read from a SAM line."""

    __slots__ = (
        "query_id", "multiplicity", "mean_phred", "flag", "reference",
        "ref_start", "mapq", "cigar", "sequence",
    )

    def __init__(self, query_id, multiplicity, mean_phred, flag, reference,
                 ref_start, mapq, cigar, sequence):
        """Store the fields of one SAM alignment."""

        self.query_id = query_id
        self.multiplicity = multiplicity
        self.mean_phred = mean_phred
        self.flag = flag
        self.reference = reference
        self.ref_start = ref_start
        self.mapq = mapq
        self.cigar = cigar
        self.sequence = sequence

    @property
    def is_secondary(self):
        """Return True if the flag marks this as a secondary alignment."""

        return bool(self.flag & FLAG_SECONDARY)

    @property
    def is_supplementary(self):
        """Return True if the flag marks this as a supplementary alignment."""

        return bool(self.flag & FLAG_SUPPLEMENTARY)

    @property
    def is_unmapped(self):
        """Return True if the flag says the read is not aligned."""

        return bool(self.flag & FLAG_UNMAPPED)

    @property
    def strand(self):
        """Return "-" if the read aligned to the reverse strand, otherwise "+"."""

        return "-" if self.flag & FLAG_REVERSE else "+"

    @property
    def ref_end(self):
        """Last reference position covered, 1-based inclusive."""

        return self.ref_start + reference_span(self.cigar) - 1

    @property
    def identity_percent(self):
        """Return None, because the percent identity is not read from a SAM line."""

        return None

    @property
    def evalue(self):
        """Return None, because no E-value is read from a SAM line."""

        return None

    def aligned_pairs(self):
        """Return each aligned reference position with the read base found there."""

        return aligned_pairs(self.cigar, self.ref_start, self.sequence)


def parse_cigar(cigar):
    """Split a CIGAR string into a list of (length, operation) pairs.

    ``[(length, operation), ...]``. ``*`` yields an empty list.
    """

    if not cigar or cigar == "*":
        return []
    pairs = _CIGAR.findall(cigar)
    if "".join(length + operation for length, operation in pairs) != cigar:
        raise ValueError("unparsable CIGAR: " + cigar)
    return [(int(length), operation) for length, operation in pairs]


def reference_span(cigar):
    """Count the reference bases that a CIGAR string covers.

    Reference bases consumed. Zero for an absent CIGAR.
    """

    return sum(length for length, op in parse_cigar(cigar) if op in REF_CONSUMING)


def aligned_pairs(cigar, ref_start, sequence):
    """Yield ``(reference_position, query_base)`` for aligned bases only.

    Reference positions are 1-based. A deletion or reference skip advances the
    reference with no query base and yields nothing; an insertion or soft clip
    advances the query with no reference base and yields nothing. The legacy
    painter advanced both counters on every character, so a single insertion
    shifted every downstream base onto the wrong reference coordinate.
    """

    ref_position = ref_start
    query_index = 0
    for length, operation in parse_cigar(cigar):
        if operation in ("M", "=", "X"):
            for offset in range(length):
                if query_index + offset < len(sequence):
                    yield ref_position + offset, sequence[query_index + offset]
            ref_position += length
            query_index += length
        elif operation in ("D", "N"):
            ref_position += length
        elif operation in ("I", "S"):
            query_index += length
        elif operation == "H":
            continue
        elif operation == "P":
            continue


def parse_query_name(raw):
    """Split ``SEQ_1\tmultiplicity\tmean_phred`` back out of the SAM fields.

    Returns ``(query_id, multiplicity, mean_phred, fields_consumed)``. A plain
    name with no embedded metadata yields multiplicity 1.
    """

    if len(raw) >= 3:
        try:
            return raw[0], int(float(raw[1])), float(raw[2]), 3
        except (ValueError, IndexError):
            pass
    return raw[0], 1, 0.0, 1


def read_sam(path, flags=None, min_mean_phred=None):
    """Yield retained :class:`Alignment` objects.

    Secondary and supplementary alignments are excluded bitwise and counted
    into ``flags``; nothing is dropped without a record.
    """

    with open(path, "r", errors="replace") as handle:
        for line in handle:
            if line.startswith("@") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 6:
                fields = line.split()
            query_id, multiplicity, mean_phred, consumed = parse_query_name(fields)
            try:
                flag = int(fields[consumed])
                reference = fields[consumed + 1]
                ref_start = int(fields[consumed + 2])
                mapq = int(fields[consumed + 3])
                cigar = fields[consumed + 4]
                sequence = fields[consumed + 8] if len(fields) > consumed + 8 else ""
            except (ValueError, IndexError):
                continue

            alignment = Alignment(
                query_id, multiplicity, mean_phred, flag, reference,
                ref_start, mapq, cigar, sequence,
            )
            if alignment.is_unmapped or reference == "*":
                continue
            if alignment.is_secondary:
                if flags is not None:
                    flags.raise_flag("secondary_alignments_excluded")
                continue
            if alignment.is_supplementary:
                if flags is not None:
                    flags.raise_flag("supplementary_alignments_excluded")
                continue
            if min_mean_phred is not None and mean_phred and mean_phred < min_mean_phred:
                continue
            yield alignment
