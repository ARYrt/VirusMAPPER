"""Sequence input that tolerates what real data contains.

``virusmapper/sequences.py`` mapped only ``A T G C N`` and raised ``KeyError``
on every other IUPAC code and on lower-case bases. Since that ran inside a Tk
callback, one ambiguous base killed the application. Everything here accepts
the full IUPAC alphabet and either case.
"""

import gzip
import os

IUPAC_COMPLEMENT = {
    "A": "T", "C": "G", "G": "C", "T": "A", "U": "A",
    "R": "Y", "Y": "R", "S": "S", "W": "W", "K": "M", "M": "K",
    "B": "V", "V": "B", "D": "H", "H": "D", "N": "N", "-": "-",
}
_TABLE = str.maketrans(
    "".join(IUPAC_COMPLEMENT) + "".join(IUPAC_COMPLEMENT).lower(),
    "".join(IUPAC_COMPLEMENT.values()) + "".join(IUPAC_COMPLEMENT.values()).lower(),
)
UNAMBIGUOUS = frozenset("ACGT")
AMBIGUOUS = frozenset("RYSWKMBVDHN")


def reverse_complement(sequence):
    """Reverse complement, IUPAC-aware, case preserved.

    The legacy ``complement()`` did not reverse. PVDP keys a read by the
    lexicographically first of the sequence and its *reverse* complement
    (Gutierrez et al. 2021, section 2.3), which is the correct canonical form
    and what this restores.
    """

    return sequence.translate(_TABLE)[::-1]


def canonical(sequence):
    """The lexicographically first of a sequence and its reverse complement."""

    upper = sequence.upper()
    rc = reverse_complement(upper)
    return upper if upper <= rc else rc


def count_ambiguous(sequence):
    """Count the bases of a sequence that are ambiguity codes, such as N or R."""

    return sum(1 for base in sequence.upper() if base in AMBIGUOUS)


def is_gzipped(path):
    """Check whether a file is compressed with gzip.

    Decided per file by its magic bytes, not by the first mate's suffix.

    ``fastq.py`` chose gzip for both mates from file 1's extension, so a plain
    R1 with a gzipped R2 read the second file as binary and produced garbage
    with no error.
    """

    try:
        with open(path, "rb") as handle:
            return handle.read(2) == b"\x1f\x8b"
    except OSError:
        return path.endswith(".gz")


def open_text(path):
    """Open a file for reading as text, whether it is gzipped or not."""

    if is_gzipped(path):
        return gzip.open(path, "rt", errors="replace")
    return open(path, "r", errors="replace")


def _bytes_consumed(handle):
    """How far into the file on disk a text handle has read, compressed or not."""

    buffer = handle.buffer
    if isinstance(buffer, gzip.GzipFile):
        # GzipFile.fileobj is a small wrapper around the real file.
        source = buffer.fileobj
        return getattr(source, "file", source).tell()
    return buffer.tell()


def read_fastq(path, on_bytes=None):
    """Yield ``(name, sequence, quality)``, streaming, with no line buffering.

    ``on_bytes`` is called every few thousand records with the position reached
    in the file, which is the only honest progress figure available before the
    number of reads is known.

    Raises ``ValueError`` on a truncated final record rather than silently
    dropping it.
    """

    records = 0
    with open_text(path) as handle:
        while True:
            records += 1
            if on_bytes is not None and records % 2000 == 0:
                on_bytes(_bytes_consumed(handle))
            header = handle.readline()
            if not header:
                return
            sequence = handle.readline()
            plus = handle.readline()
            quality = handle.readline()
            if not quality:
                raise ValueError("truncated FASTQ record at the end of " + path)
            if not header.startswith("@") or not plus.startswith("+"):
                raise ValueError("malformed FASTQ record in " + path + ": " + header.strip()[:60])
            yield header[1:].strip(), sequence.strip(), quality.strip()


def read_fasta(path):
    """Yield ``(name, sequence)``, joining wrapped lines."""

    name = None
    chunks = []
    with open_text(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name = line[1:]
                chunks = []
            else:
                chunks.append(line)
    if name is not None:
        yield name, "".join(chunks)


def phred_scores(quality, offset=33):
    """Return the quality score of each symbol in a FASTQ quality string."""

    return [ord(symbol) - offset for symbol in quality]


def sample_name(path):
    """Basename up to the first dot, using the platform's path rules.

    The legacy helpers split on ``/`` only, which is wrong for a Windows path.
    """

    return os.path.basename(path).split(".")[0]
