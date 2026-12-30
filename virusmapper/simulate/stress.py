"""A large synthetic read set, for timing VirusMAPPER on your own computer.

``generate`` writes about ten gigabytes of paired FASTQ by default. Run
VirusMAPPER on it to see how long a sample of that size takes on the computer
in front of you, and how much memory it needs.

What the set is NOT
-------------------
It is not evidence about detection on real samples. No sample was sequenced:
a program wrote every read, from the reference catalogue and from random
sequence. A run on these files measures the speed and the memory of one
computer and nothing else. No detection performance figure of any kind may be
taken from it, and this module states none.

What is written into ``out_dir``
--------------------------------
``stress_mixed_R1.fastq``, ``stress_mixed_R2.fastq``
    Read pairs. A share of them (``virus_share``) comes from the genomes of the
    catalogue, each genome changed once to ``identity`` percent with the
    existing ``IdentityMutator``. The rest comes from the background below.
    Virus pairs sit among the background pairs at random positions.
``stress_virus_only_R1.fastq``, ``stress_virus_only_R2.fastq``
    Virus pairs only. Not written when ``virus_only_gb`` is 0.
``stress_background.fasta``
    The background, 70 bases per line, so that ``makeblastdb`` can build a host
    database from it. It is random sequence with a GC content of about 0.36.
    It is not a plant genome and has none of the structure of one: no genes,
    no repeats, nothing a virus could resemble.
``stress_truth.json``
    Every parameter, the seed, the pairs written from each source, the size of
    each file, and a note saying what the data are.

How the reads are made
----------------------
The method is the small simulator's, with shortcuts that make ten gigabytes
practical in pure Python. Each shortcut is an approximation and is listed here
and in the truth file.

* A fragment length is drawn from ``InsertSizeModel`` and limited as
  ``ReadPairSampler`` limits it: not longer than the genome, not shorter than
  one read. R1 is the first ``read_length`` bases of the fragment, R2 the first
  ``read_length`` bases of its reverse complement.
* Sequencing errors: each read gets one substituted base, at a random position,
  with probability ``error_rate * read_length``. No read gets two.
* Qualities: 256 quality strings are sampled once with ``QualityModel`` and
  every read takes one of them. They are not tied to the substituted base.
* The virus pairs are spread evenly over blocks of 20,000 pairs and placed at
  random inside each block. Each one comes from a genome picked at random, all
  genomes being equally likely.

Every FASTQ record has the same number of bytes, so the number of pairs for a
requested size is known before the first one is written. A read is named
``VMSTRESS:1:<set>:1:<block>:<number in block>:<source>``, where source ``000``
is the background and the others are numbered in the truth file. The names are
there so that the counts in the truth file can be checked against the files.

The same arguments give byte-identical files on the same Python version.

The background is held in memory on both strands, about two bytes for each
base, and somewhat more while it is being made.
"""

import json
import math
import os
import platform
import random
import shutil
import struct
from itertools import accumulate, chain, repeat

from virusmapper.core import seqio
from virusmapper.core.catalogue import Catalogue
from virusmapper.simulate.insert_model import InsertSizeModel
from virusmapper.simulate.mutator import IdentityMutator
from virusmapper.simulate.quality_model import QualityModel
from virusmapper.simulate.sequence import Sequence

#: The files of one set, by the role each has in the returned ``files``.
FILE_NAMES = {
    "mixed_r1": "stress_mixed_R1.fastq",
    "mixed_r2": "stress_mixed_R2.fastq",
    "virus_only_r1": "stress_virus_only_R1.fastq",
    "virus_only_r2": "stress_virus_only_R2.fastq",
    "background_fasta": "stress_background.fasta",
    "truth": "stress_truth.json",
}

#: Carried in the truth file, so the files cannot be mistaken for a sample.
NOTE = (
    "Synthetic data. A program wrote every read, from the reference catalogue "
    "and from random sequence; no sample was sequenced. These files measure how "
    "long VirusMAPPER takes and how much memory it uses on this computer, and "
    "they measure nothing else. They are not evidence about detection on real "
    "samples, and no detection performance figure may be taken from a run on them."
)

#: Pairs built and written together. Also how often ``stop`` is asked.
PAIRS_PER_BLOCK = 20000
#: Free space asked for, as a multiple of the bytes to be written.
SPACE_MARGIN = 1.05
#: The background's target GC content.
BACKGROUND_GC = 0.36
QUALITY_POOL = 256
FASTA_WIDTH = 70

_PROGRESS_EVERY = 1000000
_BLOCK_DIGITS = 6
_INDEX_DIGITS = len(str(PAIRS_PER_BLOCK - 1))
_MAX_PAIRS = PAIRS_PER_BLOCK * 10 ** _BLOCK_DIGITS
_BACKGROUND_PIECE = 1 << 23
_BACKGROUND_NAME = "stress_background"
_FASTA_HEADER = (
    ">%s synthetic random sequence for load testing, not a genome\n" % _BACKGROUND_NAME
).encode("ascii")
#: The set, as read names carry it. Equal lengths keep every record the same size.
_SET_TAGS = {"mixed": b"MIXED", "virus_only": b"VIRUS"}
#: Room for the truth file in the free-space sum: a base, and a part per genome.
_TRUTH_BYTES = (8192, 512)

_NUCLEOTIDES = b"ACGTURYSWKMBVDHN"
_COMPLEMENT = bytes.maketrans(
    "".join(seqio.IUPAC_COMPLEMENT).encode("ascii"),
    "".join(seqio.IUPAC_COMPLEMENT.values()).encode("ascii"),
)


def _alternatives():
    """For each byte, twelve bases a substitution picks from, none of them itself.

    Twelve, so that one draw serves a base with three alternatives (A, C, G or
    T) and an ambiguity code with four.
    """

    table = []
    for value in range(256):
        others = [bytes([base]) for base in b"ACGT" if base != value]
        table.append(tuple(others * (12 // len(others))))
    return tuple(table)


_ALTERNATIVES = _alternatives()


class StressStopped(Exception):
    """``stop()`` returned true. The partial files have been removed."""


def generate(out_dir, catalogue, size_gb=10.0, virus_only_gb=1.0, seed=2026,
             virus_share=0.02, identity=97, background_mb=50, read_length=101,
             error_rate=0.002, progress=None, stop=None, on_step=None):
    """Write the stress set into ``out_dir`` and return what was written.

    ``catalogue`` is a path ``Catalogue.load`` accepts. ``size_gb`` is the size
    of the two mixed files together and ``virus_only_gb`` that of the two
    virus-only files, in gigabytes of 10^9 bytes. ``background_mb`` is the
    length of the background in millions of bases, and may be a fraction.

    ``progress(message)`` is called at the start, about once per million pairs
    and at the end. ``stop()`` is asked after every block of 20,000 pairs; when
    it returns true the files are closed and removed and ``StressStopped`` is
    raised. The files are removed in the same way if anything else goes wrong
    before the set is complete.

    Earlier stress files in ``out_dir`` are replaced, including a virus-only
    set this call does not write again, so that the folder always matches its
    truth file. Raises ``ValueError`` for an argument that cannot be used and
    when the disk has less free space than 1.05 times what will be written.

    ``on_step(name)`` is called where each part starts: ``background``,
    ``mixed``, and ``virus_only`` when that set is written.

    Returns the content of ``stress_truth.json`` with the paths of the files
    added under ``files``.
    """

    _validate(size_gb, virus_only_gb, seed, virus_share, identity, background_mb,
              read_length, error_rate)
    out_dir = os.path.abspath(os.fspath(out_dir))
    catalogue_path = os.fspath(catalogue)

    inserts = InsertSizeModel()
    longest = max(read_length, max(inserts.lengths))
    background_bases = int(round(background_mb * 1e6))
    if background_bases < longest:
        raise ValueError(
            "background_mb=%r gives %d bases of background, and at least %d are needed "
            "to cut the longest fragment from it" % (background_mb, background_bases, longest)
        )

    loaded = Catalogue.load(catalogue_path)
    genomes, skipped = _usable_genomes(loaded, read_length)
    if not any(len(bases) >= longest for _reference, bases in genomes):
        raise ValueError(
            "the catalogue at %s has no genome of at least %d bases, the longest "
            "fragment the reads are cut from" % (catalogue_path, longest)
        )

    code_width = max(3, len(str(len(genomes))))
    record_bytes = (
        len(_prefix(_SET_TAGS["mixed"], 0)) + len(_tail(0, 0, 1, code_width))
        + 2 * read_length + 4
    )
    pair_bytes = 2 * record_bytes
    mixed_pairs = _pairs_for("size_gb", size_gb, pair_bytes)
    virus_only_pairs = _pairs_for("virus_only_gb", virus_only_gb, pair_bytes)
    mixed_virus_pairs = int(round(virus_share * mixed_pairs))
    fasta_bytes = (
        len(_FASTA_HEADER) + background_bases + -(-background_bases // FASTA_WIDTH)
    )

    paths = {role: os.path.join(out_dir, name) for role, name in FILE_NAMES.items()}
    os.makedirs(out_dir, exist_ok=True)
    _require_space(
        out_dir,
        (mixed_pairs + virus_only_pairs) * pair_bytes + fasta_bytes
        + _TRUTH_BYTES[0] + _TRUTH_BYTES[1] * len(loaded),
        paths,
    )

    run = _Run(progress, stop, mixed_pairs + virus_only_pairs)
    run.check()
    # One stream of random numbers for each job, so that the mixed set, for
    # one, does not change with the size of the virus-only set.
    master = random.Random(seed)
    seeds = {
        job: master.getrandbits(64)
        for job in ("background", "genomes", "qualities", "mixed", "virus_only")
    }
    _remove(paths.values())
    step = on_step or (lambda _name: None)
    try:
        step("background")
        run.report(", making the background")
        background = _background(seeds["background"], background_bases, run.check)
        _write_fasta(paths["background_fasta"], background, run.check)
        gc_count = background.count(b"G") + background.count(b"C")

        reads = _Reads(
            read_length=read_length,
            background=background,
            viruses=_mutated(genomes, identity, seeds["genomes"], run.check),
            inserts=inserts,
            quality_seed=seeds["qualities"],
            error_chance=error_rate * read_length,
            code_width=code_width,
        )
        step("mixed")
        sets = {
            "mixed": _write_set(
                run, reads, random.Random(seeds["mixed"]), "mixed",
                paths["mixed_r1"], paths["mixed_r2"], mixed_pairs, mixed_virus_pairs,
            ),
            "virus_only": None,
        }
        if virus_only_pairs:
            step("virus_only")
            sets["virus_only"] = _write_set(
                run, reads, random.Random(seeds["virus_only"]), "virus_only",
                paths["virus_only_r1"], paths["virus_only_r2"],
                virus_only_pairs, virus_only_pairs,
            )

        accessions = [reference.accession for reference, _bases in genomes]
        for name, written in sets.items():
            if written is not None:
                written["r1"] = FILE_NAMES[name + "_r1"]
                written["r2"] = FILE_NAMES[name + "_r2"]
                written["pairs_by_accession"] = dict(zip(accessions, written.pop("tally")))

        truth = {
            "generator": "virusmapper.simulate.stress",
            "note": NOTE,
            "seed": seed,
            "parameters": {
                "catalogue": catalogue_path,
                "size_gb": size_gb,
                "virus_only_gb": virus_only_gb,
                "seed": seed,
                "virus_share": virus_share,
                "identity": identity,
                "background_mb": background_mb,
                "read_length": read_length,
                "error_rate": error_rate,
            },
            "python_version": platform.python_version(),
            "catalogue": {
                "catalogue_id": loaded.metadata.get("catalogue_id"),
                "version": loaded.metadata.get("version"),
                "catalogue_sha256": loaded.metadata.get("catalogue_sha256"),
                "sequence_sha256": loaded.metadata.get("sequence_sha256"),
                "genomes": len(loaded),
                "genomes_used": len(genomes),
                "genomes_skipped": skipped,
            },
            "method": _method(inserts, read_length, error_rate, code_width),
            "record_bytes": record_bytes,
            "background": {
                "file": FILE_NAMES["background_fasta"],
                "name": _BACKGROUND_NAME,
                "bases": background_bases,
                "gc_content": round(gc_count / background_bases, 4),
                "description": (
                    "Random sequence with a GC content of about %.2f. It is not a plant "
                    "genome and has none of the structure of one." % BACKGROUND_GC
                ),
            },
            "sources": [{"code": "0" * code_width, "source": "background"}] + [
                {
                    "code": "%0*d" % (code_width, number),
                    "source": "catalogue",
                    "accession": reference.accession,
                    "name": reference.name,
                    "length": len(bases),
                    "identity_percent": identity,
                }
                for number, (reference, bases) in enumerate(genomes, start=1)
            ],
            "sets": sets,
            "bytes": {
                FILE_NAMES[role]: os.path.getsize(path)
                for role, path in paths.items()
                if role != "truth" and os.path.isfile(path)
            },
        }
        with open(paths["truth"], "w", encoding="utf-8", newline="\n") as handle:
            handle.write(json.dumps(truth, indent=2) + "\n")
    except BaseException:
        # Half a set is of no use and can be ten gigabytes. This covers a stop,
        # a full disk and Ctrl-C alike.
        _remove(paths.values(), strict=False)
        raise

    # Outside the clean-up above: the set is whole by now and is kept, whatever
    # the caller's own function does with this last message.
    run.report(", finished")
    result = dict(truth)
    result["files"] = {role: path for role, path in paths.items() if os.path.isfile(path)}
    return result


def _validate(size_gb, virus_only_gb, seed, virus_share, identity, background_mb,
              read_length, error_rate):
    """Raise ValueError when an argument of ``generate`` has a value that cannot be used."""

    for name, value in (
        ("size_gb", size_gb), ("virus_only_gb", virus_only_gb), ("virus_share", virus_share),
        ("identity", identity), ("background_mb", background_mb), ("error_rate", error_rate),
    ):
        _require_number(name, value)
    if isinstance(seed, bool) or not isinstance(seed, int):
        raise ValueError("seed must be a whole number, not %r" % (seed,))
    if isinstance(read_length, bool) or not isinstance(read_length, int) or read_length < 30:
        raise ValueError("read_length must be a whole number of at least 30, not %r"
                         % (read_length,))
    if size_gb <= 0:
        raise ValueError("size_gb must be greater than 0, not %r" % (size_gb,))
    if virus_only_gb < 0:
        raise ValueError("virus_only_gb must not be negative (0 skips that set), not %r"
                         % (virus_only_gb,))
    if background_mb < 0:
        raise ValueError("background_mb must not be negative, not %r" % (background_mb,))
    if not 0 < virus_share < 1:
        raise ValueError("virus_share must be greater than 0 and less than 1, not %r"
                         % (virus_share,))
    if not 50 <= identity <= 100:
        raise ValueError("identity must be between 50 and 100 percent, not %r" % (identity,))
    if error_rate < 0 or error_rate * read_length > 1:
        raise ValueError(
            "error_rate must be between 0 and 1/read_length (%.4g for reads of %d bases), "
            "because a read gets one substituted base at most; got %r"
            % (1.0 / read_length, read_length, error_rate)
        )


def _require_number(name, value):
    """Raise ValueError unless the value is a finite number and not True or False."""

    try:
        usable = (
            not isinstance(value, bool)
            and isinstance(value, (int, float))
            and math.isfinite(value)
        )
    except OverflowError:
        usable = False
    if not usable:
        raise ValueError("%s must be a number, not %r" % (name, value))


def _pairs_for(name, gigabytes, pair_bytes):
    """The pairs that come nearest to the size asked for."""

    pairs = int(round(gigabytes * 1e9 / pair_bytes))
    if gigabytes > 0 and pairs < 1:
        raise ValueError(
            "%s=%r is less than one read pair, which is %d bytes" % (name, gigabytes, pair_bytes)
        )
    if pairs > _MAX_PAIRS:
        raise ValueError(
            "%s=%r is more than this generator numbers, which is %d read pairs"
            % (name, gigabytes, _MAX_PAIRS)
        )
    return pairs


def _require_space(out_dir, to_write, paths):
    """Raise ValueError when the disk has too little free space for the set.

    Refuse before the first byte rather than fill the disk after an hour.

    Stress files already in the folder are replaced, so their space counts as
    available.
    """

    needed = int(math.ceil(to_write * SPACE_MARGIN))
    replaced = sum(os.path.getsize(path) for path in paths.values() if os.path.isfile(path))
    available = shutil.disk_usage(out_dir).free + replaced
    if available < needed:
        raise ValueError(
            "Not enough free disk space in %s: the stress set needs %s GB, which includes "
            "a margin of 5 percent, and %s GB are available."
            % (out_dir, _gigabytes(needed), _gigabytes(available))
        )


def _gigabytes(count):
    """Return a count of bytes as text in gigabytes, with about three digits."""

    value = count / 1e9
    return "%.0f" % value if value >= 100 else "%.3g" % value


def _remove(paths, strict=True):
    """Delete the files, passing over any that do not exist."""

    for path in paths:
        try:
            os.remove(path)
        except FileNotFoundError:
            pass
        except OSError:
            if strict:
                raise


class _Run:
    """Progress and the stop request, counted over both sets together."""

    def __init__(self, progress, stop, total):
        """Store the progress and stop functions and the total number of pairs to write."""

        self.progress = progress
        self.stop = stop
        self.total = total
        self.done = 0

    def report(self, state=""):
        """Send a progress message that says how many read pairs are written so far."""

        if self.progress is not None:
            self.progress(
                "Stress set: %d of %d read pairs written (%d percent)%s"
                % (self.done, self.total, 100 * self.done // self.total, state)
            )

    def check(self):
        """Raise ``StressStopped`` when the stop function says to stop."""

        if self.stop is not None and self.stop():
            raise StressStopped(
                "The stress set was stopped before it was complete; "
                "the partial files have been removed."
            )

    def wrote(self, pairs):
        """Count the pairs just written, report at each million, and check for a stop."""

        before = self.done
        self.done += pairs
        if self.done // _PROGRESS_EVERY != before // _PROGRESS_EVERY:
            self.report()
        self.check()


def _usable_genomes(catalogue, read_length):
    """``(reference, bases)`` for each genome a read can be cut from, and the rest."""

    usable = []
    skipped = []
    for reference in catalogue:
        bases = (reference.sequence or "").upper()
        try:
            strange = bases.encode("ascii").translate(None, _NUCLEOTIDES)
        except UnicodeEncodeError:
            strange = True
        if not bases:
            reason = "no sequence in the catalogue"
        elif strange:
            reason = "characters that are not nucleotide codes"
        elif len(bases) < read_length:
            reason = "shorter than one read"
        else:
            usable.append((reference, bases))
            continue
        skipped.append({"accession": reference.accession, "reason": reason})
    return usable, skipped


def _mutated(genomes, identity, seed, check):
    """Each genome changed once to ``identity`` percent, as bytes."""

    mutator = IdentityMutator()
    rng = random.Random(seed)
    result = []
    for _reference, bases in genomes:
        result.append(mutator.mutate(Sequence(bases), identity, rng).bases.encode("ascii"))
        check()
    return result


def _background_table():
    """Return a table that turns each of the 256 byte values into a base.

    256 bytes to bases: each of C and G as often as the GC content asks.
    """

    strong = int(round(BACKGROUND_GC * 128))
    weak = 128 - strong
    return b"A" * weak + b"T" * weak + b"C" * strong + b"G" * strong


def _background(seed, bases, check):
    """Return the background: a random sequence of the given number of bases.

    Random bytes turned into bases, one table lookup for each.
    """

    rng = random.Random(seed)
    table = _background_table()
    pieces = []
    left = bases
    while left:
        size = min(left, _BACKGROUND_PIECE)
        pieces.append(rng.randbytes(size).translate(table))
        left -= size
        check()
    return b"".join(pieces)


def _write_fasta(path, bases, check):
    """Write the background sequence to a FASTA file, in lines of ``FASTA_WIDTH`` bases."""

    step = FASTA_WIDTH * 20000
    with open(path, "wb") as handle:
        handle.write(_FASTA_HEADER)
        for begin in range(0, len(bases), step):
            piece = bases[begin:begin + step]
            lines = [piece[at:at + FASTA_WIDTH] for at in range(0, len(piece), FASTA_WIDTH)]
            handle.write(b"\n".join(lines) + b"\n")
            check()


def _prefix(tag, block):
    """The part of a read name that a whole block shares."""

    return b"@VMSTRESS:1:%s:1:%0*d:" % (tag, _BLOCK_DIGITS, block)


def _tail(index, code, mate, code_width):
    """The rest of the header line: number in the block, source, mate."""

    return b"%0*d:%0*d %d:N:0:SYNTH\n" % (_INDEX_DIGITS, index, code_width, code, mate)


def _method(inserts, read_length, error_rate, code_width):
    """Return the description of how the reads were made, for the truth file."""

    return {
        "fragment_lengths": list(inserts.lengths),
        "fragment_weights": list(inserts.weights),
        "fragments": (
            "A fragment length is drawn from the table above and limited to the length of "
            "its genome and to no less than one read."
        ),
        "reads": (
            "R1 is the first %d bases of the fragment and R2 the first %d bases of its "
            "reverse complement." % (read_length, read_length)
        ),
        "errors": (
            "An approximation: each read gets one substituted base at a random position "
            "with probability error_rate * read_length, here %.6g. No read gets two."
            % (error_rate * read_length)
        ),
        "qualities": (
            "An approximation: %d quality strings were sampled once and each read takes "
            "one of them. They are not tied to the substituted base." % QUALITY_POOL
        ),
        "placing": (
            "Virus pairs are spread evenly over blocks of %d pairs and placed at random "
            "inside each block. Each comes from a genome picked at random, all genomes "
            "being equally likely." % PAIRS_PER_BLOCK
        ),
        "read_names": (
            "VMSTRESS:1:<set>:1:<block>:<number in block>:<source>. The source is the "
            "code listed under sources, %d digits; %s is the background."
            % (code_width, "0" * code_width)
        ),
    }


class _Reads:
    """Builds one block of FASTQ records at a time.

    Everything a pair needs is drawn for the whole block in a few calls, and
    both strands of every source are kept, so that a read is one slice. A
    record is then four pieces joined: the block's prefix, the rest of the
    header, the bases, and a quality string that carries the ``+`` line.
    """

    def __init__(self, read_length, background, viruses, inserts, quality_seed,
                 error_chance, code_width):
        """Prepare what every block shares: the sources, parts of read names, qualities."""

        self.read_length = read_length
        self.cum_weights = list(accumulate(inserts.weights))
        self.insert_picks = range(len(inserts.lengths))
        self.background = self._source(background, inserts)
        self.viruses = [
            self._source(genome, inserts) + (
                _tail(0, number, 1, code_width)[_INDEX_DIGITS:],
                _tail(0, number, 2, code_width)[_INDEX_DIGITS:],
            )
            for number, genome in enumerate(viruses, start=1)
        ]
        self.index_text = [b"%0*d" % (_INDEX_DIGITS, index) for index in range(PAIRS_PER_BLOCK)]
        self.tails1 = [_tail(index, 0, 1, code_width) for index in range(PAIRS_PER_BLOCK)]
        self.tails2 = [_tail(index, 0, 2, code_width) for index in range(PAIRS_PER_BLOCK)]
        quality = QualityModel()
        rng = random.Random(quality_seed)
        self.qualities = [
            b"\n+\n" + quality.sample_encoded(rng, read_length).encode("ascii") + b"\n"
            for _ in range(QUALITY_POOL)
        ]
        self.error_chance = error_chance
        self.log_keep = math.log1p(-error_chance) if 0 < error_chance < 1 else 0.0

    def _source(self, forward, inserts):
        """Both strands, the length, and the fragment lengths limited to it."""

        length = len(forward)
        limited = tuple(max(self.read_length, min(size, length)) for size in inserts.lengths)
        return forward, forward.translate(_COMPLEMENT)[::-1], length, limited

    def block(self, rng, prefix, pairs, virus_pairs, tally):
        """Build one block of read pairs and return the FASTQ text of each mate.

        ``pairs`` records for each mate, as bytes, and the reads given an error.

        ``virus_pairs`` of them come from the catalogue, at random positions.
        ``tally`` counts them by genome.
        """

        read_length = self.read_length
        tails1 = self.tails1
        tails2 = self.tails2
        if virus_pairs < pairs:
            # The fast path: the whole block from the background. The few virus
            # pairs then take the place of some of these.
            forward, reverse, length, sizes = self.background
            chosen = rng.choices(sizes, cum_weights=self.cum_weights, k=pairs)
            draws = struct.unpack("<%dQ" % pairs, rng.randbytes(8 * pairs))
            room = length + 1
            starts = [(draw * (room - size)) >> 64 for draw, size in zip(draws, chosen)]
            reads1 = [forward[start:start + read_length] for start in starts]
            # The fragment's far end, counted on the other strand.
            starts = [length - start - size for start, size in zip(starts, chosen)]
            reads2 = [reverse[start:start + read_length] for start in starts]
        else:
            reads1 = [b""] * pairs
            reads2 = [b""] * pairs
        if virus_pairs:
            tails1 = tails1[:pairs]
            tails2 = tails2[:pairs]
            positions = range(pairs)
            if virus_pairs < pairs:
                positions = rng.sample(positions, virus_pairs)
            viruses = self.viruses
            index_text = self.index_text
            numbers = rng.choices(range(len(viruses)), k=virus_pairs)
            picks = rng.choices(self.insert_picks, cum_weights=self.cum_weights, k=virus_pairs)
            draws = struct.unpack("<%dQ" % virus_pairs, rng.randbytes(8 * virus_pairs))
            for position, number, pick, draw in zip(positions, numbers, picks, draws):
                forward, reverse, length, sizes, end1, end2 = viruses[number]
                size = sizes[pick]
                start = (draw * (length - size + 1)) >> 64
                reads1[position] = forward[start:start + read_length]
                start = length - start - size
                reads2[position] = reverse[start:start + read_length]
                tails1[position] = index_text[position] + end1
                tails2[position] = index_text[position] + end2
                tally[number] += 1

        changed = self._substitute(rng, reads1) + self._substitute(rng, reads2)
        picks = rng.randbytes(2 * pairs)
        quality = self.qualities.__getitem__
        join = b"".join
        return (
            join(chain.from_iterable(
                zip(repeat(prefix), tails1, reads1, map(quality, picks[:pairs])))),
            join(chain.from_iterable(
                zip(repeat(prefix), tails2, reads2, map(quality, picks[pairs:])))),
            changed,
        )

    def _substitute(self, rng, reads):
        """Give some reads one wrong base, in place. Returns how many."""

        chance = self.error_chance
        if chance <= 0:
            return 0
        draw = rng.random
        if chance >= 1:
            chosen = range(len(reads))
        else:
            chosen = _one_in(draw, len(reads), self.log_keep)
        span = self.read_length * 12
        changed = 0
        for index in chosen:
            position, choice = divmod(int(draw() * span), 12)
            read = reads[index]
            reads[index] = (
                read[:position] + _ALTERNATIVES[read[position]][choice] + read[position + 1:]
            )
            changed += 1
        return changed


def _one_in(draw, count, log_keep):
    """Indexes below ``count``, each taken with the same chance, in order.

    The gap to the next one is drawn rather than a yes or no for every index,
    so the cost is one random number for each index taken, not for each read.
    """

    index = 0
    while True:
        gap = math.log(1.0 - draw()) / log_keep
        if gap >= count - index:
            return
        index += int(gap)
        yield index
        index += 1


def _write_set(run, reads, rng, name, path1, path2, pairs, virus_pairs):
    """One pair of FASTQ files. Returns the counts for the truth file."""

    tag = _SET_TAGS[name]
    tally = [0] * len(reads.viruses)
    written = 0
    virus_written = 0
    changed = 0
    block = 0
    with open(path1, "wb") as out1, open(path2, "wb") as out2:
        while written < pairs:
            count = min(PAIRS_PER_BLOCK, pairs - written)
            # The share kept exact: this block gets what brings the running
            # total of virus pairs to its place on a straight line.
            virus = virus_pairs * (written + count) // pairs - virus_written
            data1, data2, errors = reads.block(rng, _prefix(tag, block), count, virus, tally)
            out1.write(data1)
            out2.write(data2)
            written += count
            virus_written += virus
            changed += errors
            block += 1
            run.wrote(count)
    return {
        "pairs": written,
        "background_pairs": written - virus_written,
        "virus_pairs": virus_written,
        "reads_with_substituted_base": changed,
        "tally": tally,
    }
