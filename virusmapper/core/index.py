"""The BLAST index over a catalogue's sequences.

The index is derived data. It is built from ``sequences.fasta`` by
``makeblastdb`` and can be rebuilt at any time, so it is never committed and
never shipped: a BLAST+ linked against a newer LMDB writes an index that NCBI's
own binaries cannot open, and the reverse, so an index copied between machines
is not guaranteed to be readable on the second one.

This lives in the engine rather than in the command line so that the optional
window can build an index too. Somebody using the window cannot be expected to
open a terminal first.

A masked catalogue
------------------

``db build --mask`` writes the masked regions of a catalogue as lower case in
``sequences.fasta``. That alone does nothing to a search: ``makeblastdb`` does
not read the case of its input, and ``blastn -soft_masking`` is about the
query. A mask reaches the search only as mask data inside the index, named
when the search is run. So for a catalogue that says it is masked, the index
is built in three steps:

1. the sequences are written again with ``lcl|`` in front of every name;
2. ``convert2blastmask`` turns their lower case into mask data;
3. ``makeblastdb`` is given both, and stores the mask under the name
   :data:`MASK_ID`.

The ``lcl|`` is not decoration. With bare names the two programs disagree:
``makeblastdb -parse_seqids`` reads ``NC_001616.1`` as a RefSeq accession and
``convert2blastmask -parse_seqids`` reads it as a local name, no interval finds
its sequence, and ``makeblastdb`` says so in one line and still exits with
status 0. Seen with BLAST+ 2.12.0 and 2.17.0. A name that is local for both
cannot be read two ways.

What was done is written beside the index in ``<stem>.nmask.json``, and the
search reads it there (:func:`soft_mask_id`): the option is passed only to an
index that holds the mask. An index built before this, or by hand, has no such
file and is searched as it always was.
"""

import json
import os
import re
import shutil
import tempfile

from virusmapper.core import tools
from virusmapper.core.catalogue import Catalogue

#: Any one of these beside the stem means an index exists.
INDEX_SUFFIXES = (".nin", ".nal")

#: The name the mask is stored under in the index, and the one a search asks for.
MASK_ID = "vm_mask"

#: What `db index` writes down about the mask, beside the index. The name
#: starts like the index files on purpose: it belongs to the index, and
#: whoever removes ``sequences.n*`` to remove an index removes it too.
MASK_RECORD_SUFFIX = ".nmask.json"

#: Deletes the lower case letters of a line, to count them without a loop.
_NOT_LOWER = {ord(letter): None for letter in "abcdefghijklmnopqrstuvwxyz"}

#: The files `makeblastdb -mask_data` adds to an index.
_MASK_FILE = r"(\.\d+)?\.na[abc]$"


class IndexBuildError(RuntimeError):
    """makeblastdb could not build the index."""


def locate(path):
    """Load a catalogue and return it with its folder, sequence file and index name.

    ``(catalogue, directory, sequences, stem)`` for a catalogue path.
    """

    if os.path.isdir(path):
        directory = path
        catalogue_path = os.path.join(path, "catalogue.json")
        if not os.path.isfile(catalogue_path):
            raise FileNotFoundError("no catalogue.json in " + path)
    else:
        directory = os.path.dirname(os.path.abspath(path))
        catalogue_path = path
    catalogue = Catalogue.load(catalogue_path)
    sequences = os.path.join(
        directory, catalogue.metadata.get("sequence_file", "sequences.fasta"))
    stem = os.path.join(directory, catalogue.metadata.get("blast_db_name", "sequences"))
    return catalogue, directory, sequences, stem


def exists(stem):
    """Return True if an index file exists for this index name."""

    return any(os.path.isfile(stem + suffix) for suffix in INDEX_SUFFIXES)


def is_current(stem, sequences):
    """An index exists, is not older than its sequences, and holds their mask.

    The last part is for a catalogue that was masked before masks were carried
    into the index: its index is as new as its sequences and searches the
    masked regions all the same, so it is not current.
    """

    present = [stem + suffix for suffix in INDEX_SUFFIXES if os.path.isfile(stem + suffix)]
    if not present or not os.path.isfile(sequences):
        return False
    if min(os.path.getmtime(item) for item in present) < os.path.getmtime(sequences):
        return False
    return not mask_owed(stem)


def mask_record_path(stem):
    """Return the path of the file that records the mask of an index."""

    return str(stem) + MASK_RECORD_SUFFIX


def read_mask(stem):
    """What was written down about the mask when this index was built, or ``None``.

    ``None`` for an index built before masks were carried into it, and for one
    built by hand with ``makeblastdb``.
    """

    try:
        with open(mask_record_path(stem), "r", encoding="utf-8") as handle:
            record = json.load(handle)
    except (OSError, ValueError):
        return None
    return record if isinstance(record, dict) else None


def _mask_files(stem):
    """Return the paths of the mask files of an index, sorted by name."""

    directory, base = os.path.split(str(stem))
    wanted = re.compile(re.escape(base) + _MASK_FILE)
    try:
        names = os.listdir(directory or ".")
    except OSError:
        return []
    return [os.path.join(directory, name) for name in sorted(names) if wanted.match(name)]


def soft_mask_id(stem):
    """The name to give ``blastn -db_soft_mask``, or ``None``.

    ``None`` unless this index holds a mask: the record beside it says so and
    the mask files are there. The second half matters when somebody has built
    the index again by hand since, because ``blastn`` only warns about a mask
    it cannot find and then searches without it.
    """

    record = read_mask(stem)
    if not record or not record.get("applied") or not _mask_files(stem):
        return None
    return str(record.get("mask_id") or MASK_ID)


def _catalogue_masking(stem):
    """The ``masking`` entry of the ``catalogue.json`` beside an index, or ``None``."""

    path = os.path.join(os.path.dirname(os.path.abspath(str(stem))), "catalogue.json")
    try:
        with open(path, "r", encoding="utf-8") as handle:
            document = json.load(handle)
    except (OSError, ValueError):
        return None
    return document.get("masking") if isinstance(document, dict) else None


def _holds(record, stem):
    """This index holds the mask of a masked catalogue, or there was none to hold."""

    if record is None:
        return False
    if record.get("applied"):
        return bool(_mask_files(stem))
    # Built for a masked catalogue in which nothing was in lower case. An index
    # built while the catalogue was not masked says so with a reason and no count.
    return record.get("masked_bases") == 0


def _owed(masking, stem):
    """The catalogue is masked and this index does not hold its mask."""

    return bool(masking) and not _holds(read_mask(stem), stem)


def mask_owed(stem):
    """Whether the catalogue beside this index is masked while the index is not.

    True for a catalogue masked before masks were carried into the index, and
    for one that was built again with a mask over an index made without one.
    Such an index still works, and the search runs without the mask until
    ``virusmapper db index`` has built it again.
    """

    record = read_mask(stem)
    if record is not None and record.get("applied") and _mask_files(stem):
        # It holds a mask: nothing is owed, and the catalogue is not read.
        return False
    return _owed(_catalogue_masking(stem), stem)


def _run(command, program, sequences):
    """Run a program and raise IndexBuildError if it cannot start or fails."""

    try:
        completed = tools.execute(command)
    except OSError as error:
        raise IndexBuildError("%s could not be run: %s" % (program, error)) from error
    if completed.returncode != 0:
        reason = tools.explain_failure(completed.returncode, completed.stderr) or (
            (completed.stderr or "").strip()[:2000] or "no message")
        raise IndexBuildError(
            "%s failed (exit %d) while indexing %s: %s"
            % (program, completed.returncode, sequences, reason)
        )
    return completed


def _write_local_names(sequences, target):
    """Copy the sequences with ``lcl|`` before each name. Returns the counts.

    Lower case is counted on the way, because it is the mask: how many bases,
    in how many records.
    """

    records = bases = masked_bases = masked_records = 0
    masked_here = False
    with open(sequences, "r", encoding="utf-8", errors="replace") as source, \
            open(target, "w", encoding="utf-8", newline="\n") as out:
        for line in source:
            if line.startswith(">"):
                masked_records += masked_here
                masked_here = False
                records += 1
                name = line[1:].split()[0] if line[1:].split() else ""
                if name.startswith("lcl|"):
                    name = name[4:]
                out.write(">lcl|%s\n" % name)
                continue
            text = line.strip()
            if not text:
                continue
            bases += len(text)
            lower = len(text) - len(text.translate(_NOT_LOWER))
            if lower:
                masked_bases += lower
                masked_here = True
            out.write(text + "\n")
    masked_records += masked_here
    return {"records": records, "bases": bases,
            "masked_bases": masked_bases, "masked_records": masked_records}


def _stored_mask_bases(stem):
    """How many bases the index itself says are masked, or ``None`` if it cannot be asked.

    Asked with ``blastdbcmd``, which is optional. This is the check that the
    mask in the index is the mask in the catalogue, and not only that
    ``makeblastdb`` raised no error.
    """

    blastdbcmd = tools.find("blastdbcmd")
    if not blastdbcmd.available:
        return None
    try:
        info = tools.execute([blastdbcmd.path, "-db", stem, "-info"])
    except OSError:
        return None
    number = None
    for line in (info.stdout or "").splitlines():
        fields = line.split()
        if len(fields) >= 2 and fields[0].isdigit() and fields[1] == MASK_ID:
            number = fields[0]
            break
    if info.returncode != 0 or number is None:
        return 0 if info.returncode == 0 else None
    try:
        listed = tools.execute(
            [blastdbcmd.path, "-db", stem, "-entry", "all", "-outfmt", "%m" + number])
    except OSError:
        return None
    if listed.returncode != 0:
        return None
    total = 0
    for start, end in re.findall(r"(\d+)-(\d+)", listed.stdout or ""):
        total += int(end) - int(start)
    return total


def _forget_mask(stem):
    """Remove what an earlier, masked index left: its mask files and its record."""

    for path in _mask_files(stem) + [mask_record_path(stem)]:
        try:
            os.remove(path)
        except OSError:
            pass


def _write_mask_record(stem, record):
    """Write the record of the mask beside the index and return it."""

    record = dict({"written_by": "virusmapper db index"}, **record)
    with open(mask_record_path(stem), "w", encoding="utf-8", newline="\n") as handle:
        json.dump(record, handle, indent=2)
        handle.write("\n")
    return record


def _plain_command(makeblastdb, sequences, stem, title):
    """Build the makeblastdb command for an index without a mask."""

    return [
        makeblastdb.path, "-in", sequences, "-dbtype", "nucl",
        "-out", stem, "-parse_seqids", "-title", title,
    ]


def _work_folder(directory):
    """A folder for the two files the masked build needs for a moment.

    Beside the index, where there is room for a second copy of the sequences.
    makeblastdb reads -mask_data as a list separated by commas, so a folder
    with a comma in its name cannot hold the mask data, and the system's
    temporary folder is used for it.
    """

    for parent in (directory, None):
        work = tempfile.mkdtemp(prefix=".index-", dir=parent)
        if "," not in work:
            return work
        shutil.rmtree(work, ignore_errors=True)
    raise IndexBuildError(
        "the mask cannot be given to makeblastdb from a folder with a comma in "
        "its name, and both %s and the temporary folder have one" % directory
    )


def _build_masked(makeblastdb, sequences, stem, title):
    """Build the index of a masked catalogue with its mask inside. Returns the record."""

    convert = tools.find("convert2blastmask")
    if not convert.available:
        raise IndexBuildError(
            "this catalogue is masked, and its mask can only be carried into the "
            "search index with convert2blastmask, which %s. It is part of BLAST+, "
            "and the portable download carries it. No index was built: an index "
            "without the mask would search the masked regions and not say so. "
            "Run `virusmapper doctor` to see what was found."
            % ("was not found" if not convert.found
               else "does not start (%s)" % convert.error)
        )

    work = _work_folder(os.path.dirname(os.path.abspath(stem)))
    try:
        named = os.path.join(work, "sequences.fasta")
        counts = _write_local_names(sequences, named)
        if not counts["masked_bases"]:
            # Masking was chosen and the maskers found nothing to mask, which
            # is what a small set of ordinary genomes gives. There is no mask
            # to carry, so the index is the plain one.
            _run(_plain_command(makeblastdb, sequences, stem, title), "makeblastdb", sequences)
            _forget_mask(stem)
            return dict(counts, applied=False,
                        reason="the catalogue is masked and none of its bases is in lower case")
        if counts["masked_bases"] >= counts["bases"]:
            raise IndexBuildError(
                "every base of %s is in lower case, so a mask made from it would "
                "hide every reference and no read could be found. No index was "
                "built. Lower case is the mask only in a catalogue written by "
                "`virusmapper db build --mask`; build the catalogue again."
                % sequences
            )

        # The text form, not the binary one. On Windows convert2blastmask
        # writes its output as text, which puts a carriage return before every
        # line feed: harmless in text, and it breaks the binary form, so that
        # makeblastdb stopped with "error while reading masks".
        mask_data = os.path.join(work, "mask.asn")
        # No comma in it: makeblastdb reads -mask_desc, like -mask_data and
        # -mask_id, as a list separated by commas.
        described = "the lower case of the sequences.fasta of the catalogue"
        _run([
            convert.path, "-in", named, "-parse_seqids",
            "-masking_algorithm", "other", "-masking_options", described,
            "-outfmt", "maskinfo_asn1_text", "-out", mask_data,
        ], "convert2blastmask", sequences)
        completed = _run([
            makeblastdb.path, "-in", named, "-dbtype", "nucl",
            "-out", stem, "-parse_seqids", "-title", title,
            "-mask_data", mask_data, "-mask_id", MASK_ID, "-mask_desc", described,
        ], "makeblastdb", sequences)
    finally:
        shutil.rmtree(work, ignore_errors=True)

    # makeblastdb exits with status 0 when no interval found its sequence, and
    # says so in one line. An index like that searches the masked regions.
    said = "%s\n%s" % (completed.stdout or "", completed.stderr or "")
    if "No sequences matched" in said or not _mask_files(stem):
        raise IndexBuildError(
            "makeblastdb built an index for %s and left the mask out of it: %s"
            % (sequences, " ".join(
                line.strip() for line in said.splitlines() if "mask" in line.lower())[:500]
               or "it wrote no mask files")
        )
    stored = _stored_mask_bases(stem)
    if stored is not None and stored != counts["masked_bases"]:
        raise IndexBuildError(
            "the index of %s holds a mask over %d bases, and the catalogue has %d "
            "bases in lower case. The two must be the same."
            % (sequences, stored, counts["masked_bases"])
        )
    return dict(
        counts, applied=True, mask_id=MASK_ID,
        checked=("blastdbcmd reads the same number of masked bases back from the index"
                 if stored is not None else "not read back: blastdbcmd was not found"),
        programs={"convert2blastmask": convert.version, "makeblastdb": makeblastdb.version},
    )


def build(path, force=False):
    """Build the index for a catalogue. Returns ``(stem, records, built)``.

    ``built`` is ``False`` when an index was already present and current, in
    which case nothing was run. The index of a masked catalogue is not current
    while it does not hold the mask, whatever its date.
    """

    catalogue, _directory, sequences, stem = locate(path)
    if not os.path.isfile(sequences):
        raise FileNotFoundError("catalogue has no sequence file at " + sequences)
    masking = catalogue.metadata.get("masking")
    if not force and is_current(stem, sequences) and not _owed(masking, stem):
        return stem, len(catalogue), False

    tools.require("makeblastdb")
    makeblastdb = tools.find("makeblastdb")
    title = str(catalogue.metadata.get("catalogue_id", "virusmapper"))
    if masking:
        record = _build_masked(makeblastdb, sequences, stem, title)
    else:
        _run(_plain_command(makeblastdb, sequences, stem, title), "makeblastdb", sequences)
        _forget_mask(stem)
        record = {"applied": False, "reason": "the catalogue is not masked"}
    _write_mask_record(stem, record)
    return stem, len(catalogue), True


def ensure(path, progress=None):
    """Build the index only if there is none. Used by a run, never forces.

    A stale index is left alone here: rebuilding one silently in the middle of
    a run would change what the run searched without anyone having asked.
    `virusmapper db index` is the place that decides an index is out of date.
    """

    _catalogue, _directory, sequences, stem = locate(path)
    if exists(stem) or not os.path.isfile(sequences):
        return stem, False
    if progress is not None:
        progress("preparing the catalogue for its first search (done once)")
    build(path, force=True)
    return stem, True
