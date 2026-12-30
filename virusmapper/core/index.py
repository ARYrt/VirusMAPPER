"""The BLAST index over a catalogue's sequences.

The index is derived data. It is built from ``sequences.fasta`` by
``makeblastdb`` and can be rebuilt at any time, so it is never committed and
never shipped: a BLAST+ linked against a newer LMDB writes an index that NCBI's
own binaries cannot open, and the reverse, so an index copied between machines
is not guaranteed to be readable on the second one.

This lives in the engine rather than in the command line so that the optional
window can build an index too. Somebody using the window cannot be expected to
open a terminal first.
"""

import os
import subprocess

from virusmapper.core import tools
from virusmapper.core.catalogue import Catalogue

#: Any one of these beside the stem means an index exists.
INDEX_SUFFIXES = (".nin", ".nal")


class IndexBuildError(RuntimeError):
    """makeblastdb could not build the index."""


def locate(path):
    """``(catalogue, directory, sequences, stem)`` for a catalogue path."""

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
    return any(os.path.isfile(stem + suffix) for suffix in INDEX_SUFFIXES)


def is_current(stem, sequences):
    """An index exists and is not older than the sequences it was built from."""

    present = [stem + suffix for suffix in INDEX_SUFFIXES if os.path.isfile(stem + suffix)]
    if not present or not os.path.isfile(sequences):
        return False
    return min(os.path.getmtime(item) for item in present) >= os.path.getmtime(sequences)


def build(path, force=False):
    """Build the index for a catalogue. Returns ``(stem, records, built)``.

    ``built`` is ``False`` when an index was already present and current, in
    which case nothing was run.
    """

    catalogue, _directory, sequences, stem = locate(path)
    if not os.path.isfile(sequences):
        raise FileNotFoundError("catalogue has no sequence file at " + sequences)
    if not force and is_current(stem, sequences):
        return stem, len(catalogue), False

    tools.require("makeblastdb")
    makeblastdb = tools.find("makeblastdb")
    command = [
        makeblastdb.path, "-in", sequences, "-dbtype", "nucl",
        "-out", stem, "-parse_seqids",
        "-title", str(catalogue.metadata.get("catalogue_id", "virusmapper")),
    ]
    try:
        completed = subprocess.run(command, capture_output=True, text=True, check=False)
    except OSError as error:
        raise IndexBuildError("makeblastdb could not be run: %s" % error) from error
    if completed.returncode != 0:
        reason = tools.explain_failure(completed.returncode, completed.stderr) or (
            (completed.stderr or "").strip()[:2000] or "no message")
        raise IndexBuildError(
            "makeblastdb failed (exit %d) while indexing %s: %s"
            % (completed.returncode, sequences, reason)
        )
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
        progress("building the BLAST index (first use of this catalogue)")
    build(path, force=True)
    return stem, True
