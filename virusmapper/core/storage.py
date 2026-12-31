"""How much disk space VirusMAPPER takes, by kind of file.

It counts the folders that belong to VirusMAPPER and nothing else: the program,
and the folder it keeps its results and databases in. Reads, databases and
results that a person keeps in folders of their own are theirs and not counted.
"""

import os
import shutil
import sys

from virusmapper.core import paths

KINDS = (
    ("results", "Results"),
    ("databases", "Databases and their search indexes"),
    ("files", "Your own files"),
    ("bin", "In the bin"),
    ("blast", "BLAST+ programs"),
    ("program", "VirusMAPPER itself, with its samples"),
    ("other", "Settings and window files"),
)

SEQUENCE_SUFFIXES = (
    ".fasta", ".fa", ".fna", ".fastq", ".fq", ".gb", ".gbk", ".gbff", ".genbank",
)


def program_root():
    """The folder of the program: a bundle, a downloaded copy, or the package."""

    if getattr(sys, "frozen", False):
        return os.path.dirname(os.path.abspath(sys.executable))
    package = paths.install_root()
    above = os.path.dirname(package)
    return above if os.path.isfile(os.path.join(above, "pyproject.toml")) else package


def _places():
    """Return the folders to measure, each with the kind of file it holds.

    ``(folder, kind)``; a folder inside another one has its own kind.
    """

    home, program = paths.data_home(), program_root()
    places = {
        program: "program",
        home: "other",
        paths.cache_home(): "other",
        os.path.join(home, "results"): "results",
        os.path.join(home, "databases"): "databases",
        os.path.join(home, "files"): "files",
        os.path.join(home, "bin"): "bin",
        os.path.join(program, "blast"): "blast",
        os.path.join(program, "_internal", "blast"): "blast",
    }
    return {os.path.realpath(folder): kind for folder, kind in places.items()}


def measure():
    """Bytes and files of each kind, the total, and what the disk has free.

    A link is not followed and a file that cannot be read is left out: this is
    a figure to tidy up by, so it never fails a caller.
    """

    places = _places()
    totals = {kind: {"bytes": 0, "files": 0} for kind, _label in KINDS}
    sequences = 0
    seen = set()
    for root in places:
        for folder, inner, names in os.walk(root):
            if folder in seen or (folder != root and folder in places):
                inner[:] = []       # counted on its own, under its own kind
                continue
            seen.add(folder)
            for name in names:
                try:
                    size = os.lstat(os.path.join(folder, name)).st_size
                except OSError:
                    continue
                total = totals[places[root]]
                total["bytes"] += size
                total["files"] += 1
                plain = name.lower()[:-3] if name.lower().endswith(".gz") else name.lower()
                if plain.endswith(SEQUENCE_SUFFIXES):
                    sequences += size
    home = paths.data_home()
    nearest = home
    while not os.path.isdir(nearest) and os.path.dirname(nearest) != nearest:
        nearest = os.path.dirname(nearest)
    try:
        free = shutil.disk_usage(nearest).free
    except OSError:
        free = None
    return {
        "total_bytes": sum(entry["bytes"] for entry in totals.values()),
        "sequence_bytes": sequences,
        "free_bytes": free,
        "data_folder": home,
        "program_folder": program_root(),
        "kinds": [dict(totals[kind], kind=kind, label=label) for kind, label in KINDS],
    }


def readable(value):
    """Return a number of bytes as short text with a unit.

    ``1530000`` as ``1.5 MB``.
    """

    units = ("B", "KB", "MB", "GB", "TB")
    index = 0
    while value >= 1000 and index < len(units) - 1:
        value /= 1000.0
        index += 1
    return ("%.1f %s" if index and value < 100 else "%.0f %s") % (value, units[index])


def render(measured):
    """Return the measured disk space as a text table, one line for each kind."""

    lines = ["%-38s %10s %8s" % ("", "size", "files")]
    lines += ["%-38s %10s %8d" % (entry["label"], readable(entry["bytes"]), entry["files"])
              for entry in measured["kinds"]]
    lines += [
        "%-38s %10s" % ("Total", readable(measured["total_bytes"])),
        "%-38s %10s" % ("  of which sequence files", readable(measured["sequence_bytes"])),
        "",
        "Results and databases: %s" % measured["data_folder"],
        "Program: %s" % measured["program_folder"],
        "Files you keep in folders of your own are not counted.",
    ]
    if measured["free_bytes"] is not None:
        lines.insert(-3, "%-38s %10s" % ("Free on this disk", readable(measured["free_bytes"])))
    return "\n".join(lines)
