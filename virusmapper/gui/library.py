"""The databases the window offers, and what it says about each.

The thesis window searched one tiny built-in database and offered no way to
choose another. Here every run names its database, the user's own are first
class, and each entry says what it is and what it is not good for.
"""

import json
import os
import re
import shutil
import sys
import threading

from virusmapper.core import build, index, paths, pipeline
from virusmapper.core.build import (
    CLASS_CUSTOM,
    CLASS_DEMO,
    CLASS_DESCRIPTIONS,
    CLASS_THESIS_TEST,
)
from virusmapper.core.catalogue import Catalogue

NAMES = {
    CLASS_DEMO: "Potato demo",
    CLASS_THESIS_TEST: "April 2020 thesis test database",
}


class NeedsImport(ValueError):
    """The path is a database, but one with no catalogue: import it first."""


def bundled_testdata():
    """The ``testdata`` folder of a source checkout or a portable bundle.

    A bundle keeps it beside the executable, where the walkthroughs use it.
    """

    if getattr(sys, "frozen", False):
        base = os.path.dirname(os.path.abspath(sys.executable))
    else:
        base = os.path.dirname(paths.install_root())
    folder = os.path.join(base, "testdata")
    return folder if os.path.isfile(os.path.join(folder, "testdata.json")) else None


def demo_samples():
    """The bundled samples, with the answer that is expected of each."""

    root = bundled_testdata()
    if root is None:
        return []
    with open(os.path.join(root, "testdata.json"), encoding="utf-8") as handle:
        document = json.load(handle)
    return [
        {
            "name": item["sample"],
            "r1": os.path.join(root, "reads", item["r1"]),
            "r2": os.path.join(root, "reads", item["r2"]),
            "identity": item["simulated_identity_percent"],
            "expected": item["expected_outcome"],
        }
        for item in document["samples"]
    ]


class Library:
    """A list of database paths kept in the user's data directory."""

    def __init__(self, home=None):
        """Remember where the list of databases is kept."""

        self.home = home or paths.data_home()
        self.file = os.path.join(self.home, "databases.json")
        self.lock = threading.RLock()
        self._described = {}

    # -- storage ----------------------------------------------------------

    def _paths(self):
        """The databases in the list, as paths."""

        try:
            with open(self.file, encoding="utf-8") as handle:
                stored = json.load(handle)["databases"]
        except (OSError, ValueError, KeyError, TypeError):
            return []
        return [item for item in stored if isinstance(item, str)]

    def _save(self, items):
        """Write the list, in one step so that it is never half written."""

        os.makedirs(self.home, exist_ok=True)
        temporary = self.file + ".tmp"
        with open(temporary, "w", encoding="utf-8") as handle:
            json.dump({"databases": items}, handle, indent=2)
        os.replace(temporary, self.file)

    def ensure_demo(self):
        """Copy the demo catalogue somewhere writable, so it can be indexed.

        The installation may be read-only, and the index has to sit beside the
        sequences.
        """

        root = bundled_testdata()
        if root is None:
            return None
        target = os.path.join(self.home, "databases", "demo-potato")
        with self.lock:
            os.makedirs(target, exist_ok=True)
            for name in ("catalogue.json", "sequences.fasta"):
                source = os.path.join(root, "catalogue", name)
                destination = os.path.join(target, name)
                if not os.path.isfile(destination) or not _same(source, destination):
                    shutil.copyfile(source, destination)
        return target

    # -- queries ----------------------------------------------------------

    def describe(self, path):
        """Everything the window shows about one database. Never raises."""

        try:
            stamp = self._stamp(path)
            cached = self._described.get(path)
            if cached and cached[0] == stamp:
                return dict(cached[1])
            entry = self._describe(path)
            self._described[path] = (stamp, entry)
            return dict(entry)
        except Exception as error:  # an unreadable entry is shown, not hidden
            return {
                "path": path, "name": os.path.basename(path.rstrip("/\\")) or path,
                "kind": "broken", "note": str(error), "records": None, "index": "missing",
                "version": None, "bases": None, "genera": None,
            }

    @staticmethod
    def _stamp(path):
        """Sizes and dates of the files, to notice when a database changes."""

        stamp = []
        if os.path.isdir(path):
            watched = [os.path.join(path, name) for name in sorted(os.listdir(path))]
        else:
            watched = [path] + [path + suffix for suffix in (".nin", ".nal")]
        for item in watched:
            if os.path.isfile(item):
                info = os.stat(item)
                stamp.append((item, info.st_mtime_ns, info.st_size))
        return tuple(stamp)

    def _describe(self, path):
        """Read a database and say what it holds."""

        if _is_catalogue(path):
            catalogue, _directory, sequences, stem = index.locate(path)
            state = ("missing" if not index.exists(stem)
                     else "current" if index.is_current(stem, sequences) else "stale")
        else:
            catalogue, _stem = pipeline.load_catalogue(path)
            state = "current"
        metadata = catalogue.metadata
        kind = metadata.get("catalogue_class") or CLASS_CUSTOM
        name = NAMES.get(kind) or metadata.get("catalogue_id") or os.path.basename(path)
        return {
            "path": path,
            "name": name,
            "kind": kind,
            "note": CLASS_DESCRIPTIONS.get(kind, ""),
            "description": None if kind == CLASS_THESIS_TEST else metadata.get("description"),
            "query": metadata.get("query"),
            "records": len(catalogue),
            "bases": sum(reference.length or 0 for reference in catalogue),
            "genera": len({reference.genus for reference in catalogue if reference.genus}),
            "version": metadata.get("version"),
            "built_at": metadata.get("built_at"),
            "masked": bool(metadata.get("masking")),
            "ictv_msl": metadata.get("ictv_msl"),
            "excluded": {
                key: len(value) for key, value in (metadata.get("excluded") or {}).items()
            },
            "index": state,
            "bytes": sum(size for _path, _when, size in self._stamp(path)),
        }

    def entries(self):
        """Every database the window shows, sorted by name."""

        found = []
        demo = self.ensure_demo()
        if demo:
            found.append(demo)
        for path in self._paths():
            if path not in found:
                found.append(path)
        # By name, and "set 2" before "set 10": the list can grow long.
        return sorted((self.describe(path) for path in found), key=lambda entry: [
            (0, int(part), "") if part.isdecimal() else (1, 0, part)
            for part in re.split(r"(\d+)", entry["name"].casefold()) if part])

    # -- changes ----------------------------------------------------------

    def add(self, path):
        """Register a catalogue directory, or a BLAST index beside a catalogue."""

        path = os.path.abspath(os.path.expanduser(path))
        for suffix in (".nin", ".nsq", ".nhr", ".nal", ".ndb", ".njs"):
            if path.endswith(suffix):
                path = path[:-len(suffix)]
        if os.path.basename(path) == "catalogue.json":
            path = os.path.dirname(path)
        if _is_catalogue(path):
            Catalogue.load(path)
        else:
            try:
                pipeline.load_catalogue(path)
            except FileNotFoundError as error:
                if os.path.isfile(path) or index.exists(path):
                    raise NeedsImport(path) from error
                raise
        with self.lock:
            stored = self._paths()
            if path not in stored:
                self._save(stored + [path])
        return self.describe(path)

    def forget(self, path):
        """Take a database off the list. Its files are left alone."""

        with self.lock:
            self._save([item for item in self._paths() if item != path])

    def listed_under(self, folder):
        """The listed databases at ``folder`` or below it."""

        return [item for item in self._paths()
                if (item + os.sep).startswith(folder + os.sep)]

    def moved(self, old, new):
        """Keep the list right after a folder that holds databases has moved."""

        with self.lock:
            under = self.listed_under(old)
            if under:
                self._save([new + item[len(old):] if item in under else item
                            for item in self._paths()])

    def prepare(self, path, progress=None):
        """Bring the BLAST index up to date before a run searches it."""

        if _is_catalogue(path):
            _catalogue, _directory, sequences, stem = index.locate(path)
            if not index.is_current(stem, sequences):
                if progress:
                    progress("building the search index")
                index.build(path, force=True)

    def _new_folder(self, name):
        """A free folder for a new database, from the name the person gave."""

        folder = re.sub(r"[^A-Za-z0-9._-]+", "-", name.strip()).strip("-.")
        if not folder:
            raise ValueError("give the database a name")
        out = os.path.join(self.home, "databases", folder)
        if os.path.exists(out) and os.listdir(out):
            raise FileExistsError(
                "a database called %s already exists. Choose another name." % folder)
        return folder, out

    def create(self, name, files, progress=None, **options):
        """``db build`` then ``db index``. ``options`` go to :func:`build.build`."""

        folder, out = self._new_folder(name)
        build.build(files, out, catalogue_id=folder, progress=progress, **options)
        return self._finish(out, progress)

    def adopt(self, name, source, thesis_test=False, description=None, progress=None):
        """``db import`` then ``db index``."""

        folder, out = self._new_folder(name)
        build.import_database(source, out, catalogue_id=folder, thesis_test=thesis_test,
                              description=description, progress=progress)
        return self._finish(out, progress)

    def _finish(self, out, progress):
        """Build the search index of a new database and add it to the list."""

        if progress:
            progress("building the search index")
        index.build(out, force=True)
        return self.add(out)


def _is_catalogue(path):
    """True when a path is in VirusMAPPER's own format."""

    return os.path.isdir(path) or path.endswith(".json")


def _same(left, right):
    """True when two files have the same content."""

    if os.path.getsize(left) != os.path.getsize(right):
        return False
    with open(left, "rb") as one, open(right, "rb") as two:
        return one.read() == two.read()
