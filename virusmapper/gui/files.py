"""A small file manager for the folders VirusMAPPER keeps, and for no others.

It knows three rooms, "Results", "Databases" and "My files", and every path is
given as a room and the names below it. What it will not do matters more than
what it does, because a result may be all that is left of a sample:

- it never leaves the three rooms, by ``..``, by a link or by a typed path;
- it never writes over anything: a name that is taken is refused;
- a result and a database move whole, and what is inside them is not touched;
- nothing is deleted. It goes to the bin, which remembers where it came from,
  and only emptying the bin, on purpose, removes a file.
"""

import json
import os
import re
import shutil
import threading
import time
import uuid

from virusmapper.core import paths

ROOMS = (("results", "Results"), ("databases", "Databases"), ("files", "My files"))
MARKS = {"run_manifest.json": "result", "catalogue.json": "database"}
#: A result stays among the results and a database among the databases, where
#: History and the list of databases look for them.
HOMES = {"result": "results", "database": "databases"}
#: What the system may be asked to open. Never a program or a script.
OPENS = (".pdf", ".txt", ".csv", ".tsv", ".json", ".jsonl", ".fasta", ".fa", ".fna",
         ".png", ".xlsx")
#: Typed to empty the bin.
EMPTY_WORD = "DELETE"

_FORBIDDEN = re.compile(r'[\x00-\x1f/\\:*?"<>|]')
_RESERVED = re.compile(r"(con|prn|aux|nul|com\d|lpt\d)(\..*)?", re.IGNORECASE)


class Refused(ValueError):
    """The request would lose or misplace something. The message says what."""


def check_name(name):
    """A name that works on Windows, macOS and Linux, or :class:`Refused`."""

    name = str(name).strip()
    if not name:
        raise Refused("give it a name")
    if _FORBIDDEN.search(name):
        raise Refused('a name cannot have / \\ : * ? " < > or |')
    if name.startswith(".") or name.endswith(".") or _RESERVED.fullmatch(name):
        raise Refused("that name does not work on every computer. Choose another")
    if len(name) > 120:
        raise Refused("that name is too long")
    return name


class Files:
    """The Files page: VirusMAPPER's own folders, and nothing outside them."""

    def __init__(self, library):
        """Remember where the folders and the bin are."""

        self.library = library
        self.home = library.home
        self.bin = os.path.join(self.home, "bin")
        self.lock = threading.RLock()

    # -- places -----------------------------------------------------------

    def root(self, room):
        """The folder of one room, made if it is not there yet."""

        if room not in dict(ROOMS):
            raise Refused("there is no such folder here")
        folder = paths.default_output_root() if room == "results" \
            else os.path.join(self.home, room)
        os.makedirs(folder, exist_ok=True)
        return folder

    def locate(self, place):
        """The real path of ``room/name/name``, proved to be inside its room."""

        room, *names = [part for part in str(place).split("/") if part]
        root = self.root(room)
        for name in names:
            if name in (".", "..") or name.startswith(".") or "\\" in name or ":" in name:
                raise Refused("there is no such folder here")
        path = os.path.join(root, *names)
        real_root, real = os.path.realpath(root), os.path.realpath(path)
        # A link inside a room could point anywhere, so none is followed.
        if real != os.path.normpath(os.path.join(real_root, *names)):
            raise Refused("that is a link to another place, and is left alone")
        if not os.path.lexists(path):
            raise Refused("%s is no longer there" % (names[-1] if names else room))
        return path

    def _item(self, place):
        """A path that may be renamed, moved or put in the bin."""

        path = self.locate(place)
        names = [part for part in str(place).split("/") if part]
        if len(names) < 2:
            raise Refused("this folder belongs to VirusMAPPER and stays")
        for depth in range(2, len(names)):
            held = kind(self.locate("/".join(names[:depth])))
            if held != "folder":
                raise Refused("this is part of a %s. Its files belong together, so move or "
                              "bin the whole %s" % (held, held))
        if path == os.path.join(self.home, "databases", "demo-potato"):
            raise Refused("the demo database comes with the program and stays")
        if kind(path) == "result" and _being_written(path):
            raise Refused("that analysis is still running")
        return path

    # -- looking ----------------------------------------------------------

    def listing(self, place):
        """What one folder holds, for the page to draw."""

        path = self.locate(place)
        if not os.path.isdir(path):
            raise Refused("that is not a folder")
        entries = []
        with os.scandir(path) as found:
            for item in found:
                if item.name.startswith(".") or item.is_symlink():
                    continue
                try:
                    what = kind(item.path) if item.is_dir() else "file"
                    about = item.stat()
                    size = about.st_size if what == "file" else None
                    if what in HOMES:
                        # These two are flat, so their size costs one look.
                        with os.scandir(item.path) as inside:
                            size = sum(one.stat(follow_symlinks=False).st_size
                                       for one in inside if one.is_file(follow_symlinks=False))
                except OSError:
                    continue
                entries.append({"name": item.name, "kind": what, "bytes": size,
                                "changed": about.st_mtime, "path": item.path,
                                "opens": what == "file" and item.name.lower().endswith(OPENS)})
        return {
            "place": "/".join(part for part in str(place).split("/") if part),
            "kind": kind(path),
            "rooms": [{"room": room, "label": label} for room, label in ROOMS],
            "entries": entries,
            "binned": len(self._records()),
        }

    def folders(self, room):
        """Every ordinary folder of a room, as places something can move to."""

        root, found = self.root(room), []
        for folder, inner, _names in os.walk(root):
            inner[:] = sorted(name for name in inner if not name.startswith(".")
                              and kind(os.path.join(folder, name)) == "folder"
                              and not os.path.islink(os.path.join(folder, name)))
            below = os.path.relpath(folder, root)
            found.append(room if below == "." else room + "/" + below.replace(os.sep, "/"))
        return found

    def old(self, days, used=None):
        """Results and databases nobody has touched for ``days``, the largest first.

        ``used`` gives, for the id of a database, when the last result that
        names it was written. A database counts from its last use, so an old one
        that still works every week is not offered. Nothing is changed here.
        """

        limit, found = time.time() - days * 86400, []
        for room in ("results", "databases"):
            root = self.root(room)
            for folder, inner, _names in os.walk(root):
                here = [name for name in sorted(inner) if not name.startswith(".")
                        and not os.path.islink(os.path.join(folder, name))]
                inner[:] = [name for name in here
                            if kind(os.path.join(folder, name)) == "folder"]
                for name in here:
                    path = os.path.join(folder, name)
                    what = kind(path)
                    if HOMES.get(what) != room:
                        continue
                    place = "/".join([room] + os.path.relpath(path, root).split(os.sep))
                    try:
                        self._item(place)
                        last = _touched(path)
                        if what == "database":
                            last = max(last, (used or {}).get(_catalogue_id(path), 0))
                        if last < limit:
                            found.append({"place": place, "name": name, "kind": what,
                                          "bytes": _size(path), "last": last})
                    except (Refused, OSError):
                        continue
        return sorted(found, key=lambda entry: entry["bytes"], reverse=True)

    # -- changing ---------------------------------------------------------

    def create(self, place, name):
        """Make a new, empty folder."""

        parent = self.locate(place)
        if kind(parent) != "folder":
            raise Refused("a new folder cannot go inside a " + kind(parent))
        with self.lock:
            path = _free(parent, check_name(name))
            os.mkdir(path)

    def rename(self, place, name):
        """Give a file or folder another name."""

        with self.lock:
            path = self._item(place)
            name = check_name(name)
            if name == os.path.basename(path):
                return
            parent = os.path.dirname(path)
            # A change of capitals finds itself on Windows and macOS.
            taken = os.path.join(parent, name)
            if not (os.path.lexists(taken) and os.path.samefile(taken, path)):
                _free(parent, name)
            self._carry(path, taken)

    def move(self, places, target):
        """All of ``places`` into the folder ``target``, or none of them."""

        with self.lock:
            into = self.locate(target)
            if not os.path.isdir(into) or kind(into) != "folder":
                raise Refused("things cannot be moved inside a " + kind(into))
            room = str(target).split("/")[0]
            pairs = []
            for place in places:
                path = self._item(place)
                what = kind(path)
                if HOMES.get(what, room) != room:
                    raise Refused("a %s stays in %s, where the program looks for it"
                                  % (what, dict(ROOMS)[HOMES[what]]))
                if what == "folder" and room != str(place).split("/")[0] and _holds(path):
                    raise Refused("%s holds results or databases, which stay where the "
                                  "program looks for them" % os.path.basename(path))
                if (into + os.sep).startswith(path + os.sep):
                    raise Refused("a folder cannot go inside itself")
                if os.path.dirname(path) != into:
                    pairs.append((path, _free(into, os.path.basename(path))))
            if len({new for _old, new in pairs}) != len(pairs):
                raise Refused("two of these have the same name")
            for old, new in pairs:
                self._carry(old, new)

    def _carry(self, old, new):
        """Move one thing, and tell the list of databases where it went."""

        try:
            os.rename(old, new)
        except PermissionError as error:
            raise Refused("%s is open in another program. Close it and try again"
                          % os.path.basename(old)) from error
        self.library.moved(old, new)

    # -- the bin ----------------------------------------------------------

    def discard(self, places):
        """To the bin. Returns what :meth:`restore` needs to bring them back."""

        with self.lock:
            found = [(place, self._item(place)) for place in places]
            made = []
            for place, path in found:
                identifier = uuid.uuid4().hex[:12]
                folder = os.path.join(self.bin, identifier)
                os.makedirs(folder)
                listed = self.library.listed_under(path)
                record = {"place": place, "name": os.path.basename(path), "kind": kind(path),
                          "at": time.time(),
                          "listed": [os.path.relpath(one, path) for one in listed]}
                # Written first, so that a file in the bin always has its record.
                with open(os.path.join(folder, "record.json"), "w", encoding="utf-8") as handle:
                    json.dump(record, handle)
                try:
                    os.rename(path, os.path.join(folder, "item"))
                except OSError as error:
                    shutil.rmtree(folder, ignore_errors=True)
                    raise Refused("%s could not be moved to the bin. Is it open in another "
                                  "program?" % os.path.basename(path)) from error
                for one in listed:
                    self.library.forget(one)
                made.append(identifier)
            return made

    def _records(self):
        """What is in the bin, the newest first."""

        found = []
        if not os.path.isdir(self.bin):
            return found
        for identifier in os.listdir(self.bin):
            folder = os.path.join(self.bin, identifier)
            try:
                with open(os.path.join(folder, "record.json"), encoding="utf-8") as handle:
                    record = json.load(handle)
            except (OSError, ValueError):
                continue
            if os.path.lexists(os.path.join(folder, "item")):
                found.append(dict(record, id=identifier))
        return sorted(found, key=lambda record: record["at"], reverse=True)

    def binned(self):
        """The content of the bin and how much room it takes."""

        records = self._records()
        for record in records:
            record["bytes"] = _size(os.path.join(self.bin, record["id"], "item"))
        return {"entries": records, "bytes": sum(record["bytes"] for record in records),
                "word": EMPTY_WORD, "rooms": [{"room": r, "label": label} for r, label in ROOMS]}

    def restore(self, identifiers):
        """Back to where each came from. A name taken since then is refused."""

        with self.lock:
            records = {record["id"]: record for record in self._records()}
            pairs = []
            for identifier in identifiers:
                record = records.get(identifier)
                if record is None:
                    raise Refused("that is no longer in the bin")
                room, *names = record["place"].split("/")
                parent = self.root(room)
                for name in names[:-1]:
                    parent = os.path.join(parent, check_name(name))
                    if not os.path.isdir(parent):
                        os.mkdir(parent)
                self.locate("/".join([room] + names[:-1]))
                pairs.append((record, _free(parent, names[-1])))
            for record, new in pairs:
                folder = os.path.join(self.bin, record["id"])
                os.rename(os.path.join(folder, "item"), new)
                shutil.rmtree(folder, ignore_errors=True)
                for below in record.get("listed") or []:
                    self.library.add(os.path.normpath(os.path.join(new, below)))

    def empty(self, word):
        """The one way to delete for good, and it has to be spelled out."""

        if word != EMPTY_WORD:
            raise Refused("type %s to empty the bin" % EMPTY_WORD)
        with self.lock:
            for record in self._records():
                shutil.rmtree(os.path.join(self.bin, record["id"]), ignore_errors=True)
            if self._records():
                raise Refused("some files are open in another program and are still in the bin")


def kind(path):
    """Say if a path is a file, a plain folder, or one the program made."""

    if not os.path.isdir(path):
        return "file"
    for mark, what in MARKS.items():
        if os.path.isfile(os.path.join(path, mark)):
            return what
    return "folder"


def _touched(path):
    """When the newest file of a result or a database was last written."""

    return max(os.lstat(os.path.join(folder, name)).st_mtime
               for folder, _inner, names in os.walk(path) for name in names)


def _catalogue_id(path):
    """The id a database gives itself, which every result made with it repeats."""

    try:
        with open(os.path.join(path, "catalogue.json"), encoding="utf-8") as handle:
            return json.load(handle).get("catalogue_id")
    except (OSError, ValueError, AttributeError):
        return None


def _holds(path):
    """True when a folder has a result or a database somewhere inside."""

    return any(name in MARKS for _folder, _inner, names in os.walk(path) for name in names)


def _being_written(path):
    """A command line run in progress. A run that died long ago is not one."""

    try:
        with open(os.path.join(path, "run_manifest.json"), encoding="utf-8") as handle:
            if json.load(handle).get("status") != "running":
                return False
        latest = max(os.path.getmtime(os.path.join(path, name)) for name in os.listdir(path))
    except (OSError, ValueError, AttributeError):
        return False
    return time.time() - latest < 6 * 3600


def _free(parent, name):
    """The path for a new name, refused if something has that name already."""

    path = os.path.join(parent, name)
    if os.path.lexists(path):
        raise Refused("there is already something called %s there. Nothing was changed" % name)
    return path


def _size(path):
    """How many bytes a file or a whole folder takes."""

    if not os.path.isdir(path):
        return os.lstat(path).st_size
    return sum(os.lstat(os.path.join(folder, name)).st_size
               for folder, _inner, names in os.walk(path) for name in names)
