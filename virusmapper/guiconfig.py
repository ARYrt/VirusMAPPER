"""Settings the optional desktop window needs.

Replaces ``AppConfig``, which rooted everything -- including the ``Results``
directory it created -- at the directory holding ``VirusMAPPER.py``. Read-only
install locations made that unstartable. Here the install root is used for
read-only assets only, and output goes to a writable directory.

The window used to search one fixed database: the thesis version's two-record
demonstration set, 360 bases each of PVY and PVX, with no way to choose
another. A result from the window was therefore a result against 720 bases,
whatever the user believed they were screening against. The database is now
chosen by the user, shown on the window before a run, and remembered.
"""

import json
import os
import sys

from virusmapper.core import paths
from virusmapper.core.catalogue import Catalogue

ICON_NAME = "ico_virusmapper_.ico"
#: The five-genome catalogue shipped for the walkthrough. Offered as a starting
#: point so the window works on first launch, and always labelled as a demo.
DEMO_CATALOGUE = os.path.join("testdata", "catalogue")
SETTINGS_FILE = "gui.json"


class DatabaseChoice:
    """A catalogue the window can run against, and what to show for it."""

    def __init__(self, path, catalogue):
        self.path = path
        metadata = catalogue.metadata
        self.catalogue_id = metadata.get("catalogue_id") or os.path.basename(path)
        self.version = metadata.get("version")
        self.records = len(catalogue)
        self.catalogue_class = metadata.get("catalogue_class") or "custom"
        self.class_description = metadata.get("catalogue_class_description")

    def label(self):
        """One line for the window: what it is, how big, and what class."""

        text = "%s (%d reference%s)" % (
            self.catalogue_id, self.records, "" if self.records == 1 else "s")
        if self.catalogue_class != "custom":
            text += " - %s" % self.catalogue_class.replace("_", " ")
        return text

    def warning(self):
        """Set for any class that is not a database the user built."""

        if self.catalogue_class == "custom":
            return None
        return self.class_description or (
            "This is a %s catalogue." % self.catalogue_class.replace("_", " "))


def describe(path):
    """Load a catalogue directory and describe it, or raise with advice.

    The window accepts a catalogue: a folder holding ``catalogue.json``. A bare
    legacy table or a bare BLAST database has no manifest, so it is sent to
    ``virusmapper db import`` rather than being run against as it is.
    """

    if not path:
        raise FileNotFoundError("no database was chosen")
    candidate = path
    if os.path.isfile(candidate) and os.path.basename(candidate) == "catalogue.json":
        candidate = os.path.dirname(os.path.abspath(candidate))
    if not os.path.isdir(candidate):
        raise FileNotFoundError("%s is not a folder" % path)
    if not os.path.isfile(os.path.join(candidate, "catalogue.json")):
        raise FileNotFoundError(
            "%s has no catalogue.json, so it is not a VirusMAPPER catalogue.\n\n"
            "To make one from GenBank or FASTA files:\n"
            "    virusmapper db build FILE... --out FOLDER\n\n"
            "To adopt an existing table or BLAST database:\n"
            "    virusmapper db import SOURCE --out FOLDER\n\n"
            "See docs/own-database.md." % candidate
        )
    return DatabaseChoice(candidate, Catalogue.load(candidate))


class GuiSettings:
    def __init__(self, install_root=None, database=None, output_root=None,
                 settings_path=None):
        self.install_root = install_root or os.path.dirname(paths.install_root())
        self.output_root = output_root or paths.default_output_root()
        self.settings_path = settings_path or os.path.join(
            paths.data_home(), SETTINGS_FILE)
        self.choice = None
        for candidate in (database, self._remembered(), self._demo()):
            if not candidate:
                continue
            try:
                self.choice = describe(candidate)
            except (OSError, ValueError, KeyError):
                continue
            break

    @property
    def database(self):
        return self.choice.path if self.choice else None

    def _demo(self):
        roots = [self.install_root]
        if getattr(sys, "frozen", False):
            # In the portable download the test files sit beside the executable.
            roots.insert(0, os.path.dirname(os.path.abspath(sys.executable)))
        for root in roots:
            candidate = os.path.join(root, DEMO_CATALOGUE)
            if os.path.isdir(candidate):
                return candidate
        return None

    def _remembered(self):
        try:
            with open(self.settings_path, "r", encoding="utf-8") as handle:
                return json.load(handle).get("database")
        except (OSError, ValueError, AttributeError):
            return None

    def choose(self, path):
        """Switch to another catalogue and remember it. Raises if it is not one."""

        self.choice = describe(path)
        try:
            os.makedirs(os.path.dirname(self.settings_path), exist_ok=True)
            with open(self.settings_path, "w", encoding="utf-8") as handle:
                json.dump({"database": os.path.abspath(self.choice.path)}, handle)
        except OSError:
            # Not being able to remember the choice is not a reason to refuse it.
            pass
        return self.choice

    @property
    def icon(self):
        return os.path.join(self.install_root, "Databases", ICON_NAME)

    def ensure_output(self):
        return paths.ensure_writable(self.output_root)
