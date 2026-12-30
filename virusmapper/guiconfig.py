"""Settings the optional desktop window needs.

Replaces ``AppConfig``, which rooted everything -- including the ``Results``
directory it created -- at the directory holding ``VirusMAPPER.py``. Read-only
install locations made that unstartable. Here the install root is used for
read-only assets only, and output goes to a writable directory.
"""

import os

from virusmapper.core import paths

ICON_NAME = "ico_virusmapper_.ico"
LEGACY_DATABASE = os.path.join("Databases", "viral_refseqs")


class GuiSettings:
    def __init__(self, install_root=None, database=None, output_root=None):
        self.install_root = install_root or os.path.dirname(paths.install_root())
        self.database = database or self._default_database()
        self.output_root = output_root or paths.default_output_root()

    def _default_database(self):
        candidate = os.path.join(self.install_root, LEGACY_DATABASE)
        directory = os.path.dirname(candidate)
        if os.path.isdir(directory):
            return candidate
        return None

    @property
    def icon(self):
        return os.path.join(self.install_root, "Databases", ICON_NAME)

    def ensure_output(self):
        return paths.ensure_writable(self.output_root)
