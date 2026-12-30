"""Find and check the external aligners.

Nothing in the legacy code verified that ``magicblast`` or ``blastn`` were on
``PATH``, so a missing tool surfaced as an uncaught ``FileNotFoundError`` from
inside a Tk callback. ``virusmapper doctor`` exists because of that.

``shutil.which`` searches ``PATH``, and a portable bundle appends its own
``blast`` folder to ``PATH`` rather than prepending it, so a BLAST+ the user
installed themselves still wins and the run manifest records which one ran.
"""

import hashlib
import os
import shutil
import subprocess

# The default search is dc-megablast, so BLAST+ alone is enough for a run and
# for building a database. Magic-BLAST is only needed for `--aligner
# magicblast`, and listing it as required made `doctor` report a healthy
# installation as broken. The maskers are needed to build a screening
# database, not to use one.
REQUIRED = ("blastn", "makeblastdb")
OPTIONAL = ("magicblast", "dustmasker", "windowmasker", "minimap2")


class ToolError(RuntimeError):
    pass


class ExternalTool:
    def __init__(self, name, path=None, version=None, error=None):
        self.name = name
        self.path = path
        self.version = version
        self.error = error

    @property
    def available(self):
        return self.path is not None

    def as_record(self):
        record = {"name": self.name, "version": self.version, "path": self.path}
        if self.path and os.path.isfile(self.path):
            record["sha256"] = _sha256(self.path)
        if self.error:
            record["error"] = self.error
        return record


def _sha256(path):
    digest = hashlib.sha256()
    try:
        with open(path, "rb") as handle:
            for block in iter(lambda: handle.read(1 << 20), b""):
                digest.update(block)
    except OSError:
        return None
    return "sha256:" + digest.hexdigest()


def _version_of(path, name):
    for argv in ([path, "-version"], [path, "--version"]):
        try:
            completed = subprocess.run(
                argv, capture_output=True, text=True, timeout=30, check=False
            )
        except (OSError, subprocess.SubprocessError):
            continue
        text = (completed.stdout or completed.stderr or "").strip()
        if text:
            return text.splitlines()[0].strip()
    return None


def find(name):
    path = shutil.which(name)
    if path is None:
        return ExternalTool(name, error="not found on PATH")
    return ExternalTool(name, path=path, version=_version_of(path, name))


def inspect(names=None):
    names = names if names is not None else (REQUIRED + OPTIONAL)
    return {name: find(name) for name in names}


def require(*names):
    """Raise a message a user can act on, naming every tool that is missing."""

    missing = [name for name in names if not find(name).available]
    if missing:
        raise ToolError(
            "missing external tool(s): %s. Install BLAST+ and Magic-BLAST, or run "
            "'virusmapper doctor' to see what was found." % ", ".join(missing)
        )
