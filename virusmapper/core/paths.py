"""Where things live.

``AppConfig.from_install`` put ``Results/`` inside the directory holding
``VirusMAPPER.py``. In Program Files, ``/usr``, a read-only AppImage mount or a
macOS ``.app`` bundle that directory is not writable and the application cannot
start, which blocked the installer goal outright. Code and data stay where they
were installed; everything written goes to a user-chosen directory or the OS
data directory.
"""

import os
import platform
import tempfile
import uuid

APP_NAME = "VirusMAPPER"


def install_root():
    """The directory containing the installed package."""

    return os.path.dirname(os.path.dirname(os.path.realpath(__file__)))


def data_home():
    """The OS location for application data, honouring the usual overrides."""

    override = os.environ.get("VIRUSMAPPER_HOME")
    if override:
        return os.path.abspath(os.path.expanduser(override))

    system = platform.system()
    if system == "Windows":
        base = os.environ.get("LOCALAPPDATA") or os.path.expanduser("~")
        return os.path.join(base, APP_NAME)
    if system == "Darwin":
        return os.path.join(os.path.expanduser("~"), "Library", "Application Support", APP_NAME)
    base = os.environ.get("XDG_DATA_HOME") or os.path.join(
        os.path.expanduser("~"), ".local", "share"
    )
    return os.path.join(base, "virusmapper")


def cache_home():
    override = os.environ.get("VIRUSMAPPER_CACHE")
    if override:
        return os.path.abspath(os.path.expanduser(override))
    system = platform.system()
    if system == "Windows":
        base = os.environ.get("LOCALAPPDATA") or os.path.expanduser("~")
        return os.path.join(base, APP_NAME, "cache")
    if system == "Darwin":
        return os.path.join(os.path.expanduser("~"), "Library", "Caches", APP_NAME)
    base = os.environ.get("XDG_CACHE_HOME") or os.path.join(os.path.expanduser("~"), ".cache")
    return os.path.join(base, "virusmapper")


def default_output_root():
    return os.path.join(data_home(), "results")


def ensure_writable(path):
    """Create ``path`` and prove it can be written, with a clear error if not."""

    path = os.path.abspath(os.path.expanduser(path))
    try:
        os.makedirs(path, exist_ok=True)
        probe = os.path.join(path, ".virusmapper-write-test")
        with open(probe, "w") as handle:
            handle.write("ok")
        os.remove(probe)
    except OSError as error:
        raise OSError(
            "cannot write to %s (%s). Choose another directory with --out, or set "
            "VIRUSMAPPER_HOME." % (path, error)
        ) from error
    return path


def run_workspace(output_root, run_id):
    """Per-run directory. Temporary files are per run, never shared.

    The legacy temp files -- ``tempQuery.fasta``, ``tempSubject.fasta``,
    ``tempOut.txt`` -- were fixed paths in one shared directory, so two runs
    corrupted each other's alignments.
    """

    return ensure_writable(os.path.join(output_root, "run_" + run_id))


def new_run_id():
    return uuid.uuid4().hex[:12]


def scratch_dir(prefix="virusmapper-"):
    return tempfile.mkdtemp(prefix=prefix)
