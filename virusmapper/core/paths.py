"""Where things live.

``AppConfig.from_install`` put ``Results/`` inside the directory holding
``VirusMAPPER.py``. In Program Files, ``/usr``, a read-only AppImage mount or a
macOS ``.app`` bundle that directory is not writable and the application cannot
start, which blocked the installer goal outright. Code and data stay where they
were installed; everything written goes to a user-chosen directory or the OS
data directory.
"""

import datetime
import os
import platform
import re
import tempfile
import uuid

APP_NAME = "VirusMAPPER"

#: The name of the folder one run writes into. Six fields after the word
#: ``results``, separated by hyphens, so that a person can tell from the name
#: alone what a folder holds, and so that a listing sorted by name groups a
#: sample's runs against one database in the order they were made.
FOLDER_PATTERN = "results-{kind}-{sample}-{database}-{date}-{time}-{id}"

#: ``TEST`` is a run against the bundled demo catalogue, ``RUN`` is any other.
FOLDER_KINDS = ("TEST", "RUN")

#: Longest sample and database fields, in characters. With both at the limit
#: the whole name is 107 characters, well inside the 255 a file system allows
#: for one name.
SAMPLE_FIELD_LIMIT = 40
DATABASE_FIELD_LIMIT = 30

#: How much of the 12-character run id the folder name carries.
ID_FIELD_LENGTH = 6

#: What a field with nothing usable in it becomes.
EMPTY_FIELD = "unnamed"

_NOT_FIELD = re.compile(r"[^A-Za-z0-9._]")
_REPEATED_UNDERSCORE = re.compile(r"_{2,}")
_ID_FIELD = re.compile(r"[0-9a-f]{%d}" % ID_FIELD_LENGTH)
_FOLDER_NAME = re.compile(
    r"results-(?P<kind>%s)-(?P<sample>[A-Za-z0-9._]+)-(?P<database>[A-Za-z0-9._]+)"
    r"-(?P<date>[0-9]{8})-(?P<time>[0-9]{6})-(?P<id>[0-9a-f]{%d})"
    % ("|".join(FOLDER_KINDS), ID_FIELD_LENGTH)
)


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
    """Return the system folder for cached files, or the one set in VIRUSMAPPER_CACHE."""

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
    """Return the default folder for results, inside the data folder."""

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


def folder_field(value, limit):
    """One field of a results folder name, at most ``limit`` characters.

    The hyphen separates the fields, so it cannot appear inside one. Every
    character outside ``[A-Za-z0-9._]`` becomes ``_``, the hyphen included;
    repeats of ``_`` collapse; ``.`` and ``_`` are stripped from both ends; and
    a field left empty becomes ``unnamed``. What is left is safe as part of a
    file name on Windows, macOS and Linux: no separator, no reserved character,
    no space, nothing outside ASCII, and no dot at either end.
    """

    text = "" if value is None else str(value)
    text = _REPEATED_UNDERSCORE.sub("_", _NOT_FIELD.sub("_", text)).strip("._")
    # Cutting can leave a dot or an underscore at the new end.
    text = text[:limit].rstrip("._")
    return text or EMPTY_FIELD


def kind_for(catalogue_class):
    """``TEST`` for the bundled demo catalogue, ``RUN`` for every other."""

    return "TEST" if catalogue_class == "demo" else "RUN"


def results_folder_name(kind, sample, database, when, run_id):
    """The folder name for one run, following :data:`FOLDER_PATTERN`.

    ``when`` is the datetime the run started, in local time; its date and time
    are written as they stand. ``run_id`` is the 12-character run id, of which
    the first six characters go into the name. The whole id stays in the
    manifest and in the results JSON.
    """

    if kind not in FOLDER_KINDS:
        raise ValueError("a results folder is %s, not %r" % (" or ".join(FOLDER_KINDS), kind))
    identifier = str(run_id)[:ID_FIELD_LENGTH]
    if not _ID_FIELD.fullmatch(identifier):
        raise ValueError("a run id starts with %d hexadecimal characters, not %r"
                         % (ID_FIELD_LENGTH, identifier))
    return FOLDER_PATTERN.format(
        kind=kind,
        sample=folder_field(sample, SAMPLE_FIELD_LIMIT),
        database=folder_field(database, DATABASE_FIELD_LIMIT),
        date="%04d%02d%02d" % (when.year, when.month, when.day),
        time="%02d%02d%02d" % (when.hour, when.minute, when.second),
        id=identifier,
    )


def parse_results_folder(name):
    """The six fields of a results folder name, or ``None`` for any other name.

    Takes the folder's own name, not a path to it. Every value is the text
    that stands in the name: ``kind``, ``sample``, ``database``, ``date``
    (``YYYYMMDD``), ``time`` (``HHMMSS``) and ``id``. The ``run_<id>`` folders
    written before this pattern existed give ``None``; they are still read by
    ``virusmapper report``, which looks at what a folder holds and not at what
    it is called.
    """

    if not isinstance(name, str):
        return None
    match = _FOLDER_NAME.fullmatch(name)
    if match is None:
        return None
    fields = match.groupdict()
    # Only a name this module could have written is recognised.
    if (folder_field(fields["sample"], SAMPLE_FIELD_LIMIT) != fields["sample"]
            or folder_field(fields["database"], DATABASE_FIELD_LIMIT) != fields["database"]):
        return None
    try:
        datetime.datetime.strptime(fields["date"] + fields["time"], "%Y%m%d%H%M%S")
    except ValueError:
        return None
    return fields


def run_workspace(output_root, folder):
    """Create the folder for one run and return its path.

    Per-run directory. Temporary files are per run, never shared.

    The legacy temp files -- ``tempQuery.fasta``, ``tempSubject.fasta``,
    ``tempOut.txt`` -- were fixed paths in one shared directory, so two runs
    corrupted each other's alignments. ``folder`` is the name given by
    :func:`results_folder_name`.
    """

    return ensure_writable(os.path.join(output_root, folder))


def new_run_id():
    """Return a new random run id of 12 hexadecimal characters."""

    return uuid.uuid4().hex[:12]


def scratch_dir(prefix="virusmapper-"):
    """Create a new temporary folder and return its path."""

    return tempfile.mkdtemp(prefix=prefix)
