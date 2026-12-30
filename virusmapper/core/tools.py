"""Find and check the external aligners.

Nothing in the legacy code verified that ``magicblast`` or ``blastn`` were on
``PATH``, so a missing tool surfaced as an uncaught ``FileNotFoundError`` from
inside a Tk callback. ``virusmapper doctor`` exists because of that.

``shutil.which`` searches ``PATH``, and a portable bundle appends its own
``blast`` folder to ``PATH`` rather than prepending it, so a BLAST+ the user
installed themselves still wins and the run manifest records which one ran.

Finding a file is not the same as being able to run it. On Windows a
``blastn.exe`` copied without the DLLs that ship beside it is found on ``PATH``
and cannot start, and the first version of this module reported that as
healthy. Every tool is now executed, and one that does not start is reported
as broken with the reason, not as present.
"""

import hashlib
import os
import re
import shutil
import subprocess
import sys

# The default search is dc-megablast, so BLAST+ alone is enough for a run and
# for building a database. Magic-BLAST is only needed for `--aligner
# magicblast`, and listing it as required made `doctor` report a healthy
# installation as broken. The maskers are needed to build a screening
# database, not to use one.
REQUIRED = ("blastn", "makeblastdb")
# blastdbcmd is only needed for `db import` of an existing BLAST database.
# convert2blastmask is only needed to index a masked catalogue: it turns the
# lower case of the catalogue into the mask data the index holds.
OPTIONAL = ("magicblast", "dustmasker", "windowmasker", "convert2blastmask",
            "blastdbcmd", "minimap2")

#: Windows NTSTATUS values a process "exits" with when the loader could not
#: start it at all. subprocess reports them as large positive integers.
_WINDOWS_LOADER_FAILURES = {
    0xC0000135: "a DLL it needs is missing",
    0xC000007B: "it or one of its DLLs is for a different processor architecture",
    0xC0000139: "a DLL it needs is the wrong version",
}


class ToolError(RuntimeError):
    """The error raised when a needed tool is missing or does not run."""

    pass


class MissingProgram(ToolError):
    """BLAST+ is not on this computer: the one problem that a download solves."""

    def __init__(self, message, missing=()):
        """Keep the message and the names of the programs that were not found."""

        super().__init__(message)
        self.missing = tuple(missing)


class RunStopped(RuntimeError):
    """The user asked for the run to stop. Recorded as ``cancelled``."""


#: A windowed program on Windows opens a console for every child process unless
#: told not to. Empty everywhere else.
HIDE_CONSOLE = (
    {"creationflags": subprocess.CREATE_NO_WINDOW} if os.name == "nt" else {}
)


#: Options whose value BLAST+ reads as a list of names and cuts at every space.
#: A folder such as "VirusMAPPER-dev (2)", which is what a second download is
#: called on Windows, or a user name with a space, cut the name in two and the
#: program found nothing. For every program but makeblastdb it is ``-db``.
_NAME_LISTS = {"makeblastdb": ("-out", "-in")}
_NAME_LIST = ("-db",)

#: Options that name one file. A space does them no harm. They are made
#: absolute when the program is started from another folder.
_ONE_FILE = ("-query", "-out", "-in", "-mask_data", "-ustat", "-seqidlist", "-logfile")


def _program_name(argv):
    """Return the name of the program a command starts, without folder or ``.exe``."""

    name = os.path.basename(str(argv[0])).lower()
    return name[:-4] if name.endswith(".exe") else name


def in_a_safe_folder(argv):
    """Return the command and the folder to run it in, so that no name is cut at a space.

    BLAST+ cuts a database name at a space, and quoting does not help
    ``makeblastdb`` at all. A name without its folder has no space to cut, so
    the program is started in the folder of the database and given the bare
    name. A command without a space in those names is returned as it came,
    with no folder, and runs exactly as it always did.
    """

    argv = [str(item) for item in argv]
    program = _program_name(argv)
    listed = _NAME_LISTS.get(program, _NAME_LIST)
    places = [index + 1 for index, item in enumerate(argv[:-1]) if item in listed]
    if not any(re.search(r"\s", argv[index]) for index in places):
        return argv, None

    # The folder of the database: -out for makeblastdb, -db for the others.
    anchor = min(places, key=lambda index: listed.index(argv[index - 1]))
    folder = os.path.dirname(os.path.abspath(argv[anchor]))
    safe = list(argv)
    for index in range(1, len(argv)):
        option, value = argv[index - 1], argv[index]
        if index in places:
            absolute = os.path.abspath(value)
            try:
                name = os.path.relpath(absolute, folder)
            except ValueError:  # another drive, on Windows
                name = absolute
            if re.search(r"\s", name):
                if program == "makeblastdb":
                    raise ToolError(
                        "BLAST+ cannot build an index for a file whose own name has a "
                        "space, or that lies in another folder with a space: %s. "
                        "Rename it without spaces." % absolute)
                # Inner quotes keep a name whole for -db.
                name = '"%s"' % name
            safe[index] = name
        elif option in _ONE_FILE and value and not os.path.isabs(value):
            safe[index] = os.path.abspath(value)
    return safe, folder


def execute(argv, stop=None):
    """Run a tool to completion, or kill it when ``stop()`` turns true.

    Returns the ``CompletedProcess``; the caller checks the exit status. A
    search can take many minutes, so a stop that waited for it to finish would
    not be a stop.
    """

    argv, folder = in_a_safe_folder(argv)
    process = subprocess.Popen(
        argv, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, cwd=folder,
        **HIDE_CONSOLE
    )
    while True:
        try:
            out, err = process.communicate(timeout=0.25 if stop else None)
        except subprocess.TimeoutExpired:
            if stop():
                process.kill()
                process.communicate()
                raise RunStopped("stopped by the user") from None
            continue
        except BaseException:
            process.kill()
            process.communicate()
            raise
        return subprocess.CompletedProcess(argv, process.returncode, out, err)


class ExternalTool:
    """One external program: its name, its path, its version and any error."""

    def __init__(self, name, path=None, version=None, error=None):
        """Store what is known about one tool."""

        self.name = name
        self.path = path
        self.version = version
        self.error = error

    @property
    def found(self):
        """A file of that name was found. It may still be unable to run."""

        return self.path is not None

    @property
    def available(self):
        """Found, and it started when it was executed."""

        return self.path is not None and self.error is None

    def as_record(self):
        """Return the name, version, path and checksum of the tool as a dictionary."""

        record = {"name": self.name, "version": self.version, "path": self.path}
        if self.path and os.path.isfile(self.path):
            record["sha256"] = _sha256(self.path)
        if self.error:
            record["error"] = self.error
        return record


def _sha256(path):
    """Return the SHA-256 checksum of a file, or None if it cannot be read."""

    digest = hashlib.sha256()
    try:
        with open(path, "rb") as handle:
            for block in iter(lambda: handle.read(1 << 20), b""):
                digest.update(block)
    except OSError:
        return None
    return "sha256:" + digest.hexdigest()


#: What different BLAST+ builds print when an index exists and cannot be read.
_UNREADABLE_INDEX = (
    "LMDB",
    "MDB_",
    "Database memory map file error",
    "BLAST Database error",
)


def explain_failure(returncode, stderr=""):
    """Turn an exit status into something a person can act on, or ``None``.

    Two failures are common enough, and opaque enough as raw output, to be
    worth naming: a Windows executable that cannot load, and a BLAST index
    written by a different BLAST+ build.
    """

    status = returncode & 0xFFFFFFFF if returncode is not None else None
    if status in _WINDOWS_LOADER_FAILURES:
        return (
            "Windows could not start it: %s (status 0x%08X). BLAST+ for Windows "
            "needs the .dll files that ship beside its .exe files, in the same "
            "folder. Re-run packaging/fetch_blast.py, or copy every .dll from "
            "the bin folder of NCBI's BLAST+ archive next to the executables."
            % (_WINDOWS_LOADER_FAILURES[status], status)
        )
    text = stderr or ""
    if "No alias or index file found" in text:
        return (
            "this database has no BLAST index yet. Build it with "
            "`virusmapper db index <catalogue>`."
        )
    # The index is there and this BLAST+ cannot read it. The wording differs
    # by build: Homebrew's 2.17 says "File is not an LMDB file", Ubuntu's 2.16
    # says "Database memory map file error". Either way the remedy is the same.
    if any(marker in text for marker in _UNREADABLE_INDEX):
        return (
            "this BLAST+ cannot read the BLAST index beside this database. It "
            "was written by a different BLAST+ build, or it is damaged. The "
            "index is derived data: rebuild it with "
            "`virusmapper db index --force <catalogue>`."
        )
    return None


def _probe(path):
    """Execute the tool. Returns ``(version, error)``; one of them is ``None``.

    ``error`` is set only when the tool demonstrably did not start: the
    operating system refused to run it, or it exited non-zero without printing
    anything for either spelling of the version flag.
    """

    failure = None
    for argv in ([path, "-version"], [path, "--version"]):
        try:
            completed = subprocess.run(
                argv, capture_output=True, text=True, timeout=30, check=False,
                **HIDE_CONSOLE
            )
        except subprocess.TimeoutExpired:
            failure = "it did not answer `%s` within 30 seconds" % argv[1]
            continue
        except OSError as error:
            failure = "the operating system refused to run it (%s)" % error
            continue
        text = (completed.stdout or completed.stderr or "").strip()
        if text:
            return text.splitlines()[0].strip(), None
        if completed.returncode != 0:
            failure = explain_failure(completed.returncode) or (
                "it exited with status %d and printed nothing" % completed.returncode
            )
    return None, "found at %s but it does not run: %s" % (path, failure or "no output")


#: The BLAST+ release from which ``blastn`` can share its threads between the
#: queries instead of between the sequences of the database (``-mt_mode 1``).
QUERY_THREADING_SINCE = (2, 12, 0)

#: The size of a reference, in million bases, below which the virus search is
#: faster with its reads shared out. Measured on four processors with BLAST+
#: 2.12.0 and 60,000 reads of 150 bases (seconds, shared by database against
#: shared by query): 1 Mb 5.0 / 2.7, 5 Mb 5.6 / 6.0, 10 Mb 6.6 / 10.5,
#: 40 Mb 12.0 / 34.0, 113 Mb 24.1 / 89.4. The two cross between 3 and 5 Mb.
QUERY_THREADING_BELOW_MB = 4.0

_query_threading = {}


def version_tuple(text):
    """Read the three version numbers out of the text a tool prints.

    ``blastn: 2.12.0+`` -> ``(2, 12, 0)``. ``None`` when no version can be read.
    """

    match = re.search(r"(\d+)\.(\d+)\.(\d+)", text or "")
    return tuple(int(part) for part in match.groups()) if match else None


def supports_query_threading(name="blastn"):
    """Whether the ``blastn`` on ``PATH`` accepts ``-mt_mode 1``. Asked once."""

    path = shutil.which(name)
    if path not in _query_threading:
        version = version_tuple(find(name).version) if path else None
        _query_threading[path] = bool(version and version >= QUERY_THREADING_SINCE)
    return _query_threading[path]


def database_megabases(stem):
    """The size of a nucleotide BLAST database in million bases, or ``None``.

    Read from the sizes of its sequence files (``.nsq``, which hold four bases
    to a byte), so no program has to be run and it costs nothing. It is a size
    to choose by and not a count: ambiguity codes add a little. ``None`` when
    no such file is beside the name, as for an alias that points elsewhere.
    """

    directory, base = os.path.split(str(stem))
    wanted = re.compile(re.escape(base) + r"(\.\d+)?\.nsq$")
    try:
        names = os.listdir(directory or ".")
    except OSError:
        return None
    sizes = [os.path.getsize(os.path.join(directory, name))
             for name in names if wanted.match(name)]
    return sum(sizes) * 4 / 1e6 if sizes else None


def search_shares_queries(megabases):
    """Whether the virus search should share its reads out, for a reference of this size.

    BLAST+ can put several threads to work in two ways and neither is always
    the faster one. Sharing the *database* is its own default: each thread
    scans a part of the reference, so it helps in proportion to how much
    reference there is, and on a catalogue of a few genomes it gives nothing
    (four threads took as long as one). Sharing the *queries* (``-mt_mode 1``)
    is what helps there, and costs dearly on a large reference: against 113 Mb
    it took 89 seconds where sharing the database took 24. So the search
    shares the reads below ``QUERY_THREADING_BELOW_MB`` and the database from
    there up, and a reference whose size cannot be read is treated as large,
    since sharing the database is the way that is never slower than one
    thread.
    """

    return megabases is not None and megabases < QUERY_THREADING_BELOW_MB


def thread_arguments(threads, by_query=True, name="blastn"):
    """The arguments that put ``threads`` processors to work on a search.

    ``by_query`` asks for the reads to be shared out (``-mt_mode 1``); it is
    honoured on BLAST+ 2.12.0 and later, and an older one is given the thread
    count alone, which shares the database. What a search writes is the same
    either way, byte for byte; only the time changes. The virus search chooses
    with ``search_shares_queries``. The host step always shares the reads: with
    its settings that was the faster way against every host reference measured
    (5, 50, 200 and 800 Mb).

    Returns an empty list for one thread or none, which is BLAST's default.
    """

    if not threads or int(threads) <= 1:
        return []
    arguments = ["-num_threads", str(int(threads))]
    if by_query and supports_query_threading(name):
        arguments += ["-mt_mode", "1"]
    return arguments


def threading_used(threads, by_query=True, name="blastn"):
    """How a search with ``threads`` is shared out, in words, for the manifest."""

    if not threads or int(threads) <= 1:
        return "one processor"
    return "by query" if by_query and supports_query_threading(name) else "by database"


def copy_root():
    """Return the folder of a downloaded copy of VirusMAPPER, or None if this is not one.

    A downloaded copy has the ``packaging`` folder with the script that fetches
    BLAST+ beside the package. An installed package and a bundle do not.
    """

    root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.realpath(__file__))))
    return root if os.path.isfile(os.path.join(root, "packaging", "fetch_blast.py")) else None


def own_folders():
    """Return the folders where VirusMAPPER keeps a BLAST+ of its own.

    The start files download BLAST+ into the ``blast`` folder of the copy they
    are in. The command line looks there too, so that a person who opened the
    window once, or said yes to the download, never has to know what a search
    path is.
    """

    root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.realpath(__file__))))
    return [os.path.join(root, "blast")]


def locate(name):
    """Return the path of a program: the computer's own first, then VirusMAPPER's own copy."""

    path = shutil.which(name)
    if path is None:
        for folder in own_folders():
            path = shutil.which(name, path=folder)
            if path is not None:
                break
    return path


def find(name):
    """Look for a tool, check that it starts, and return what was found."""

    path = locate(name)
    if path is None:
        return ExternalTool(name, error="not found on this computer")
    version, error = _probe(path)
    return ExternalTool(name, path=path, version=version, error=error)


def inspect(names=None):
    """Find each named tool, or every known tool, and return them by name."""

    names = names if names is not None else (REQUIRED + OPTIONAL)
    return {name: find(name) for name in names}


#: Said wherever BLAST+ is missing, in words for somebody who has never heard of it.
WHAT_BLAST_IS = (
    "BLAST+ is not on this computer yet. It is the free search program from "
    "NCBI that VirusMAPPER works with."
)

#: NCBI's own folder of BLAST+ installers, for a copy that cannot fetch it itself.
#: It is the folder ``packaging/fetch_blast.py`` downloads from.
BLAST_INSTALL_PAGE = "https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/LATEST/"


def how_to_get_blast():
    """Return the one thing to do to get BLAST+, for the way this copy was installed."""

    if copy_root():
        python = os.path.basename(sys.executable or "python")
        python = python[:-4] if python.lower().endswith(".exe") else python
        return (
            "run this once in VirusMAPPER's folder. It downloads BLAST+ from NCBI into "
            "that folder, checks it, and needs the internet for a few minutes:\n"
            "    %s packaging/start.py --check" % python
        )
    return (
        "install BLAST+ from NCBI's download folder (%s), then run "
        "`virusmapper doctor` to check it." % BLAST_INSTALL_PAGE
    )


def fetch_blast():
    """Download BLAST+ into this copy's own ``blast`` folder, and say whether it is there.

    The same download the start files make, with the same script and the same
    version: both are read from ``packaging/start.py``, so there is one place
    that says which BLAST+ a copy fetches.
    """

    root = copy_root()
    if root is None:
        return False
    import importlib.util

    spec = importlib.util.spec_from_file_location(
        "virusmapper_start", os.path.join(root, "packaging", "start.py"))
    start = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(start)
    start.certificates()
    done = subprocess.run(
        [sys.executable, os.path.join(root, "packaging", "fetch_blast.py"),
         "--version", start.VERSION, "--platform", str(start.blast_platform()),
         "--out", start.BLAST],
        check=False)
    return done.returncode == 0 and all(locate(name) for name in REQUIRED)


def require(*names):
    """Raise a message a user can act on, naming every tool that cannot be used."""

    missing, broken = [], []
    for name in names:
        tool = find(name)
        if not tool.found:
            missing.append(name)
        elif not tool.available:
            broken.append("%s: %s" % (name, tool.error))
    if missing and not broken:
        raise MissingProgram(
            "%s (Looked for: %s.)" % (WHAT_BLAST_IS, ", ".join(missing)), missing=missing)
    if missing or broken:
        said = []
        if missing:
            said.append("not found on this computer: %s." % ", ".join(missing))
        said.extend(broken)
        raise ToolError(
            "BLAST+ cannot be used as it is. " + " ".join(said)
            + " Run `virusmapper doctor` to see what was found."
        )


def self_test():
    """Index a small sequence and search it. Returns ``(ok, detail)``.

    `-version` proves a binary starts. This proves the pair can do the one
    thing a run needs of them -- build an index and find an alignment in it --
    on this machine, with these binaries, in about a tenth of a second.
    """

    import random
    import tempfile

    blastn, makeblastdb = find("blastn"), find("makeblastdb")
    if not (blastn.available and makeblastdb.available):
        return False, "skipped: blastn and makeblastdb are both needed"

    generator = random.Random(20261230)
    subject = "".join(generator.choice("ACGT") for _ in range(600))
    query = subject[200:400]
    with tempfile.TemporaryDirectory(prefix="virusmapper-selftest-") as work:
        fasta = os.path.join(work, "subject.fasta")
        probe = os.path.join(work, "query.fasta")
        with open(fasta, "w", encoding="ascii") as handle:
            handle.write(">SELFTEST_1\n%s\n" % subject)
        with open(probe, "w", encoding="ascii") as handle:
            handle.write(">QUERY_1\n%s\n" % query)
        stem = os.path.join(work, "selftest")
        steps = (
            [makeblastdb.path, "-in", fasta, "-dbtype", "nucl", "-out", stem],
            [blastn.path, "-task", "dc-megablast", "-db", stem, "-query", probe,
             "-outfmt", "6 sseqid pident length"],
        )
        output = ""
        for argv in steps:
            try:
                argv, folder = in_a_safe_folder(argv)
                completed = subprocess.run(
                    argv, capture_output=True, text=True, timeout=120, check=False,
                    cwd=folder, **HIDE_CONSOLE
                )
            except (OSError, subprocess.SubprocessError) as error:
                return False, "%s could not be run: %s" % (os.path.basename(argv[0]), error)
            if completed.returncode != 0:
                reason = explain_failure(completed.returncode, completed.stderr) or (
                    (completed.stderr or "").strip()[:300] or "no message")
                return False, "%s exited with status %d: %s" % (
                    os.path.basename(argv[0]), completed.returncode, reason)
            output = completed.stdout or ""
    fields = output.split()
    if len(fields) >= 3 and fields[0].endswith("SELFTEST_1") and fields[2] == "200":
        return True, "indexed a 600 nt sequence and found a 200 nt alignment in it"
    return False, "the search ran but did not return the expected alignment: %r" % output[:200]
