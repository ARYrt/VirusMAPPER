#!/usr/bin/env python3
"""Download the official BLAST+ binaries for one platform and verify them.

VirusMAPPER needs ``blastn`` and ``makeblastdb``, a masked database needs
``dustmasker``, ``windowmasker`` and ``convert2blastmask``, and importing an
existing BLAST database needs ``blastdbcmd``. BLAST+ is in the public domain -- NCBI
states this in the BLAST+ release notes and on its software page -- so the
binaries can be redistributed inside a bundle. That is what makes a one-file
download possible at all: without it the first step of every walkthrough would
be "install BLAST+ yourself", which is the opposite of what was asked for.

Nothing here is built from source. The released binaries are downloaded from
NCBI and checked against the md5 NCBI publishes beside them.

    python3 packaging/fetch_blast.py --version 2.17.0 --platform linux \
        --out packaging/vendor/linux

On Windows the executables are not self-contained: NCBI ships DLLs beside them
in the archive's ``bin`` folder, and ``blastn.exe`` copied without them is found
on ``PATH`` and cannot start (exit status 0xC0000135). So every ``.dll`` in that
folder is kept too, and after extraction the fetched ``blastn`` is executed
with ``PATH`` cut down to the operating system's own folders. A hosted CI
runner has enough software installed that a missing DLL can be satisfied by
something unrelated on its ``PATH``; a laboratory PC has nothing of the kind.

This script needs network access to ftp.ncbi.nlm.nih.gov, which the
development container used to write it does not have. It is exercised in CI on
the hosted runners, not there.

When it cannot do its work it says so in the plain form of the program: what
happened, one thing to do, and the exact detail. No Python error is printed. It
then ends with a code that is not 0, so whoever started it knows that the
reason is already on the screen and need not explain it a second time.
"""

import argparse
import hashlib
import os
import platform as host_platform
import shutil
import subprocess
import sys
import tarfile
import tempfile
import textwrap
import time
import urllib.request
import zipfile

BASE = "https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/{version}/"

# NCBI's own archive naming. x64-macosx is a universal build on recent
# releases; arm64-macosx exists for some versions. The caller picks.
ARCHIVES = {
    "linux": "ncbi-blast-{version}+-x64-linux.tar.gz",
    "linux-arm64": "ncbi-blast-{version}+-aarch64-linux.tar.gz",
    "macos": "ncbi-blast-{version}+-x64-macosx.tar.gz",
    "macos-arm64": "ncbi-blast-{version}+-aarch64-macosx.tar.gz",
    "windows": "ncbi-blast-{version}+-x64-win64.tar.gz",
}

#: Only these executables are shipped, plus on Windows the DLLs beside them.
#: The full release is over 200 MB and most of it is protein search, which this
#: tool does not do.
WANTED = ("blastn", "makeblastdb", "dustmasker", "windowmasker",
          "convert2blastmask", "blastdbcmd")


#: How the script ends. Any code but DONE means that the reason was printed.
DONE = 0
UNEXPECTED = 1       # an error nobody foresaw; its name and text are the detail
NOT_REACHED = 3      # NCBI was not reached: no connection, no such name, no answer
REFUSED = 4          # NCBI answered, and not with the file
NOT_AS_PUBLISHED = 5  # the file is not the one NCBI published, or not all of it
NOT_USABLE = 6       # the programs were written and do not start
NOT_WRITTEN = 7      # the folder for the programs could not be written

#: A connection is tried this many times, with these waits in between.
TRIES = 3
WAITS_S = (2, 4)
#: The longest wait for one answer of the server.
TIMEOUT_S = 60
#: Answers of a server that is busy and may give the file the next time.
BUSY = (429, 500, 502, 503, 504)

#: NCBI's folder of BLAST+ installers, for a person to open in a browser.
FOLDER = "https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/LATEST/"

#: Said at the end of every failure that a second try may not mend.
WITHOUT_INTERNET = (
    "No internet on this computer? Copy the folder `blast` from a VirusMAPPER folder on "
    "another computer with the same system into VirusMAPPER's folder here."
)

TRY_AGAIN = "check that this computer is connected to the internet, then try again. " \
            "To test the connection, open this address in a browser:\n    " + FOLDER


class Failed(SystemExit):
    """A fetch that did not work: its exit code, what happened, what to do, the detail."""

    def __init__(self, code, what, action, detail=None, also=None):
        """Keep the parts of the message. The text of the exception is what happened."""

        super().__init__(what if detail is None else "%s %s" % (what, detail))
        self.exit_code = code
        self.what = what
        self.action = action
        self.detail = detail
        self.also = also

    def lines(self):
        """Return the lines to print: what happened, one thing to do, the detail."""

        printed = textwrap.wrap("Not done. " + self.what, 79)
        first, _, command = self.action.partition("\n")
        printed.extend(textwrap.wrap("What to do: " + first, 79))
        if command:
            # An address or a command to copy is never wrapped.
            printed.extend(command.split("\n"))
        if self.detail:
            printed.append("Detail: " + " ".join(str(self.detail).split()))
        if self.also:
            printed.extend(textwrap.wrap(self.also, 79))
        return printed


def report_command():
    """Return the command that writes a bug report, as it is typed in a copy."""

    python = os.path.basename(sys.executable or "python")
    python = python[:-4] if python.lower().endswith(".exe") else python
    return "%s -m virusmapper bug" % python


def not_reached(url, error):
    """Return the :class:`Failed` for a server that was not reached, by the kind of error."""

    host = urllib.request.urlparse(url).hostname or "ftp.ncbi.nlm.nih.gov"
    reason = getattr(error, "reason", error)
    kind = type(reason).__name__
    detail = "%s: %s" % (type(error).__name__, error)
    if kind == "gaierror":
        # The name of the server could not be turned into an address.
        return Failed(
            NOT_REACHED,
            "BLAST+ could not be downloaded: this computer could not find NCBI's download "
            "server (%s). It is probably not connected to the internet right now." % host,
            TRY_AGAIN, detail, WITHOUT_INTERNET)
    if "SSL" in kind or "Certificate" in kind:
        return Failed(
            NOT_REACHED,
            "BLAST+ could not be downloaded: this computer could not check that the "
            "server it reached is NCBI's (%s)." % host,
            "check that the date and the time of this computer are right, then try again.",
            detail, WITHOUT_INTERNET)
    return Failed(
        NOT_REACHED,
        "BLAST+ could not be downloaded: NCBI's download server (%s) did not answer, or "
        "the connection broke off." % host,
        TRY_AGAIN, detail, WITHOUT_INTERNET)


def download(url, destination, opener=None, wait=time.sleep):
    """Download one file, trying again after a short wait when the server is not reached.

    ``opener`` and ``wait`` stand in for the network and the clock in the tests.
    """

    opener = opener or urllib.request.urlopen
    network = (urllib.request.URLError, urllib.request.http.client.HTTPException, OSError)
    sys.stderr.write("fetching %s\n" % url)
    with open(destination, "wb") as handle:
        for attempt in range(1, TRIES + 1):
            handle.seek(0)
            handle.truncate()
            try:
                with opener(url, timeout=TIMEOUT_S) as response:
                    while True:
                        block = response.read(1 << 16)
                        if not block:
                            return destination
                        handle.write(block)
            except urllib.request.HTTPError as error:
                if error.code not in BUSY or attempt == TRIES:
                    raise Failed(
                        REFUSED,
                        "BLAST+ could not be downloaded: NCBI's server answered with an "
                        "error (%d) and not with the file." % error.code,
                        "try again later. If it stays like this, report it:\n    "
                        + report_command(),
                        "%s for %s" % (error, url)) from None
                said = "NCBI's server is busy (%d)" % error.code
            except network as error:
                if attempt == TRIES:
                    raise not_reached(url, error) from None
                said = "no answer from NCBI's server"
            pause = WAITS_S[attempt - 1]
            sys.stderr.write("%s. Trying again in %d seconds (try %d of %d).\n"
                             % (said, pause, attempt + 1, TRIES))
            wait(pause)
    return destination


def md5_of(path):
    digest = hashlib.md5()  # noqa: S324 - NCBI publishes md5, not sha256
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def verify(archive, md5_file):
    """NCBI publishes `<archive>.md5` as `<hex>  <filename>`."""

    with open(md5_file, "r", encoding="utf-8") as handle:
        expected = handle.read().split()[0].strip()
    actual = md5_of(archive)
    if actual != expected:
        raise Failed(
            NOT_AS_PUBLISHED,
            "BLAST+ was downloaded, and the file is not the one NCBI published: its "
            "checksum is different. The download was probably cut short.",
            "try again.",
            "md5 mismatch for %s: expected %s, got %s"
            % (os.path.basename(archive), expected, actual))
    sys.stderr.write("md5 ok: %s\n" % expected)
    return expected


def extract(archive, out_dir):
    """Pull out the wanted executables and the DLLs beside them, flat.

    Archive members are untrusted input, so each name is checked and each file
    is written by basename into a directory we chose. Nothing is extracted by
    the path the archive asks for.

    Returns ``(executables, libraries)``.
    """

    os.makedirs(out_dir, exist_ok=True)
    found = []
    libraries = []

    def take(name, reader):
        base = os.path.basename(name)
        lowered = base.lower()
        parent = os.path.basename(os.path.dirname(name.replace("\\", "/")))
        if lowered.endswith(".dll"):
            # Only the ones shipped beside the executables. They are what the
            # Windows loader looks for first, in the executable's own folder.
            if parent != "bin":
                return
            libraries.append(base)
        else:
            stem = base[:-4] if lowered.endswith(".exe") else base
            if stem not in WANTED:
                return
            found.append(stem)
        target = os.path.join(out_dir, base)
        with open(target, "wb") as handle:
            shutil.copyfileobj(reader, handle)
        os.chmod(target, 0o755)

    if archive.endswith(".zip"):
        with zipfile.ZipFile(archive) as bundle:
            for info in bundle.infolist():
                if info.is_dir():
                    continue
                with bundle.open(info) as reader:
                    take(info.filename, reader)
    else:
        with tarfile.open(archive) as bundle:
            for member in bundle:
                if not member.isfile():
                    continue
                reader = bundle.extractfile(member)
                if reader is not None:
                    take(member.name, reader)

    missing = sorted(set(WANTED) - set(found))
    if missing:
        raise Failed(
            NOT_AS_PUBLISHED,
            "NCBI's archive does not hold every program that VirusMAPPER needs.",
            "report it:\n    " + report_command(),
            "not in the archive: %s" % ", ".join(missing))
    return sorted(set(found)), sorted(set(libraries))


def runs_here(platform):
    """Whether binaries for ``platform`` can be executed on this machine."""

    system = host_platform.system()
    machine = host_platform.machine().lower()
    arm = machine in ("arm64", "aarch64")
    return {
        "windows": system == "Windows" and not arm,
        "linux": system == "Linux" and not arm,
        "linux-arm64": system == "Linux" and arm,
        # Apple silicon runs x64 binaries through Rosetta when it is installed,
        # which is not something to assume. Only the matching build is tried.
        "macos": system == "Darwin" and not arm,
        "macos-arm64": system == "Darwin" and arm,
    }.get(platform, False)


def isolated_path():
    """A ``PATH`` holding only what the operating system itself provides."""

    if os.name == "nt":
        root = os.environ.get("SystemRoot", r"C:\Windows")
        return os.pathsep.join([os.path.join(root, "System32"), root])
    return os.pathsep.join(["/usr/bin", "/bin"])


def verify_starts(out_dir, names=("blastn", "makeblastdb")):
    """Execute the fetched binaries with nothing else on ``PATH`` to lean on.

    This is the check that would have caught a Windows bundle shipping without
    its DLLs. It fails the fetch, so it fails the build.
    """

    environment = dict(os.environ)
    environment["PATH"] = isolated_path()
    suffix = ".exe" if os.name == "nt" else ""
    for name in names:
        binary = os.path.join(out_dir, name + suffix)
        try:
            completed = subprocess.run(
                [binary, "-version"], capture_output=True, text=True, timeout=60,
                check=False, env=environment,
            )
        except OSError as error:
            raise Failed(
                NOT_USABLE,
                "BLAST+ was downloaded, and it cannot be started on this computer.",
                "report it:\n    " + report_command(),
                "%s could not be run: %s" % (binary, error)) from error
        if completed.returncode != 0 or not (completed.stdout or "").strip():
            raise Failed(
                NOT_USABLE,
                "BLAST+ was downloaded, and it does not start on this computer.",
                "report it:\n    " + report_command(),
                "%s does not start on its own (exit status %d, 0x%08X). "
                "Something it needs is not in %s. %s"
                % (binary, completed.returncode, completed.returncode & 0xFFFFFFFF,
                   out_dir, (completed.stderr or "").strip()))
        sys.stderr.write("starts on its own: %s\n" % completed.stdout.strip().splitlines()[0])


def main(argv=None):
    """Do the fetch, and say in plain words why when it cannot be done."""

    try:
        return fetch(argv)
    except Failed as failed:
        sys.stderr.write("\n".join(failed.lines()) + "\n")
        return failed.exit_code
    except OSError as error:
        # What is left once the network is dealt with: the folder to write to.
        failed = Failed(
            NOT_WRITTEN,
            "BLAST+ was downloaded, and its programs could not be written into "
            "VirusMAPPER's folder.",
            "check that you may write in that folder and that the disk is not full, "
            "then try again.",
            "%s: %s" % (type(error).__name__, error))
    except Exception as error:  # noqa: BLE001, nothing may reach the screen as a traceback
        failed = Failed(
            UNEXPECTED,
            "The download of BLAST+ stopped on an error that was not foreseen.",
            "try again. If it stops again, report it:\n    " + report_command(),
            "%s: %s" % (type(error).__name__, error))
    sys.stderr.write("\n".join(failed.lines()) + "\n")
    return failed.exit_code


def fetch(argv=None):
    """Download, check, extract and try BLAST+ for one platform."""

    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--version", required=True, help="BLAST+ release, e.g. 2.17.0")
    parser.add_argument("--platform", required=True, choices=sorted(ARCHIVES))
    parser.add_argument("--out", required=True, help="directory for the binaries")
    parser.add_argument(
        "--skip-start-check", action="store_true",
        help="do not execute the fetched blastn afterwards (it is executed by "
             "default whenever the platform fetched is the one this is running on)")
    args = parser.parse_args(argv)

    name = ARCHIVES[args.platform].format(version=args.version)
    url = BASE.format(version=args.version) + name

    with tempfile.TemporaryDirectory(prefix="blast-fetch-") as work:
        archive = download(url, os.path.join(work, name))
        md5_file = download(url + ".md5", os.path.join(work, name + ".md5"))
        checksum = verify(archive, md5_file)
        found, libraries = extract(archive, args.out)

    if args.platform == "windows" and not libraries:
        # Not an error by itself -- a future release could link statically --
        # but worth saying, because the check below is then the only guard.
        sys.stderr.write("note: the archive carried no .dll beside its executables\n")

    with open(os.path.join(args.out, "BLAST_VERSION.txt"), "w", encoding="utf-8") as handle:
        handle.write(
            "BLAST+ %s (%s)\narchive: %s\narchive md5: %s\nbinaries: %s\n"
            "libraries: %s\n"
            "BLAST+ is in the public domain (NCBI). Redistributed unmodified.\n"
            % (args.version, args.platform, name, checksum, ", ".join(found),
               ", ".join(libraries) or "none")
        )
    sys.stderr.write("wrote %s to %s\n" % (", ".join(found + libraries), args.out))

    if args.skip_start_check:
        sys.stderr.write("start check skipped by request\n")
    elif runs_here(args.platform):
        verify_starts(args.out)
    else:
        sys.stderr.write(
            "start check not possible: %s binaries do not run on this machine\n"
            % args.platform)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
