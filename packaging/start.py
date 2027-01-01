#!/usr/bin/env python3
"""Open VirusMAPPER's window from a downloaded copy of this folder.

For somebody who does not use a terminal: ``Start VirusMAPPER.bat`` on Windows
and ``start.sh`` on Linux and macOS call this. It installs nothing on the
computer. The one thing the program needs besides Python is BLAST+, and if the
computer has none this fetches NCBI's own build into the ``blast`` folder here,
once, through ``fetch_blast.py``, which checks it against NCBI's checksum.

    python packaging/start.py            open the window
    python packaging/start.py --check    check everything and open nothing
    python packaging/start.py --fetch    use BLAST+ from here even if there is another
"""

import os
import platform
import shutil
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BLAST = os.path.join(ROOT, "blast")
VERSION = "2.17.0"
NEEDED = ("blastn", "makeblastdb")


def blast_platform():
    arm = platform.machine().lower() in ("arm64", "aarch64")
    return {"Windows": "windows", "Darwin": "macos-arm64" if arm else "macos",
            "Linux": "linux-arm64" if arm else "linux"}.get(platform.system())


def have_blast(path=None):
    return all(shutil.which(name, path=path) for name in NEEDED)


def certificates():
    """Python from python.org on a Mac starts with no certificates to check
    a download against. macOS keeps its own list, which is as good."""

    if platform.system() != "Darwin" or os.environ.get("SSL_CERT_FILE"):
        return
    import ssl

    known, system = ssl.get_default_verify_paths().cafile, "/etc/ssl/cert.pem"
    if known is None and os.path.isfile(system):
        os.environ["SSL_CERT_FILE"] = system


def main(arguments):
    if sys.version_info < (3, 9):
        print("VirusMAPPER needs Python 3.9 or later. This is Python %s.\n"
              "Get a newer one from https://www.python.org/downloads/"
              % platform.python_version())
        return 1
    # The computer's own BLAST+ is used when there is one.
    own = "--fetch" in arguments
    order = [BLAST, os.environ.get("PATH", "")]
    os.environ["PATH"] = os.pathsep.join(order if own else reversed(order))
    if not have_blast(BLAST if own else None):
        certificates()
        print("First time only: downloading BLAST+ from NCBI. This can take a few minutes.",
              flush=True)
        done = subprocess.run(
            [sys.executable, os.path.join(ROOT, "packaging", "fetch_blast.py"),
             "--version", VERSION, "--platform", str(blast_platform()), "--out", BLAST],
            check=False)
        if done.returncode:
            # The script has said why, in plain words, and what to do. A second
            # message here would guess at a reason it does not know.
            return 1
        if not have_blast():
            print("\nNot done. BLAST+ was downloaded, and its programs are not where "
                  "VirusMAPPER\nlooks for them: %s\nWhat to do: start this again." % BLAST)
            return 1
    command = "doctor" if "--check" in arguments else "gui"
    if command == "gui":
        print("Opening VirusMAPPER. Keep this window open while you use it.", flush=True)
    return subprocess.run([sys.executable, "-m", "virusmapper", command], cwd=ROOT,
                          check=False).returncode


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
