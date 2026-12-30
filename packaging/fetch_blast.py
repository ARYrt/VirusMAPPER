#!/usr/bin/env python3
"""Download the official BLAST+ binaries for one platform and verify them.

VirusMAPPER needs ``blastn`` and ``makeblastdb``, and the database build needs
``dustmasker`` and ``windowmasker``. BLAST+ is in the public domain -- NCBI
states this in the BLAST+ release notes and on its software page -- so the
binaries can be redistributed inside a bundle. That is what makes a one-file
download possible at all: without it the first step of every walkthrough would
be "install BLAST+ yourself", which is the opposite of what was asked for.

Nothing here is built from source. The released binaries are downloaded from
NCBI and checked against the md5 NCBI publishes beside them.

    python3 packaging/fetch_blast.py --version 2.17.0 --platform linux \
        --out packaging/vendor/linux

This script needs network access to ftp.ncbi.nlm.nih.gov, which the
development container used to write it does not have. It is exercised in CI on
the release runners, not here.
"""

import argparse
import hashlib
import os
import shutil
import sys
import tarfile
import tempfile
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

#: Only these are shipped. The full release is over 200 MB and most of it is
#: protein search, which this tool does not do.
WANTED = ("blastn", "makeblastdb", "dustmasker", "windowmasker")


def download(url, destination):
    sys.stderr.write("fetching %s\n" % url)
    with urllib.request.urlopen(url) as response, open(destination, "wb") as handle:
        shutil.copyfileobj(response, handle)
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
        raise SystemExit(
            "error: md5 mismatch for %s\n  expected %s\n  got      %s"
            % (os.path.basename(archive), expected, actual)
        )
    sys.stderr.write("md5 ok: %s\n" % expected)
    return expected


def extract(archive, out_dir):
    """Pull out only the four executables, flat, discarding the archive paths.

    Archive members are untrusted input, so each name is checked and each file
    is written by basename into a directory we chose. Nothing is extracted by
    the path the archive asks for.
    """

    os.makedirs(out_dir, exist_ok=True)
    found = []

    def take(name, reader):
        base = os.path.basename(name)
        stem = base[:-4] if base.lower().endswith(".exe") else base
        if stem not in WANTED:
            return
        target = os.path.join(out_dir, base)
        with open(target, "wb") as handle:
            shutil.copyfileobj(reader, handle)
        os.chmod(target, 0o755)
        found.append(stem)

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
        raise SystemExit("error: not in the archive: %s" % ", ".join(missing))
    return sorted(set(found))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--version", required=True, help="BLAST+ release, e.g. 2.17.0")
    parser.add_argument("--platform", required=True, choices=sorted(ARCHIVES))
    parser.add_argument("--out", required=True, help="directory for the binaries")
    args = parser.parse_args(argv)

    name = ARCHIVES[args.platform].format(version=args.version)
    url = BASE.format(version=args.version) + name

    with tempfile.TemporaryDirectory(prefix="blast-fetch-") as work:
        archive = download(url, os.path.join(work, name))
        md5_file = download(url + ".md5", os.path.join(work, name + ".md5"))
        checksum = verify(archive, md5_file)
        found = extract(archive, args.out)

    with open(os.path.join(args.out, "BLAST_VERSION.txt"), "w", encoding="utf-8") as handle:
        handle.write(
            "BLAST+ %s (%s)\narchive: %s\narchive md5: %s\nbinaries: %s\n"
            "BLAST+ is in the public domain (NCBI). Redistributed unmodified.\n"
            % (args.version, args.platform, name, checksum, ", ".join(found))
        )
    sys.stderr.write("wrote %s to %s\n" % (", ".join(found), args.out))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
