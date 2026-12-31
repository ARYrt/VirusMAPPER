"""Finding a tool is not the same as being able to run it.

These cover the three things that went wrong on a real Windows machine: BLAST+
fetched without the DLLs it needs, `doctor` reporting that as healthy, and a
raw exit status reaching the user with no explanation.

None of these need BLAST+ or a network connection.
"""

import importlib.util
import io
import os
import stat
import sys
import tarfile
import tempfile
import unittest
import zipfile
from unittest import mock

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)

from virusmapper.core import tools  # noqa: E402


def load_fetch_blast():
    path = os.path.join(REPO, "packaging", "fetch_blast.py")
    spec = importlib.util.spec_from_file_location("fetch_blast", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def windows_archive(path, with_dlls=True):
    """A stand-in for NCBI's win64 archive, with the same layout."""

    members = {
        "ncbi-blast-2.17.0+/bin/blastn.exe": b"MZ blastn",
        "ncbi-blast-2.17.0+/bin/makeblastdb.exe": b"MZ makeblastdb",
        "ncbi-blast-2.17.0+/bin/dustmasker.exe": b"MZ dustmasker",
        "ncbi-blast-2.17.0+/bin/windowmasker.exe": b"MZ windowmasker",
        "ncbi-blast-2.17.0+/bin/convert2blastmask.exe": b"MZ convert2blastmask",
        "ncbi-blast-2.17.0+/bin/blastdbcmd.exe": b"MZ blastdbcmd",
        "ncbi-blast-2.17.0+/bin/blastp.exe": b"MZ blastp, not wanted",
        "ncbi-blast-2.17.0+/doc/README.txt": b"not wanted",
        "ncbi-blast-2.17.0+/doc/extra/stray.dll": b"not beside the executables",
    }
    if with_dlls:
        members["ncbi-blast-2.17.0+/bin/nghttp2.dll"] = b"MZ nghttp2"
        members["ncbi-blast-2.17.0+/bin/ncbi-vdb-md.dll"] = b"MZ ncbi-vdb-md"
    with tarfile.open(path, "w:gz") as bundle:
        for name, content in members.items():
            info = tarfile.TarInfo(name)
            info.size = len(content)
            bundle.addfile(info, io.BytesIO(content))
    return path


class FetchBlastTests(unittest.TestCase):
    def setUp(self):
        self.fetch = load_fetch_blast()
        self.work = tempfile.mkdtemp(prefix="vm-fetch-")

    def test_the_dlls_beside_the_executables_are_kept(self):
        """blastn.exe without these is found on PATH and cannot start."""

        archive = windows_archive(os.path.join(self.work, "blast.tar.gz"))
        out = os.path.join(self.work, "out")
        executables, libraries = self.fetch.extract(archive, out)
        self.assertEqual(executables, sorted(self.fetch.WANTED))
        self.assertEqual(libraries, ["ncbi-vdb-md.dll", "nghttp2.dll"])
        written = sorted(os.listdir(out))
        self.assertIn("nghttp2.dll", written)
        self.assertIn("ncbi-vdb-md.dll", written)
        self.assertIn("blastn.exe", written)

    def test_nothing_else_is_extracted(self):
        archive = windows_archive(os.path.join(self.work, "blast.tar.gz"))
        out = os.path.join(self.work, "out")
        self.fetch.extract(archive, out)
        written = set(os.listdir(out))
        self.assertNotIn("blastp.exe", written)
        self.assertNotIn("README.txt", written)
        self.assertNotIn("stray.dll", written)

    def test_a_member_cannot_choose_where_it_is_written(self):
        """Archive paths are untrusted. Everything lands flat in the output."""

        archive = os.path.join(self.work, "evil.zip")
        with zipfile.ZipFile(archive, "w") as bundle:
            bundle.writestr("../../bin/blastn.exe", b"MZ")
            bundle.writestr("x/bin/makeblastdb.exe", b"MZ")
            bundle.writestr("x/bin/dustmasker.exe", b"MZ")
            bundle.writestr("x/bin/windowmasker.exe", b"MZ")
            bundle.writestr("x/bin/convert2blastmask.exe", b"MZ")
            bundle.writestr("x/bin/blastdbcmd.exe", b"MZ")
            bundle.writestr("/abs/bin/evil.dll", b"MZ")
        out = os.path.join(self.work, "out")
        self.fetch.extract(archive, out)
        for root, _dirs, files in os.walk(self.work):
            for name in files:
                if name != "evil.zip":
                    self.assertEqual(os.path.abspath(root), os.path.abspath(out), name)

    def test_a_missing_executable_fails_the_fetch(self):
        archive = os.path.join(self.work, "short.tar.gz")
        with tarfile.open(archive, "w:gz") as bundle:
            info = tarfile.TarInfo("x/bin/blastn.exe")
            info.size = 2
            bundle.addfile(info, io.BytesIO(b"MZ"))
        with self.assertRaises(SystemExit) as caught:
            self.fetch.extract(archive, os.path.join(self.work, "out"))
        self.assertIn("makeblastdb", str(caught.exception))

    @unittest.skipIf(os.name == "nt", "uses a shell script as the stand-in binary")
    def test_a_fetched_binary_that_cannot_start_fails_the_fetch(self):
        """The check a hosted runner's crowded PATH cannot mask."""

        out = os.path.join(self.work, "out")
        os.makedirs(out)
        for name in ("blastn", "makeblastdb"):
            path = os.path.join(out, name)
            with open(path, "w", encoding="ascii") as handle:
                handle.write("#!/bin/sh\nexit 53\n")
            os.chmod(path, os.stat(path).st_mode | stat.S_IXUSR)
        with self.assertRaises(SystemExit) as caught:
            self.fetch.verify_starts(out)
        self.assertIn("does not start on its own", str(caught.exception))

    def served(self, archive):
        """Stand in for NCBI: give the archive, then the checksum NCBI would publish."""

        with open(archive, "rb") as handle:
            content = handle.read()
        published = ("%s  %s\n" % (self.fetch.md5_of(archive),
                                   os.path.basename(archive))).encode("ascii")
        asked = []

        def opener(url, timeout=None):
            asked.append(url)
            return io.BytesIO(published if url.endswith(".md5") else content)

        real = self.fetch.download
        self.fetch.download = lambda url, destination: real(url, destination, opener=opener)
        return asked

    def run_main(self, out):
        """Run the script's ``main`` for Windows, without starting the stand-in programs."""

        from contextlib import redirect_stderr

        said = io.StringIO()
        with redirect_stderr(said):
            code = self.fetch.main(["--version", "2.17.0", "--platform", "windows",
                                    "--out", out, "--skip-start-check"])
        return code, said.getvalue()

    def test_the_whole_way_with_a_server_that_answers(self):
        asked = self.served(windows_archive(os.path.join(self.work, "served.tar.gz")))
        out = os.path.join(self.work, "blast")
        code, said = self.run_main(out)
        self.assertEqual(code, self.fetch.DONE, said)
        self.assertEqual(len(asked), 2)
        self.assertTrue(asked[0].startswith("https://ftp.ncbi.nlm.nih.gov/blast/executables/"))
        self.assertEqual(asked[1], asked[0] + ".md5")
        self.assertIn("md5 ok: ", said)
        self.assertNotIn("Not done", said)
        for name in self.fetch.WANTED:
            self.assertTrue(os.path.isfile(os.path.join(out, name + ".exe")), name)
        self.assertTrue(os.path.isfile(os.path.join(out, "BLAST_VERSION.txt")))

    def test_a_folder_that_cannot_be_written_is_said_in_plain_words(self):
        self.served(windows_archive(os.path.join(self.work, "served.tar.gz")))
        in_the_way = os.path.join(self.work, "a file where the folder should be")
        with open(in_the_way, "w", encoding="ascii") as handle:
            handle.write("x")
        code, said = self.run_main(os.path.join(in_the_way, "blast"))
        self.assertEqual(code, self.fetch.NOT_WRITTEN, said)
        self.assertNotIn("Traceback", said)
        self.assertIn("Not done. BLAST+ was downloaded, and its programs could not be written",
                      " ".join(said.split()))
        self.assertEqual(sum(line.startswith("What to do: ") for line in said.splitlines()), 1)

    def test_the_start_check_uses_only_the_systems_own_folders(self):
        path = self.fetch.isolated_path()
        for entry in path.split(os.pathsep):
            self.assertTrue(os.path.isabs(entry), entry)
        self.assertNotIn(os.environ.get("RUNNER_TEMP", "\0"), path)
        self.assertLessEqual(len(path.split(os.pathsep)), 2)


class ToolProbeTests(unittest.TestCase):
    def test_a_missing_dll_on_windows_is_named_as_one(self):
        # 0xC0000135, STATUS_DLL_NOT_FOUND, as subprocess reports it.
        for status in (3221225781, -1073741515):
            message = tools.explain_failure(status)
            self.assertIn("DLL", message)
            self.assertIn("0xC0000135", message)
            self.assertIn("fetch_blast.py", message)

    def test_an_index_from_another_blast_build_says_how_to_rebuild_it(self):
        message = tools.explain_failure(
            2, "BLAST Database error: LMDB runtime error: mdb_env_open: "
               "MDB_INVALID: File is not an LMDB file")
        self.assertIn("db index --force", message)

    def test_a_missing_index_says_how_to_build_it(self):
        message = tools.explain_failure(
            2, "BLAST Database error: No alias or index file found for nucleotide database")
        self.assertIn("virusmapper db index", message)

    def test_an_unreadable_index_is_explained_whatever_the_build_calls_it(self):
        """Ubuntu's BLAST+ 2.16 words the same fault differently, and CI found it."""

        for stderr in (
            "BLAST Database error: Database memory map file error",
            "BLAST Database error: LMDB runtime error: mdb_env_open: MDB_VERSION_MISMATCH",
        ):
            message = tools.explain_failure(3, stderr)
            self.assertIsNotNone(message, stderr)
            self.assertIn("db index --force", message)

    def test_a_missing_index_is_not_mistaken_for_an_unreadable_one(self):
        message = tools.explain_failure(
            2, "BLAST Database error: No alias or index file found for nucleotide database")
        self.assertIn("db index <catalogue>", message)
        self.assertNotIn("--force", message)

    def test_an_ordinary_failure_is_left_alone(self):
        self.assertIsNone(tools.explain_failure(1, "Error: something else"))

    @unittest.skipIf(os.name == "nt", "uses a shell script as the stand-in binary")
    def test_a_tool_that_is_found_but_does_not_start_is_not_available(self):
        """The bug: `[ok] blastn` with no version, and a run that then failed."""

        work = tempfile.mkdtemp(prefix="vm-tools-")
        fake = os.path.join(work, "blastn")
        with open(fake, "w", encoding="ascii") as handle:
            handle.write("#!/bin/sh\nexit 53\n")
        os.chmod(fake, os.stat(fake).st_mode | stat.S_IXUSR)
        with mock.patch.dict(os.environ, {"PATH": work}):
            tool = tools.find("blastn")
            self.assertTrue(tool.found)
            self.assertFalse(tool.available)
            self.assertIn("does not run", tool.error)
            with self.assertRaises(tools.ToolError) as caught:
                tools.require("blastn")
            self.assertIn("does not run", str(caught.exception))

    @unittest.skipIf(os.name == "nt", "uses a shell script as the stand-in binary")
    def test_doctor_fails_loudly_when_blastn_cannot_start(self):
        import contextlib

        from virusmapper.cli import main

        work = tempfile.mkdtemp(prefix="vm-doctor-")
        fake = os.path.join(work, "blastn")
        with open(fake, "w", encoding="ascii") as handle:
            handle.write("#!/bin/sh\nexit 53\n")
        os.chmod(fake, os.stat(fake).st_mode | stat.S_IXUSR)
        buffer = io.StringIO()
        with mock.patch.dict(os.environ, {"PATH": work}), \
                contextlib.redirect_stdout(buffer):
            status = main(["doctor"])
        text = buffer.getvalue()
        self.assertEqual(status, 1)
        self.assertIn("[FAIL] blastn", text)
        self.assertIn("NOT READY", text)
        self.assertNotIn("Everything a run needs is present", text)

    def test_a_tool_that_is_absent_is_reported_as_absent(self):
        with mock.patch.dict(os.environ, {"PATH": tempfile.mkdtemp(prefix="vm-empty-")}), \
                mock.patch.object(tools, "own_folders", return_value=[]):
            tool = tools.find("blastn")
        self.assertFalse(tool.found)
        self.assertFalse(tool.available)
        self.assertEqual(tool.error, "not found on this computer")


@unittest.skipUnless(tools.find("blastn").available and tools.find("makeblastdb").available,
                     "BLAST+ is not installed")
class SelfTestTests(unittest.TestCase):
    def test_the_self_test_indexes_and_searches(self):
        ok, detail = tools.self_test()
        self.assertTrue(ok, detail)

    def test_doctor_reports_a_working_installation_as_ready(self):
        import contextlib

        from virusmapper.cli import main

        buffer = io.StringIO()
        with contextlib.redirect_stdout(buffer):
            status = main(["doctor"])
        self.assertEqual(status, 0)
        self.assertIn("[ok  ] self-test", buffer.getvalue())
        self.assertIn("Everything a run needs is present.", buffer.getvalue())


if __name__ == "__main__":
    unittest.main()
