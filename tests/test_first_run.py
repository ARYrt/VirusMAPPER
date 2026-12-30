"""A first run on a computer that has never seen the program.

On a real Windows computer the first run from a downloaded copy went wrong in
three ways, and each has its tests here:

- BLAST+ had just been downloaded into the copy's own ``blast`` folder and the
  check said that everything was present, but the command line looked only
  where the system looks and did not find it.
- A second download is unpacked into ``VirusMAPPER-dev (2)``. BLAST+ cuts a
  database name at a space, so nothing could be indexed or searched there.
- The message named a search path and a program. It was taken for a harmless
  note. An error now says what happened and one thing to do, in plain words,
  and a run that reached its end says so.
"""

import contextlib
import importlib.util
import io
import os
import shutil
import stat
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)

from virusmapper import cli  # noqa: E402
from virusmapper.core import (  # noqa: E402
    aligner,
    benchmark,
    build,
    genbank,
    hostfilter,
    index,
    pdfreport,
    problems,
    tools,
)

TESTDATA = os.path.join(REPO, "testdata")
GENOMES = os.path.join(TESTDATA, "genomes", "viruses_of_resolution.fasta")

#: What a second download is called on Windows, plus a user name with a space.
SPACED = os.path.join("Ana Maria", "VirusMAPPER-dev (2)")


def available(*names):
    return all(tools.find(name).available for name in names)


HAS_BLAST = available("blastn", "makeblastdb")
HAS_MASK = HAS_BLAST and available("convert2blastmask", "dustmasker", "windowmasker")
HAS_BLASTDBCMD = HAS_BLAST and available("blastdbcmd")


def run_cli(*arguments):
    """Run the command line in this process and return its code, stdout and stderr."""

    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = cli.main(list(arguments))
    return code, out.getvalue(), err.getvalue()


class Work(unittest.TestCase):
    def setUp(self):
        self.work = tempfile.mkdtemp(prefix="vm-first-run-")
        self.addCleanup(shutil.rmtree, self.work, ignore_errors=True)
        self.spaced = os.path.join(self.work, SPACED)
        os.makedirs(self.spaced)

    def copy_of_the_demo(self):
        """The bundled catalogue without its index, and one pair of reads, in the spaced folder."""

        catalogue = os.path.join(self.spaced, "testdata", "catalogue")
        os.makedirs(catalogue)
        for name in ("catalogue.json", "sequences.fasta"):
            shutil.copy(os.path.join(TESTDATA, "catalogue", name), catalogue)
        reads = os.path.join(self.spaced, "testdata", "reads")
        os.makedirs(reads)
        for mate in ("R1", "R2"):
            shutil.copy(os.path.join(TESTDATA, "reads", "demo_positive_%s.fastq.gz" % mate), reads)
        return catalogue, os.path.join(reads, "demo_positive_R1.fastq.gz")


@unittest.skipUnless(HAS_BLAST, "BLAST+ is not installed")
class AFolderWithASpace(Work):
    def test_a_first_run_builds_the_index_and_searches(self):
        catalogue, r1 = self.copy_of_the_demo()
        code, out, err = run_cli("run", "--r1", r1, "--db", catalogue,
                                 "--out", os.path.join(self.spaced, "my results"))
        self.assertEqual(code, 0, err[-600:])
        self.assertIn("Potato virus Y", out)
        self.assertIn(cli.RUN_DONE, out)
        self.assertTrue(index.exists(os.path.join(catalogue, "sequences")))

    def test_the_same_run_from_inside_the_folder_with_relative_names(self):
        catalogue, r1 = self.copy_of_the_demo()
        before = os.getcwd()
        os.chdir(self.spaced)
        try:
            code, out, err = run_cli(
                "run", "--r1", os.path.relpath(r1), "--db", os.path.relpath(catalogue),
                "--out", "results")
        finally:
            os.chdir(before)
        self.assertEqual(code, 0, err[-600:])
        self.assertIn("Potato virus Y", out)

    def test_a_host_database_in_such_a_folder(self):
        catalogue, r1 = self.copy_of_the_demo()
        host = os.path.join(self.spaced, "host db")
        os.makedirs(host)
        fasta = os.path.join(host, "host.fasta")
        with open(fasta, "w", encoding="ascii") as handle:
            handle.write(">HOST_1\n%s\n" % ("ACGTTGCA" * 200))
        done = tools.execute([tools.find("makeblastdb").path, "-in", fasta, "-dbtype", "nucl",
                              "-out", os.path.join(host, "host")])
        self.assertEqual(done.returncode, 0, done.stderr)
        code, out, err = run_cli("run", "--r1", r1, "--db", catalogue,
                                 "--host-db", os.path.join(host, "host"),
                                 "--out", os.path.join(self.spaced, "out"))
        self.assertEqual(code, 0, err[-600:])
        self.assertIn("reads removed", err)
        self.assertIn("Potato virus Y", out)

    @unittest.skipUnless(HAS_MASK, "the masking programs are not installed")
    def test_a_masked_catalogue_is_built_and_searched_there(self):
        _catalogue, r1 = self.copy_of_the_demo()
        masked = os.path.join(self.spaced, "my catalogue")
        code, _out, err = run_cli("db", "build", GENOMES, "--out", masked, "--mask")
        self.assertEqual(code, 0, err[-600:])
        self.assertEqual(index.soft_mask_id(os.path.join(masked, "sequences")), index.MASK_ID)
        code, out, err = run_cli("run", "--r1", r1, "--db", masked,
                                 "--out", os.path.join(self.spaced, "out"))
        self.assertEqual(code, 0, err[-600:])
        self.assertIn("Potato virus Y", out)

    @unittest.skipUnless(HAS_BLASTDBCMD, "blastdbcmd is not installed")
    def test_a_blast_database_is_imported_from_there(self):
        catalogue, _r1 = self.copy_of_the_demo()
        self.assertIsNotNone(index.build(catalogue, force=True)[0])
        code, out, err = run_cli("db", "import", os.path.join(catalogue, "sequences"),
                                 "--out", os.path.join(self.spaced, "imported one"))
        self.assertEqual(code, 0, err[-600:])
        self.assertIn("5 records", out)

    def test_the_self_test_in_a_temporary_folder_with_a_space(self):
        with mock.patch.object(tempfile, "tempdir", self.spaced):
            ok, detail = tools.self_test()
        self.assertTrue(ok, detail)


class TheCommandIsMadeSafe(unittest.TestCase):
    """How a command is changed, without running anything."""

    def setUp(self):
        self.work = os.path.realpath(tempfile.mkdtemp(prefix="vm-safe-"))
        self.addCleanup(shutil.rmtree, self.work, ignore_errors=True)
        self.spaced = os.path.join(self.work, "a b (2)")
        os.makedirs(self.spaced)

    def test_a_command_without_a_space_is_not_touched(self):
        argv = ["blastn", "-db", "/data/catalogue/sequences", "-query", "q.fasta", "-out", "o.tsv"]
        self.assertEqual(tools.in_a_safe_folder(argv), (argv, None))

    def test_a_space_elsewhere_is_no_reason_to_change_anything(self):
        argv = ["blastn", "-db", "/data/sequences", "-query", "/my reads/q.fasta"]
        self.assertEqual(tools.in_a_safe_folder(argv), (argv, None))

    def test_a_search_is_started_in_the_folder_of_its_database(self):
        stem = os.path.join(self.spaced, "sequences")
        argv, folder = tools.in_a_safe_folder(
            ["/usr/bin/blastn", "-task", "dc-megablast", "-db", stem, "-query", "q.fasta",
             "-out", os.path.join(self.spaced, "o u t.tsv"), "-outfmt", "6 qseqid sseqid"])
        self.assertEqual(folder, self.spaced)
        self.assertEqual(argv[argv.index("-db") + 1], "sequences")
        # A file that was named from the old folder is still found from the new one.
        self.assertEqual(argv[argv.index("-query") + 1], os.path.abspath("q.fasta"))
        # One file is one name, with or without a space.
        self.assertEqual(argv[argv.index("-out") + 1], os.path.join(self.spaced, "o u t.tsv"))
        self.assertEqual(argv[argv.index("-outfmt") + 1], "6 qseqid sseqid")
        self.assertEqual(argv[argv.index("-task") + 1], "dc-megablast")

    def test_an_index_is_built_in_the_folder_it_goes_to(self):
        argv, folder = tools.in_a_safe_folder(
            ["makeblastdb.EXE", "-in", os.path.join(self.spaced, "sequences.fasta"),
             "-dbtype", "nucl", "-out", os.path.join(self.spaced, "sequences"),
             "-mask_data", os.path.join(self.spaced, "work", "mask.asn")])
        self.assertEqual(folder, self.spaced)
        self.assertEqual(argv[argv.index("-in") + 1], "sequences.fasta")
        self.assertEqual(argv[argv.index("-out") + 1], "sequences")
        self.assertEqual(argv[argv.index("-mask_data") + 1],
                         os.path.join(self.spaced, "work", "mask.asn"))

    def test_sequences_in_a_folder_beside_the_index_are_named_from_it(self):
        argv, folder = tools.in_a_safe_folder(
            ["makeblastdb", "-in", os.path.join(self.spaced, "work", "named.fasta"),
             "-out", os.path.join(self.spaced, "host", "background")])
        self.assertEqual(folder, os.path.join(self.spaced, "host"))
        self.assertEqual(argv[argv.index("-in") + 1], os.path.join("..", "work", "named.fasta"))
        self.assertEqual(argv[argv.index("-out") + 1], "background")

    def test_a_database_whose_own_name_has_a_space_is_kept_whole(self):
        argv, folder = tools.in_a_safe_folder(
            ["blastdbcmd", "-db", os.path.join(self.spaced, "my host"), "-info"])
        self.assertEqual(folder, self.spaced)
        self.assertEqual(argv[argv.index("-db") + 1], '"my host"')

    def test_a_file_to_index_whose_own_name_has_a_space_is_refused_in_plain_words(self):
        with self.assertRaises(tools.ToolError) as raised:
            tools.in_a_safe_folder(
                ["makeblastdb", "-in", os.path.join(self.spaced, "my viruses.fasta"),
                 "-out", os.path.join(self.spaced, "my viruses")])
        self.assertIn("Rename it without spaces", str(raised.exception))
        self.assertIn("my viruses", str(raised.exception))


def a_program(folder, name):
    """Write a small program that a search of that folder finds, on any system."""

    os.makedirs(folder, exist_ok=True)
    if os.name == "nt":
        path = os.path.join(folder, name + ".cmd")
        with open(path, "w", encoding="ascii") as handle:
            handle.write("@echo %s: 9.9.9+\r\n" % name)
    else:
        path = os.path.join(folder, name)
        with open(path, "w", encoding="ascii") as handle:
            handle.write("#!/bin/sh\necho '%s: 9.9.9+'\n" % name)
        os.chmod(path, os.stat(path).st_mode | stat.S_IXUSR)
    return path


class TheCopysOwnBlastFolder(unittest.TestCase):
    def setUp(self):
        self.work = tempfile.mkdtemp(prefix="vm-own-")
        self.addCleanup(shutil.rmtree, self.work, ignore_errors=True)
        self.empty = os.path.join(self.work, "empty")
        os.makedirs(self.empty)
        self.own = os.path.join(self.work, "blast")

    def test_it_is_the_folder_the_start_file_downloads_into(self):
        spec = importlib.util.spec_from_file_location(
            "start_for_test", os.path.join(REPO, "packaging", "start.py"))
        start = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(start)
        self.assertEqual(os.path.realpath(tools.own_folders()[0]), os.path.realpath(start.BLAST))
        self.assertEqual(os.path.realpath(tools.copy_root()), os.path.realpath(start.ROOT))

    def test_a_program_there_is_found_without_any_search_path(self):
        path = a_program(self.own, "makeblastdb")
        with mock.patch.dict(os.environ, {"PATH": self.empty}), \
                mock.patch.object(tools, "own_folders", return_value=[self.own]):
            self.assertEqual(os.path.realpath(tools.locate("makeblastdb")), os.path.realpath(path))
            self.assertTrue(tools.find("makeblastdb").found)
            self.assertIsNone(tools.locate("blastn"))

    def test_the_computers_own_program_comes_first(self):
        a_program(self.own, "blastn")
        system = a_program(os.path.join(self.work, "system"), "blastn")
        with mock.patch.dict(os.environ, {"PATH": os.path.dirname(system)}), \
                mock.patch.object(tools, "own_folders", return_value=[self.own]):
            self.assertEqual(os.path.realpath(tools.locate("blastn")), os.path.realpath(system))

    def test_what_the_check_finds_a_plain_run_finds_too(self):
        """Both ask ``tools.find``, so the check cannot say "present" for a run that fails."""

        for name in tools.REQUIRED:
            a_program(self.own, name)
        with mock.patch.dict(os.environ, {"PATH": self.empty}), \
                mock.patch.object(tools, "own_folders", return_value=[self.own]):
            found = tools.inspect(tools.REQUIRED)
            self.assertTrue(all(tool.found for tool in found.values()))
            tools.require(*tools.REQUIRED)  # does not raise

    def test_the_download_uses_the_start_files_own_version_and_folder(self):
        asked = []

        def no_download(argv, **_options):
            asked.append(argv)
            return subprocess.CompletedProcess(argv, 0)

        with mock.patch.object(tools.subprocess, "run", no_download), \
                mock.patch.object(tools, "locate", return_value="there"):
            self.assertTrue(tools.fetch_blast())
        (argv,) = asked
        self.assertEqual(argv[0], sys.executable)
        self.assertEqual(os.path.realpath(argv[1]),
                         os.path.realpath(os.path.join(REPO, "packaging", "fetch_blast.py")))
        self.assertRegex(argv[argv.index("--version") + 1], r"^\d+\.\d+\.\d+$")
        self.assertEqual(os.path.realpath(argv[argv.index("--out") + 1]),
                         os.path.realpath(os.path.join(REPO, "blast")))

    def test_a_download_that_fails_is_not_taken_for_blast(self):
        failed = subprocess.CompletedProcess([], 1)
        with mock.patch.object(tools.subprocess, "run", return_value=failed), \
                mock.patch.object(tools, "locate", return_value=None):
            self.assertFalse(tools.fetch_blast())


#: Words that mean nothing to somebody who works at a bench.
PROGRAMMERS_WORDS = ("PATH", "external tool", "Traceback", "stderr", "exit status")


def every_kind_of_error():
    return [
        tools.MissingProgram("BLAST+ is not on this computer yet.", missing=("makeblastdb",)),
        tools.ToolError("blastn: cannot start"),
        tools.RunStopped("stopped by the user"),
        index.IndexBuildError("makeblastdb failed (exit 1) while indexing x"),
        build.BuildError("no record in x.gb"),
        genbank.GenBankError("line 4 is not GenBank"),
        hostfilter.HostDatabaseError("no index at host"),
        aligner.AlignerError("magicblast exited with status 2"),
        pdfreport.ReportError("x holds no finished run"),
        benchmark.BenchmarkError("blastn did not start"),
        FileNotFoundError("input file not found: plot7.fastq"),
        PermissionError(13, "Permission denied", "/root/x"),
        OSError(28, "No space left on device"),
        OSError(5, "Input/output error"),
        RuntimeError("blastn exited with status -11: no message"),
        ValueError("--min-reads must be a whole number"),
        KeyError("accession"),
        ZeroDivisionError("division by zero"),
    ]


class ErrorsInPlainWords(unittest.TestCase):
    def test_every_error_says_what_happened_and_one_thing_to_do(self):
        for error in every_kind_of_error():
            with self.subTest(error=type(error).__name__):
                printed = problems.lines(error)
                self.assertTrue(printed[0].startswith("Not done. "), printed)
                self.assertEqual(sum(line.startswith("What to do: ") for line in printed), 1)
                what, action, _detail = problems.explain(error)
                for word in PROGRAMMERS_WORDS:
                    self.assertNotIn(word, what + action, word)
                self.assertTrue(what.endswith("."), what)
                # Sentences and one command to copy: never a list to choose from.
                self.assertLessEqual(action.count("\n"), 1, action)

    def test_the_exact_message_is_kept_for_whoever_helps(self):
        printed = problems.lines(RuntimeError("blastn exited with status -11: no message"))
        self.assertEqual(printed[-1], "Detail: blastn exited with status -11: no message")

    def test_missing_blast_says_what_it_is_and_gives_the_one_command(self):
        error = tools.MissingProgram(tools.WHAT_BLAST_IS, missing=("makeblastdb",))
        printed = problems.lines(error)
        text = "\n".join(printed)
        self.assertIn("BLAST+ is not on this computer yet", " ".join(text.split()))
        self.assertIn("free search program from NCBI", " ".join(text.split()))
        commands = [line for line in printed if line.startswith("    ")]
        self.assertEqual(len(commands), 1)
        self.assertTrue(commands[0].endswith(" packaging/start.py --check"), commands)
        self.assertEqual(printed[-1], "Detail: looked for makeblastdb")

    def test_an_installed_package_is_sent_to_ncbi_and_the_check(self):
        with mock.patch.object(tools, "copy_root", return_value=None):
            action = tools.how_to_get_blast()
        self.assertIn(tools.BLAST_INSTALL_PAGE, action)
        self.assertIn("virusmapper doctor", action)
        self.assertNotIn("packaging", action)

    def test_a_fault_of_the_program_is_called_one(self):
        what, action, detail = problems.explain(KeyError("accession"))
        self.assertIn("not in what you did", what)
        self.assertIn("virusmapper bug", action)
        self.assertTrue(detail.startswith("KeyError: "))

    def test_requiring_a_missing_program_raises_the_kind_a_download_solves(self):
        with mock.patch.object(tools, "locate", return_value=None):
            with self.assertRaises(tools.MissingProgram) as raised:
                tools.require("blastn", "makeblastdb")
        self.assertEqual(raised.exception.missing, ("blastn", "makeblastdb"))
        for word in PROGRAMMERS_WORDS:
            self.assertNotIn(word, str(raised.exception))

    def test_the_command_line_prints_the_plain_form_and_fails(self):
        with mock.patch.dict(cli.HANDLERS, {"doctor": mock.Mock(side_effect=KeyError("x"))}):
            code, out, err = run_cli("doctor")
        self.assertEqual(code, 1)
        self.assertEqual(out, "")
        self.assertTrue(err.startswith("Not done. "), err)
        self.assertIn("\nWhat to do: ", err)
        self.assertNotIn("error:", err)
        self.assertNotIn(cli.RUN_DONE, err)


def at_a_terminal(answer):
    """Patches for a person at a terminal who types ``answer``."""

    stack = contextlib.ExitStack()
    stack.enter_context(mock.patch.object(cli, "_at_a_terminal", return_value=True))
    asked = stack.enter_context(mock.patch("builtins.input", return_value=answer))
    return stack, asked


class TheOfferToDownload(unittest.TestCase):
    def setUp(self):
        self.calls = []
        missing = tools.MissingProgram(tools.WHAT_BLAST_IS, missing=("makeblastdb",))

        def handler(_args):
            self.calls.append(1)
            if len(self.calls) == 1:
                raise missing
            return 0

        patcher = mock.patch.dict(cli.HANDLERS, {"doctor": handler})
        patcher.start()
        self.addCleanup(patcher.stop)

    def test_yes_downloads_and_starts_the_command_again_once(self):
        stack, asked = at_a_terminal("")
        with stack, mock.patch.object(tools, "fetch_blast", return_value=True) as fetch:
            code, _out, err = run_cli("doctor")
        self.assertEqual(code, 0)
        self.assertEqual(len(self.calls), 2)
        fetch.assert_called_once_with()
        asked.assert_called_once()
        self.assertIn("free search program from NCBI", " ".join(err.split()))
        self.assertNotIn("Not done.", err)

    def test_no_downloads_nothing_and_says_what_to_do(self):
        stack, _asked = at_a_terminal("n")
        with stack, mock.patch.object(tools, "fetch_blast") as fetch:
            code, _out, err = run_cli("doctor")
        self.assertEqual(code, 1)
        self.assertEqual(len(self.calls), 1)
        fetch.assert_not_called()
        self.assertIn("Not done. ", err)
        self.assertIn("packaging/start.py --check", err)

    def test_a_download_that_fails_ends_in_the_plain_message(self):
        stack, _asked = at_a_terminal("y")
        with stack, mock.patch.object(tools, "fetch_blast", return_value=False):
            code, _out, err = run_cli("doctor")
        self.assertEqual(code, 1)
        self.assertEqual(len(self.calls), 1)
        self.assertIn("Not done. ", err)

    def test_nobody_is_asked_when_no_person_is_there(self):
        with mock.patch("builtins.input") as asked, \
                mock.patch.object(tools, "fetch_blast") as fetch:
            code, _out, err = run_cli("doctor")
        self.assertEqual(code, 1)
        asked.assert_not_called()
        fetch.assert_not_called()
        self.assertIn("Not done. ", err)

    def test_an_installed_package_has_nothing_to_offer(self):
        stack, asked = at_a_terminal("y")
        with stack, mock.patch.object(tools, "copy_root", return_value=None), \
                mock.patch.object(tools, "fetch_blast") as fetch:
            code, _out, err = run_cli("doctor")
        self.assertEqual(code, 1)
        asked.assert_not_called()
        fetch.assert_not_called()
        self.assertIn(tools.BLAST_INSTALL_PAGE, err)


class TheCheckInPlainWords(unittest.TestCase):
    def doctor_without_blast(self):
        empty = tempfile.mkdtemp(prefix="vm-empty-")
        self.addCleanup(shutil.rmtree, empty, ignore_errors=True)
        with mock.patch.dict(os.environ, {"PATH": empty}), \
                mock.patch.object(tools, "own_folders", return_value=[]):
            return run_cli("doctor")

    def test_an_optional_program_that_is_absent_needs_nothing(self):
        _code, out, _err = self.doctor_without_blast()
        optional = [line for line in out.splitlines() if line.startswith("[none]")]
        self.assertTrue(optional)
        for line in optional:
            self.assertTrue(line.endswith("not installed. It is optional: nothing to do."), line)

    def test_without_blast_it_is_not_ready_and_says_the_one_thing_to_do(self):
        code, out, _err = self.doctor_without_blast()
        self.assertEqual(code, 1)
        self.assertIn("NOT READY", out)
        self.assertNotIn("Everything a run needs is present", out)
        self.assertIn("What to do: ", out)
        self.assertIn("packaging/start.py --check", out)
        for word in PROGRAMMERS_WORDS:
            self.assertNotIn(word, out, word)


if __name__ == "__main__":
    unittest.main()
