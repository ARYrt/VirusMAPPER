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
    """Real BLAST+ in a folder with a space, whichever version the computer has.

    BLAST+ 2.12 can be helped by starting it inside the folder; 2.16 and 2.17
    cannot, because ``makeblastdb`` opens the new index again by its full path.
    These tests are the ones that told the difference.
    """

    def setUp(self):
        super().setUp()
        if not a_second_name_exists(self.spaced):
            self.skipTest(NO_SECOND_NAME)

    def test_a_first_run_builds_the_index_and_searches(self):
        catalogue, r1 = self.copy_of_the_demo()
        code, out, err = run_cli("run", "--r1", r1, "--db", catalogue,
                                 "--out", os.path.join(self.spaced, "my results"))
        self.assertEqual(code, 0, err[-600:])
        self.assertIn("Potato virus Y", out)
        self.assertIn(cli.RUN_DONE, out)
        self.assertTrue(index.exists(os.path.join(catalogue, "sequences")))
        # The second name was for the time of the command only: no index file
        # and no result names it.
        for folder in (catalogue, os.path.join(self.spaced, "my results")):
            for base, _folders, names in os.walk(folder):
                for name in names:
                    with open(os.path.join(base, name), "rb") as handle:
                        self.assertNotIn(b"vm-name-", handle.read(), name)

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


def a_second_name_exists(folder):
    """Say whether this computer can name a folder with a space in a way without one."""

    try:
        with tools.WithoutSpaces(["blastn", "-db", os.path.join(folder, "x")]):
            return True
    except tools.NameWithSpace:
        return False


NO_SECOND_NAME = "this disk keeps no short names; the program says so in plain words"


def no_second_name():
    """Make the computer give no second name, as a Windows disk without short names does."""

    stack = contextlib.ExitStack()
    stack.enter_context(mock.patch.object(tools, "_short_name", side_effect=lambda path: path))
    stack.enter_context(mock.patch.object(tools.WithoutSpaces, "_link_to", return_value=None))
    return stack


class TheCommandIsMadeSafe(unittest.TestCase):
    """How a command is changed, without running BLAST+."""

    def setUp(self):
        self.work = os.path.realpath(tempfile.mkdtemp(prefix="vm-safe-"))
        self.addCleanup(shutil.rmtree, self.work, ignore_errors=True)
        self.spaced = os.path.join(self.work, "a b (2)")
        os.makedirs(os.path.join(self.spaced, "work"))
        self.kept = os.path.join(self.spaced, "sequences.fasta")
        with open(self.kept, "w", encoding="ascii") as handle:
            handle.write(">A\nACGT\n")
        self.stem = os.path.join(self.spaced, "sequences")

    def needs_a_second_name(self):
        if not a_second_name_exists(self.spaced):
            self.skipTest(NO_SECOND_NAME)

    @staticmethod
    def value(argv, option):
        return argv[argv.index(option) + 1]

    def assert_gone(self, links):
        for link, holder in links:
            self.assertFalse(os.path.lexists(link), link)
            self.assertFalse(os.path.exists(holder), holder)

    def assert_untouched(self):
        self.assertEqual(sorted(os.listdir(self.spaced)), ["sequences.fasta", "work"])
        with open(self.kept, encoding="ascii") as handle:
            self.assertEqual(handle.read(), ">A\nACGT\n")

    def test_a_command_without_a_space_is_not_touched(self):
        argv = ["blastn", "-db", "/data/catalogue/sequences", "-query", "q.fasta", "-out", "o.tsv"]
        with tools.WithoutSpaces(argv) as safe:
            self.assertEqual(safe.argv, argv)
            self.assertEqual(safe._links, [])

    def test_a_space_elsewhere_is_no_reason_to_change_anything(self):
        argv = ["blastn", "-db", "/data/sequences", "-query", "/my reads/q.fasta"]
        with tools.WithoutSpaces(argv) as safe:
            self.assertEqual(safe.argv, argv)
            self.assertEqual(safe._links, [])

    def test_a_search_is_given_another_name_of_the_same_folder(self):
        self.needs_a_second_name()
        given = ["/usr/bin/blastn", "-task", "dc-megablast", "-db", self.stem,
                 "-query", "q.fasta", "-out", os.path.join(self.spaced, "o u t.tsv"),
                 "-outfmt", "6 qseqid sseqid"]
        with tools.WithoutSpaces(given) as safe:
            database = self.value(safe.argv, "-db")
            self.assertNotRegex(database, r"\s")
            self.assertEqual(os.path.basename(database), "sequences")
            self.assertTrue(os.path.samefile(os.path.dirname(database), self.spaced))
            self.assertTrue(os.path.samefile(database + ".fasta", self.kept))
            # One file is one name, with or without a space: it stays as it was given.
            for option in ("-task", "-query", "-out", "-outfmt"):
                self.assertEqual(self.value(safe.argv, option), self.value(given, option))
            self.assertEqual(safe.given, given)

    def test_an_index_is_built_through_the_second_name(self):
        self.needs_a_second_name()
        given = ["makeblastdb.EXE", "-in", self.kept, "-dbtype", "nucl", "-out", self.stem,
                 "-mask_data", os.path.join(self.spaced, "work", "mask.asn")]
        with tools.WithoutSpaces(given) as safe:
            for option in ("-in", "-out", "-mask_data"):
                self.assertNotRegex(self.value(safe.argv, option), r"\s")
            self.assertEqual(os.path.dirname(self.value(safe.argv, "-in")),
                             os.path.dirname(self.value(safe.argv, "-out")))
            self.assertTrue(os.path.samefile(
                os.path.dirname(self.value(safe.argv, "-mask_data")),
                os.path.join(self.spaced, "work")))
            self.assertEqual(self.value(safe.argv, "-dbtype"), "nucl")

    def test_a_relative_name_inside_such_a_folder_is_made_safe_too(self):
        self.needs_a_second_name()
        before = os.getcwd()
        os.chdir(self.spaced)
        try:
            with tools.WithoutSpaces(
                    ["makeblastdb", "-in", "sequences.fasta", "-out", "sequences"]) as safe:
                for option in ("-in", "-out"):
                    value = self.value(safe.argv, option)
                    self.assertNotRegex(value, r"\s")
                    self.assertTrue(os.path.isabs(value))
        finally:
            os.chdir(before)

    def test_the_link_is_removed_and_the_folder_is_not_touched(self):
        self.needs_a_second_name()
        with tools.WithoutSpaces(["blastn", "-db", self.stem]) as safe:
            links = list(safe._links)
            database = self.value(safe.argv, "-db")
            self.assertTrue(os.path.exists(database + ".fasta"))
        self.assert_gone(links)
        if links:
            self.assertFalse(os.path.exists(database + ".fasta"))
        self.assert_untouched()

    def test_the_link_is_removed_when_the_command_falls_over(self):
        self.needs_a_second_name()
        links = []
        with self.assertRaises(RuntimeError):
            with tools.WithoutSpaces(["blastn", "-db", self.stem]) as safe:
                links.extend(safe._links)
                raise RuntimeError("the program fell over")
        self.assert_gone(links)
        self.assert_untouched()

    def test_what_the_program_printed_names_the_real_folder(self):
        self.needs_a_second_name()
        with tools.WithoutSpaces(["blastn", "-db", self.stem]) as safe:
            printed = "No alias or index file found for [%s]" % self.value(safe.argv, "-db")
            self.assertIn(self.stem, safe.said(printed))
            self.assertEqual(safe.said(""), "")

    def test_a_short_windows_name_is_used_and_no_link_is_made(self):
        short = os.path.join(self.work, "AB2~1")
        with mock.patch.object(tools, "_short_name", return_value=short):
            with tools.WithoutSpaces(["blastn", "-db", self.stem]) as safe:
                self.assertEqual(self.value(safe.argv, "-db"), os.path.join(short, "sequences"))
                self.assertEqual(safe._links, [])
                printed = "cannot open " + os.path.join(short, "sequences")
                self.assertIn(self.stem, safe.said(printed))

    def test_a_database_whose_own_name_has_a_space_is_kept_whole(self):
        self.needs_a_second_name()
        with tools.WithoutSpaces(
                ["blastdbcmd", "-db", os.path.join(self.spaced, "my host"), "-info"]) as safe:
            value = self.value(safe.argv, "-db")
            self.assertTrue(value.startswith('"') and value.endswith('"'), value)
            self.assertEqual(os.path.basename(value.strip('"')), "my host")
            self.assertNotRegex(os.path.dirname(value.strip('"')), r"\s")

    def test_a_file_to_index_whose_own_name_has_a_space_is_refused_in_plain_words(self):
        with self.assertRaises(tools.ToolError) as raised:
            with tools.WithoutSpaces(
                    ["makeblastdb", "-in", os.path.join(self.spaced, "my viruses.fasta"),
                     "-out", os.path.join(self.spaced, "my viruses")]):
                pass
        self.assertIn("Rename it without spaces", str(raised.exception))
        self.assertIn("my viruses", str(raised.exception))
        what, action, detail = problems.explain(raised.exception)
        self.assertIn("own name has a space", what)
        self.assertIn("rename", action)
        self.assertIn("my viruses.fasta", detail)

    def test_a_computer_that_gives_no_second_name_says_so_in_plain_words(self):
        with no_second_name():
            with self.assertRaises(tools.NameWithSpace) as raised:
                with tools.WithoutSpaces(["blastn", "-db", self.stem]):
                    pass
        what, action, detail = problems.explain(raised.exception)
        self.assertIn("a folder whose path has a space", what)
        self.assertIn("move the folder", action)
        self.assertIn("Nothing in the folder was changed", action)
        self.assertEqual(detail, self.spaced)
        printed = problems.lines(raised.exception)
        self.assertTrue(printed[0].startswith("Not done. "))
        self.assert_untouched()


@unittest.skipUnless(HAS_BLAST, "BLAST+ is not installed")
class NoSecondName(Work):
    """A disk that gives the folder no other name: plain words, and nothing changed."""

    def test_a_run_ends_in_plain_words_and_changes_nothing(self):
        catalogue, r1 = self.copy_of_the_demo()
        before = sorted(os.listdir(catalogue))
        with no_second_name():
            code, out, err = run_cli("run", "--r1", r1, "--db", catalogue,
                                     "--out", os.path.join(self.spaced, "out"))
        self.assertEqual(code, 1)
        self.assertIn("Not done. BLAST+ cannot work in a folder whose path has a space", err)
        self.assertIn("What to do: move the folder", err)
        self.assertNotIn("Done.", out)
        self.assertEqual(sorted(os.listdir(catalogue)), before)

    def test_the_check_says_it_too(self):
        with no_second_name(), mock.patch.object(tempfile, "tempdir", self.spaced):
            ok, detail = tools.self_test()
        self.assertFalse(ok)
        self.assertIn("a folder whose path has a space", detail)


@unittest.skipUnless(os.name == "nt", "short names are a Windows matter")
class ShortNamesOnWindows(Work):
    def test_the_short_name_is_the_same_folder_without_a_space(self):
        short = tools._short_name(self.spaced)
        if tools._has_space(short):
            self.skipTest(NO_SECOND_NAME)
        self.assertNotEqual(short, self.spaced)
        self.assertTrue(os.path.samefile(short, self.spaced))

    def test_a_folder_that_is_not_there_comes_back_as_it_was(self):
        missing = os.path.join(self.spaced, "not here")
        self.assertEqual(tools._short_name(missing), missing)

    def test_no_link_is_ever_made(self):
        try:
            with tools.WithoutSpaces(["blastn", "-db", os.path.join(self.spaced, "x")]) as safe:
                self.assertEqual(safe._links, [])
        except tools.NameWithSpace:
            self.skipTest(NO_SECOND_NAME)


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
