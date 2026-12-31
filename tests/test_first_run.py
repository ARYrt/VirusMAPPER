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

    def copy_of_the_demo(self, folder=None):
        """The bundled catalogue without its index, and one pair of reads, in the spaced folder."""

        folder = folder or self.spaced
        catalogue = os.path.join(folder, "testdata", "catalogue")
        os.makedirs(catalogue)
        for name in ("catalogue.json", "sequences.fasta"):
            shutil.copy(os.path.join(TESTDATA, "catalogue", name), catalogue)
        reads = os.path.join(folder, "testdata", "reads")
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


@unittest.skipUnless(HAS_BLAST, "BLAST+ is not installed")
class NoBlastButTheCopysOwn(Work):
    """The computer has no BLAST+ of its own. Only the copy's own folder holds one.

    This is a new computer after "Download it now? y". There the check found
    BLAST+ and the index was built, and then the search stopped with "blastn
    could not be run": the search named ``blastn`` by its bare name, and the
    computer looked only on its search path. Every test here runs with a
    search path that holds no BLAST+ at all, on every system.
    """

    def setUp(self):
        super().setUp()
        own = os.path.dirname(tools.find("blastn").path)
        nothing = os.path.join(self.work, "nothing-here")
        os.makedirs(nothing)
        kept = [nothing]
        if os.name == "nt":
            # Windows itself, for the libraries every program needs. No BLAST+ is there.
            kept.append(os.path.join(os.environ.get("SystemRoot", r"C:\Windows"), "System32"))
        for patch in (mock.patch.dict(os.environ, {"PATH": os.pathsep.join(kept)}),
                      mock.patch.object(tools, "own_folders", return_value=[own])):
            patch.start()
            self.addCleanup(patch.stop)
        for name in ("blastn", "makeblastdb"):
            self.assertIsNone(shutil.which(name), "this test needs a search path without BLAST+")
        self.copy = os.path.join(self.work, "copy")

    def test_the_bundled_sample_runs_from_the_first_line_to_done(self):
        catalogue, r1 = self.copy_of_the_demo(self.copy)
        code, out, err = run_cli("run", "--r1", r1, "--db", catalogue,
                                 "--out", os.path.join(self.copy, "my-first-run"))
        self.assertEqual(code, 0, err[-600:])
        self.assertNotIn("Not done.", err)
        self.assertNotIn("stopped", err)
        self.assertIn("Potato virus Y", out)
        self.assertIn(cli.RUN_DONE, out)

    def test_host_reads_are_removed_with_the_copys_own_blastn(self):
        catalogue, r1 = self.copy_of_the_demo(self.copy)
        host = os.path.join(self.copy, "host")
        os.makedirs(host)
        fasta = os.path.join(host, "host.fasta")
        with open(fasta, "w", encoding="ascii") as handle:
            handle.write(">HOST_1\n%s\n" % ("ACGTTGCA" * 200))
        done = tools.execute(["makeblastdb", "-in", fasta, "-dbtype", "nucl",
                              "-out", os.path.join(host, "host")])
        self.assertEqual(done.returncode, 0, done.stderr)
        code, out, err = run_cli("run", "--r1", r1, "--db", catalogue,
                                 "--host-db", os.path.join(host, "host"),
                                 "--out", os.path.join(self.copy, "out"))
        self.assertEqual(code, 0, err[-600:])
        self.assertIn("reads removed", err)
        self.assertIn("Potato virus Y", out)

    def test_the_check_and_the_run_find_the_same_programs(self):
        code, out, _err = run_cli("doctor")
        self.assertEqual(code, 0, out[-600:])
        self.assertIn("Everything a run needs is present.", out)
        # The check has just said yes. A plain command must not say no.
        done = tools.execute(["blastn", "-version"])
        self.assertEqual(done.returncode, 0, done.stderr)
        self.assertIn("blastn", done.stdout)

    def test_a_bare_name_is_started_by_the_path_that_was_found(self):
        with tools.WithoutSpaces(["blastn", "-version"]) as safe:
            self.assertTrue(os.path.isabs(safe.argv[0]), safe.argv[0])
            self.assertTrue(os.path.samefile(safe.argv[0], tools.find("blastn").path))
            # What is kept for the record is the command as it was written.
            self.assertEqual(safe.given[0], "blastn")

    def test_every_search_command_can_be_started_here(self):
        from virusmapper.core import blast

        commands = {
            "the search": blast.DiscontiguousMegablast("db").argv("q.fasta", "o.tsv"),
            "the host filter": hostfilter.argv("db", "q.fasta", "o.tsv"),
        }
        for what, argv in commands.items():
            with self.subTest(what):
                started = tools.with_its_path(argv)[0]
                self.assertTrue(os.path.isabs(started), "%s would start %r" % (what, started))
                self.assertTrue(os.path.isfile(started))

    def test_a_program_that_is_nowhere_keeps_its_name_for_the_plain_message(self):
        self.assertEqual(tools.with_its_path(["no-such-program", "-x"]), ["no-such-program", "-x"])


class ProgramsAreStartedInOnePlace(unittest.TestCase):
    """A new search step cannot start a program past the lookup."""

    #: Files that may start a process themselves, and why.
    MAY_START = {
        "virusmapper/core/tools.py": "the one place: it finds the program first",
        "virusmapper/core/benchmark.py": "asks the system what it is, and starts Python itself",
    }

    def test_only_the_listed_files_start_a_process(self):
        import ast

        starters = {"Popen", "run", "call", "check_call", "check_output", "getoutput",
                    "getstatusoutput", "system", "popen", "startfile", "spawnv", "spawnl",
                    "execv", "execl"}
        found = {}
        package = os.path.join(REPO, "virusmapper")
        for base, folders, names in os.walk(package):
            folders[:] = [name for name in folders if name not in ("gui", "__pycache__")]
            for name in names:
                if not name.endswith(".py"):
                    continue
                path = os.path.join(base, name)
                with open(path, encoding="utf-8") as handle:
                    tree = ast.parse(handle.read())
                for node in ast.walk(tree):
                    if (isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute)
                            and isinstance(node.func.value, ast.Name)
                            and node.func.value.id in ("subprocess", "os")
                            and node.func.attr in starters):
                        relative = os.path.relpath(path, REPO).replace(os.sep, "/")
                        found.setdefault(relative, []).append(node.lineno)
        self.assertEqual(sorted(found), sorted(self.MAY_START),
                         "a program is started outside tools.execute: %r" % found)


def started_as(argv0, executable="/usr/bin/python3", frozen=False):
    """Make the program believe it was started in the given way."""

    stack = contextlib.ExitStack()
    stack.enter_context(mock.patch.object(sys, "argv", [argv0, "run"]))
    stack.enter_context(mock.patch.object(sys, "executable", executable))
    if frozen:
        stack.enter_context(mock.patch.object(sys, "frozen", True, create=True))
    return stack


AS_A_COPY = os.path.join(REPO, "virusmapper", "__main__.py")


class CommandsAsTheyAreTypedHere(unittest.TestCase):
    """A message never tells somebody to run a command that does not exist where they are."""

    def test_a_copy_started_with_python_is_told_python_m(self):
        with started_as(AS_A_COPY):
            self.assertEqual(tools.own_command(), "python3 -m virusmapper")
            self.assertEqual(
                tools.as_typed_here("run `virusmapper doctor`. It tests BLAST+."),
                "run `python3 -m virusmapper doctor`. It tests BLAST+.")
            self.assertEqual(
                tools.as_typed_here('To add it, run: virusmapper db index "x"'),
                'To add it, run: python3 -m virusmapper db index "x"')

    def test_the_python_is_named_as_it_was_typed(self):
        with started_as(AS_A_COPY, executable=os.path.join("C:", "Python313", "python.exe")):
            self.assertEqual(tools.own_command(), "python -m virusmapper")

    def test_what_is_not_a_command_is_left_alone(self):
        with started_as(AS_A_COPY):
            for text in ("python3 -m virusmapper gui",
                         "the virusmapper package",
                         "virusmapper/core/tools.py",
                         "written by virusmapper",
                         "my-virusmapper run",
                         ""):
                self.assertEqual(tools.as_typed_here(text), text)

    def test_an_installed_command_keeps_its_name(self):
        with started_as(os.path.join(os.sep, "usr", "local", "bin", "virusmapper")):
            self.assertEqual(tools.own_command(), "virusmapper")
            self.assertEqual(tools.as_typed_here("run `virusmapper doctor`."),
                             "run `virusmapper doctor`.")

    def test_a_bundle_is_told_the_name_of_its_program(self):
        program = os.path.join(os.sep, "opt", "VirusMAPPER", "virusmapper")
        with started_as(program, executable=program, frozen=True), \
                mock.patch.object(shutil, "which", return_value=None):
            self.assertEqual(tools.own_command(), os.path.join(".", "virusmapper"))

    def test_an_error_names_the_command_that_works_in_a_copy(self):
        with started_as(AS_A_COPY):
            printed = problems.lines(RuntimeError("blastn could not be run: [WinError 2]"))
        text = "\n".join(printed)
        self.assertIn("What to do: run `python3 -m virusmapper doctor`.", text)
        self.assertNotIn("run `virusmapper doctor`", text)
        for line in printed[:2]:
            self.assertLessEqual(len(line), 79)

    def test_every_advice_of_the_plain_errors_is_rewritten(self):
        errors = [RuntimeError("blastn exited with status 3"), index.IndexBuildError("x"),
                  OSError(28, "No space left on device"), KeyError("unexpected")]
        with started_as(AS_A_COPY):
            for error in errors:
                with self.subTest(type(error).__name__):
                    text = "\n".join(problems.lines(error))
                    self.assertIn("python3 -m virusmapper ", text)
                    self.assertNotRegex(text, r"`virusmapper (doctor|db|storage|bug)")

    def test_a_note_under_a_step_is_rewritten_too(self):
        from virusmapper.core import console

        printed = io.StringIO()
        with started_as(AS_A_COPY):
            story = console.Story(steps=1, stream=printed)
            story.note('To add it, run: virusmapper db index "x"')
        self.assertIn("python3 -m virusmapper db index", printed.getvalue())


class TheQuestionComesBeforeTheRun(unittest.TestCase):
    """BLAST+ is missing: one question, one download, and the run says its name once."""

    def setUp(self):
        from virusmapper.core import console

        self.console = console
        self.ran = []
        self.required = []

    def a_run(self, fails_first=False):
        """A stand-in for a command: it prints its name and settings as every command does."""

        def handler(_args):
            self.ran.append(1)
            story = self.console.Story(steps=1, stream=sys.stderr)
            story.start([("reads", "x.fastq")], subtitle="Screening and triage.")
            if fails_first and len(self.ran) == 1:
                raise tools.MissingProgram(tools.WHAT_BLAST_IS, missing=("makeblastdb",))
            return 0

        return handler

    def blast_arrives_with_the_download(self):
        """BLAST+ is missing until ``fetch_blast`` has been called."""

        fetched = []

        def require(*names):
            self.required.append(names)
            if not fetched:
                raise tools.MissingProgram(tools.WHAT_BLAST_IS, missing=names)

        stack = contextlib.ExitStack()
        stack.enter_context(mock.patch.object(tools, "require", side_effect=require))
        fetch = stack.enter_context(mock.patch.object(
            tools, "fetch_blast", side_effect=lambda: fetched.append(1) or True))
        return stack, fetch

    def test_a_run_asks_before_its_first_line_and_says_its_name_once(self):
        terminal, asked = at_a_terminal("y")
        blast, fetch = self.blast_arrives_with_the_download()
        with terminal, blast, mock.patch.dict(cli.HANDLERS, {"run": self.a_run()}):
            code, _out, err = run_cli("run", "--r1", "x.fastq", "--db", "catalogue")
        self.assertEqual(code, 0, err)
        asked.assert_called_once()
        fetch.assert_called_once_with()
        self.assertEqual(len(self.ran), 1)
        self.assertEqual(err.count(self.console.title()), 1)
        self.assertLess(err.index("free search program"), err.index(self.console.title()))

    def test_a_no_ends_before_anything_is_started(self):
        terminal, _asked = at_a_terminal("n")
        blast, fetch = self.blast_arrives_with_the_download()
        with terminal, blast, mock.patch.dict(cli.HANDLERS, {"run": self.a_run()}):
            code, out, err = run_cli("run", "--r1", "x.fastq", "--db", "catalogue")
        self.assertEqual(code, 1)
        fetch.assert_not_called()
        self.assertEqual(self.ran, [])
        self.assertIn("Not done. ", err)
        self.assertNotIn(self.console.title(), err)
        self.assertEqual(out, "")

    def test_json_is_never_asked_and_prints_nothing_on_stdout(self):
        terminal, asked = at_a_terminal("y")
        blast, fetch = self.blast_arrives_with_the_download()
        with terminal, blast, mock.patch.dict(cli.HANDLERS, {"run": self.a_run()}):
            code, out, err = run_cli("run", "--r1", "x.fastq", "--db", "catalogue", "--json")
        self.assertEqual(code, 1)
        asked.assert_not_called()
        fetch.assert_not_called()
        self.assertEqual(out, "")
        self.assertIn("Not done. ", err)

    def test_a_broken_blast_ends_in_the_plain_form_and_not_in_a_traceback(self):
        broken = tools.ToolError("BLAST+ cannot be used as it is. blastn: a library is missing")
        with mock.patch.object(tools, "require", side_effect=broken), \
                mock.patch.dict(cli.HANDLERS, {"run": self.a_run()}):
            code, _out, err = run_cli("run", "--r1", "x.fastq", "--db", "catalogue")
        self.assertEqual(code, 1)
        self.assertEqual(self.ran, [])
        self.assertIn("Not done. ", err)
        self.assertIn("a library is missing", err)

    def test_a_command_that_is_started_again_says_its_name_once(self):
        terminal, _asked = at_a_terminal("y")
        with terminal, mock.patch.object(tools, "fetch_blast", return_value=True), \
                mock.patch.dict(cli.HANDLERS, {"doctor": self.a_run(fails_first=True)}):
            code, _out, err = run_cli("doctor")
        self.assertEqual(code, 0, err)
        self.assertEqual(len(self.ran), 2)
        self.assertEqual(err.count(self.console.title()), 1)
        self.assertEqual(err.count("x.fastq"), 1)
        # The next command in the same process says its name again.
        self.assertFalse(self.console.Story.said_before)

    def test_the_flag_is_put_back_when_the_second_start_fails(self):
        def handler(_args):
            self.ran.append(1)
            raise tools.MissingProgram(tools.WHAT_BLAST_IS, missing=("makeblastdb",))

        terminal, _asked = at_a_terminal("y")
        with terminal, mock.patch.object(tools, "fetch_blast", return_value=True), \
                mock.patch.dict(cli.HANDLERS, {"doctor": handler}):
            code, _out, err = run_cli("doctor")
        self.assertEqual(code, 1)
        self.assertEqual(len(self.ran), 2)
        self.assertIn("Not done. ", err)
        self.assertFalse(self.console.Story.said_before)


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
            # Only the program is given its full path, where the computer has one.
            self.assertEqual(safe.argv[1:], argv[1:])
            self.assertEqual(safe.given, argv)
            self.assertEqual(safe._links, [])

    def test_a_space_elsewhere_is_no_reason_to_change_anything(self):
        argv = ["blastn", "-db", "/data/sequences", "-query", "/my reads/q.fasta"]
        with tools.WithoutSpaces(argv) as safe:
            self.assertEqual(safe.argv[1:], argv[1:])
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
            answer = tools.fetch_blast()
        self.assertFalse(answer)
        # The script ends with a code that is not 0 only after it said why.
        self.assertTrue(answer.said)

    def test_a_download_that_ends_well_and_leaves_no_program_has_said_nothing(self):
        done = subprocess.CompletedProcess([], 0)
        with mock.patch.object(tools.subprocess, "run", return_value=done), \
                mock.patch.object(tools, "locate", return_value=None):
            answer = tools.fetch_blast()
        self.assertFalse(answer)
        self.assertFalse(answer.said)


def the_fetch_script():
    """Load ``packaging/fetch_blast.py`` as a module of its own."""

    spec = importlib.util.spec_from_file_location(
        "fetch_blast_for_tests", os.path.join(REPO, "packaging", "fetch_blast.py"))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class TheStartFileAddsNothingToAFailedDownload(unittest.TestCase):
    """A double click that cannot download BLAST+ shows one message: the script's own."""

    def setUp(self):
        spec = importlib.util.spec_from_file_location(
            "start_for_the_download", os.path.join(REPO, "packaging", "start.py"))
        self.start = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(self.start)
        patcher = mock.patch.dict(os.environ, {})
        patcher.start()
        self.addCleanup(patcher.stop)

    def started(self, code):
        """Start it where BLAST+ is missing and the download ends with ``code``."""

        out = io.StringIO()
        ended = subprocess.CompletedProcess([], code)
        with mock.patch.object(self.start, "have_blast", return_value=False), \
                mock.patch.object(self.start, "certificates"), \
                mock.patch.object(self.start.subprocess, "run", return_value=ended) as run, \
                contextlib.redirect_stdout(out):
            result = self.start.main(["--check"])
        return result, out.getvalue(), run

    def test_after_a_failure_that_was_said_it_says_nothing_more(self):
        result, printed, run = self.started(3)
        self.assertEqual(result, 1)
        run.assert_called_once()
        self.assertIn("fetch_blast.py", run.call_args[0][0][1])
        self.assertNotIn("Not done", printed)
        self.assertNotIn("internet", printed)
        self.assertNotIn("could not", printed)

    def test_a_download_that_ended_well_and_left_no_program_is_said_in_the_plain_form(self):
        result, printed, _run = self.started(0)
        self.assertEqual(result, 1)
        self.assertIn("\nNot done. BLAST+ was downloaded", printed)
        self.assertIn("\nWhat to do: start this again.", printed)


class Answer:
    """What a server sends: some blocks of bytes, and perhaps a break in the middle."""

    def __init__(self, blocks, breaks_after=None):
        """Keep the blocks, and after how many of them the connection breaks."""

        self.blocks = list(blocks)
        self.breaks_after = breaks_after
        self.given = 0

    def __enter__(self):
        """Be usable in a ``with`` statement, as a real answer is."""

        return self

    def __exit__(self, *_error):
        """Close nothing: there is nothing open."""

        return False

    def read(self, _size=-1):
        """Give the next block, an empty one at the end, or break off."""

        if self.breaks_after is not None and self.given == self.breaks_after:
            raise ConnectionResetError(10054, "connection reset by peer")
        self.given += 1
        return self.blocks[self.given - 1] if self.given <= len(self.blocks) else b""


class AFailedDownloadIsSaidInPlainWords(unittest.TestCase):
    """What a person sees when BLAST+ cannot be downloaded: no Python error, one thing to do.

    On 30 December 2026 a computer could not look up NCBI's address during the
    download. The person saw forty lines of Python, and then a message that
    sent them to the same download again.
    """

    def setUp(self):
        self.fetch = the_fetch_script()
        self.work = tempfile.mkdtemp(prefix="vm-fetch-plain-")
        self.addCleanup(shutil.rmtree, self.work, ignore_errors=True)
        self.waits = []
        self.asked = []

    def network(self, *answers):
        """Stand in for the network: each call gives the next answer, or raises it."""

        answers = list(answers)

        def opener(url, timeout=None):
            self.asked.append((url, timeout))
            answer = answers.pop(0) if len(answers) > 1 else answers[0]
            if isinstance(answer, BaseException):
                raise answer
            return answer

        real = self.fetch.download
        self.fetch.download = lambda url, destination: real(
            url, destination, opener=opener, wait=self.waits.append)

    def run_it(self):
        """Run the script's ``main`` for Windows and return its code and what it printed."""

        err = io.StringIO()
        with contextlib.redirect_stderr(err):
            code = self.fetch.main(["--version", "2.17.0", "--platform", "windows",
                                    "--out", os.path.join(self.work, "blast")])
        return code, err.getvalue()

    def assert_plain(self, printed):
        """Assert the plain form: no Python error, what happened, one thing to do."""

        for word in ("Traceback", 'File "', "urllib", "raise ", "socket.py"):
            self.assertNotIn(word, printed.split("Detail:")[0], printed)
        lines = printed.splitlines()
        self.assertEqual(sum(line.startswith("Not done. ") for line in lines), 1, printed)
        self.assertEqual(sum(line.startswith("What to do: ") for line in lines), 1, printed)
        self.assertEqual(sum(line.startswith("Detail: ") for line in lines), 1, printed)
        # The words for the person fit a narrow terminal. The detail is the exact
        # message, as long as it is.
        ours = [line for line in lines if "http" not in line and not line.startswith("Detail: ")]
        self.assertLessEqual(max(len(line) for line in ours), 80, printed)

    def test_a_name_that_cannot_be_looked_up_is_said_as_no_internet(self):
        import socket
        import urllib.error

        self.network(urllib.error.URLError(socket.gaierror(11001, "getaddrinfo failed")))
        code, printed = self.run_it()
        self.assertEqual(code, self.fetch.NOT_REACHED)
        self.assert_plain(printed)
        flat = " ".join(printed.split())
        self.assertIn("this computer could not find NCBI's download server "
                      "(ftp.ncbi.nlm.nih.gov)", flat)
        self.assertIn("It is probably not connected to the internet right now.", flat)
        self.assertIn("What to do: check that this computer is connected to the internet, "
                      "then try again.", flat)
        self.assertIn("    " + self.fetch.FOLDER, printed.splitlines())
        self.assertIn("getaddrinfo failed", printed.split("Detail:")[1])
        # A computer that never has internet is told the other way.
        self.assertIn("Copy the folder `blast` from a VirusMAPPER folder on another computer",
                      flat)
        # It does not send the person to the same download under another name.
        self.assertNotIn("start.py", printed)

    def test_it_tries_three_times_with_a_longer_wait_each_time(self):
        self.network(TimeoutError("timed out"))
        code, printed = self.run_it()
        self.assertEqual(code, self.fetch.NOT_REACHED)
        self.assertEqual(len(self.asked), 3)
        self.assertEqual(self.waits, [2, 4])
        self.assertEqual({timeout for _url, timeout in self.asked}, {self.fetch.TIMEOUT_S})
        self.assertIn("Trying again in 2 seconds (try 2 of 3).", printed)
        self.assertIn("Trying again in 4 seconds (try 3 of 3).", printed)
        self.assert_plain(printed)
        self.assertIn("did not answer, or the connection broke off", " ".join(printed.split()))

    def test_a_second_try_that_works_gives_the_whole_file_and_nothing_of_the_first(self):
        path = os.path.join(self.work, "file")
        answers = [Answer([b"half of the fi"], breaks_after=1), Answer([b"the ", b"whole file"])]
        got = self.fetch.download(
            "https://ftp.ncbi.nlm.nih.gov/x", path, wait=self.waits.append,
            opener=lambda url, timeout=None: answers.pop(0))
        self.assertEqual(got, path)
        with open(path, "rb") as handle:
            self.assertEqual(handle.read(), b"the whole file")
        self.assertEqual(self.waits, [2])

    def test_a_file_that_is_not_there_is_not_asked_for_three_times(self):
        import urllib.error

        self.network(urllib.error.HTTPError("https://x", 404, "Not Found", {}, None))
        code, printed = self.run_it()
        self.assertEqual(code, self.fetch.REFUSED)
        self.assertEqual(len(self.asked), 1)
        self.assertEqual(self.waits, [])
        self.assert_plain(printed)
        self.assertIn("answered with an error (404) and not with the file",
                      " ".join(printed.split()))
        self.assertIn("-m virusmapper bug", printed)

    def test_a_busy_server_is_asked_again(self):
        import urllib.error

        self.network(urllib.error.HTTPError("https://x", 503, "Busy", {}, None))
        code, printed = self.run_it()
        self.assertEqual(code, self.fetch.REFUSED)
        self.assertEqual(len(self.asked), 3)
        self.assertIn("NCBI's server is busy (503). Trying again in 2 seconds", printed)
        self.assert_plain(printed)

    def test_a_server_that_cannot_be_checked_is_not_called_no_internet(self):
        import ssl
        import urllib.error

        self.network(urllib.error.URLError(
            ssl.SSLCertVerificationError(1, "certificate verify failed")))
        code, printed = self.run_it()
        self.assertEqual(code, self.fetch.NOT_REACHED)
        self.assert_plain(printed)
        flat = " ".join(printed.split())
        self.assertIn("could not check that the server it reached is NCBI's", flat)
        self.assertIn("What to do: check that the date and the time of this computer are "
                      "right, then try again.", flat)

    def test_a_file_that_is_not_the_published_one_is_said(self):
        self.network(Answer([b"an archive that was cut sh"]),
                     Answer([b"0123456789abcdef0123456789abcdef  name\n"]))
        code, printed = self.run_it()
        self.assertEqual(code, self.fetch.NOT_AS_PUBLISHED)
        self.assert_plain(printed)
        self.assertIn("the file is not the one NCBI published", " ".join(printed.split()))
        self.assertIn("What to do: try again.", printed)

    def test_an_error_nobody_foresaw_is_still_no_python_error(self):
        self.network(ValueError("something new"))
        code, printed = self.run_it()
        self.assertEqual(code, self.fetch.UNEXPECTED)
        self.assert_plain(printed)
        self.assertIn("Detail: ValueError: something new", printed)

    def test_every_code_but_done_is_a_failure_that_was_said(self):
        codes = [self.fetch.UNEXPECTED, self.fetch.NOT_REACHED, self.fetch.REFUSED,
                 self.fetch.NOT_AS_PUBLISHED, self.fetch.NOT_USABLE, self.fetch.NOT_WRITTEN]
        self.assertEqual(self.fetch.DONE, 0)
        self.assertEqual(len(set(codes)), len(codes))
        self.assertNotIn(0, codes)
        # 2 is what Python's own option reader ends with: it is left to it.
        self.assertNotIn(2, codes)

    def test_started_as_a_person_starts_it_with_no_way_out_it_prints_no_python_error(self):
        # The real script in a real process, sent to a port of this computer
        # where nothing listens. It tries three times, so it takes six seconds.
        environment = dict(os.environ)
        for name in ("HTTPS_PROXY", "https_proxy", "ALL_PROXY", "all_proxy"):
            environment[name] = "http://127.0.0.1:9"
        for name in ("NO_PROXY", "no_proxy"):
            environment.pop(name, None)
        done = subprocess.run(
            [sys.executable, os.path.join(REPO, "packaging", "fetch_blast.py"),
             "--version", "2.17.0", "--platform", "windows",
             "--out", os.path.join(self.work, "blast")],
            capture_output=True, text=True, timeout=300, env=environment)
        self.assertEqual(done.returncode, self.fetch.NOT_REACHED, done.stderr[-600:])
        self.assert_plain(done.stderr)
        self.assertEqual(done.stdout, "")
        self.assertFalse(os.path.exists(os.path.join(self.work, "blast", "blastn.exe")))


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

    def test_a_download_that_said_why_it_failed_is_not_explained_a_second_time(self):
        # The script has printed its own "Not done." by then. A second one
        # would send the person back to the same download.
        stack, _asked = at_a_terminal("y")
        said = tools.Fetched(False, said=True)
        with stack, mock.patch.object(tools, "fetch_blast", return_value=said):
            code, _out, err = run_cli("doctor")
        self.assertEqual(code, 1)
        self.assertEqual(len(self.calls), 1)
        self.assertNotIn("Not done.", err)
        self.assertNotIn("packaging/start.py --check", err)

    def test_a_download_that_ended_well_and_left_nothing_is_still_explained(self):
        stack, _asked = at_a_terminal("y")
        with stack, mock.patch.object(tools, "fetch_blast",
                                      return_value=tools.Fetched(False, said=False)):
            code, _out, err = run_cli("doctor")
        self.assertEqual(code, 1)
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
