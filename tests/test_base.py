"""The base rules, held by what the program does and by how it is built.

Some rules of this project were held by a sentence in a document and by
nothing else. Each one here is held by a test that fails when the rule is
broken, whoever breaks it:

- A run uses no network. The engine imports no network module, needs no
  package from outside the standard library, and the bundled samples are run
  with every way to another computer refused.
- Nothing of a laboratory is in the repository: no reads, no results, no key
  and no password, and no file larger than the pictures of the window.
- One version number, and one version line.
- Every failure of every command is said in the plain form of
  ``core.problems``: what happened, and one thing to do.
- ``--json`` prints JSON and nothing else.
- Where BLAST+ is installed, the tests that need it cannot skip in silence.

What these tests cannot see:

- What a program that VirusMAPPER starts does by itself. The connections are
  refused inside Python only. For BLAST+ the tests read the command instead:
  which programs are started, that none is told to search at NCBI, and that
  the usage report of BLAST+ is turned off.
- A network call written without an import statement that names it. Loading a
  module by its name in a string, or starting a program, is a way out, so the
  files that may do that are listed one by one in ``WAYS_OUT``.
- ``virusmapper benchmark`` and ``virusmapper gui``. The first takes a minute
  and more, the second is a page served to this computer, with tests of its
  own in ``test_gui.py``.
- Whether a tracked sequence file is laboratory data. A test can hold names,
  kinds and sizes. What the bases are needs a person.
- A secret that looks like ordinary text. The search knows the usual forms.
"""

import argparse
import ast
import contextlib
import io
import json
import os
import re
import shutil
import socket
import subprocess
import sys
import tempfile
import unittest
import urllib.request
from unittest import mock

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)

from virusmapper import DISPLAY_NAME, __version__, cli  # noqa: E402
from virusmapper.core import bugreport, console, index, storage, tools  # noqa: E402

PACKAGE = os.path.join(REPO, "virusmapper")
TESTDATA = os.path.join(REPO, "testdata")
CATALOGUE = os.path.join(TESTDATA, "catalogue")
GENOMES = os.path.join(TESTDATA, "genomes", "viruses_of_resolution.fasta")
THESIS_DEMO = os.path.join(REPO, "tests", "thesis_demo")
SAMPLES = ("demo_positive", "demo_divergent", "demo_negative")

HAS_BLAST = tools.find("blastn").available and tools.find("makeblastdb").available

#: The programs of BLAST+ that VirusMAPPER knows, and the only ones it starts.
BLAST_PROGRAMS = frozenset(tools.REQUIRED + tools.OPTIONAL)

#: Real cases that break a base rule today, in files that this piece of work
#: did not change. A test that meets one of them passes while the case is
#: still broken and fails when it is mended, so that its line is taken out.
KNOWN_UNTIL_FIXED = {
    # virusmapper/gui/window.py, line 57, in open_window(): one line of its own
    # ("No window could be opened. Try `virusmapper gui --mode browser`.") and
    # the exit code 1. It is not the plain form: no "Not done.", no "What to do:".
    "gui --mode window, when no window can be opened":
        "virusmapper/gui/window.py:57",
}


def check(test, case, holds, message):
    """Assert a rule. For a case of KNOWN_UNTIL_FIXED, assert that it is still broken."""

    if case in KNOWN_UNTIL_FIXED:
        test.assertFalse(
            holds, "%r holds now: take its line out of KNOWN_UNTIL_FIXED." % case)
    else:
        test.assertTrue(holds, message)


def reads(sample, mate):
    """Return the path of one file of a bundled sample."""

    return os.path.join(TESTDATA, "reads", "%s_R%d.fastq.gz" % (sample, mate))


def run_cli(*arguments):
    """Run the command line in this process and return its code, stdout and stderr."""

    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        try:
            code = cli.main([str(argument) for argument in arguments])
        except SystemExit as left:
            # argparse leaves this way, for --version and for wrong arguments.
            code = left.code
    return code, out.getvalue(), err.getvalue()


def commands(parser=None, words=()):
    """Return every command of the parser, as its words and its own parser."""

    parser = parser or cli.build_parser()
    found = []
    for action in parser._actions:
        if isinstance(action, argparse._SubParsersAction):
            for name, child in action.choices.items():
                found.append((words + (name,), child))
                found.extend(commands(child, words + (name,)))
    return found


def own_folders(work):
    """Return a patch that keeps the program's own folders inside ``work``."""

    return mock.patch.dict(os.environ, {
        "VIRUSMAPPER_HOME": os.path.join(work, "home"),
        "VIRUSMAPPER_CACHE": os.path.join(work, "cache"),
    })


@contextlib.contextmanager
def a_person_types(text):
    """Stand in for a person at a terminal who types ``text``."""

    with mock.patch.object(cli, "_at_a_terminal", return_value=True), \
            mock.patch.object(sys, "stdin", io.StringIO(text)):
        yield


class Work(unittest.TestCase):
    """A test with a folder of its own, and the program's folders inside it."""

    def setUp(self):
        self.work = tempfile.mkdtemp(prefix="vm-base-")
        self.addCleanup(shutil.rmtree, self.work, ignore_errors=True)
        own = own_folders(self.work)
        own.start()
        self.addCleanup(own.stop)

    def path(self, *parts):
        """Return a path inside the folder of this test."""

        return os.path.join(self.work, *parts)

    def a_file(self, name, text):
        """Write a small text file in the folder of this test and return its path."""

        with open(self.path(name), "w", encoding="utf-8") as handle:
            handle.write(text)
        return self.path(name)


# ----------------------------------------------------------------------------
# 1. A run uses no network: structure
# ----------------------------------------------------------------------------

#: Modules that open a connection, or that exist to talk to another computer.
#: ``urllib`` alone is here too: after ``import urllib`` the name
#: ``urllib.request`` works as soon as any other module has loaded it.
NETWORK_MODULES = (
    "socket", "socketserver", "ssl", "http", "urllib", "urllib3", "requests", "httpx",
    "aiohttp", "asyncio", "ftplib", "smtplib", "smtpd", "poplib", "imaplib", "nntplib",
    "telnetlib", "xmlrpc", "webbrowser", "wsgiref", "websocket", "websockets", "pycurl",
    "paramiko", "boto3", "botocore",
)

#: The part of a network package that only takes an address apart as text.
NOT_NETWORK = ("urllib.parse",)

#: The Python files outside ``virusmapper/`` that are read too, so that the
#: list below names every file of the repository that may reach the network.
OUTSIDE_THE_PACKAGE = ("packaging", "scripts")

#: Every file that imports a network module, the module, and why it may.
#: The window in ``virusmapper/gui/`` is not read: it serves a page to this
#: computer, and ``test_gui.py`` holds that it listens on 127.0.0.1 only.
#: No file of the engine is here, and none may be added without a reason.
MAY_IMPORT_A_NETWORK_MODULE = {
    "packaging/fetch_blast.py": (
        "urllib.request",
        "downloads BLAST+ from NCBI. A start file, a workflow or a person starts it; "
        "the engine starts it in one place, after the person said yes"),
    "packaging/start.py": (
        "ssl",
        "asks Python where its certificates are, before that download. It opens nothing"),
    "scripts/make_pvy_pvx_demo.py": (
        "urllib.request",
        "a developer's script: it fetches two public RefSeq records from NCBI to write "
        "tests/thesis_demo again"),
}

#: Ways out of the program that are not an import of a network module: starting
#: another program, loading code by a name in a string, calling the system's
#: own libraries, and opening the window.
DOOR_MODULES = ("subprocess", "importlib", "runpy", "ctypes", "multiprocessing", "pty",
                "virusmapper.gui", "virusmapper.app")
DOOR_CALLS = ("__import__", "exec", "eval")
DOOR_CALLS_OF_OS = ("system", "popen", "startfile", "fork", "forkpty")
DOOR_CALLS_OF_OS_THAT_START_WITH = ("exec", "spawn", "posix_spawn")

#: Every way out that a file of the engine uses today, and why it may.
WAYS_OUT = {
    "virusmapper/core/tools.py": {
        "subprocess": "starts the BLAST+ programs. `fetch_blast` starts "
                      "packaging/fetch_blast.py, and only after the person said yes",
        "importlib": "`fetch_blast` reads the BLAST+ version to fetch from packaging/start.py",
        "ctypes": "asks Windows for the short name of a folder with a space in its path",
    },
    "virusmapper/core/benchmark.py": {
        "subprocess": "asks macOS for the processor and the memory, and starts "
                      "`virusmapper run` once for each pass of a measurement",
        "ctypes": "asks Windows how much memory the computer has",
    },
    "virusmapper/core/manifest.py": {
        "ctypes": "asks Windows for the peak memory of the run",
    },
    "virusmapper/app.py": {
        "virusmapper.gui": "the one way into the optional window",
    },
    "virusmapper/cli.py": {
        "virusmapper.app": "`virusmapper gui` opens the window when the person asks for it",
    },
}

#: The one function of the engine that may start the download of BLAST+. It
#: asks first, and ``test_first_run.py::TheOfferToDownload`` holds the answers.
STARTS_THE_DOWNLOAD = {("virusmapper/cli.py", "_offer_blast")}

#: The top-level modules of the standard library of Python 3.9, the oldest
#: Python this project runs on (``requires-python`` in ``pyproject.toml``).
#: Python 3.9 cannot list them itself: ``sys.stdlib_module_names`` came with
#: 3.10. So the list is written out, and on newer Pythons a test compares it
#: with what Python says. A module that is not here is either a package from
#: outside or too new for Python 3.9, and the engine may use neither.
STDLIB_OF_PYTHON_3_9 = frozenset("""
    __future__ abc aifc antigravity argparse array ast asynchat asyncio asyncore atexit
    audioop base64 bdb binascii binhex bisect builtins bz2 cProfile calendar cgi cgitb chunk
    cmath cmd code codecs codeop collections colorsys compileall concurrent configparser
    contextlib contextvars copy copyreg crypt csv ctypes curses dataclasses datetime dbm
    decimal difflib dis distutils doctest email encodings ensurepip enum errno faulthandler
    fcntl filecmp fileinput fnmatch formatter fractions ftplib functools gc genericpath
    getopt getpass gettext glob graphlib grp gzip hashlib heapq hmac html http idlelib
    imaplib imghdr imp importlib inspect io ipaddress itertools json keyword lib2to3
    linecache locale logging lzma mailbox mailcap marshal math mimetypes mmap modulefinder
    msilib msvcrt multiprocessing netrc nis nntplib nt ntpath nturl2path numbers opcode
    operator optparse os ossaudiodev parser pathlib pdb pickle pickletools pipes pkgutil
    platform plistlib poplib posix posixpath pprint profile pstats pty pwd py_compile pyclbr
    pydoc pydoc_data pyexpat queue quopri random re readline reprlib resource rlcompleter
    runpy sched secrets select selectors shelve shlex shutil signal site smtpd smtplib
    sndhdr socket socketserver spwd sqlite3 sre_compile sre_constants sre_parse ssl stat
    statistics string stringprep struct subprocess sunau symbol symtable sys sysconfig
    syslog tabnanny tarfile telnetlib tempfile termios textwrap this threading time timeit
    tkinter token tokenize trace traceback tracemalloc tty turtle turtledemo types typing
    unicodedata unittest urllib uu uuid venv warnings wave weakref webbrowser winreg
    winsound wsgiref xdrlib xml xmlrpc zipapp zipfile zipimport zlib zoneinfo
""".split())

#: Modules of Python 3.9 that a later Python took out of its standard library.
GONE_SINCE_PYTHON_3_9 = frozenset("""
    aifc asynchat asyncore audioop binhex cgi cgitb chunk crypt distutils formatter imghdr
    imp lib2to3 mailcap msilib nis nntplib ossaudiodev parser pipes smtpd sndhdr spwd sunau
    symbol telnetlib uu xdrlib
""".split())

#: What the window may import from outside the standard library: pywebview,
#: the optional extra ``gui`` of ``pyproject.toml``. Without it a browser is used.
THE_WINDOW_MAY_ALSO_IMPORT = {"webview"}


def python_files(folder, skip=()):
    """Return (name with / in it, path) for every Python file under a folder of the repository."""

    found = []
    for base, folders, names in os.walk(os.path.join(REPO, folder)):
        folders[:] = sorted(name for name in folders if name != "__pycache__")
        relative = os.path.relpath(base, REPO).replace(os.sep, "/")
        if relative.startswith(skip):
            folders[:] = []
            continue
        found.extend((relative + "/" + name, os.path.join(base, name))
                     for name in sorted(names) if name.endswith(".py"))
    return found


def engine_files():
    """Return every Python file of the package that is not the window."""

    return python_files("virusmapper", skip=("virusmapper/gui",))


def source_of(path):
    """Return the text of a Python file."""

    with open(path, "r", encoding="utf-8") as handle:
        return handle.read()


def imports_in(source, package=""):
    """Return (line, dotted name) for every import in a source text, wherever it is written.

    ``from a import b`` is given as ``a.b``, so that ``from urllib import
    request`` is seen for what it is. A relative import is given by its full
    name, worked out from ``package``, the package that the file is in.
    """

    found = []
    for node in ast.walk(ast.parse(source)):
        if isinstance(node, ast.Import):
            found.extend((node.lineno, alias.name) for alias in node.names)
        elif isinstance(node, ast.ImportFrom):
            parts = package.split(".") if package else []
            if node.level:
                parts = parts[:len(parts) - (node.level - 1)]
            else:
                parts = []
            if node.module:
                parts = parts + [node.module]
            base = ".".join(parts)
            for alias in node.names:
                name = base if alias.name == "*" else (base + "." + alias.name).strip(".")
                found.append((node.lineno, name))
    return found


def imports_of(name, path):
    """Return (line, dotted name) for every import of one file of the repository."""

    return imports_in(source_of(path), package=os.path.dirname(name).replace("/", "."))


def is_or_is_in(name, modules):
    """Tell whether a dotted name is one of the modules, or a part of one of them."""

    return any(name == module or name.startswith(module + ".") for module in modules)


def network_imports(pairs):
    """Return the (line, name) pairs that name a network module."""

    return [(line, name) for line, name in pairs
            if is_or_is_in(name, NETWORK_MODULES) and not is_or_is_in(name, NOT_NETWORK)]


def ways_out_in(source, package=""):
    """Return the ways out of the program that a source text uses, as a set of names."""

    found = set()
    for _line, name in imports_in(source, package):
        found.update(door for door in DOOR_MODULES if is_or_is_in(name, (door,)))
    for node in ast.walk(ast.parse(source)):
        if not isinstance(node, ast.Call):
            continue
        called = node.func
        if isinstance(called, ast.Name) and called.id in DOOR_CALLS:
            found.add(called.id)
        elif (isinstance(called, ast.Attribute) and isinstance(called.value, ast.Name)
              and called.value.id == "os"
              and (called.attr in DOOR_CALLS_OF_OS
                   or called.attr.startswith(DOOR_CALLS_OF_OS_THAT_START_WITH))):
            found.add("os." + called.attr)
    return found


def callers_of(source, wanted):
    """Return the names of the functions in a source text that call ``wanted``."""

    found = set()

    def visit(node, inside):
        """Walk the tree and remember the function that each call is written in."""

        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
            inside = node.name
        if isinstance(node, ast.Call):
            called = node.func
            name = called.attr if isinstance(called, ast.Attribute) else getattr(
                called, "id", None)
            if name == wanted:
                found.add(inside)
        for child in ast.iter_child_nodes(node):
            visit(child, inside)

    visit(ast.parse(source), "the top of the file")
    return found


def project_table():
    """Return the text of the ``[project]`` table of ``pyproject.toml``."""

    text = source_of(os.path.join(REPO, "pyproject.toml"))
    return re.search(r"(?ms)^\[project\]\n(.*?)(?=^\[)", text).group(1)


class TheEngineHasNoWayToTheNetwork(unittest.TestCase):
    """What the engine imports, and the ways out of it that are not an import."""

    def test_there_are_files_to_read(self):
        self.assertGreater(len(engine_files()), 30)
        self.assertFalse([name for name, _path in engine_files() if "/gui/" in name])

    def test_no_file_imports_a_network_module_unless_it_is_listed_with_a_reason(self):
        found = {}
        files = engine_files()
        for folder in OUTSIDE_THE_PACKAGE:
            files = files + python_files(folder)
        for name, path in files:
            modules = sorted({module for _line, module in network_imports(imports_of(name, path))})
            if modules:
                found[name] = modules
        allowed = {name: [module] for name, (module, _why) in MAY_IMPORT_A_NETWORK_MODULE.items()}
        self.assertEqual(
            found, allowed,
            "A file imports a network module and is not on the list, or is on the list and "
            "imports none. A run uses no network: take the import out, or, for a script "
            "that a person starts, add it to MAY_IMPORT_A_NETWORK_MODULE with its reason.")
        for name, (_module, why) in MAY_IMPORT_A_NETWORK_MODULE.items():
            self.assertFalse(name.startswith("virusmapper/"), name)
            self.assertGreater(len(why), 20, name)

    def test_the_ways_out_of_the_engine_are_the_listed_ones(self):
        found = {}
        for name, path in engine_files():
            doors = ways_out_in(source_of(path), os.path.dirname(name).replace("/", "."))
            if doors:
                found[name] = sorted(doors)
        self.assertEqual(
            found, {name: sorted(doors) for name, doors in WAYS_OUT.items()},
            "A file of the engine starts a program, loads code by name, calls a system "
            "library or opens the window, and WAYS_OUT does not say so (or says so of a "
            "file that no longer does). Each way out needs its line and its reason.")
        for name, doors in WAYS_OUT.items():
            for door, why in doors.items():
                self.assertGreater(len(why), 20, "%s: %s" % (name, door))

    def test_the_download_of_blast_is_started_from_the_one_place_that_asks_first(self):
        found = set()
        for name, path in engine_files():
            found.update((name, function)
                         for function in callers_of(source_of(path), "fetch_blast"))
        self.assertEqual(found, STARTS_THE_DOWNLOAD)

    def test_the_search_sees_every_way_of_writing_an_import(self):
        source = (
            "import os, socket\n"
            "import urllib.request as web\n"
            "import urllib\n"
            "from urllib import request\n"
            "from urllib import parse\n"
            "from urllib.parse import quote\n"
            "from http import client\n"
            "def late():\n"
            "    import ftplib\n"
            "    from . import gui\n"
            "    from ..simulate import stress\n"
            "    import subprocess\n"
            "    os.system('x')\n"
            "    os.execv('x', [])\n"
            "    return __import__('requests')\n"
        )
        pairs = imports_in(source, package="virusmapper.core")
        self.assertEqual(
            sorted({name for _line, name in network_imports(pairs)}),
            ["ftplib", "http.client", "socket", "urllib", "urllib.request"])
        self.assertIn((10, "virusmapper.core.gui"), pairs)
        self.assertIn((11, "virusmapper.simulate.stress"), pairs)
        self.assertEqual(
            ways_out_in(source, package="virusmapper"),
            {"subprocess", "os.system", "os.execv", "__import__", "virusmapper.gui"})
        self.assertEqual(callers_of("def a():\n    tools.fetch_blast()\nfetch_blast()\n",
                                    "fetch_blast"), {"a", "the top of the file"})


class TheEngineNeedsTheStandardLibraryOnly(unittest.TestCase):
    """``dependencies = []`` stays true, and so does what it stands for."""

    def test_the_project_declares_no_dependency(self):
        table = project_table()
        declared = re.search(r"(?ms)^dependencies\s*=\s*\[(.*?)\]", table)
        self.assertIsNotNone(declared, "pyproject.toml has no `dependencies` in [project]")
        listed = [line.strip() for line in declared.group(1).splitlines()
                  if line.strip() and not line.strip().startswith("#")]
        self.assertEqual(
            listed, [],
            "The engine and the command line need the standard library only. A package "
            "that everybody must install is a decision for the owner, not a line to add.")
        try:
            import tomllib
        except ImportError:
            # Python 3.9 and 3.10 cannot read TOML. The pattern above did.
            return
        with open(os.path.join(REPO, "pyproject.toml"), "rb") as handle:
            self.assertEqual(tomllib.load(handle)["project"]["dependencies"], [])

    def test_the_oldest_python_is_the_one_whose_modules_are_listed(self):
        self.assertIn('requires-python = ">=3.9"', project_table(),
                      "The oldest Python changed: write STDLIB_OF_PYTHON_3_9 again for it.")

    def test_the_engine_imports_nothing_from_outside_python_3_9(self):
        found = []
        for name, path in engine_files():
            for line, module in imports_of(name, path):
                top = module.split(".")[0]
                if top != "virusmapper" and top not in STDLIB_OF_PYTHON_3_9:
                    found.append("%s:%d imports %s" % (name, line, module))
        self.assertEqual(
            found, [],
            "The engine imports a module that the standard library of Python 3.9 does "
            "not have: a package from outside, or a module of a newer Python.")

    def test_the_window_imports_nothing_from_outside_but_its_optional_window_package(self):
        found = set()
        for name, path in python_files("virusmapper/gui"):
            for _line, module in imports_of(name, path):
                top = module.split(".")[0]
                if top != "virusmapper" and top not in STDLIB_OF_PYTHON_3_9:
                    found.add(top)
        self.assertLessEqual(found, THE_WINDOW_MAY_ALSO_IMPORT)

    def test_the_list_for_python_3_9_holds_the_standard_library_and_nothing_else(self):
        known = getattr(sys, "stdlib_module_names", None)
        if known is None:
            self.skipTest("Python 3.9 cannot list its standard library. The jobs on a newer "
                          "Python compare the list; this one holds the rule with it.")
        self.assertLessEqual(GONE_SINCE_PYTHON_3_9, STDLIB_OF_PYTHON_3_9)
        # Whatever this Python no longer has must be a module that is known to
        # have been taken out. Anything else in the list is not standard library.
        self.assertEqual(sorted(STDLIB_OF_PYTHON_3_9 - GONE_SINCE_PYTHON_3_9 - known), [],
                         "the list names a module that is not standard library")


# ----------------------------------------------------------------------------
# 1. A run uses no network: behaviour
# ----------------------------------------------------------------------------

#: The calls of ``socket`` that reach another computer or look one up.
SOCKET_CALLS = (
    (socket.socket, "connect"), (socket.socket, "connect_ex"), (socket.socket, "sendto"),
    (socket, "create_connection"), (socket, "getaddrinfo"), (socket, "gethostbyname"),
    (socket, "gethostbyname_ex"), (socket, "gethostbyaddr"),
)


@contextlib.contextmanager
def no_network():
    """Refuse every connection while the block runs, and yield the list of what was tried.

    The list is what a test reads. The error alone is not enough: a program
    that catches every error would hide it and go on.
    """

    tried = []

    def refuse(name):
        """Return a stand-in for one call that notes the address and raises."""

        def refused(*arguments, **_options):
            """Note what was asked for, and refuse it."""

            address = [argument for argument in arguments
                       if not isinstance(argument, socket.socket)]
            tried.append("%s%r" % (name, tuple(address)))
            raise AssertionError("the network was asked for: socket.%s%r" % (name, tuple(address)))

        return refused

    with contextlib.ExitStack() as stack:
        for owner, name in SOCKET_CALLS:
            stack.enter_context(mock.patch.object(owner, name, refuse(name)))
        yield tried


def started_by_python_itself():
    """Tell whether a program is being started by Python's own ``platform`` module.

    ``platform`` runs ``uname -p`` on Linux and macOS, and ``ver`` on Windows,
    to learn the name of the processor or of the system. It is Python's, it
    stays on the computer, and it is left out of what the engine started.
    """

    frame = sys._getframe(1)
    while frame is not None:
        if frame.f_globals.get("__name__") == "platform":
            return True
        frame = frame.f_back
    return False


@contextlib.contextmanager
def programs_started():
    """Note every program that is started while the block runs, as a list of its words."""

    started = []

    class Noting(subprocess.Popen):
        """A ``Popen`` that writes down what it is asked to start."""

        def __init__(self, args, *rest, **options):
            """Note the words of the command, then start it as usual."""

            if not started_by_python_itself():
                started.append([args] if isinstance(args, str) else [str(word) for word in args])
            super().__init__(args, *rest, **options)

    with mock.patch.object(subprocess, "Popen", Noting):
        yield started


def program_name(path):
    """Return the plain name of a program: no folder, no ``.exe``, in lower case."""

    # Windows may give a short name such as MAKEBL~1.EXE for a path with a space.
    name = os.path.basename(os.path.realpath(path) if os.path.exists(path) else path).lower()
    return name[:-4] if name.endswith(".exe") else name


class Guarded(object):
    """Runs the commands of a test class once, with every connection refused."""

    @classmethod
    def setUpClass(cls):
        cls.work = tempfile.mkdtemp(prefix="vm-base-guarded-")
        cls.addClassCleanup(shutil.rmtree, cls.work, ignore_errors=True)
        own = own_folders(cls.work)
        own.start()
        cls.addClassCleanup(own.stop)
        cls.done = {}
        with no_network() as cls.tried, programs_started() as cls.started:
            cls.commands()

    @classmethod
    def do(cls, name, *arguments):
        """Run one command and keep its code, its output and what it tried to reach."""

        before = len(cls.tried)
        code, out, err = run_cli(*arguments)
        cls.done[name] = (code, out, err, list(cls.tried[before:]))
        return out

    def assert_it_stayed_here(self, *names):
        """Assert that each command reached its end and asked for no other computer."""

        for name in names:
            with self.subTest(command=name):
                code, _out, err, tried = self.done[name]
                self.assertEqual(tried, [], "`virusmapper %s` asked for the network" % name)
                self.assertEqual(code, 0, err[-800:])


class TheGuardItself(unittest.TestCase):
    """The guard is tried on a real attempt, so that it cannot go blind unnoticed."""

    def test_it_refuses_a_connection_and_names_the_address(self):
        # 192.0.2.1 is an address set aside for examples. Nothing is sent to it.
        with no_network() as tried:
            with self.assertRaises(AssertionError) as refused:
                socket.create_connection(("192.0.2.1", 9), timeout=1)
            self.assertIn("192.0.2.1", str(refused.exception))
            plain = socket.socket()
            self.addCleanup(plain.close)
            with self.assertRaises(AssertionError):
                plain.connect(("192.0.2.1", 9))
            with self.assertRaises(AssertionError):
                socket.getaddrinfo("virusmapper.invalid", 443)
        self.assertEqual(len(tried), 3, tried)

    def test_an_attempt_that_the_program_hides_is_still_noted(self):
        with no_network() as tried:
            try:
                urllib.request.urlopen("http://192.0.2.1/usage", timeout=1)
            except Exception:  # noqa: S110, the way a quiet "usage ping" would be written
                pass
        self.assertTrue(tried)

    def test_it_puts_everything_back(self):
        before = [getattr(owner, name) for owner, name in SOCKET_CALLS]
        with no_network():
            pass
        self.assertEqual([getattr(owner, name) for owner, name in SOCKET_CALLS], before)
        self.assertNotIn("connect", vars(socket.socket))

    def test_it_notes_a_program_and_leaves_pythons_own_question_out(self):
        import platform

        with programs_started() as started:
            subprocess.run([sys.executable, "-c", "pass"], check=True)
            platform.uname().processor  # noqa: B018, the attribute is worked out when read
        self.assertEqual([program_name(words[0]) for words in started],
                         [program_name(sys.executable)])


@unittest.skipUnless(HAS_BLAST, "BLAST+ is not installed")
class ARunOpensNoConnection(Guarded, unittest.TestCase):
    """The bundled samples and what follows a run, with every connection refused."""

    @classmethod
    def commands(cls):
        """Run the samples, then the commands that read a finished run or check BLAST+."""

        cls.do("db index", "db", "index", CATALOGUE)
        for sample in SAMPLES:
            cls.do("run " + sample, "run", "--r1", reads(sample, 1), "--r2", reads(sample, 2),
                   "--db", CATALOGUE, "--out", cls.work)
        cls.do("run --json", "run", "--r1", reads("demo_negative", 1), "--db", CATALOGUE,
               "--out", os.path.join(cls.work, "json"), "--json")
        cls.folders = sorted(os.path.join(cls.work, name) for name in os.listdir(cls.work)
                             if name.startswith("results-"))
        cls.do("report", "report", cls.folders[0])
        cls.do("report --json", "report", cls.folders[0], "--json")
        cls.do("report --pdf", "report", cls.folders[0], "--pdf")
        cls.do("consolidate", "consolidate", *cls.folders)
        cls.do("doctor", "doctor")
        cls.do("doctor --db", "doctor", "--db", CATALOGUE, "--json")
        cls.do("db build", "db", "build", GENOMES, "--out", os.path.join(cls.work, "built"))
        cls.do("db import", "db", "import",
               os.path.join(THESIS_DEMO, "Databases", "database_viral.tsv"),
               "--out", os.path.join(cls.work, "imported"))

    def test_the_index_of_the_demo_catalogue_is_built_without_the_network(self):
        self.assert_it_stayed_here("db index")

    def test_a_run_of_each_bundled_sample_opens_no_connection(self):
        self.assertEqual(len(self.folders), len(SAMPLES))
        self.assert_it_stayed_here("run --json", *("run " + sample for sample in SAMPLES))

    def test_printing_a_run_again_opens_no_connection(self):
        self.assert_it_stayed_here("report", "report --json", "report --pdf")

    def test_one_report_over_several_runs_opens_no_connection(self):
        self.assert_it_stayed_here("consolidate")

    def test_the_check_of_the_installation_opens_no_connection(self):
        self.assert_it_stayed_here("doctor", "doctor --db")

    def test_building_a_catalogue_opens_no_connection(self):
        self.assert_it_stayed_here("db build", "db import")

    def test_only_blast_is_started_and_never_to_search_at_ncbi(self):
        self.assertGreater(len(self.started), 10)
        for words in self.started:
            self.assertIn(program_name(words[0]), BLAST_PROGRAMS,
                          "a run started a program that is not BLAST+: %s" % " ".join(words))
            # -remote sends the reads to NCBI and searches there.
            self.assertNotIn("-remote", words, " ".join(words))


class TheSmallCommandsOpenNoConnection(Guarded, unittest.TestCase):
    """The commands that need no BLAST+, with every connection refused."""

    @classmethod
    def commands(cls):
        """Run every quick command that does not search."""

        cls.do("storage", "storage")
        cls.do("storage --json", "storage", "--json")
        cls.do("bug", "bug")
        cls.do("db links", "db", "links")
        cls.do("db links potato", "db", "links", "potato")
        cls.do("db info", "db", "info", CATALOGUE)
        cls.do("db verify", "db", "verify", CATALOGUE)
        cls.do("db template", "db", "template", GENOMES,
               "--out", os.path.join(cls.work, "table.csv"))
        cls.do("db build --no-index", "db", "build", GENOMES, "--no-index",
               "--out", os.path.join(cls.work, "built"))
        cls.do("simulate", "simulate", "--fasta", GENOMES, "--reads", "20", "--seed", "1",
               "--out-dir", os.path.join(cls.work, "simulated"))
        cls.do("stress", "stress", "--out", os.path.join(cls.work, "stress"),
               "--size-gb", "0.002", "--virus-only-gb", "0", "--background-mb", "0.2")

    def test_none_of_them_opens_a_connection(self):
        self.assertEqual(len(self.done), 11)
        self.assert_it_stayed_here(*sorted(self.done))

    def test_the_links_to_ncbi_are_printed_and_not_opened(self):
        _code, out, _err, tried = self.done["db links potato"]
        self.assertIn("https://www.ncbi.nlm.nih.gov/", out)
        self.assertEqual(tried, [])

    def test_nothing_but_blast_is_started(self):
        for words in self.started:
            self.assertIn(program_name(words[0]), BLAST_PROGRAMS, " ".join(words))


#: Run in a Python of its own, so that what the engine sets for BLAST+ is seen
#: and what a developer's own shell sets is not. It prints, for every program
#: that the engine starts, its name and the BLAST_USAGE_REPORT it was given.
USAGE_REPORT_PROBE = """
import json, os, subprocess, sys
sys.path.insert(0, sys.argv[1])
noted = []

class Noting(subprocess.Popen):
    def __init__(self, args, *rest, **options):
        given = options.get("env")
        given = os.environ if given is None else given
        noted.append([str(args if isinstance(args, str) else args[0]),
                      given.get("BLAST_USAGE_REPORT")])
        super().__init__(args, *rest, **options)

subprocess.Popen = Noting
from virusmapper.core import tools
tools.self_test()
tools.execute([tools.find("blastn").path, "-version"])
print(json.dumps(noted))
"""


@unittest.skipUnless(HAS_BLAST, "BLAST+ is not installed")
class BlastSendsNoUsageReport(Work):
    """BLAST+ reports each search to NCBI unless it is told not to."""

    def test_every_blast_program_is_started_with_the_usage_report_turned_off(self):
        environment = {name: value for name, value in os.environ.items()
                       if name != "BLAST_USAGE_REPORT"}
        done = subprocess.run([sys.executable, "-c", USAGE_REPORT_PROBE, REPO],
                              env=environment, capture_output=True, text=True, timeout=300)
        self.assertEqual(done.returncode, 0, done.stderr[-800:])
        given = [value for program, value in json.loads(done.stdout.splitlines()[-1])
                 if program_name(program) in BLAST_PROGRAMS]
        self.assertGreater(len(given), 3)
        check(self, "BLAST+ is started with its usage report left on",
              all(str(value).lower() == "false" for value in given),
              "BLAST+ was started without BLAST_USAGE_REPORT=false, so NCBI's own build "
              "of it tells NCBI about the search.")

    def test_blast_itself_says_that_its_usage_report_is_off(self):
        # Asked to say more, BLAST+ writes "Phone home enabled" or "Phone home
        # disabled" when it starts. A build that has no usage report writes
        # neither line, and a build that keeps it off by itself (the one of
        # Debian and Ubuntu) writes the second line whatever it is told.
        environment = {name: value for name, value in os.environ.items()
                       if name != "BLAST_USAGE_REPORT"}
        environment["DIAG_POST_LEVEL"] = "Info"
        with mock.patch.dict(os.environ, environment, clear=True):
            for name in ("blastn", "makeblastdb"):
                with self.subTest(program=name):
                    done = tools.execute([name, "-version"])
                    said = done.stdout + done.stderr
                    self.assertEqual(done.returncode, 0, said[-400:])
                    self.assertNotIn("Phone home enabled", said)
                    left_alone = subprocess.run(
                        [tools.find(name).path, "-version"], capture_output=True,
                        text=True, timeout=120, **tools.HIDE_CONSOLE)
                    if "Phone home enabled" in left_alone.stdout + left_alone.stderr:
                        # This build reports by itself, so the switch did the work.
                        self.assertIn("Phone home disabled", said)


# ----------------------------------------------------------------------------
# 2. Hygiene: what is tracked
# ----------------------------------------------------------------------------

#: Endings of sequencing data, of results, of office files and of archives.
#: A file with one of them is tracked only if it is listed in TRACKED_DATA.
DATA_ENDINGS = (
    # reads and alignments
    ".fastq", ".fq", ".fastq.gz", ".fq.gz", ".bam", ".sam", ".cram", ".bai", ".crai", ".sra",
    ".ab1", ".abi", ".scf", ".sff", ".fast5", ".pod5", ".bcl", ".vcf", ".bcf",
    # sequences and catalogues
    ".fasta", ".fa", ".fna", ".fas", ".gb", ".gbk", ".gbff", ".genbank", ".embl",
    ".nhr", ".nin", ".nsq", ".ndb", ".not", ".ntf", ".nto", ".nog", ".nos", ".nal", ".njs",
    # tables and office files
    ".tsv", ".csv", ".xlsx", ".xls", ".xlsm", ".ods", ".docx", ".doc", ".odt", ".rtf",
    ".pptx", ".ppt", ".odp", ".pdf", ".sqlite", ".db", ".mdb", ".accdb",
    # archives, which can hold any of the above
    ".zip", ".7z", ".rar", ".tar", ".tgz", ".gz", ".bz2", ".xz", ".zst",
)

#: Every data file that is tracked, by folder, and why it may be there.
#: All of it is public or written by a program. None of it is a laboratory's.
TRACKED_DATA = {
    "testdata/reads": (
        "reads that scripts/make_testdata.py simulates with a fixed seed; on Linux, CI "
        "writes them again and compares",
        {"demo_positive_R1.fastq.gz", "demo_positive_R2.fastq.gz",
         "demo_divergent_R1.fastq.gz", "demo_divergent_R2.fastq.gz",
         "demo_negative_R1.fastq.gz", "demo_negative_R2.fastq.gz"}),
    "testdata/genomes": (
        "the five public RefSeq genomes that the reads are cut from, and a decoy of "
        "random bases that the same script writes",
        {"viruses_of_resolution.fasta", "decoy_nonviral.fasta"}),
    "testdata/catalogue": (
        "the sequences of the demo catalogue: the same five public genomes",
        {"sequences.fasta"}),
    "tests/thesis_demo": (
        "the two small read files of the thesis version's demonstration, cut from "
        "public RefSeq records",
        {"testfile_1.fastq", "testfile_2.fastq"}),
    "tests/thesis_demo/Databases": (
        "the two-record catalogue of that demonstration, from public RefSeq records",
        {"viral_refseqs.fasta", "database_viral.tsv"}),
}

#: The kinds of file that are not text and may be tracked, and what they are.
NOT_TEXT = {
    ".png": "pictures of the window, for the README",
    ".gif": "moving pictures of the window, for the README",
    ".ico": "the icon of the bundle for Windows",
    ".woff2": "the font of the window",
    ".fastq.gz": "the simulated reads, listed one by one in TRACKED_DATA",
}

#: What a run and a consolidated report write. Results stay with the laboratory.
RUN_OUTPUT = re.compile(
    r"(?:^|/)(?:[Rr]esults|results-[^/]*|consolidated-[^/]*)/"
    r"|_(?:results\.json|hits\.jsonl|hits\.tsv|summary\.tsv|consensus\.fasta|nr\.fasta"
    r"|report\.pdf)$"
    r"|(?:^|/)(?:run_manifest\.json|consolidated\.json|consolidated_report\.pdf"
    r"|consolidated_table\.tsv)$")

#: Names of files that hold keys or passwords, as ``.gitignore`` names them.
SECRET_FILE = re.compile(
    r"(?:^|/)(?:\.env(?:\.(?!example$)[^/]*)?|[^/]*\.env|[^/]*\.(?:pem|key|p12|pfx)"
    r"|id_rsa[^/]*|id_ed25519[^/]*)$")

#: A value that stands for "put yours here", or that is worked out when the
#: program runs. It is not a secret.
NOT_A_REAL_VALUE = re.compile(
    r"(?i)^(?:x+|\*+|\.+|none|null|true|false|changeme|example.*|your[-_ ]?.*)$|[<>{}$%]")

#: A secret written as the value of a name: ``api_key = "..."``, ``password: '...'``.
ASSIGNED = re.compile(
    r"(?i)\b(?:api[_-]?key|secret|token|passw(?:or)?d|pwd)\b[\"']?\s*[:=]\s*"
    r"[\"']([^\"'\s]{8,})[\"']")

#: A password inside an address: ``https://name:<password>@host``.
IN_AN_ADDRESS = re.compile(r"\b[a-z][a-z0-9+.\-]*://[^/\s:@\"']+:([^/\s:@\"']+)@")

#: The forms of a secret that the search knows. Each is one kind and one pattern.
SECRETS = (
    ("a private key", re.compile(r"-----BEGIN [A-Z0-9 ]*PRIVATE KEY")),
    ("an AWS key id", re.compile(r"\b(?:AKIA|ASIA)[0-9A-Z]{16}\b")),
    ("a GitHub token",
     re.compile(r"\bgh[pousr]_[A-Za-z0-9]{30,}|\bgithub_pat_[A-Za-z0-9_]{20,}")),
    ("a Slack token", re.compile(r"\bxox[abprs]-[A-Za-z0-9-]{10,}")),
    ("a Google API key", re.compile(r"\bAIza[0-9A-Za-z_\-]{35}\b")),
    ("an API key that starts with sk-", re.compile(r"\bsk-[A-Za-z0-9_\-]{24,}")),
    ("an NCBI API key", re.compile(r"(?i)\bapi_key=[0-9a-f]{36}\b")),
    ("a password inside an address", IN_AN_ADDRESS),
    ("a key or a password written as a value", ASSIGNED),
)

#: The lines of ``.gitignore`` that keep laboratory data and secrets out, by
#: what they keep out. `git add` leaves a file alone when one of them fits.
KEPT_OUT_BY_GITIGNORE = (
    ("results folders", ("Results/", "results/")),
    ("alignments", ("*.sam",)),
    ("sequencing reads", ("*.fastq", "*.fastq.gz", "*.fq", "*.fq.gz")),
    ("articles and reports", ("*.pdf",)),
    ("files of settings that hold passwords", (".env", ".env.*", "*.env")),
    ("private keys", ("*.pem", "*.key", "*.p12", "*.pfx", "id_rsa*", "id_ed25519*")),
)

#: The only lines of ``.gitignore`` that let a file back in.
LET_IN_BY_GITIGNORE = {
    "!/tests/thesis_demo/testfile_1.fastq", "!/tests/thesis_demo/testfile_2.fastq",
    "!/testdata/reads/demo_*.fastq.gz", "!.env.example", "!*.env.example",
}

#: Names that git must leave out wherever they are put, and names it must not.
A_LABORATORY_WOULD_HAVE = (
    "plot7_R1.fastq", "plot7_R1.fastq.gz", "reads/plot7.fq", "reads/plot7.fq.gz",
    "testdata/reads/plot7_R1.fastq.gz", "tests/thesis_demo/plot7.fastq",
    "Results/plot7/plot7_results.json", "results/plot7_summary.tsv", "plot7.sam",
    "article.pdf", ".env", ".env.local", "server.env", "server.pem", "private.key",
    "certificate.p12", "certificate.pfx", "id_rsa", "id_ed25519",
)
THE_REPOSITORY_NEEDS = (
    "tests/thesis_demo/testfile_1.fastq", "tests/thesis_demo/testfile_2.fastq",
    "testdata/reads/demo_positive_R1.fastq.gz", "testdata/reads/demo_negative_R2.fastq.gz",
    ".env.example",
)

#: The largest tracked file today is docs/images/window/teaser.gif, 3.0 MB, a
#: moving picture of the window. The pictures of the window may be up to 4 MB.
#: The largest file that is not such a picture is a bundled read file of
#: 235 kB, so everything else may be up to 500 kB, about twice that.
LARGEST_PICTURE_OF_THE_WINDOW = 4000000
PICTURES_OF_THE_WINDOW = "docs/images/window/"
LARGEST_OTHER_FILE = 500000


def git(*arguments):
    """Ask git a question about this checkout, and skip where there is no checkout."""

    # Skipped only where there is no repository, as in an unpacked download.
    # In a checkout a failing git is an error, so that the tests cannot go quiet.
    if not os.path.exists(os.path.join(REPO, ".git")):
        raise unittest.SkipTest("not a git checkout, so git has no list of tracked files")
    return subprocess.run(("git",) + arguments, cwd=REPO, capture_output=True, check=True).stdout


def tracked():
    """Return the name of every file that git tracks, with / between its parts."""

    return sorted(name for name in git("ls-files", "-z").decode("utf-8").split("\0") if name)


def contents(name):
    """Return the bytes of a tracked file as text, one character for each byte."""

    with open(os.path.join(REPO, *name.split("/")), "rb") as handle:
        return handle.read().decode("latin-1")


def kind_of(name):
    """Return the ending of a file name in lower case, with ``.fastq.gz`` as one ending."""

    name = name.lower()
    for ending in (".fastq.gz", ".fq.gz", ".tar.gz"):
        if name.endswith(ending):
            return ending
    return os.path.splitext(name)[1] or os.path.basename(name)


def secrets_in(text):
    """Return (line, kind) for every secret in a text. The secret itself is not returned."""

    found = []
    for kind, pattern in SECRETS:
        for match in pattern.finditer(text):
            if match.groups() and NOT_A_REAL_VALUE.search(match.group(1)):
                continue
            found.append((text.count("\n", 0, match.start()) + 1, kind))
    return sorted(found)


class NothingOfALaboratoryIsTracked(unittest.TestCase):
    """What git tracks: no laboratory data, no results, no secret, nothing large."""

    def test_the_only_data_files_are_the_listed_ones(self):
        listed = {folder + "/" + name
                  for folder, (_why, names) in TRACKED_DATA.items() for name in names}
        data = {name for name in tracked() if name.lower().endswith(DATA_ENDINGS)}
        self.assertEqual(
            sorted(data - listed), [],
            "A sequence, table, office or archive file is tracked and is not listed. "
            "Laboratory data stays on the laboratory's computers. If the file is public "
            "or written by a program, add it to TRACKED_DATA with its reason.")
        self.assertEqual(sorted(listed - data), [],
                         "a listed file is not tracked any more: take it out of TRACKED_DATA")
        for folder, (why, _names) in TRACKED_DATA.items():
            self.assertGreater(len(why), 20, folder)

    def test_a_file_that_is_not_text_is_a_picture_a_font_or_a_listed_read_file(self):
        found = []
        for name in tracked():
            with open(os.path.join(REPO, *name.split("/")), "rb") as handle:
                # The way git itself tells text from the rest: a zero byte near the start.
                if b"\0" in handle.read(8000) and kind_of(name) not in NOT_TEXT:
                    found.append(name)
        self.assertEqual(
            found, [],
            "A tracked file is not text and is not of a listed kind. A spreadsheet, an "
            "archive or a data file of any kind stays out of the repository.")

    def test_no_tracked_file_is_what_a_run_writes(self):
        self.assertEqual([name for name in tracked() if RUN_OUTPUT.search(name)], [],
                         "Results stay with the laboratory. A picture or an example for a "
                         "document gets a name of its own, in docs/.")

    def test_no_tracked_file_is_a_file_of_keys_or_passwords(self):
        self.assertEqual([name for name in tracked() if SECRET_FILE.search(name)], [])

    def test_no_tracked_file_holds_a_key_a_token_or_a_password(self):
        found = []
        for name in tracked():
            found.extend("%s:%d holds %s" % (name, line, kind)
                         for line, kind in secrets_in(contents(name)))
        self.assertEqual(
            found, [],
            "A secret is tracked. Taking the line out is not enough: the key is in the "
            "history, so it must be withdrawn where it was issued.")

    def test_the_search_for_secrets_sees_each_form_and_not_a_placeholder(self):
        # Put together here, so that this file holds none of them as written.
        letters = "abcdefghijklmnopqrstuvwxyz0123456789"
        samples = {
            "a private key": "-----BEGIN " + "RSA PRIVATE KEY-----",
            "an AWS key id": "AKIA" + letters[:16].upper(),
            "a GitHub token": "ghp" + "_" + letters,
            "a Slack token": "xoxb" + "-" + letters[:20],
            "a Google API key": "AIza" + letters[:35],
            "an API key that starts with sk-": "sk" + "-" + letters,
            "an NCBI API key": "efetch.fcgi?api" + "_key=" + "0123456789abcdef" * 2 + "0123",
            "a password inside an address": "https://ary:" + letters[:12] + "@example.org/x",
            "a key or a password written as a value": "pass" + "word = '" + letters[:12] + "'",
        }
        self.assertEqual(set(samples), {kind for kind, _pattern in SECRETS})
        for kind, sample in samples.items():
            self.assertEqual(secrets_in("first line\n" + sample + "\n"), [(2, kind)], kind)
        harmless = (
            "api" + "_key = '<your key here>'",
            "pass" + "word: \"${{ secrets.PASSWORD }}\"",
            "tok" + "en = secrets.token_urlsafe(32)",
            "https://name:${TOKEN}@example.org/",
            "Looked for a key in https://www.ncbi.nlm.nih.gov/account/settings/",
        )
        for sample in harmless:
            self.assertEqual(secrets_in(sample), [], sample)

    def test_the_ignore_file_still_keeps_reads_results_and_keys_out(self):
        with open(os.path.join(REPO, ".gitignore"), "r", encoding="utf-8") as handle:
            lines = [line.strip() for line in handle.read().splitlines()]
        for what, patterns in KEPT_OUT_BY_GITIGNORE:
            for pattern in patterns:
                self.assertIn(pattern, lines, ".gitignore no longer keeps %s out" % what)
        self.assertEqual(
            {line for line in lines if line.startswith("!")}, LET_IN_BY_GITIGNORE,
            "A line of .gitignore that starts with ! lets files back in. The only ones "
            "are for the simulated test files and for an example of settings.")

    def test_git_leaves_out_what_a_laboratory_would_have_wherever_it_is_put(self):
        asked = A_LABORATORY_WOULD_HAVE + THE_REPOSITORY_NEEDS
        ignored = subprocess.run(
            ("git", "check-ignore", "--no-index", "-z", "--stdin"), cwd=REPO,
            input="\0".join(asked).encode("utf-8"), capture_output=True, check=False)
        if not os.path.exists(os.path.join(REPO, ".git")):
            self.skipTest("not a git checkout, so git cannot be asked what it leaves out")
        # git answers 0 when it leaves something out and 1 when it leaves nothing out.
        self.assertIn(ignored.returncode, (0, 1), ignored.stderr)
        left_out = {name for name in ignored.stdout.decode("utf-8").split("\0") if name}
        self.assertEqual(sorted(set(A_LABORATORY_WOULD_HAVE) - left_out), [],
                         "git would add these if somebody put them in the folder")
        self.assertEqual(sorted(set(THE_REPOSITORY_NEEDS) & left_out), [],
                         "git leaves out a file that the tests need")

    def test_no_tracked_file_is_larger_than_the_limit(self):
        found = []
        for name in tracked():
            size = os.path.getsize(os.path.join(REPO, *name.split("/")))
            limit = (LARGEST_PICTURE_OF_THE_WINDOW if name.startswith(PICTURES_OF_THE_WINDOW)
                     else LARGEST_OTHER_FILE)
            if size > limit:
                found.append("%s has %d bytes, more than %d" % (name, size, limit))
        self.assertEqual(
            found, [],
            "A large file is tracked. Git keeps every version of it for ever. Data and "
            "measurements stay outside; a picture can be made smaller.")


# ----------------------------------------------------------------------------
# 3. One version number and one version line
# ----------------------------------------------------------------------------

class OneVersion(Work):
    """The version is written in three places and printed in one form."""

    def test_the_three_places_state_the_same_version(self):
        declared = re.search(r'(?m)^version\s*=\s*"([^"]+)"\s*$', project_table())
        cited = re.search(r'(?m)^version:\s*"?([^"\s]+)"?\s*$',
                          source_of(os.path.join(REPO, "CITATION.cff")))
        self.assertIsNotNone(declared, "pyproject.toml states no version")
        self.assertIsNotNone(cited, "CITATION.cff states no version")
        self.assertEqual(
            {"pyproject.toml": declared.group(1), "CITATION.cff": cited.group(1),
             "virusmapper/__init__.py": __version__},
            dict.fromkeys(("pyproject.toml", "CITATION.cff", "virusmapper/__init__.py"),
                          __version__))
        self.assertRegex(__version__, r"^\d+\.\d+\.\d+$")

    def test_the_version_option_prints_the_version_line_and_nothing_else(self):
        code, out, err = run_cli("--version")
        self.assertEqual((code, err), (0, ""))
        self.assertEqual(out, "%s, v%s\n" % (DISPLAY_NAME, __version__))
        self.assertEqual(out, console.title() + "\n")
        self.assertRegex(out, r"^VirusMAPPER \d+\.\d+, v\d+\.\d+\.\d+\n$")

    def test_a_command_and_the_check_open_with_the_same_line(self):
        _code, _out, steps = run_cli("run", "--r1", self.path("no-reads.fastq"),
                                     "--db", CATALOGUE, "--out", self.path("out"))
        self.assertEqual(steps.splitlines()[0], console.title())
        _code, check_of_the_installation, _err = run_cli("doctor")
        self.assertEqual(check_of_the_installation.splitlines()[0], console.title())


# ----------------------------------------------------------------------------
# 4. Every failure is said in the plain form
# ----------------------------------------------------------------------------

#: The check keeps a form of its own, on stdout, because what it found is its
#: result: "NOT READY. A run will fail until this is fixed:" and, for a missing
#: BLAST+, a "What to do:" line. ``test_first_run.py::TheCheckInPlainWords``
#: holds that form. It is the one command that fails in another form.
ITS_OWN_FORM = ("doctor",)

#: Commands with nothing to get wrong: no file, no folder, no name. Their
#: engine call is made to fail, to see that the command adds no form of its own.
NOTHING_TO_GET_WRONG = {
    "storage": (storage, "measure"),
    "bug": (bugreport, "render"),
}


def in_plain_form(err):
    """Tell whether a text holds the plain form: what happened, and one thing to do."""

    lines = err.splitlines()
    return (any(line.startswith(("Not done. ", "Stopped")) for line in lines)
            and sum(line.startswith("What to do: ") for line in lines) == 1)


class EveryFailureIsSaidInPlainWords(Work):
    """Each command is driven into one cheap failure, and what it prints is read.

    Wrong arguments are not here: a missing or unknown option is answered by
    argparse, with its own ``usage:`` and ``error:`` lines and the exit code
    2, before any command starts. The last test holds that. Ctrl+C is not a
    failure either: it prints ``interrupted``, which ``test_console.py`` holds.
    """

    def failures(self):
        """Return one cheap failure for every command, as the words to type."""

        missing = self.path("not-there")
        notes = self.a_file("notes.txt", "these are notes, not a sequence file\n")
        os.makedirs(self.path("empty"))
        return {
            "run": ("run", "--r1", missing, "--db", CATALOGUE, "--out", self.path("out")),
            "doctor": ("doctor",),
            "storage": ("storage",),
            "bug": ("bug",),
            "db": ("db",),
            "db info": ("db", "info", missing),
            "db verify": ("db", "verify", missing),
            "db build": ("db", "build", notes, "--out", self.path("built")),
            "db import": ("db", "import", notes, "--out", self.path("imported")),
            "db links": ("db", "links", "no-such-name"),
            "db template": ("db", "template", "--out", notes),
            "db index": ("db", "index", missing),
            "report": ("report", self.path("empty")),
            "consolidate": ("consolidate", self.path("empty")),
            "stress": ("stress", "--out", self.path("stress"), "--db", missing),
            "benchmark": ("benchmark", "--workload", "quick", "--db", missing,
                          "--out", self.path("bench")),
            "simulate": ("simulate", "--fasta", notes, "--out-dir", self.path("simulated")),
            # A port that no computer has: refused before anything is served.
            "gui": ("gui", "--mode", "serve", "--port", "70000"),
        }

    def test_there_is_a_failure_for_every_command_of_the_parser(self):
        self.assertEqual(sorted(self.failures()),
                         sorted(" ".join(words) for words, _parser in commands()),
                         "A new command needs one cheap failure in failures().")

    def test_every_command_fails_in_the_plain_form_and_prints_no_result(self):
        for name, words in sorted(self.failures().items()):
            if name in ITS_OWN_FORM:
                continue
            with self.subTest(command=name):
                with contextlib.ExitStack() as stack:
                    if name in NOTHING_TO_GET_WRONG:
                        owner, function = NOTHING_TO_GET_WRONG[name]
                        stack.enter_context(mock.patch.object(
                            owner, function, side_effect=OSError(5, "Input/output error")))
                    code, out, err = run_cli(*words)
                self.assertEqual(code, 1, err)
                self.assertTrue(in_plain_form(err), err)
                # A failed command prints no result: a result over nothing would
                # read as a sample in which nothing was found.
                self.assertEqual(out, "")
                self.assertNotIn("Traceback", err)

    def test_the_check_keeps_its_own_form_and_still_says_one_thing_to_do(self):
        empty = self.path("no-programs")
        os.makedirs(empty)
        with mock.patch.dict(os.environ, {"PATH": empty}), \
                mock.patch.object(tools, "own_folders", return_value=[]):
            code, out, err = run_cli(*self.failures()["doctor"])
        self.assertEqual((code, err), (1, ""))
        self.assertIn("NOT READY", out)
        self.assertEqual(sum(line.strip().startswith("What to do: ")
                             for line in out.splitlines()), 1, out)

    def test_a_folder_with_no_results_is_not_a_run_and_says_so(self):
        for words in (("report",), ("report", "--json"), ("report", "--pdf")):
            with self.subTest(command=" ".join(words)):
                os.makedirs(self.path("empty"), exist_ok=True)
                code, out, err = run_cli(*words + (self.path("empty"),))
                self.assertEqual((code, out), (1, ""))
                self.assertTrue(err.startswith(
                    "Not done. The report could not be written from these results.\n"
                    "What to do: check that every folder you named is a results folder"),
                    err)
                self.assertIn(" holds no *_results.json, so it is not a finished run",
                              err.splitlines()[-1])
                self.assertTrue(err.splitlines()[-1].startswith("Detail: "), err)

    def test_db_alone_names_every_subcommand_to_choose_from(self):
        code, out, err = run_cli("db")
        self.assertEqual((code, out), (1, ""))
        self.assertTrue(in_plain_form(err), err)
        detail = err.splitlines()[-1]
        self.assertTrue(detail.startswith("Detail: `virusmapper db` needs a subcommand: "), err)
        for words, _parser in commands():
            if words[0] == "db" and len(words) == 2:
                self.assertRegex(detail, r"\b%s\b" % words[1])

    def test_a_catalogue_whose_lengths_do_not_agree_fails_the_check_in_the_plain_form(self):
        catalogue = self.path("catalogue")
        shutil.copytree(CATALOGUE, catalogue,
                        ignore=shutil.ignore_patterns("sequences.n*"))
        with open(os.path.join(catalogue, "catalogue.json"), "r", encoding="utf-8") as handle:
            stated = json.load(handle)
        accession = stated["records"][0]["accession"]
        true_length = stated["records"][0]["molecule"]["length"]
        stated["records"][0]["molecule"]["length"] = true_length - 4
        with open(os.path.join(catalogue, "catalogue.json"), "w", encoding="utf-8") as handle:
            json.dump(stated, handle)
        code, out, err = run_cli("db", "verify", catalogue)
        self.assertEqual((code, out), (1, ""))
        self.assertTrue(in_plain_form(err), err)
        self.assertEqual(
            err.splitlines()[-1],
            "Detail: the catalogue states a length that the sequence does not have, for "
            "1 record: %s states %d bases and its sequence has %d."
            % (accession, true_length - 4, true_length))

    def test_a_no_to_changed_thresholds_is_a_stop_and_not_an_error(self):
        for typed in ("n\n", "no\n", "\n", ""):
            with self.subTest(typed=typed):
                with a_person_types(typed):
                    code, out, err = run_cli(
                        "run", "--r1", reads("demo_negative", 1), "--db", CATALOGUE,
                        "--min-reads", "5", "--out", self.path("out"))
                self.assertEqual((code, out), (1, ""))
                # At a terminal the answer and its Enter stand after the question.
                self.assertTrue(err.endswith(
                    "Continue? [y/N] Not done. Stopped, as you asked.\n"
                    "What to do: run the command again when you want it.\n"), err[-400:])
                self.assertNotIn("[1/5]", err)
                self.assertFalse(os.path.exists(self.path("out")), "something was written")

    def test_the_window_that_cannot_open_says_so_in_the_plain_form(self):
        from virusmapper.gui import window

        with mock.patch.dict(sys.modules, {"webview": None}), \
                mock.patch.object(window.desktop, "app_browser", return_value=None):
            code, _out, err = run_cli("gui", "--mode", "window")
        self.assertEqual(code, 1)
        check(self, "gui --mode window, when no window can be opened", in_plain_form(err),
              "`virusmapper gui --mode window` failed in a form of its own:\n" + err)

    def test_wrong_arguments_are_answered_by_argparse_and_by_nothing_else(self):
        for words in (("run",), ("run", "--no-such-option"), ("no-such-command",),
                      ("db", "build"), ("gui", "--mode", "no-such-mode")):
            with self.subTest(command=" ".join(words)):
                code, out, err = run_cli(*words)
                self.assertEqual((code, out), (2, ""))
                self.assertTrue(err.startswith("usage: virusmapper"), err)
                self.assertIn("error: ", err.splitlines()[-1])
                self.assertNotIn("Not done.", err)


class AQuestionIsAskedOnStderr(Work):
    """A question to the person never goes to stdout, where the result goes."""

    def setUp(self):
        super().setUp()
        missing = tools.MissingProgram(tools.WHAT_BLAST_IS, missing=("makeblastdb",))
        patcher = mock.patch.dict(cli.HANDLERS, {
            "storage": mock.Mock(side_effect=missing), "doctor": mock.Mock(side_effect=missing)})
        patcher.start()
        self.addCleanup(patcher.stop)

    def test_the_offer_to_download_blast_is_asked_on_stderr(self):
        with a_person_types("n\n"), mock.patch.object(tools, "fetch_blast") as fetch:
            code, out, err = run_cli("storage")
        self.assertEqual((code, out), (1, ""))
        self.assertIn("Download it now? [Y/n] ", err)
        fetch.assert_not_called()

    def test_yes_and_only_yes_starts_the_download(self):
        for typed, downloads in (("\n", 1), ("y\n", 1), ("YES\n", 1), ("n\n", 0), ("no\n", 0),
                                 ("later\n", 0), ("", 0)):
            with self.subTest(typed=typed):
                with a_person_types(typed), \
                        mock.patch.object(tools, "fetch_blast", return_value=False) as fetch:
                    code, out, _err = run_cli("storage")
                self.assertEqual((code, out, fetch.call_count), (1, "", downloads))

    def test_nobody_is_asked_and_nothing_is_downloaded_under_json(self):
        with a_person_types("y\n"), mock.patch.object(tools, "fetch_blast") as fetch:
            code, out, err = run_cli("doctor", "--json")
        self.assertEqual((code, out), (1, ""))
        self.assertNotIn("Download it now?", err)
        fetch.assert_not_called()


# ----------------------------------------------------------------------------
# 5. --json prints JSON and nothing else
# ----------------------------------------------------------------------------

#: Every command that has ``--json``. A new one is added here and tried below.
HAS_JSON = ("doctor", "report", "run", "storage")


class JsonAndNothingElse(Work):
    """With ``--json``, stdout is one JSON object from its first byte to its last."""

    def assert_json_alone(self, out):
        """Assert that a text is one JSON object and nothing more, and return the object."""

        payload = json.loads(out)
        self.assertIsInstance(payload, dict)
        self.assertTrue(out.startswith("{") and out.endswith("}\n"), out[:80])
        return payload

    def test_these_are_the_commands_that_have_json(self):
        found = sorted(" ".join(words) for words, parser in commands()
                       if any("--json" in action.option_strings for action in parser._actions))
        self.assertEqual(found, sorted(HAS_JSON),
                         "A command got --json, or lost it. Add it to HAS_JSON and try it here.")

    def test_the_check_and_the_storage_table_print_json_alone(self):
        code, out, _err = run_cli("doctor", "--json")
        self.assertIn(code, (0, 1))
        self.assertIn("healthy", self.assert_json_alone(out))
        code, out, _err = run_cli("storage", "--json")
        self.assertEqual(code, 0)
        self.assert_json_alone(out)

    def test_a_check_that_is_not_ready_still_prints_json_alone(self):
        os.makedirs(self.path("no-programs"))
        with mock.patch.dict(os.environ, {"PATH": self.path("no-programs")}), \
                mock.patch.object(tools, "own_folders", return_value=[]):
            code, out, err = run_cli("doctor", "--json")
        self.assertEqual((code, err), (1, ""))
        self.assertIs(self.assert_json_alone(out)["healthy"], False)

    def test_a_failure_under_json_prints_nothing_on_stdout(self):
        os.makedirs(self.path("empty"))
        for words in (("run", "--r1", self.path("not-there"), "--db", CATALOGUE,
                       "--out", self.path("out"), "--json"),
                      ("report", self.path("empty"), "--json")):
            with self.subTest(command=words[0]):
                code, out, err = run_cli(*words)
                self.assertEqual((code, out), (1, ""))
                self.assertTrue(in_plain_form(err), err)

    @unittest.skipUnless(HAS_BLAST, "BLAST+ is not installed")
    def test_a_run_and_its_report_print_json_alone(self):
        the_demo_index()
        code, out, err = run_cli("run", "--r1", reads("demo_positive", 1),
                                 "--r2", reads("demo_positive", 2), "--db", CATALOGUE,
                                 "--out", self.path("out"), "--json")
        self.assertEqual((code, err), (0, ""))
        run = self.assert_json_alone(out)
        folder, = os.listdir(self.path("out"))
        code, out, err = run_cli("report", self.path("out", folder), "--json")
        self.assertEqual((code, err), (0, ""))
        # The results file as it is: what the run printed, without the list of
        # files that the run adds once they are all written.
        again = self.assert_json_alone(out)
        self.assertIn("viruses", again)
        self.assertEqual({key: run[key] for key in again}, again)

    @unittest.skipUnless(HAS_BLAST, "BLAST+ is not installed")
    def test_the_question_about_changed_thresholds_stays_out_of_the_json(self):
        the_demo_index()
        with a_person_types("y\n"):
            code, out, err = run_cli("run", "--r1", reads("demo_negative", 1),
                                     "--db", CATALOGUE, "--min-reads", "5",
                                     "--out", self.path("out"), "--json")
        self.assertEqual(code, 0, err)
        self.assert_json_alone(out)
        self.assertIn("WARNING: non-default thresholds are in effect.", err)
        self.assertIn("Continue? [y/N] ", err)


# ----------------------------------------------------------------------------
# 6. With BLAST+ installed, the tests that need it cannot skip in silence
# ----------------------------------------------------------------------------

def the_demo_index():
    """Build the index of the bundled catalogue, and fail where that cannot be done."""

    code, _out, err = run_cli("db", "index", CATALOGUE)
    if code != 0:
        raise AssertionError(
            "BLAST+ is installed and the index of the demo catalogue could not be built. "
            "The tests that run the bundled samples skip then, and say nothing.\n" + err)


class NothingSkipsInSilence(Work):
    """Some test classes skip when the demo index cannot be built. This one fails."""

    def test_where_blast_is_installed_the_demo_index_is_built(self):
        if not HAS_BLAST:
            if os.environ.get("CI"):
                self.fail("BLAST+ is not installed on this CI job, so every test that "
                          "searches would skip and the job would still be green.")
            self.skipTest("BLAST+ is not installed")
        # The call that the other test files make before they run the samples.
        the_demo_index()
        self.assertTrue(index.exists(os.path.join(CATALOGUE, "sequences")))
        # And a build from nothing, in case an index was already there.
        catalogue = self.path("catalogue")
        shutil.copytree(CATALOGUE, catalogue, ignore=shutil.ignore_patterns("sequences.n*"))
        code, out, err = run_cli("db", "index", catalogue)
        self.assertEqual(code, 0, err)
        self.assertRegex(out, r"^indexed 5 records at ")
        self.assertTrue(index.exists(os.path.join(catalogue, "sequences")))

    def test_the_files_that_other_tests_skip_without_are_there(self):
        for parts in (("tests", "thesis_demo", "testfile_1.fastq"),
                      ("tests", "thesis_demo", "testfile_2.fastq"),
                      ("virusmapper", "gui", "web", "palette.css")):
            self.assertTrue(os.path.isfile(os.path.join(REPO, *parts)), "/".join(parts))


if __name__ == "__main__":
    unittest.main()
