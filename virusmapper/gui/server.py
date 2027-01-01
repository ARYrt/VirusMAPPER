"""The page's back end: standard library HTTP, bound to this computer only.

Any web page open in the user's browser can send requests to 127.0.0.1, so
every API call needs a token that only our own page was given, and the Host
header must be the loopback address (which defeats DNS rebinding).
"""

import http.server
import json
import mimetypes
import os
import secrets
import socketserver
import sys
import threading
import time
import urllib.parse
import webbrowser
from datetime import datetime

from virusmapper import LICENCE_NOTICE, LICENCE_STATUS, __version__
from virusmapper.core import (
    bugreport,
    build,
    constraints,
    flags,
    hostfilter,
    ncbi_links,
    paths,
    report,
    seqio,
    storage,
    tools,
)
from virusmapper.core.evidence import Thresholds
from virusmapper.gui import desktop, preview, runs
from virusmapper.gui.credits import CREDITS
from virusmapper.gui.files import OPENS, Files
from virusmapper.gui.jobs import SLOTS, Runner
from virusmapper.gui.library import Library, NeedsImport, demo_samples
from virusmapper.gui.settings import Settings

WEB = os.path.join(os.path.dirname(os.path.abspath(__file__)), "web")
MAX_BODY = 1 << 20
FASTQ_SUFFIXES = (".fastq", ".fq", ".fastq.gz", ".fq.gz")
TYPES = {".js": "text/javascript", ".css": "text/css", ".woff2": "font/woff2",
         ".svg": "image/svg+xml", ".html": "text/html"}


class Application:
    """Everything the page can ask for. Methods named ``api_*`` are routes."""

    def __init__(self, output_root=None, dialogs=None):
        """What the page can ask for, before anything has been asked."""

        self.library = Library()
        self.runner = Runner(self.library)
        self.output_root = output_root or paths.default_output_root()
        #: Set by the window when it can show the system's own file dialog.
        self.dialogs = dialogs
        self.token = secrets.token_urlsafe(24)
        self.left_at = None
        #: Set by the first question of the page, so it is really on the screen.
        self.arrived = threading.Event()
        #: Set when Quit was confirmed on the page.
        self.quitting = threading.Event()
        self._tools = None
        self.files = Files(self.library)
        self.settings = Settings(self.library.home)

    # -- state ------------------------------------------------------------

    def api_state(self, _query):
        """Everything the page needs when it opens."""

        if self._tools is None:
            self._tools = {
                name: {"available": tool.available, "version": tool.version}
                for name, tool in tools.inspect(tools.REQUIRED).items()
            }
        return {
            "version": __version__,
            "tools": self._tools,
            "output_root": self.output_root,
            "home": os.path.expanduser("~"),
            "threads": os.cpu_count(),
            "native_dialogs": self.dialogs is not None,
            "databases": self.library.entries(),
            "samples": demo_samples(),
            "thresholds": Thresholds.DEFAULTS,
            "flags": {
                name: {"severity": severity, "description": description}
                for name, (_stage, severity, description) in flags.VOCABULARY.items()
            },
            "credits": CREDITS,
            "licence": [LICENCE_STATUS, LICENCE_NOTICE],
            "constraints": constraints.as_record(),
            "ncbi": ncbi_searches(),
            "settings": self.settings.read(),
            "job": self.runner.snapshot(),
        }

    def api_settings(self, query):
        """Save the choices made in Settings."""

        return self.settings.change(query)

    def api_storage(self, _query):
        """How much room VirusMAPPER takes on the disk."""

        return storage.measure()

    def api_storage_open(self, _query):
        """Show the folder that takes the room."""

        desktop.reveal(paths.ensure_writable(paths.data_home()))
        return {}

    def api_bug(self, _query):
        """What a bug report starts with."""

        job = self.runner.job
        return {"template": bugreport.TEMPLATE, "email": bugreport.EMAIL,
                "facts": bugreport.facts(
                    error=job.error if job else None, detail=job.detail if job else None,
                    interface="window")}

    def api_bug_open(self, query):
        """Opens a new email or issue with the report in it. The person sends it."""

        address = bugreport.address(query["where"], str(query["text"]))
        return {"opened": bool(webbrowser.open(address))}

    def api_job(self, _query):
        """How far the running job has come."""

        return self.runner.snapshot()

    def api_bye(self, _query):
        """The page was closed."""

        self.left_at = time.monotonic()
        return {}

    def api_quit(self, _query):
        """Quit was confirmed. The window closes, and the program ends."""

        self.quitting.set()
        return {}

    # -- choosing files ---------------------------------------------------

    def api_pick(self, query):
        """Open the system's own dialog to choose files, if there is one."""

        if self.dialogs is None:
            return {"native": False}
        return {"native": True, "paths": self.dialogs(query["kind"], query.get("title", ""))}

    def api_browse(self, query):
        """A folder listing for the page's own picker."""

        kind = query.get("kind", "reads")
        folder = os.path.abspath(os.path.expanduser(query.get("path") or "~"))
        while not os.path.isdir(folder) and os.path.dirname(folder) != folder:
            folder = os.path.dirname(folder)
        wanted = {
            "reads": FASTQ_SUFFIXES,
            "sequences": (".gb", ".gbk", ".genbank", ".gbff", ".fasta", ".fa", ".fna"),
            "table": (".csv", ".tsv", ".txt"),
            "database": (".json", ".tsv", ".nin", ".nal"),
            "host": (".nin", ".nal"),
        }.get(kind, ())
        entries = []
        with os.scandir(folder) as listing:
            for item in listing:
                if item.name.startswith("."):
                    continue
                try:
                    is_folder = item.is_dir()
                    size = None if is_folder else item.stat().st_size
                except OSError:
                    continue
                if is_folder or item.name.lower().endswith(wanted or ("\0",)):
                    entries.append({"name": item.name, "folder": is_folder, "bytes": size,
                                    "path": os.path.join(folder, item.name)})
        entries.sort(key=lambda entry: (not entry["folder"], entry["name"].lower()))
        parent = os.path.dirname(folder)
        return {
            "path": folder,
            "parent": None if parent == folder else parent,
            "places": desktop.places(),
            "is_database": os.path.isfile(os.path.join(folder, "catalogue.json")),
            "entries": entries[:2000],
        }

    def api_inspect(self, query):
        """Is this a FASTQ file, and is its mate beside it?"""

        path = os.path.abspath(os.path.expanduser(query["path"]))
        if not os.path.isfile(path):
            raise FileNotFoundError("no such file: " + path)
        first = next(seqio.read_fastq(path), None)
        if first is None:
            raise ValueError("%s contains no reads" % os.path.basename(path))
        return {"path": path, "name": os.path.basename(path),
                "bytes": os.path.getsize(path), "read_length": len(first[1]),
                "mate": find_mate(path)}

    def api_inspect_host(self, query):
        """Check a host database before a run uses it."""

        stem = hostfilter.resolve(query["path"])
        return {"path": stem, "name": os.path.basename(stem)}

    # -- running ----------------------------------------------------------

    def api_run(self, query):
        """Start an analysis: one run for each database chosen."""

        for key in ("r1", "r2"):
            if query.get(key) and not os.path.isfile(query[key]):
                raise FileNotFoundError("no such file: " + query[key])
        if query.get("r2") and os.path.realpath(query["r1"]) == os.path.realpath(query["r2"]):
            raise ValueError("Reads 1 and Reads 2 are the same file")
        root = paths.ensure_writable(query.get("output_root") or self.output_root)
        self.output_root = root
        overrides = {
            key: type(Thresholds.DEFAULTS[key])(value)
            for key, value in (query.get("thresholds") or {}).items()
            if key in Thresholds.DEFAULTS
        }
        chosen = query.get("databases") or [query["database"]]
        if len(chosen) > SLOTS:
            raise ValueError("choose at most %d databases" % SLOTS)
        if len({os.path.realpath(one) for one in chosen}) < len(chosen):
            raise ValueError("the same database was chosen twice")
        self.runner.start_run(query["r1"], query.get("r2"), chosen, root,
                              overrides=overrides, threads=query.get("threads") or None,
                              host_db=query.get("host_db") or None)
        return self.runner.snapshot()

    def api_stop(self, _query):
        """Stop the running job."""

        self.runner.stop()
        return self.runner.snapshot()

    # -- results ----------------------------------------------------------

    def _run_directory(self, query):
        """The run folder asked for, refused if History does not know it."""

        directory = query["directory"]
        if not runs.inside(directory, runs.default_roots(self.output_root)):
            raise PermissionError("not a run folder this window knows about")
        return directory

    def api_history(self, _query):
        """Every past run."""

        return {"runs": runs.history(runs.default_roots(self.output_root)),
                "output_root": self.output_root}

    def api_result(self, query):
        """One result, whole."""

        return runs.load(self._run_directory(query))

    def api_depth(self, query):
        """How many reads cover each part of a reference, for the chart."""

        return runs.depth_profile(self._run_directory(query), query["reference"],
                                  query["length"], query.get("bins", 600))

    def api_text(self, query):
        """The text report of a run."""

        payload = runs.load(self._run_directory(query))["payload"]
        return {"text": report.render_text_report(payload)}

    def api_reveal(self, query):
        """Show the folder of a run."""

        desktop.reveal(self._run_directory(query))
        return {}

    def api_open_pdf(self, query):
        """Open the PDF of a run, dark or on white."""

        desktop.open_file(runs.pdf(self._run_directory(query),
                                   "light" if query.get("print") else "dark"))
        return {}

    def api_report(self, query):
        """A report to be read in the window: its pages, or the drawing of one page."""

        if query.get("together"):
            made = self._joint_report()
            path = runs.consolidated_pdf(made) if query.get("print") else made["pdf"]
        else:
            path = runs.pdf(self._run_directory(query), "light" if query.get("print") else "dark")
        report = preview.Report(path)
        if query.get("page") is not None:
            return {"svg": report.svg(int(query["page"]))}
        return {"pages": [report.size(page) for page in range(len(report.pages))]}

    def _joint_report(self):
        """What the last report over several results wrote, if it is still at hand."""

        job = self.runner.job
        made = job.result if job and not self.runner.busy else None
        if made and job.kind != "report":
            made = made.get("report")
        if not made:
            raise ValueError("that report is no longer at hand. It is in its folder")
        return made

    def api_consolidate(self, query):
        """Start one report over several results."""

        chosen = [self._run_directory({"directory": one}) for one in query["directories"]]
        if len(chosen) < 2:
            raise ValueError("choose at least two results")
        self.runner.start_report(chosen)
        return self.runner.snapshot()

    def api_consolidated_open(self, query):
        """The report just made, on dark or on white, or its folder."""

        made = self._joint_report()
        if query.get("folder"):
            desktop.reveal(made["directory"])
        else:
            desktop.open_file(runs.consolidated_pdf(made) if query.get("print") else made["pdf"])
        return {}

    # -- VirusMAPPER's own folders ----------------------------------------

    def api_files(self, query):
        """What one folder of the Files page holds."""

        return self.files.listing(query["place"])

    def api_files_folders(self, query):
        """The folders something can be moved to."""

        return {"folders": self.files.folders(query["room"])}

    def api_files_bin(self, _query):
        """What is in the bin."""

        return self.files.binned()

    def api_files_old(self, query):
        """Old results and databases, offered for the bin. Nothing is moved here."""

        months = query["months"]
        if months not in (6, 12, 24):
            raise ValueError("choose 6 months, 1 year or 2 years")
        used = {}
        for run in runs.history(runs.default_roots(self.output_root)):
            if run["started_at"]:
                at = datetime.fromisoformat(run["started_at"]).timestamp()
                used[run["database"]] = max(at, used.get(run["database"], 0))
        return {"entries": self.files.old({6: 183, 12: 365, 24: 730}[months], used)}

    def api_files_change(self, query):
        """One change, by name. Refused while a job may be using the files."""

        if self.runner.busy:
            raise ValueError("wait until the analysis or the build has finished")
        made = {
            "create": lambda: self.files.create(query["place"], query["name"]),
            "rename": lambda: self.files.rename(query["place"], query["name"]),
            "move": lambda: self.files.move(query["places"], query["target"]),
            "discard": lambda: self.files.discard(query["places"]),
            "restore": lambda: self.files.restore(query["ids"]),
            "empty": lambda: self.files.empty(query["word"]),
        }[query["change"]]()
        return {"made": made, "databases": self.library.entries()}

    def api_files_open(self, query):
        """A document in its own program, or a folder in the file manager."""

        path = self.files.locate(query["place"])
        if os.path.isdir(path):
            desktop.reveal(path)
        elif path.lower().endswith(OPENS):
            desktop.open_file(path)
        else:
            desktop.reveal(os.path.dirname(path))
        return {}

    # -- databases --------------------------------------------------------

    def api_ncbi_open(self, query):
        """Opens one of the ready-made searches in the person's own browser.

        Only an address this program carries, never one the page sends.
        """

        for preset in ncbi_links.PRESETS:
            if preset["id"] == query["id"]:
                webbrowser.open(preset["url"])
                return {}
        raise ValueError("no such search")

    def api_database_add(self, query):
        """Put an existing database in the list."""

        try:
            entry = self.library.add(query["path"])
        except NeedsImport as error:
            return {"needs_import": str(error)}
        return {"added": entry, "databases": self.library.entries()}

    def api_database_forget(self, query):
        """Take a database off the list. Its files stay."""

        self.library.forget(query["path"])
        return {"databases": self.library.entries()}

    def api_database_build(self, query):
        """Build a new database from sequence files."""

        self.runner.start_build(query["name"], lambda progress: self.library.create(
            query["name"], query["files"], progress=progress,
            mask=bool(query.get("mask")),
            exclude_unverified=not query.get("include_unverified"),
            metadata_path=query.get("metadata") or None,
            description=query.get("description") or None,
            query=query.get("query") or None))
        return self.runner.snapshot()

    def api_sequence_kinds(self, query):
        """Whether the chosen files are GenBank, FASTA or both, read from their first lines."""

        kinds = {build.sniff(path) for path in query["files"]}
        return {"genbank": "genbank" in kinds, "fasta": "fasta" in kinds}

    def api_metadata_template(self, query):
        """A metadata table to fill in, written where the person said and shown there."""

        folder = paths.ensure_writable(query["folder"])
        stem = os.path.join(folder, "metadata_template")
        path, number = stem + ".csv", 1
        while os.path.exists(path):
            number += 1
            path = "%s_%d.csv" % (stem, number)
        rows = build.write_metadata_template(path, query.get("files") or ())
        desktop.reveal(folder)
        return {"path": path, "rows": rows}

    def api_database_import(self, query):
        """Take over a database in another format."""

        self.runner.start_build(query["name"], lambda progress: self.library.adopt(
            query["name"], query["source"], progress=progress,
            thesis_test=bool(query.get("thesis_test")),
            description=query.get("description") or None))
        return self.runner.snapshot()

    def api_databases(self, _query):
        """The list of databases."""

        return {"databases": self.library.entries()}


def ncbi_searches():
    """The ready-made searches, each with what to do on the page it opens."""

    return {
        "untested": ncbi_links.UNTESTED,
        "good_to_know": ncbi_links.GOOD_TO_KNOW,
        "presets": [dict(
            {key: entry[key] for key in ("id", "site", "title", "url", "query", "note", "tested")},
            steps=["If the page opens without the filters set, set them by hand. "
                   + entry["by_hand"], *ncbi_links.DOWNLOAD[entry["site"]],
                   "Come back here and choose that file under Sequence files."],
            narrowing=ncbi_links.NARROWING if entry["site"] == ncbi_links.NCBI_VIRUS else (),
            format_note=ncbi_links.FORMAT_NOTE[entry["site"]].replace(
                "with --metadata", "in a metadata table below"),
        ) for entry in ncbi_links.PRESETS],
    }


def find_mate(path):
    """The other file of a pair, by the usual ``_R1``/``_R2``, ``_1``/``_2`` names."""

    folder, name = os.path.split(path)
    for one, two in (("_R1", "_R2"), ("_r1", "_r2"), ("_1.", "_2."), (".R1", ".R2")):
        for here, there in ((one, two), (two, one)):
            head, found, tail = name.rpartition(here)
            if found:
                mate = os.path.join(folder, head + there + tail)
                if os.path.isfile(mate):
                    return {"path": mate, "is_first": there == one}
    return None


class Handler(http.server.BaseHTTPRequestHandler):
    """Answers the page, and nobody else."""

    application = None
    protocol_version = "HTTP/1.1"
    server_version = "VirusMAPPER"
    sys_version = ""

    def log_message(self, *_args):
        """Write no log line for each request."""

        pass

    def _trusted_host(self):
        """True when the request was meant for this computer."""

        host = (self.headers.get("Host") or "").rsplit(":", 1)[0]
        return host in ("127.0.0.1", "localhost")

    def _send(self, status, body, content_type):
        """Send one answer, with headers that keep other sites out."""

        self.send_response(status)
        self.send_header("Content-Type", content_type)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("Referrer-Policy", "no-referrer")
        self.send_header(
            "Content-Security-Policy",
            "default-src 'self'; style-src 'self' 'unsafe-inline'; img-src 'self' data:; "
            "frame-ancestors 'none'; base-uri 'none'; form-action 'none'")
        self.end_headers()
        if self.command != "HEAD":
            self.wfile.write(body)

    def _json(self, status, value):
        """Send an answer as JSON."""

        self._send(status, json.dumps(value).encode("utf-8"), "application/json; charset=utf-8")

    def do_GET(self):  # noqa: N802 - the base class names it
        """Send one file of the page."""

        if not self._trusted_host():
            self._json(403, {"error": "forbidden"})
            return
        name = urllib.parse.unquote(urllib.parse.urlsplit(self.path).path).lstrip("/")
        target = os.path.realpath(os.path.join(WEB, name or "index.html"))
        if not target.startswith(os.path.realpath(WEB) + os.sep) or not os.path.isfile(target):
            self._json(404, {"error": "not found"})
            return
        suffix = os.path.splitext(target)[1]
        kind = TYPES.get(suffix) or mimetypes.guess_type(target)[0] or "application/octet-stream"
        if kind.startswith("text/"):
            kind += "; charset=utf-8"
        with open(target, "rb") as handle:
            self._send(200, handle.read(), kind)

    def do_POST(self):  # noqa: N802 - the base class names it
        """Do what the page asks, if it carries the right token."""

        length = int(self.headers.get("Content-Length") or 0)
        if length > MAX_BODY:
            self.close_connection = True
            self._json(413, {"error": "request too large"})
            return
        body = self.rfile.read(length)
        parts = urllib.parse.urlsplit(self.path)
        # sendBeacon cannot set a header, so the goodbye carries it in the query.
        offered = self.headers.get("X-VirusMAPPER-Token") or (
            urllib.parse.parse_qs(parts.query).get("t") or [""])[0]
        if not self._trusted_host() or not secrets.compare_digest(
                offered.encode("utf-8"), self.application.token.encode("utf-8")):
            self._json(403, {"error": "forbidden"})
            return
        name = parts.path.rpartition("/api/")[2].replace("-", "_")
        method = getattr(self.application, "api_" + name, None)
        if method is None:
            self._json(404, {"error": "no such call"})
            return
        if name != "bye":
            self.application.left_at = None
            self.application.arrived.set()
        try:
            self._json(200, method(json.loads(body) if body else {}))
        except Exception as error:  # every failure reaches the page as text
            text = error.args[0] if isinstance(error, KeyError) and error.args else error
            self._json(400, {"error": str(text) or error.__class__.__name__})


class Server(socketserver.ThreadingMixIn, http.server.HTTPServer):
    """A small web server that only this computer can reach."""

    daemon_threads = True

    def __init__(self, application, port=0):
        """Take a free port on this computer only."""

        handler = type("BoundHandler", (Handler,), {"application": application})
        super().__init__(("127.0.0.1", port), handler)
        self.application = application

    def server_bind(self):
        """Take the port without asking the network for a name."""

        # HTTPServer asks the network for this computer's name here, which can
        # take many seconds on a Mac or with no network. Nothing uses the name.
        socketserver.TCPServer.server_bind(self)
        self.server_name, self.server_port = self.server_address[:2]

    def handle_error(self, request, client_address):
        """Say nothing when a browser drops a connection, and print any other error."""

        # Safari does it often, and nothing is lost: it asks again when it needs to.
        if not isinstance(sys.exc_info()[1], ConnectionError):
            super().handle_error(request, client_address)

    @property
    def url(self):
        """The address of the page, with its token."""

        # In the fragment, which browsers never send or log.
        return "http://127.0.0.1:%d/#t=%s" % (self.server_address[1], self.application.token)

    def start(self):
        """Begin to answer, in the background."""

        threading.Thread(target=self.serve_forever, daemon=True, name="virusmapper-http").start()
        return self
