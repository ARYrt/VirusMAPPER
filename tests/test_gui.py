"""The optional window: what it searches, what it shows, and who may talk to it.

Two things went wrong in the first version of the window and both stay pinned
here. It searched one fixed database, the thesis version's two-record
demonstration set, with no way to choose another. And for a sample below the
species demarcation it said "1 virus(es) reported" and showed neither the
identity nor the flag, which is the one case where the reader most needs them.

The server tests need nothing. The run tests need BLAST+. The page test also
needs Node with Playwright, and skips without it unless VIRUSMAPPER_PAGE_TEST
is set, which CI does so that it cannot skip there by accident.
"""

import http.client
import io
import json
import os
import re
import shutil
import socket
import struct
import subprocess
import sys
import tempfile
import threading
import time
import unittest
from unittest import mock

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)

from virusmapper.core import constraints, ncbi_links, pipeline, report, tools  # noqa: E402
from virusmapper.core.tools import RunStopped  # noqa: E402
from virusmapper.gui import desktop, jobs, library, runs, server, window  # noqa: E402
from virusmapper.gui.credits import CREDITS  # noqa: E402

DEMO = os.path.join(REPO, "testdata", "catalogue")
READS = os.path.join(REPO, "testdata", "reads")
WEB = os.path.join(REPO, "virusmapper", "gui", "web")
HAS_BLAST = tools.find("blastn").available and tools.find("makeblastdb").available
FASTA = ">LAB_ONE\n%s\n>LAB_TWO\n%s\n" % ("ACGTTGCA" * 60, "GGATCCTA" * 60)


def web(name):
    with open(os.path.join(WEB, name), encoding="utf-8") as handle:
        return handle.read()


def reads(sample, mate):
    return os.path.join(READS, "demo_%s_R%d.fastq.gz" % (sample, mate))


class GuiTestCase(unittest.TestCase):
    """Every test gets its own data directory, never the person's."""

    def setUp(self):
        self.work = tempfile.mkdtemp(prefix="vm-gui-")
        self.addCleanup(shutil.rmtree, self.work, ignore_errors=True)
        patch = mock.patch.dict(os.environ, {"VIRUSMAPPER_HOME": self.work})
        patch.start()
        self.addCleanup(patch.stop)

    def file(self, name, text):
        path = os.path.join(self.work, name)
        with open(path, "w", encoding="utf-8", newline="\n") as handle:
            handle.write(text)
        return path

    def finish(self, runner, seconds=120):
        deadline = time.time() + seconds
        while runner.busy and time.time() < deadline:
            time.sleep(0.02)
        self.assertFalse(runner.busy, "the job did not finish")
        return runner.snapshot()


class LibraryTests(GuiTestCase):
    def test_the_demo_is_offered_from_a_writable_copy_and_labelled(self):
        entry = library.Library().entries()[0]
        self.assertEqual(entry["kind"], "demo")
        self.assertEqual(entry["records"], 5)
        self.assertIn("Not a screening database", entry["note"])
        self.assertTrue(entry["path"].startswith(self.work))

    def test_the_thesis_demonstration_set_is_never_offered(self):
        for entry in library.Library().entries():
            self.assertNotIn("viral_refseqs", entry["path"])

    def test_a_database_of_ones_own_is_added_and_remembered(self):
        mine = os.path.join(self.work, "my-viruses")
        shutil.copytree(DEMO, mine, ignore=shutil.ignore_patterns("sequences.n*"))
        with open(os.path.join(mine, "catalogue.json"), encoding="utf-8") as handle:
            document = json.load(handle)
        document.update(catalogue_id="potato-colombia-2026", catalogue_class="custom")
        self.file(os.path.join("my-viruses", "catalogue.json"), json.dumps(document))
        entry = library.Library().add(os.path.join(mine, "catalogue.json"))
        self.assertEqual((entry["name"], entry["kind"]), ("potato-colombia-2026", "custom"))
        again = library.Library()
        self.assertIn(mine, [item["path"] for item in again.entries()])
        again.forget(mine)
        self.assertNotIn(mine, [item["path"] for item in again.entries()])
        self.assertTrue(os.path.isfile(os.path.join(mine, "catalogue.json")))

    def test_databases_are_listed_by_name(self):
        found = library.Library()
        names = ["Tomato", "potato set 10", "Potato set 2", "2026 leaves"]
        paths = [os.path.join(self.work, str(number)) for number in range(len(names))]
        found._save(paths)
        found.ensure_demo = lambda: None
        found.describe = lambda path: {"name": names[paths.index(path)]}
        self.assertEqual([entry["name"] for entry in found.entries()],
                         ["2026 leaves", "Potato set 2", "potato set 10", "Tomato"])

    def test_a_database_that_has_gone_is_shown_as_broken_not_hidden(self):
        found = library.Library()
        found._save([os.path.join(self.work, "deleted")])
        self.assertIn("broken", [entry["kind"] for entry in found.entries()])

    def test_a_database_without_a_catalogue_asks_to_be_imported(self):
        table = self.file("old.tsv", "not looked at yet\n")
        with self.assertRaises(library.NeedsImport):
            library.Library().add(table)

    @unittest.skipUnless(HAS_BLAST, "BLAST+ is not installed")
    def test_building_and_importing_leave_a_database_ready_to_search(self):
        found = library.Library()
        built = found.create("Mi papa 2026", [self.file("lab.fasta", FASTA)],
                             description="two of ours", query="picked by hand")
        self.assertEqual(built["name"], "Mi-papa-2026")
        self.assertEqual((built["records"], built["index"]), (2, "current"))
        self.assertEqual(built["description"], "two of ours")
        with self.assertRaises(FileExistsError):
            found.create("Mi papa 2026", [self.file("lab.fasta", FASTA)])
        thesis = found.adopt("old", os.path.join(built["path"], "sequences"), thesis_test=True)
        self.assertEqual(thesis["kind"], "thesis_test")
        self.assertIn("not an audited reference catalogue", thesis["note"])


class ServerTests(GuiTestCase):
    def setUp(self):
        super().setUp()
        self.application = server.Application(output_root=os.path.join(self.work, "out"))
        self.server = server.Server(self.application).start()
        self.addCleanup(self.server.server_close)
        self.addCleanup(self.server.shutdown)

    def ask(self, method, path, body=None, token=None, host=None):
        connection = http.client.HTTPConnection("127.0.0.1", self.server.server_address[1])
        self.addCleanup(connection.close)
        headers = {"X-VirusMAPPER-Token": self.application.token if token is None else token}
        if host:
            headers["Host"] = host
        connection.request(method, path, json.dumps(body or {}), headers)
        reply = connection.getresponse()
        return reply.status, reply.read(), reply

    def test_it_listens_on_this_computer_only(self):
        self.assertEqual(self.server.server_address[0], "127.0.0.1")

    def test_a_call_needs_the_token(self):
        for token in ("", "wrong", "ñ".encode("utf-8").decode("latin-1")):
            self.assertEqual(self.ask("POST", "/api/state", token=token)[0], 403)
        self.assertEqual(self.ask("POST", "/api/state")[0], 200)

    def test_another_host_name_is_refused(self):
        """A page elsewhere that resolves its own name to 127.0.0.1."""

        self.assertEqual(self.ask("POST", "/api/state", host="evil.example:80")[0], 403)
        self.assertEqual(self.ask("GET", "/", host="evil.example")[0], 403)

    def test_only_a_search_this_program_carries_is_opened(self):
        with mock.patch.object(server.webbrowser, "open") as browser:
            status = self.ask("POST", "/api/ncbi-open", {"id": "https://x.example"})[0]
            self.assertEqual(status, 400)
            browser.assert_not_called()

    def test_a_run_is_known_by_its_manifest_and_not_by_its_name(self):
        for name, wanted in (("run_abc", True), ("results-TEST-any-name", True), ("mine", False)):
            folder = os.path.join(self.application.output_root, name)
            os.makedirs(folder)
            if wanted:
                with open(os.path.join(folder, "run_manifest.json"), "w") as handle:
                    handle.write("{}")
            self.assertEqual(runs.inside(folder, [self.application.output_root]), wanted)
            status = self.ask("POST", "/api/consolidate", {"directories": [folder] * 2})[0]
            if not wanted:
                self.assertEqual(status, 400)

    def test_only_the_page_folder_is_served(self):
        self.assertEqual(self.ask("GET", "/")[0], 200)
        for path in ("/../server.py", "/%2e%2e/server.py", "/..%2fserver.py",
                     "/%2fetc%2fpasswd", "/loader"):
            self.assertEqual(self.ask("GET", path)[0], 404, path)

    def test_the_page_may_load_nothing_from_elsewhere(self):
        policy = self.ask("GET", "/")[2].getheader("Content-Security-Policy")
        self.assertIn("default-src 'self'", policy)
        for name in ("index.html", "app.css", "app.js"):
            found = set(re.findall(r"https?://[^\s\"')]+", web(name)))
            self.assertLessEqual(found, {"http://www.w3.org/2000/svg"}, name)

    def test_a_failure_reaches_the_page_as_text(self):
        status, body, _reply = self.ask("POST", "/api/inspect", {"path": "/nowhere.fastq"})
        self.assertEqual(status, 400)
        self.assertIn("no such file", json.loads(body)["error"])

    def test_only_run_folders_can_be_read(self):
        for directory in (self.work, os.path.join(self.work, "out"), REPO):
            status, _body, _reply = self.ask("POST", "/api/result", {"directory": directory})
            self.assertEqual(status, 400, directory)

    def test_the_mate_is_found_beside_a_reads_file(self):
        first = self.application.api_inspect({"path": reads("positive", 1)})
        self.assertEqual(first["mate"], {"path": reads("positive", 2), "is_first": False})
        second = self.application.api_inspect({"path": reads("positive", 2)})
        self.assertEqual(second["mate"], {"path": reads("positive", 1), "is_first": True})

    def test_the_same_file_twice_is_refused(self):
        with self.assertRaisesRegex(ValueError, "same file"):
            self.application.api_run(
                {"r1": reads("positive", 1), "r2": reads("positive", 1), "database": DEMO})


class WordingTests(unittest.TestCase):
    def test_the_window_has_one_name(self):
        """VirusMAPPER 2.0 as a title or label. In a sentence it stays VirusMAPPER."""

        self.assertEqual(window.TITLE, "VirusMAPPER 2.0")
        self.assertIn("<title>%s</title>" % window.TITLE, web("index.html"))
        self.assertIn("<b>%s</b>" % window.TITLE, web("index.html"))
        self.assertIn('"Welcome to %s"' % window.TITLE, web("welcome.js"))
        self.assertIn('el("h2", {}, "%s")' % window.TITLE, web("app.js"))

    def test_the_holders_in_about_are_the_ones_in_the_licence(self):
        with open(os.path.join(REPO, "LICENSE"), encoding="utf-8") as handle:
            licence = handle.read()
        held = [line.split(") ", 1)[1].split(" ", 1) for line in licence.splitlines()
                if line.startswith("Copyright (c)")]
        self.assertEqual(CREDITS["copyright"],
                         ["Copyright %s, %s" % (year, holder) for year, holder in held])

    def test_the_notice_on_every_screen_is_the_shared_wording(self):
        page = " ".join(re.sub(r"<[^>]+>", "", web("index.html")).split())
        self.assertIn(constraints.SCOPE, page)
        self.assertIn(constraints.CONFIRMATION, page)

    def test_the_page_makes_no_infection_claim(self):
        for name in ("index.html", "app.js", "files.js", "reader.js", "welcome.js"):
            text = web(name).lower()
            for word in ("infected", "diagnosed", "virus-free", "virus(es)"):
                self.assertNotIn(word, text, name)
            for line in text.splitlines():
                if "infection" in line and not line.strip().startswith(("/*", "//")):
                    self.assertIn("not a probability of infection", line)

    def test_the_status_line_counts_what_is_below_the_demarcation(self):
        payload = {"viruses": [{"call": "weak", "identity": {
            "mean_percent": 86.2, "below_species_demarcation": True}}], "flags": []}
        line = report.status_line(payload)
        self.assertIn("1 below the species demarcation", line)
        self.assertNotIn("infect", line.lower())

    def test_the_engine_never_imports_the_window(self):
        folder = os.path.join(REPO, "virusmapper", "core")
        for name in os.listdir(folder):
            if name.endswith(".py"):
                with open(os.path.join(folder, name), encoding="utf-8") as handle:
                    self.assertNotRegex(handle.read(), r"(?m)^\s*(from|import) virusmapper\.gui")


class OpeningTests(GuiTestCase):
    def test_starting_does_not_ask_the_network_for_a_name(self):
        with mock.patch("socket.getfqdn", side_effect=AssertionError("asked the network")):
            server.Server(server.Application()).server_close()

    def test_a_dropped_connection_prints_nothing_and_a_real_error_does(self):
        running = server.Server(server.Application())
        self.addCleanup(running.server_close)
        for error, printed in ((ConnectionResetError(54, "reset"), False),
                               (BrokenPipeError(32, "pipe"), False),
                               (ValueError("a real fault"), True)):
            with mock.patch("sys.stderr", io.StringIO()) as terminal:
                try:
                    raise error
                except Exception:
                    running.handle_error(None, ("127.0.0.1", 1))
            self.assertEqual("Traceback" in terminal.getvalue(), printed, repr(error))
            self.assertEqual(bool(terminal.getvalue()), printed, repr(error))

    def test_the_server_goes_on_after_a_browser_resets_a_connection(self):
        running = server.Server(server.Application()).start()
        self.addCleanup(running.server_close)
        self.addCleanup(running.shutdown)
        with mock.patch("sys.stderr", io.StringIO()) as terminal:
            with mock.patch.object(running, "shutdown_request",
                                   side_effect=running.shutdown_request) as ended:
                browser = socket.create_connection(running.server_address)
                # Closed this way, the system sends a reset and not a goodbye.
                browser.setsockopt(socket.SOL_SOCKET, socket.SO_LINGER, struct.pack(
                    "hh" if sys.platform == "win32" else "ii", 1, 0))
                browser.sendall(b"GET / HT")
                browser.close()
                deadline = time.monotonic() + 10
                while not ended.called and time.monotonic() < deadline:
                    time.sleep(0.02)
                self.assertTrue(ended.called)
            again = http.client.HTTPConnection(*running.server_address, timeout=10)
            self.addCleanup(again.close)
            again.request("GET", "/")
            self.assertEqual(again.getresponse().status, 200)
        self.assertEqual(terminal.getvalue(), "")

    def test_it_falls_back_when_there_is_no_native_window(self):
        with mock.patch.dict(sys.modules, {"webview": None}), \
                mock.patch.object(window.desktop, "app_browser", return_value=None), \
                mock.patch.object(window, "_browser_tab") as tab:
            self.assertEqual(window.open_window(), 0)
            self.assertEqual(tab.call_count, 1)
            self.assertEqual(window.open_window(mode="window"), 1)
            self.assertEqual(tab.call_count, 1)

    def test_quit_ends_the_window_and_the_program(self):
        application = server.Application()
        browser = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(60)"])
        self.addCleanup(browser.wait)
        self.addCleanup(browser.kill)
        waiting = mock.patch.object(browser, "wait", side_effect=subprocess.TimeoutExpired("", 3))
        self.assertEqual(application.api_quit({}), {})
        with waiting:
            window._until_it_ends(application, browser)
        self.assertIsNotNone(browser.wait(10), "the window outlived Quit")
        window._until_the_page_leaves(application)

    def test_on_a_mac_the_browser_ends_with_its_window(self):
        for system, ends in (("Darwin", True), ("Linux", False)):
            application, browser = server.Application(), mock.MagicMock()
            application.left_at = time.monotonic() - 60
            browser.poll.side_effect = [None, None, None, 0, 0]
            browser.wait.side_effect = subprocess.TimeoutExpired("", 3)
            with mock.patch.object(window.platform, "system", return_value=system):
                window._until_it_ends(application, browser)
            self.assertEqual(browser.terminate.called, ends, system)

    def test_a_mac_opens_the_browser_another_way_when_the_dock_program_fails(self):
        application, tried = server.Application(), []

        def one(_application, start, _command):
            """Fail with the first way of starting, and note both."""

            tried.append(start)
            return len(tried) > 1

        with mock.patch.object(window.platform, "system", return_value="Darwin"), \
                mock.patch.object(window.desktop, "app_browser", return_value="/browser"), \
                mock.patch.object(window, "_one_browser", side_effect=one):
            self.assertTrue(window._app_mode(application, "http://127.0.0.1/"))
        self.assertEqual(tried, [window.icons.DockProgram, subprocess.Popen])

    def test_a_browser_that_shows_nothing_is_ended_and_left(self):
        application, browser = server.Application(), mock.MagicMock()
        browser.poll.return_value = None
        with mock.patch.object(window, "ARRIVAL_SECONDS", 0.3), \
                mock.patch.object(window.icons, "DockProgram", return_value=browser) as start:
            self.assertFalse(window._one_browser(application, start, ["/browser"]))
            self.assertTrue(browser.kill.called)
            application.arrived.set()
            self.assertTrue(window._the_page_arrives(application, browser))

    def test_the_x_is_held_back_only_while_something_runs(self):
        application, shown = server.Application(), mock.MagicMock()
        handlers = []
        shown.events.closing.__iadd__.side_effect = lambda one: handlers.append(one)
        asked = threading.Event()
        shown.evaluate_js.side_effect = lambda _text: asked.set()
        gone = threading.Event()
        shown.destroy.side_effect = gone.set
        window._ask_before_closing(application, shown)
        self.assertTrue(handlers[0](), "an idle window did not close")
        with mock.patch.object(type(application.runner), "busy", True):
            self.assertFalse(handlers[0]())
            self.assertTrue(asked.wait(5), "the question was not shown")
            application.api_quit({})
            self.assertTrue(handlers[0]())
        self.assertTrue(gone.wait(5), "Quit left the window open")


@unittest.skipUnless(HAS_BLAST, "BLAST+ is not installed")
class RunTests(GuiTestCase):
    def setUp(self):
        super().setUp()
        self.runner = jobs.Runner(library.Library())
        self.demo = self.runner.library.entries()[0]["path"]
        self.out = os.path.join(self.work, "out")

    def start(self, sample, **options):
        self.runner.start_run(
            reads(sample, 1), reads(sample, 2), self.demo, self.out, **options)

    def test_the_divergent_sample_keeps_call_identity_and_flag_together(self):
        """The regression: this used to read "1 virus(es) reported"."""

        self.start("divergent")
        job = self.finish(self.runner)
        self.assertEqual(job["state"], "done", job["detail"])
        self.assertTrue(all(step["done"] for step in job["stages"]))
        loaded = runs.load(job["result"]["directory"])
        record = loaded["payload"]["viruses"][0]
        self.assertEqual(record["call"], "weak")
        self.assertIn("NOT of Potato virus Y", record["note"])
        call = runs.history([self.out])[0]["calls"]["weak"]
        self.assertEqual(call["count"], 1)
        self.assertAlmostEqual(call["identity"][0], record["identity"]["mean_percent"])
        self.assertIn("ref_below_species_demarcation", call["flags"])

    def test_reads_that_fit_two_references_are_said_in_the_words_of_the_report(self):
        self.start("positive")
        directory = self.finish(self.runner)["result"]["directory"]
        self.assertIsNone(runs.load(directory)["payload"]["viruses"][0]["tied_note"])
        path = runs._results_file(directory)
        with open(path, encoding="utf-8") as handle:
            payload = json.load(handle)
        payload["viruses"][0]["reads"]["tied"] = 7
        payload["viruses"][0]["tied_with"] = ["NC_000001.1"]
        with open(path, "w", encoding="utf-8") as handle:
            json.dump(payload, handle)
        record = runs.load(directory)["payload"]["viruses"][0]
        self.assertEqual(record["tied_note"], report.tied_note(record))
        self.assertIn("fit another reference equally well (NC_000001.1)", record["tied_note"])

    def test_the_drawn_depth_agrees_with_the_engine(self):
        result = pipeline.run(r1=reads("positive", 1), r2=reads("positive", 2),
                              database=self.demo, output_root=self.out)
        for accession, depth in result.depth.items():
            drawn = runs.depth_profile(result.directory, accession, len(depth), bins=100)
            self.assertEqual(len(drawn["depth"]), 100)
            engine = sum(depth) / len(depth)
            self.assertAlmostEqual(sum(drawn["depth"]) / 100, engine, delta=0.02 * engine)

    def test_a_joint_report_on_white_joins_the_folder_of_the_dark_one(self):
        chosen = [pipeline.run(r1=reads(name, 1), r2=reads(name, 2), database=self.demo,
                               output_root=self.out).directory
                  for name in ("positive", "negative")]
        application = server.Application(output_root=self.out)
        with self.assertRaisesRegex(ValueError, "no longer at hand"):
            application.api_consolidated_open({"print": True})
        application.api_consolidate({"directories": chosen})
        job = self.finish(application.runner)
        self.assertEqual(job["state"], "done", job["detail"])
        made = job["result"]
        before = {name: self.content(made["directory"], name)
                  for name in os.listdir(made["directory"])}
        beside = sorted(os.listdir(self.out))
        light = os.path.join(made["directory"], "consolidated_report_light.pdf")

        results = runs._results_file(chosen[0])
        original = self.content(results)
        with open(results, "ab") as handle:
            handle.write(b"\n")
        with mock.patch.object(server.desktop, "open_file") as opener:
            with self.assertRaisesRegex(ValueError, "changed since"):
                application.api_consolidated_open({"print": True})
            opener.assert_not_called()
            self.assertEqual(sorted(os.listdir(made["directory"])), sorted(before))
            with open(results, "wb") as handle:
                handle.write(original)
            application.api_consolidated_open({"print": True})
            # Asked again, it opens the file already there.
            with mock.patch.object(runs.pdfreport, "write_consolidated") as writer:
                application.api_consolidated_open({"print": True})
                writer.assert_not_called()
            self.assertEqual(opener.call_args_list, [mock.call(light)] * 2)
        self.assertEqual(self.content(light)[:5], b"%PDF-")
        self.assertNotEqual(self.content(light), before["consolidated_report.pdf"])
        self.assertEqual(sorted(os.listdir(made["directory"])),
                         sorted([*before, os.path.basename(light)]))
        for name, content in before.items():
            self.assertEqual(self.content(made["directory"], name), content, name)
        self.assertEqual(sorted(os.listdir(self.out)), beside)

    @staticmethod
    def content(*parts):
        with open(os.path.join(*parts), "rb") as handle:
            return handle.read()

    def test_only_one_job_runs_at_a_time(self):
        self.start("positive")
        with self.assertRaises(jobs.Busy):
            self.start("negative")
        self.finish(self.runner)

    def several(self, number):
        """The demo database, and copies of it at other places."""

        source = os.path.dirname(self.demo)
        copies = []
        for index in range(number):
            target = os.path.join(self.work, "copy%d" % index)
            shutil.copytree(source, target)
            copies.append(os.path.join(target, os.path.basename(self.demo)))
        return copies

    def test_two_and_four_databases_are_separate_runs_and_one_report(self):
        application = server.Application(output_root=self.out)
        single = pipeline.run(r1=reads("positive", 1), r2=reads("positive", 2),
                              database=self.demo, output_root=self.out).directory
        expected = runs.load(single)["payload"]["viruses"]
        for number in (2, 4):
            chosen = self.several(4)[:number]
            application.api_run({"r1": reads("positive", 1), "r2": reads("positive", 2),
                                 "databases": chosen, "output_root": self.out})
            job = self.finish(application.runner)
            self.assertEqual(job["state"], "done", job["detail"])
            self.assertEqual((job["part"], job["parts"]), (number, number))
            made = job["result"]["runs"]
            self.assertEqual([run["database"] for run in made], chosen)
            self.assertEqual(len({run["directory"] for run in made}), number)
            for run in made:
                # Searched alone, so the figures are those of a run started alone.
                self.assertEqual(runs.load(run["directory"])["payload"]["viruses"], expected)
            with open(os.path.join(job["result"]["report"]["directory"],
                                   "consolidated.json"), encoding="utf-8") as handle:
                self.assertEqual(len(json.load(handle)["runs"]), number)
            with mock.patch.object(server.desktop, "open_file") as opener:
                application.api_consolidated_open({})
                opener.assert_called_once_with(job["result"]["report"]["pdf"])
            for index in range(4):
                shutil.rmtree(os.path.join(self.work, "copy%d" % index))

    def test_one_database_makes_no_joint_report(self):
        application = server.Application(output_root=self.out)
        application.api_run({"r1": reads("negative", 1), "databases": [self.demo],
                             "output_root": self.out})
        job = self.finish(application.runner)
        self.assertEqual(job["state"], "done", job["detail"])
        self.assertEqual(len(job["result"]["runs"]), 1)
        self.assertNotIn("report", job["result"])
        with self.assertRaisesRegex(ValueError, "no longer at hand"):
            application.api_consolidated_open({})

    def test_the_same_database_twice_or_a_fifth_is_refused(self):
        application = server.Application(output_root=self.out)
        for chosen, words in (([self.demo] * 2, "twice"), (list("abcde"), "at most 4")):
            with self.assertRaisesRegex(ValueError, words):
                application.api_run({"r1": reads("negative", 1), "databases": chosen,
                                     "output_root": self.out})

    def test_a_second_database_that_fails_is_named_and_the_first_result_stays(self):
        self.runner.start_run(reads("negative", 1), None,
                              [self.demo, os.path.join(self.work, "none")], self.out)
        job = self.finish(self.runner)
        self.assertEqual(job["state"], "failed")
        self.assertIn("Database 2 of 2", job["error"])
        self.assertIn("in History", job["error"])
        self.assertIn("completed", [run["status"] for run in runs.history([self.out])])

    def test_a_stopped_run_is_recorded_as_cancelled(self):
        self.start("positive")
        self.runner.stop()
        self.assertEqual(self.finish(self.runner)["state"], "stopped")
        self.assertEqual(runs.history([self.out])[0]["status"], "cancelled")

    def test_a_failed_run_says_why(self):
        self.runner.start_run(self.file("bad.fastq", "not a read\n" * 4), None, self.demo, self.out)
        job = self.finish(self.runner)
        self.assertEqual(job["state"], "failed")
        self.assertIn("malformed FASTQ", job["error"])


class StopTests(unittest.TestCase):
    def test_a_long_tool_is_killed_when_asked(self):
        started = time.time()
        with self.assertRaises(RunStopped):
            tools.execute([sys.executable, "-c", "import time; time.sleep(60)"],
                          stop=lambda: True)
        self.assertLess(time.time() - started, 10)

    def test_a_tool_that_finishes_returns_its_output(self):
        done = tools.execute([sys.executable, "-c", "print('x' * 200000)"], stop=lambda: False)
        self.assertEqual((done.returncode, len(done.stdout.strip())), (0, 200000))


class WorkflowDiagramTests(unittest.TestCase):
    """The diagram in About is drawn by hand, so it has to be held to the program."""

    def test_it_names_the_steps_the_program_shows(self):
        diagram = web("workflow.svg")
        steps = re.search(r"const STEPS = \{(.*?)\};", web("app.js")).group(1)
        for name in re.findall(r'"([^"]+)"', steps):
            self.assertIn(">%s<" % name, diagram)
        self.assertIn("EPPO PM 7/151", diagram)
        self.assertNotRegex(diagram, r"https?://(?!www\.w3\.org)")


class RevealTests(unittest.TestCase):
    """"Open folder" has to end with the folder in front of the window."""

    def test_linux_tells_the_file_manager_when_it_was_asked(self):
        with mock.patch.object(desktop.shutil, "which", return_value="/usr/bin/x"), \
                mock.patch.object(desktop.subprocess, "run") as run, \
                mock.patch.object(desktop.subprocess, "Popen") as opener:
            run.return_value.returncode = 0
            desktop._show_on_linux(os.path.abspath("a folder"))
            argv = run.call_args[0][0]
            self.assertIn("org.freedesktop.FileManager1.ShowFolders", argv)
            self.assertIn("a%20folder", argv[-2])
            self.assertRegex(argv[-1], r"^string:.+_TIME\d+$")
            opener.assert_not_called()
            run.return_value.returncode = 1
            desktop._show_on_linux(os.path.abspath("a folder"))
            self.assertRegex(opener.call_args[1]["env"]["DESKTOP_STARTUP_ID"], r"_TIME\d+$")

    # These two open a real folder on the screen, so only on a build machine.

    @unittest.skipUnless(os.environ.get("CI") and sys.platform == "win32", "opens a window")
    def test_windows_puts_the_folder_above_another_window(self):
        import ctypes
        other = subprocess.Popen(
            [sys.executable, "-c", "import tkinter as t; r=t.Tk(); r.title('vm-in-front');"
             "r.geometry('900x700+0+0'); r.lift(); r.focus_force(); r.mainloop()"])
        self.addCleanup(other.wait)
        self.addCleanup(other.kill)
        user32 = ctypes.WinDLL("user32")
        user32.GetTopWindow.restype = user32.GetWindow.restype = ctypes.c_void_p
        user32.GetWindow.argtypes = [ctypes.c_void_p, ctypes.c_uint]
        user32.GetWindowTextW.argtypes = [ctypes.c_void_p, ctypes.c_wchar_p, ctypes.c_int]
        folder = tempfile.mkdtemp(prefix="vm-folder-")

        def order():
            titles, handle = [], user32.GetTopWindow(None)
            while handle:
                text = ctypes.create_unicode_buffer(300)
                user32.GetWindowTextW(handle, text, 300)
                titles.append(text.value)
                handle = user32.GetWindow(handle, 2)
            mine = [i for i, t in enumerate(titles) if os.path.basename(folder) in t]
            front = [i for i, t in enumerate(titles) if t == "vm-in-front"]
            return mine, front

        self.wait_for(lambda: order()[1], "the other window did not open")
        desktop.reveal(folder)
        self.wait_for(lambda: order()[0] and order()[0][0] < order()[1][0],
                      "the folder stayed behind the other window")

    @unittest.skipUnless(os.environ.get("CI") and sys.platform == "darwin", "opens a window")
    def test_macos_brings_finder_forward(self):
        def front():
            asn = subprocess.run(["lsappinfo", "front"], capture_output=True, text=True,
                                 check=False).stdout.strip()
            return subprocess.run(["lsappinfo", "info", "-only", "name", asn],
                                  capture_output=True, text=True, check=False).stdout

        subprocess.run(["open", "-a", "TextEdit"], check=True)
        self.addCleanup(subprocess.run, ["pkill", "-x", "TextEdit"], check=False)
        self.wait_for(lambda: "TextEdit" in front(), "the other program did not open")
        desktop.reveal(tempfile.mkdtemp(prefix="vm-folder-"))
        self.wait_for(lambda: "Finder" in front(), "Finder stayed behind")

    def wait_for(self, condition, message, seconds=30):
        deadline = time.monotonic() + seconds
        while time.monotonic() < deadline:
            if condition():
                return
            time.sleep(0.2)
        self.fail(message)


def playwright_ready():
    node = shutil.which("node")
    return node is not None and subprocess.run(
        [node, "-e", "require('playwright')"], cwd=REPO, capture_output=True, check=False
    ).returncode == 0


@unittest.skipUnless(HAS_BLAST or os.environ.get("VIRUSMAPPER_PAGE_TEST"),
                     "BLAST+ is not installed")
class PageTests(GuiTestCase):
    def test_the_page_in_a_real_browser(self):
        if not os.environ.get("VIRUSMAPPER_PAGE_TEST") and not playwright_ready():
            self.skipTest("Node with Playwright is not installed")
        # What the page asks this computer to open is noted and not opened.
        opened = []
        for target, name in ((server.desktop, "open_file"), (server.webbrowser, "open"),
                             (server.desktop, "reveal")):
            patch = mock.patch.object(target, name, side_effect=opened.append)
            patch.start()
            self.addCleanup(patch.stop)
        served = server.Server(
            server.Application(output_root=os.path.join(self.work, "out"))).start()
        self.addCleanup(served.server_close)
        self.addCleanup(served.shutdown)
        argv = ["node", os.path.join(REPO, "tests", "page", "check_page.js"), served.url]
        shots = os.environ.get("VIRUSMAPPER_PAGE_SHOTS")
        if shots:
            os.makedirs(shots, exist_ok=True)
            argv.append(shots)
        done = subprocess.run(argv, cwd=REPO, capture_output=True, text=True,
                              encoding="utf-8", timeout=180, check=False)
        self.assertEqual(done.returncode, 0, done.stdout + done.stderr)
        over_one, over_three, mail, together, white, single, printable, search, folder = opened
        self.assertTrue(over_one.endswith("_report.pdf"), over_one)
        self.assertTrue(over_three.endswith("consolidated_report.pdf"), over_three)
        self.assertTrue(printable.endswith("_report_light.pdf"), printable)
        self.assertEqual(white, os.path.join(os.path.dirname(together),
                                             "consolidated_report_light.pdf"))
        self.assertTrue(mail.startswith("mailto:"), mail)
        self.addCleanup(shutil.rmtree, folder, True)
        for path in (together, white, single):
            with open(path, "rb") as handle:
                self.assertEqual(handle.read(5), b"%PDF-")
        self.assertEqual(search, ncbi_links.PRESETS[0]["url"])


if __name__ == "__main__":
    unittest.main()
