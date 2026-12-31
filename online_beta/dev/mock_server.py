"""A stand-in for the API, for working on the page. Not deployed, not secure.

    python online_beta/dev/mock_server.py            # http://127.0.0.1:8765
    python online_beta/dev/mock_server.py --fixtures # rebuild fixtures/ (needs BLAST+)

It serves web/ and answers the contract in online_beta/README.md. Uploads go to
a second port, so that they cross an origin as they do with S3. Nothing uploaded
is kept or searched: the answer is a stored result of the real command line tool
on the bundled test reads. The run name picks which: a name containing
"divergent" or "negative" gives that sample, anything else gives "positive".
"failed", "limit", "expired" and "paused" give those endings instead.
"""

import argparse
import datetime
import json
import mimetypes
import os
import re
import subprocess
import sys
import tempfile
import threading
import time
import uuid
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
WEB = os.path.join(os.path.dirname(HERE), "web")
FIXTURES = os.path.join(HERE, "fixtures")
SAMPLES = ("positive", "divergent", "negative")
MEGABYTE = 1024 * 1024
sys.path.insert(0, REPO)

RUNS = {}
SETTINGS = {"used": 7, "limit": 60, "queue": 3.0, "run": 5.0, "upload_origin": ""}


def make_fixtures():
    from virusmapper.core import report

    os.makedirs(FIXTURES, exist_ok=True)
    for sample in SAMPLES:
        reads = os.path.join(REPO, "testdata", "reads", "demo_%s_R%d.fastq.gz")
        with tempfile.TemporaryDirectory() as out:
            done = subprocess.run(
                [sys.executable, "-m", "virusmapper", "run", "--json",
                 "--r1", reads % (sample, 1), "--r2", reads % (sample, 2),
                 "--db", os.path.join(REPO, "testdata", "catalogue"), "--out", out],
                cwd=REPO, check=True, stdout=subprocess.PIPE)
        payload = json.loads(done.stdout)
        summary = {key: payload[key] for key in ("run", "catalogue", "flags", "viruses")}
        summary["viruses_total"] = len(payload["viruses"])
        summary["report_text"] = report.render_text_report(payload)
        path = os.path.join(FIXTURES, sample + ".json")
        with open(path, "w", encoding="utf-8") as handle:
            json.dump(summary, handle, indent=1)
            handle.write("\n")
        print(path)


def notices():
    from virusmapper.core import constraints

    return {
        "scope": constraints.SCOPE, "detection_meaning": constraints.DETECTION_MEANING,
        "confidence_is": constraints.CONFIDENCE_IS, "confirmation": constraints.CONFIRMATION,
        "no_performance_claim": constraints.NO_PERFORMANCE_CLAIM,
    }


def public(run, full=False):
    """The run as the API shows it, moved along by the clock."""

    if run["started"]:
        elapsed = time.time() - run["started"]
        if elapsed < SETTINGS["queue"]:
            run["state"] = "queued"
        elif elapsed < SETTINGS["queue"] + SETTINGS["run"]:
            run["state"] = "running"
        elif "failed" in run["label"].lower():
            run["state"] = "failed"
            run["message"] = "The reads file ends in the middle of a record."
        else:
            run["state"] = "finished"
    shown = {key: run[key] for key in (
        "id", "label", "catalogue", "created_at", "state", "message", "files")}
    if full and run["state"] == "finished":
        sample = next((name for name in SAMPLES if name in run["label"].lower()), "positive")
        with open(os.path.join(FIXTURES, sample + ".json"), encoding="utf-8") as handle:
            shown["result"] = json.load(handle)
        shown["downloads"] = [
            {"name": name, "size": len(shown["result"]["report_text"]),
             "url": "%s/results/%s" % (SETTINGS["upload_origin"], sample)}
            for name in ("results.zip", "report.txt")]
    return shown


class Quiet(BaseHTTPRequestHandler):
    protocol_version = "HTTP/1.1"

    def log_message(self, *_args):
        pass

    def send(self, status, body=b"", kind="application/json", headers=()):
        self.send_response(status)
        self.send_header("Content-Type", kind)
        self.send_header("Content-Length", str(len(body)))
        for name, value in headers:
            self.send_header(name, value)
        self.end_headers()
        self.wfile.write(body)

    def drain(self):
        """Read the request body in pieces and return its last one."""

        left, piece = int(self.headers.get("Content-Length") or 0), b""
        while left:
            piece = self.rfile.read(min(left, MEGABYTE))
            if not piece:
                break
            left -= len(piece)
        return piece


class Storage(Quiet):
    """Plays S3: takes a form POST from another origin and forgets it."""

    CORS = (("Access-Control-Allow-Origin", "*"),)

    def do_OPTIONS(self):
        self.send(204, headers=self.CORS)

    def do_POST(self):
        self.drain()
        self.send(204, headers=self.CORS)

    def do_GET(self):
        sample = self.path.rsplit("/", 1)[-1]
        if sample not in SAMPLES:
            return self.send(404)
        with open(os.path.join(FIXTURES, sample + ".json"), encoding="utf-8") as handle:
            text = json.load(handle)["report_text"]
        self.send(200, text.encode(), "text/plain; charset=utf-8",
                  [("Content-Disposition", 'attachment; filename="report.txt"')])


class Site(Quiet):
    def reply(self, status, value):
        self.send(status, json.dumps(value).encode(), headers=[("Cache-Control", "no-store")])

    def refuse(self, status, code, message):
        self.reply(status, {"error": {"code": code, "message": message}})

    def do_GET(self):
        path = self.path.split("?")[0]
        if path == "/api/session":
            today = datetime.date.today()
            following = (today.replace(day=1) + datetime.timedelta(days=32)).replace(day=1)
            return self.reply(200, {
                "email": "someone@example.org", "notices": notices(),
                "limits": {"max_total_bytes": 200 * MEGABYTE, "max_minutes": 60},
                "usage": {"used": SETTINGS["used"], "limit": SETTINGS["limit"],
                          "resets_on": following.isoformat()}})
        if path == "/api/runs":
            return self.reply(200, {"runs": [public(run) for run in reversed(RUNS.values())]})
        if path.startswith("/api/runs/"):
            run = RUNS.get(path.split("/")[3])
            if run is None:
                return self.refuse(404, "not_found", "There is no such run.")
            return self.reply(200, {"run": public(run, full=True)})
        name = "index.html" if path == "/" else path.lstrip("/")
        if not re.fullmatch(r"[a-z.-]+", name) or not os.path.isfile(os.path.join(WEB, name)):
            return self.refuse(404, "not_found", "There is no such page.")
        with open(os.path.join(WEB, name), "rb") as handle:
            body = handle.read()
        policy = ("default-src 'self'; connect-src 'self' %s; object-src 'none'; "
                  "base-uri 'none'; form-action 'self'; frame-ancestors 'none'"
                  % SETTINGS["upload_origin"])
        self.send(200, body, mimetypes.guess_type(name)[0] or "application/octet-stream",
                  [("Content-Security-Policy", policy), ("Cache-Control", "no-store")])

    def do_POST(self):
        body = self.drain()
        if self.headers.get("X-VirusMAPPER") != "1":
            return self.refuse(403, "bad_request", "The page's header is missing.")
        parts = self.path.strip("/").split("/")
        if len(parts) == 4 and parts[3] == "start" and parts[2] in RUNS:
            run = RUNS[parts[2]]
            run["started"], run["state"] = time.time(), "queued"
            return self.reply(202, {"run": public(run)})
        if parts != ["api", "runs"]:
            return self.refuse(404, "not_found", "There is no such run.")
        asked = json.loads(body)
        label = asked["label"].lower()
        if "limit" in label:
            return self.refuse(429, "month_full", "This month's runs are used up. "
                                                  "They start again on the first of next month.")
        if "paused" in label:
            return self.send(429, b'{"Message":"Rate Exceeded."}')
        if "expired" in label:
            return self.send(302, headers=[("Location", "https://login.example.org/")])
        run_id = uuid.uuid4().hex
        SETTINGS["used"] += 1
        RUNS[run_id] = {
            "id": run_id, "label": asked["label"], "catalogue": asked["catalogue"],
            "created_at": datetime.datetime.now(datetime.timezone.utc).isoformat(),
            "state": "uploading", "message": "", "files": asked["files"], "started": None}
        self.reply(201, {"run": public(RUNS[run_id]), "uploads": [
            {"role": item["role"], "url": SETTINGS["upload_origin"] + "/bucket",
             "fields": {"key": "uploads/%s/%s" % (run_id, item["role"]), "policy": "mock"}}
            for item in asked["files"]]})

    def do_DELETE(self):
        self.drain()
        RUNS.pop(self.path.rsplit("/", 1)[-1], None)
        self.send(204)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--port", type=int, default=8765)
    parser.add_argument("--used", type=int, default=7, help="runs already used this month")
    parser.add_argument("--fixtures", action="store_true", help="rebuild fixtures/ and stop")
    args = parser.parse_args()
    if args.fixtures:
        return make_fixtures()
    SETTINGS["used"] = args.used
    SETTINGS["upload_origin"] = "http://127.0.0.1:%d" % (args.port + 1)
    storage = ThreadingHTTPServer(("127.0.0.1", args.port + 1), Storage)
    threading.Thread(target=storage.serve_forever, daemon=True).start()
    print("http://127.0.0.1:%d" % args.port, flush=True)
    ThreadingHTTPServer(("127.0.0.1", args.port), Site).serve_forever()


if __name__ == "__main__":
    main()
