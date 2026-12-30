"""The function behind the page: it serves the page and answers the API.

The contract is in ``online_beta/README.md``. Three things are deliberate:

* Every path, the page's own files included, needs a verified invited identity.
* A run is counted against the month before any upload is signed. The count is
  what keeps the spending below its ceiling, so it is taken first and is never
  given back, not even when a run is deleted.
* Reads go from the browser to S3 and never pass through here. Addresses and
  file names are not written to the log.
"""

import base64
import datetime
import json
import os
import re
import secrets
import time

import access

try:
    import constraints  # put beside this file by the packaging
except ImportError:
    from virusmapper.core import constraints

HERE = os.path.dirname(os.path.abspath(__file__))

UPLOAD_SECONDS = 3600
DOWNLOAD_SECONDS = 600
RECORD_SECONDS = 3 * 86400
MONTH_SECONDS = 100 * 86400
#: A run marked as submitted with no job to show for it after this long is lost.
SUBMIT_GRACE = 300
MAX_BODY = 16384
UNFINISHED = ("uploading", "queued", "running")
RESULT_FILES = ("report.txt", "results.zip")

READ_NAMES = (".fastq", ".fq")
REFERENCE_NAMES = (".fasta", ".fa", ".fna", ".fas", ".ffn", ".gb", ".gbk", ".gbff",
                   ".genbank", ".seq", ".txt")

TYPES = {
    ".html": "text/html; charset=utf-8", ".css": "text/css; charset=utf-8",
    ".js": "text/javascript; charset=utf-8", ".json": "application/json",
    ".svg": "image/svg+xml", ".png": "image/png", ".ico": "image/x-icon",
    ".woff2": "font/woff2", ".txt": "text/plain; charset=utf-8",
}


class Problem(Exception):
    """An answer other than success, with a sentence for the person."""

    def __init__(self, status, code, message):
        super().__init__(code)
        self.status, self.code, self.message = status, code, message


def _code_of(error):
    """The AWS error code, or ``None`` when it is not an answer from AWS."""

    response = getattr(error, "response", None)
    return response.get("Error", {}).get("Code") if isinstance(response, dict) else None


MISSING = ("404", "NoSuchKey", "NotFound", "403", "AccessDenied", "Forbidden")
CONDITION = "ConditionalCheckFailedException"


def _log(event, **fields):
    print(json.dumps(dict(fields, event=event), sort_keys=True))


def _iso(seconds):
    return datetime.datetime.fromtimestamp(
        int(seconds), datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _clean(text, limit):
    return "".join(c for c in text if c.isprintable()).strip()[:limit]


def _number(value):
    return isinstance(value, int) and not isinstance(value, bool)


class Service:
    def __init__(self, env, s3, dynamodb, batch, gate, clock=time.time, web=None):
        self.bucket = env["BUCKET"]
        self.table = env["TABLE"]
        self.queue = env["JOB_QUEUE"]
        self.definition = env["JOB_DEFINITION"]
        self.runs_per_month = int(env["RUNS_PER_MONTH"])
        self.max_total = int(env["MAX_TOTAL_BYTES"])
        self.max_minutes = int(env["MAX_MINUTES"])
        self.region = env.get("AWS_REGION", "us-east-1")
        self.s3, self.db, self.batch = s3, dynamodb, batch
        self.gate, self.clock = gate, clock
        self.static = _static_files(web)

    # -- requests ---------------------------------------------------------

    def handle(self, event):
        http = event.get("requestContext", {}).get("http", {})
        method = http.get("method", "GET").upper()
        path = event.get("rawPath") or "/"
        headers = {k.lower(): v for k, v in (event.get("headers") or {}).items()}
        try:
            try:
                email = self.gate.admit(headers.get(access.HEADER))
            except access.Refused as refusal:
                _log("refused", reason=refusal.reason)
                if refusal.reason == "not_invited":
                    raise Problem(403, "not_invited", "This address is not on the invite "
                                  "list for the beta.") from refusal
                raise Problem(403, "sign_in", "Sign in again: open the page's usual "
                              "address and enter your e-mail.") from refusal
            except access.Unavailable as error:
                _log("keys_unavailable")
                raise Problem(503, "sign_in_unavailable", "The sign-in could not be checked "
                              "just now. Try again in a minute.") from error
            if path.startswith("/api/"):
                return self._api(method, path, headers, event, email)
            return self._page(method, path)
        except Problem as problem:
            return self._json(problem.status, {
                "error": {"code": problem.code, "message": problem.message}})
        except Exception as error:
            # The type and AWS's code only: a message could quote a file name.
            _log("error", kind=type(error).__name__, aws=_code_of(error))
            return self._json(500, {"error": {
                "code": "internal", "message": "Something went wrong on our side. "
                "Try again, and tell Ary if it keeps happening."}})

    def _api(self, method, path, headers, event, email):
        if method in ("POST", "DELETE") and headers.get("x-virusmapper") != "1":
            raise Problem(403, "missing_header", "This request did not come from the page.")
        if path == "/api/session" and method == "GET":
            return self._json(200, self.session(email))
        if path == "/api/runs" and method == "GET":
            return self._json(200, {"runs": self.list_runs(email)})
        if path == "/api/runs" and method == "POST":
            return self._json(201, self.create(email, _body(event)))
        match = re.match(r"^/api/runs/([0-9a-f]{32})(/start)?$", path)
        if match:
            run_id, start = match.groups()
            if start and method == "POST":
                return self._json(202, {"run": self.start(email, run_id)})
            if not start and method == "GET":
                return self._json(200, {"run": self.show(email, run_id)})
            if not start and method == "DELETE":
                self.delete(email, run_id)
                return self._answer(204, "", None)
        raise Problem(404, "not_found", "There is nothing at this address.")

    def _page(self, method, path):
        if method not in ("GET", "HEAD"):
            raise Problem(405, "method", "This address can only be read.")
        # A lookup among the files that exist, so no path can climb out.
        found = self.static.get("/index.html" if path == "/" else path)
        if found is None:
            raise Problem(404, "not_found", "There is nothing at this address.")
        with open(found, "rb") as handle:
            data = handle.read()
        kind = TYPES.get(os.path.splitext(found)[1].lower(), "application/octet-stream")
        return self._answer(200, data, kind, cache="private, no-cache")

    def _json(self, status, value):
        return self._answer(status, json.dumps(value), "application/json")

    def _answer(self, status, body, kind, cache="no-store"):
        headers = {
            "Cache-Control": cache,
            "Content-Security-Policy": "; ".join((
                "default-src 'none'", "script-src 'self'", "style-src 'self'",
                "img-src 'self' data:", "font-src 'self'",
                "connect-src 'self' https://%s.s3.%s.amazonaws.com" % (self.bucket, self.region),
                "form-action 'none'", "base-uri 'none'", "frame-ancestors 'none'")),
            "Cross-Origin-Opener-Policy": "same-origin",
            "Cross-Origin-Resource-Policy": "same-origin",
            "Permissions-Policy": "camera=(), geolocation=(), microphone=()",
            "Referrer-Policy": "no-referrer",
            "Strict-Transport-Security": "max-age=31536000",
            "X-Content-Type-Options": "nosniff",
            "X-Frame-Options": "DENY",
            "X-Robots-Tag": "noindex, nofollow",
        }
        if kind:
            headers["Content-Type"] = kind
        binary = isinstance(body, bytes)
        return {"statusCode": status, "headers": headers, "isBase64Encoded": binary,
                "body": base64.b64encode(body).decode("ascii") if binary else body}

    # -- operations -------------------------------------------------------

    def session(self, email):
        now = datetime.datetime.fromtimestamp(self.clock(), datetime.timezone.utc)
        following = (now.replace(day=1) + datetime.timedelta(days=32)).replace(day=1)
        item = self.db.get_item(TableName=self.table, Key={"pk": {"S": self._month()}},
                                ConsistentRead=True).get("Item", {})
        return {
            "email": email,
            "notices": {
                "scope": constraints.SCOPE,
                "detection_meaning": constraints.DETECTION_MEANING,
                "confidence_is": constraints.CONFIDENCE_IS,
                "confirmation": constraints.CONFIRMATION,
                "no_performance_claim": constraints.NO_PERFORMANCE_CLAIM,
            },
            "limits": {"max_total_bytes": self.max_total, "max_minutes": self.max_minutes},
            "usage": {"used": int(item.get("used", {}).get("N", 0)),
                      "limit": self.runs_per_month,
                      "resets_on": following.date().isoformat()},
        }

    def create(self, email, body):
        label, catalogue, files = self._validate(body)
        if any(run["state"] in UNFINISHED for run in self.list_runs(email)):
            raise Problem(409, "run_in_progress", "You already have a run in progress. Wait "
                          "for it to finish, or delete it first.")
        self._count()
        now = int(self.clock())
        run = {"id": secrets.token_hex(16), "owner": email, "state": "uploading",
               "message": "", "created": now, "job": None,
               "label": label, "catalogue": catalogue, "files": files}
        self.db.put_item(
            TableName=self.table, ConditionExpression="attribute_not_exists(pk)",
            Item={
                "pk": {"S": "run#" + run["id"]}, "owner": {"S": email},
                "state": {"S": "uploading"}, "message": {"S": ""},
                "created": {"N": str(now)}, "expires": {"N": str(now + RECORD_SECONDS)},
                "about": {"S": json.dumps(
                    {"label": label, "catalogue": catalogue, "files": files})},
            })
        uploads = []
        for item in files:
            form = self.s3.generate_presigned_post(
                Bucket=self.bucket, Key=self._upload(run["id"], item["role"]),
                Conditions=[["content-length-range", item["size"], item["size"]]],
                ExpiresIn=UPLOAD_SECONDS)
            uploads.append({"role": item["role"], "url": form["url"], "fields": form["fields"]})
        _log("created", run=run["id"], files=len(files),
             bytes=sum(item["size"] for item in files))
        return {"run": self._public(run), "uploads": uploads}

    def start(self, email, run_id):
        run = self._refresh(self._own(email, run_id))
        if run["state"] != "uploading":
            raise Problem(409, "already_started", "This run has already been started.")
        for item in run["files"]:
            try:
                size = self.s3.head_object(
                    Bucket=self.bucket, Key=self._upload(run_id, item["role"]))["ContentLength"]
            except Exception as error:
                if _code_of(error) not in MISSING:
                    raise
                size = None
            if size != item["size"]:
                raise Problem(409, "upload_incomplete", "Not every file has arrived yet. "
                              "Upload the missing file and start again.")
        # Only one caller can move the run out of "uploading".
        if not self._change(run, "queued", expected="uploading"):
            raise Problem(409, "already_started", "This run has already been started.")
        spec = {"id": run_id, "catalogue": run["catalogue"],
                "files": [{"role": f["role"], "name": f["name"]} for f in run["files"]]}
        try:
            job = self.batch.submit_job(
                jobName="run-" + run_id, jobQueue=self.queue, jobDefinition=self.definition,
                containerOverrides={"environment": [
                    {"name": "JOB_SPEC", "value": json.dumps(spec)}]})["jobId"]
        except Exception as error:
            _log("submit_failed", run=run_id, kind=type(error).__name__, aws=_code_of(error))
            self._fail(run, "The run could not be started. The beta may be paused; ask Ary.")
            raise Problem(503, "not_started", "The run could not be started. The beta may "
                          "be paused; ask Ary.") from error
        run["job"] = job
        if not self._change(run, "queued", expected="queued"):
            # Deleted while it was being submitted.
            self._terminate(job)
            raise self._absent()
        _log("started", run=run_id)
        return self._public(run)

    def list_runs(self, email):
        runs, start = [], {}
        while True:
            page = self.db.scan(
                TableName=self.table, ConsistentRead=True,
                FilterExpression="begins_with(pk, :run) AND #owner = :owner",
                ExpressionAttributeNames={"#owner": "owner"},
                ExpressionAttributeValues={":run": {"S": "run#"}, ":owner": {"S": email}},
                **start)
            runs.extend(_run_of(item) for item in page.get("Items", []))
            if not page.get("LastEvaluatedKey"):
                break
            start = {"ExclusiveStartKey": page["LastEvaluatedKey"]}
        runs = [run for run in runs if run["created"] + RECORD_SECONDS > self.clock()]
        runs.sort(key=lambda run: (-run["created"], run["id"]))
        return [self._public(self._refresh(run)) for run in runs]

    def show(self, email, run_id):
        run = self._refresh(self._own(email, run_id))
        public = self._public(run)
        if run["state"] == "finished":
            public["result"] = self._read_json(run_id, "summary.json")
            public["downloads"] = self._downloads(run_id)
            if public["result"] is None:
                public["message"] = "The results of this run have been deleted."
        return public

    def delete(self, email, run_id):
        run = self._own(email, run_id)
        if run["job"] and run["state"] in UNFINISHED:
            self._terminate(run["job"])
        self._remove(run, results=True)
        self.db.delete_item(TableName=self.table, Key={"pk": {"S": "run#" + run_id}})
        _log("deleted", run=run_id)

    # -- the count --------------------------------------------------------

    def _month(self):
        now = datetime.datetime.fromtimestamp(self.clock(), datetime.timezone.utc)
        return now.strftime("month#%Y-%m")

    def _count(self):
        """Take one run from the month. One atomic write, so two cannot share a place."""

        try:
            self.db.update_item(
                TableName=self.table, Key={"pk": {"S": self._month()}},
                UpdateExpression="ADD used :one SET expires = :expires",
                ConditionExpression="attribute_not_exists(used) OR used < :limit",
                ExpressionAttributeValues={
                    ":one": {"N": "1"}, ":limit": {"N": str(self.runs_per_month)},
                    ":expires": {"N": str(int(self.clock()) + MONTH_SECONDS)}})
        except Exception as error:
            if _code_of(error) != CONDITION:
                raise
            _log("month_full")
            raise Problem(429, "month_full", "This month's runs have all been used. The "
                          "count starts again on the first of next month.") from error

    # -- state ------------------------------------------------------------

    def _own(self, email, run_id):
        item = self.db.get_item(TableName=self.table, Key={"pk": {"S": "run#" + run_id}},
                                ConsistentRead=True).get("Item")
        # Somebody else's run and no run at all are the same answer.
        if not item or item["owner"]["S"] != email:
            raise self._absent()
        return _run_of(item)

    @staticmethod
    def _absent():
        return Problem(404, "not_found", "There is no such run. It may have been deleted.")

    def _refresh(self, run):
        """Bring a run up to date with what the job has done."""

        now = self.clock()
        if run["state"] == "uploading":
            if now > run["created"] + UPLOAD_SECONDS + SUBMIT_GRACE:
                self._fail(run, "The files were not all uploaded within an hour.")
            return run
        if run["state"] not in UNFINISHED:
            return run
        if self._settle(run):
            return run
        if not run["job"]:
            if now > run["created"] + UPLOAD_SECONDS + 2 * SUBMIT_GRACE:
                self._fail(run, "The run was lost before it started. Please submit it again.")
            return run
        jobs = self.batch.describe_jobs(jobs=[run["job"]]).get("jobs", [])
        status = jobs[0].get("status") if jobs else None
        if status in ("SUCCEEDED", "FAILED", None):
            # The job writes its outcome last, perhaps since it was looked for.
            if self._settle(run):
                return run
            reason = (jobs[0].get("statusReason") or "").lower() if jobs else ""
            if "timeout" in reason or "duration" in reason:
                message = ("The run was stopped because it took longer than %d minutes."
                           % self.max_minutes)
            else:
                message = "The run stopped before it produced a result."
            self._fail(run, message)
        elif status == "RUNNING" and run["state"] != "running":
            self._change(run, "running", expected="queued")
        return run

    def _settle(self, run):
        outcome = self._read_json(run["id"], "outcome.json")
        if not isinstance(outcome, dict) or outcome.get("status") not in ("finished", "failed"):
            return False
        message = str(outcome.get("message") or "")[:2000]
        if outcome["status"] == "failed":
            self._fail(run, message or "The run failed.")
        else:
            self._change(run, "finished", expected=run["state"], message=message)
        return True

    def _fail(self, run, message):
        self._remove(run)
        self._change(run, "failed", expected=run["state"], message=message)

    def _change(self, run, state, expected, message=None):
        """Move a run on, if it is still where it was. Says whether it moved."""

        values = {":state": {"S": state}, ":expected": {"S": expected},
                  ":message": {"S": run["message"] if message is None else message}}
        update = "SET #state = :state, #message = :message"
        if run["job"]:
            update += ", job = :job"
            values[":job"] = {"S": run["job"]}
        moved = True
        try:
            self.db.update_item(
                TableName=self.table, Key={"pk": {"S": "run#" + run["id"]}},
                UpdateExpression=update,
                ConditionExpression="attribute_exists(pk) AND #state = :expected",
                ExpressionAttributeNames={"#state": "state", "#message": "message"},
                ExpressionAttributeValues=values)
        except Exception as error:
            if _code_of(error) != CONDITION:
                raise
            moved = False
        run["state"] = state
        if message is not None:
            run["message"] = message
        return moved

    # -- storage ----------------------------------------------------------

    @staticmethod
    def _upload(run_id, role):
        return "uploads/%s/%s" % (run_id, role)

    def _remove(self, run, results=False):
        keys = [self._upload(run["id"], item["role"]) for item in run["files"]]
        if results:
            keys += ["results/%s/%s" % (run["id"], name)
                     for name in ("outcome.json", "summary.json") + RESULT_FILES]
        answer = self.s3.delete_objects(Bucket=self.bucket, Delete={
            "Objects": [{"Key": key} for key in keys], "Quiet": True}) or {}
        if answer.get("Errors"):
            raise RuntimeError("not every object could be deleted")

    def _read_json(self, run_id, name):
        try:
            answer = self.s3.get_object(Bucket=self.bucket,
                                        Key="results/%s/%s" % (run_id, name))
        except Exception as error:
            if _code_of(error) not in MISSING:
                raise
            return None
        try:
            return json.loads(answer["Body"].read().decode("utf-8"))
        except ValueError:
            return None

    def _downloads(self, run_id):
        found = []
        for name in RESULT_FILES:
            key = "results/%s/%s" % (run_id, name)
            try:
                size = self.s3.head_object(Bucket=self.bucket, Key=key)["ContentLength"]
            except Exception as error:
                if _code_of(error) not in MISSING:
                    raise
                continue
            found.append({"name": name, "size": size, "url": self.s3.generate_presigned_url(
                "get_object", ExpiresIn=DOWNLOAD_SECONDS, Params={
                    "Bucket": self.bucket, "Key": key, "ResponseContentDisposition":
                        'attachment; filename="virusmapper-%s-%s"' % (run_id[:8], name)})})
        return found

    def _terminate(self, job):
        self.batch.terminate_job(jobId=job, reason="deleted by the person who submitted it")

    # -- shapes -----------------------------------------------------------

    @staticmethod
    def _public(run):
        return {"id": run["id"], "label": run["label"], "catalogue": run["catalogue"],
                "created_at": _iso(run["created"]), "state": run["state"],
                "message": run["message"], "files": run["files"],
                "result": None, "downloads": []}

    def _validate(self, body):
        def bad(message, code="invalid"):
            return Problem(400, code, message)

        if body.get("not_lab_material") is not True:
            raise bad("Confirm that these files are not the laboratory's material.",
                      "confirmation_needed")
        label = body.get("label", "")
        if not isinstance(label, str):
            raise bad("The label must be text.")
        catalogue = body.get("catalogue")
        if catalogue not in ("demo", "own"):
            raise bad("Choose the demonstration catalogue or your own reference file.")
        given = body.get("files")
        if not isinstance(given, list) or not 1 <= len(given) <= 3:
            raise bad("Choose a reads file.")
        files, roles = [], set()
        for item in given:
            if not isinstance(item, dict):
                raise bad("The list of files is not readable.")
            role, name, size = item.get("role"), item.get("name"), item.get("size")
            if role not in ("r1", "r2", "reference") or role in roles:
                raise bad("The list of files is not readable.")
            roles.add(role)
            name = _clean(re.split(r"[\\/]", name)[-1], 200) if isinstance(name, str) else ""
            stem = name.lower()[:-3] if name.lower().endswith(".gz") else name.lower()
            wanted = REFERENCE_NAMES if role == "reference" else READ_NAMES
            if not stem.endswith(wanted) or stem in wanted:
                raise bad("The reference must be a FASTA or GenBank file, plain or gzipped."
                          if role == "reference" else
                          "Reads must be .fastq or .fq files, plain or gzipped.", "file_type")
            if not _number(size) or size < 1:
                raise bad("One of the files is empty.", "file_empty")
            files.append({"role": role, "name": name, "size": size})
        if "r1" not in roles:
            raise bad("Choose a reads file.")
        if ("reference" in roles) != (catalogue == "own"):
            raise bad("Add your reference file, or choose the demonstration catalogue.")
        if sum(item["size"] for item in files) > self.max_total:
            raise Problem(413, "too_large", "These files add up to more than the limit of "
                          "%d MB for one run." % (self.max_total // 1000000))
        files.sort(key=lambda item: ("r1", "r2", "reference").index(item["role"]))
        return _clean(label, 80) or "Untitled run", catalogue, files


def _run_of(item):
    about = json.loads(item["about"]["S"])
    return dict(about, id=item["pk"]["S"][len("run#"):], owner=item["owner"]["S"],
                state=item["state"]["S"], message=item["message"]["S"],
                created=int(item["created"]["N"]), job=item.get("job", {}).get("S"))


def _body(event):
    raw = event.get("body") or ""
    try:
        if event.get("isBase64Encoded"):
            raw = base64.b64decode(raw, validate=True).decode("utf-8")
        if len(raw) > MAX_BODY:
            raise ValueError("too long")
        value = json.loads(raw)
    except (ValueError, RecursionError) as error:
        raise Problem(400, "invalid", "The request is not readable.") from error
    if not isinstance(value, dict):
        raise Problem(400, "invalid", "The request is not readable.")
    return value


def _static_files(folder=None):
    """``{path as asked for: file}`` for everything under ``web/``."""

    if folder is None:
        folder = os.path.join(HERE, "web")
        if not os.path.isdir(folder):
            folder = os.path.join(os.path.dirname(HERE), "web")
    found = {}
    for directory, _folders, names in os.walk(folder):
        for name in names:
            path = os.path.join(directory, name)
            if not name.startswith("."):
                found["/" + os.path.relpath(path, folder).replace(os.sep, "/")] = path
    return found


_service = None


def build_service(env):
    import boto3
    from botocore.config import Config

    region = env.get("AWS_REGION", "us-east-1")
    # The regional endpoint, so that signed addresses match the page's policy
    # and a new bucket outside us-east-1 does not answer with a redirect.
    s3 = boto3.client("s3", region_name=region,
                      endpoint_url="https://s3.%s.amazonaws.com" % region,
                      config=Config(signature_version="s3v4",
                                    s3={"addressing_style": "virtual"}))
    gate = access.Gate(env["ACCESS_TEAM_DOMAIN"].strip(), env["ACCESS_AUD"].strip(),
                       env["INVITED_EMAILS"].split(","))
    # A submission is not retried: a lost answer could otherwise start two jobs.
    batch = boto3.client("batch", region_name=region,
                         config=Config(retries={"total_max_attempts": 1}))
    return Service(env, s3, boto3.client("dynamodb", region_name=region), batch, gate)


def handler(event, _context):
    global _service
    if _service is None:
        _service = build_service(os.environ)
    return _service.handle(event)
