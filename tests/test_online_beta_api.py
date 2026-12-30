"""The online beta's API: who gets in, what is counted, whose runs are whose.

AWS and Cloudflare are played by small fakes, so this needs no account, no
network and no installed package. The signing key is made here, each time.
"""

import base64
import contextlib
import hashlib
import io
import json
import os
import random
import sys
import tempfile
import unittest
from unittest import mock

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)
sys.path.insert(0, os.path.join(REPO, "online_beta", "api"))

import access  # noqa: E402
import app  # noqa: E402

from virusmapper.core import constraints  # noqa: E402

TEAM = "team.cloudflareaccess.com"
AUD = "a" * 64
ANA, BEN = "ana@example.org", "ben@example.org"
NOW = 1798621200  # 2026-12-30 09:00 UTC
MB = 1000000


def _is_prime(n, rng):
    if any(n % p == 0 for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)):
        return False
    d, s = n - 1, 0
    while d % 2 == 0:
        d, s = d // 2, s + 1
    for _ in range(12):
        x = pow(rng.randrange(2, n - 1), d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def make_key(seed):
    """A throwaway RSA key. Seeded, so for tests only."""

    rng = random.Random(seed)

    def prime():
        while True:
            n = rng.getrandbits(1024) | (3 << 1022) | 1
            if n % 65537 != 1 and _is_prime(n, rng):
                return n

    p, q = prime(), prime()
    inverse, a, b = 0, 65537, (p - 1) * (q - 1)
    phi, x0, x1 = b, 1, 0
    while b:  # extended Euclid: pow(e, -1, m) works too, spelled out for clarity
        a, b, x0, x1 = b, a % b, x1, x0 - (a // b) * x1
    inverse = x0 % phi
    return p * q, inverse


def b64(data):
    if isinstance(data, dict):
        data = json.dumps(data).encode()
    return base64.urlsafe_b64encode(data).rstrip(b"=").decode()


KEY = make_key(1)
OTHER_KEY = make_key(2)


def jwks(kid="k1", key=KEY):
    return {"keys": [{"kid": kid, "kty": "RSA", "alg": "RS256", "e": "AQAB",
                      "n": b64(key[0].to_bytes(256, "big"))}]}


def token(email=ANA, key=KEY, header=None, **claims):
    head = dict({"alg": "RS256", "kid": "k1", "typ": "JWT"}, **(header or {}))
    body = {"aud": [AUD], "iss": "https://" + TEAM, "type": "app", "email": email,
            "iat": NOW, "nbf": NOW, "exp": NOW + 3600}
    body.update(claims)
    body = {k: v for k, v in body.items() if v is not None}
    message = "%s.%s" % (b64(head), b64(body))
    tail = access._SHA256_PREFIX + hashlib.sha256(message.encode()).digest()
    block = b"\x00\x01" + b"\xff" * (253 - len(tail)) + b"\x00" + tail
    signed = pow(int.from_bytes(block, "big"), key[1], key[0]).to_bytes(256, "big")
    return "%s.%s" % (message, b64(signed))


class AwsError(Exception):
    def __init__(self, code):
        super().__init__(code)
        self.response = {"Error": {"Code": code}}


class FakeTable:
    """Just enough DynamoDB to honour the conditions app.py relies on."""

    def __init__(self):
        self.items = {}

    def get_item(self, Key, **_):
        item = self.items.get(Key["pk"]["S"])
        return {"Item": json.loads(json.dumps(item))} if item else {}

    def put_item(self, Item, **_):
        assert Item["pk"]["S"] not in self.items
        self.items[Item["pk"]["S"]] = Item

    def delete_item(self, Key, **_):
        self.items.pop(Key["pk"]["S"], None)

    def scan(self, ExpressionAttributeValues, **_):
        owner = ExpressionAttributeValues[":owner"]
        return {"Items": [json.loads(json.dumps(i)) for i in self.items.values()
                          if i["pk"]["S"].startswith("run#") and i["owner"] == owner]}

    def update_item(self, Key, UpdateExpression, ConditionExpression,
                    ExpressionAttributeValues, **_):
        pk, values = Key["pk"]["S"], ExpressionAttributeValues
        item = self.items.get(pk)
        if UpdateExpression.startswith("ADD used"):
            assert ConditionExpression == "attribute_not_exists(used) OR used < :limit"
            used = int((item or {}).get("used", {"N": "0"})["N"])
            if item and used >= int(values[":limit"]["N"]):
                raise AwsError(app.CONDITION)
            self.items[pk] = {"pk": {"S": pk}, "used": {"N": str(used + 1)},
                              "expires": values[":expires"]}
            return
        assert ConditionExpression == "attribute_exists(pk) AND #state = :expected"
        if not item or item["state"] != values[":expected"]:
            raise AwsError(app.CONDITION)
        item["state"], item["message"] = values[":state"], values[":message"]
        if ":job" in values:
            item["job"] = values[":job"]


class FakeS3:
    def __init__(self):
        self.objects = {}
        self.posts = []

    def generate_presigned_post(self, Bucket, Key, Conditions, ExpiresIn):
        self.posts.append((Key, Conditions, ExpiresIn))
        return {"url": "https://b.s3.us-east-1.amazonaws.com/", "fields": {"key": Key}}

    def generate_presigned_url(self, _operation, Params, ExpiresIn):
        return "https://signed/%s?%d" % (Params["Key"], ExpiresIn)

    def head_object(self, Bucket, Key):
        if Key not in self.objects:
            raise AwsError("404")
        value = self.objects[Key]
        return {"ContentLength": value if isinstance(value, int) else len(value)}

    def get_object(self, Bucket, Key):
        if Key not in self.objects:
            raise AwsError("NoSuchKey")
        return {"Body": io.BytesIO(self.objects[Key])}

    def delete_objects(self, Bucket, Delete):
        for item in Delete["Objects"]:
            self.objects.pop(item["Key"], None)
        return {}


class FakeBatch:
    def __init__(self):
        self.jobs = {}
        self.submitted = []
        self.terminated = []
        self.on_submit = None

    def submit_job(self, **request):
        if self.on_submit:
            self.on_submit()
        self.submitted.append(request)
        job = "job-%d" % len(self.submitted)
        self.jobs[job] = {"jobId": job, "status": "RUNNABLE"}
        return {"jobId": job}

    def describe_jobs(self, jobs):
        return {"jobs": [self.jobs[j] for j in jobs if j in self.jobs]}

    def terminate_job(self, jobId, reason):
        self.terminated.append(jobId)


class ApiTestCase(unittest.TestCase):
    limit = 5

    def setUp(self):
        self.now = NOW
        self.fetches = []
        self.keys = jwks()
        self.s3, self.table, self.batch = FakeS3(), FakeTable(), FakeBatch()
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        for name in ("index.html", "app.js"):
            with open(os.path.join(folder.name, name), "w", encoding="utf-8") as handle:
                handle.write("<p>%s</p>" % name)
        self.service = app.Service(
            {"BUCKET": "b", "TABLE": "t", "JOB_QUEUE": "q", "JOB_DEFINITION": "d",
             "RUNS_PER_MONTH": str(self.limit), "MAX_TOTAL_BYTES": str(200 * MB),
             "MAX_MINUTES": "60"},
            self.s3, self.table, self.batch,
            access.Gate(TEAM, AUD, [" Ana@Example.org", BEN, ""], fetch=self.fetch,
                        clock=lambda: self.now),
            clock=lambda: self.now, web=folder.name)
        self.log = io.StringIO()

    def fetch(self, url):
        self.fetches.append(url)
        if isinstance(self.keys, Exception):
            raise self.keys
        return self.keys

    def call(self, method, path, body=None, who=ANA, jwt=None, headers=None):
        head = {"X-VirusMAPPER": "1"} if headers is None else dict(headers)
        jwt = token(who, nbf=self.now, exp=self.now + 60) if jwt is None else jwt
        if jwt:
            head["Cf-Access-Jwt-Assertion"] = jwt
        with contextlib.redirect_stdout(self.log):
            answer = self.service.handle({
                "requestContext": {"http": {"method": method}}, "rawPath": path,
                "headers": head, "body": None if body is None else json.dumps(body)})
        text = answer["body"]
        if answer["headers"].get("Content-Type") == "application/json":
            text = json.loads(text)
        return answer["statusCode"], text

    def request(self, **changes):
        return dict({"label": "leaf 3", "catalogue": "demo", "not_lab_material": True,
                     "files": [{"role": "r1", "name": "secret_R1.fastq.gz", "size": 10}]},
                    **changes)

    def create(self, who=ANA, **changes):
        status, answer = self.call("POST", "/api/runs", self.request(**changes), who=who)
        self.assertEqual(status, 201, answer)
        return answer["run"]["id"]

    def started(self, who=ANA):
        run = self.create(who)
        self.s3.objects["uploads/%s/r1" % run] = 10
        status, answer = self.call("POST", "/api/runs/%s/start" % run, who=who)
        self.assertEqual(status, 202, answer)
        return run

    def finish(self, run):
        self.s3.objects.update({
            "results/%s/outcome.json" % run: b'{"status": "finished", "message": "Done."}',
            "results/%s/summary.json" % run: b'{"viruses": []}',
            "results/%s/report.txt" % run: b"report",
            "results/%s/results.zip" % run: b"zip"})


class AccessTests(ApiTestCase):
    def refused(self, jwt, reason):
        self.log.truncate(0)
        for path in ("/", "/app.js", "/api/session", "/api/runs"):
            status, _ = self.call("GET", path, jwt=jwt)
            self.assertEqual(status, 403, path)
        self.assertIn('"reason": "%s"' % reason, self.log.getvalue())

    def test_an_invited_person_is_admitted_whatever_the_case(self):
        for who in (ANA, "ANA@example.ORG"):
            status, answer = self.call("GET", "/api/session", who=who)
            self.assertEqual((status, answer["email"]), (200, ANA))

    def test_no_token(self):
        self.refused("", "no_token")

    def test_a_forged_signature(self):
        self.refused(token(key=OTHER_KEY), "signature")

    def test_a_changed_body_with_the_original_signature(self):
        head, _, signature = token("eve@example.org").split(".")
        self.refused(".".join((head, token().split(".")[1], signature)), "signature")

    def test_algorithm_none_and_hmac(self):
        head, body, _ = token().split(".")
        self.refused("%s.%s." % (b64({"alg": "none", "kid": "k1"}), body), "algorithm")
        self.refused(token(header={"alg": "HS256"}), "algorithm")

    def test_dates(self):
        self.refused(token(exp=NOW - 31, nbf=NOW - 100), "expired")
        self.refused(token(nbf=NOW + 31), "not_yet_valid")
        self.refused(token(exp=None), "malformed")

    def test_another_application_or_team(self):
        self.refused(token(aud=["b" * 64]), "audience")
        self.refused(token(aud=None), "audience")
        self.refused(token(iss="https://other.cloudflareaccess.com"), "issuer")
        self.refused(token(type="org"), "token_type")

    def test_somebody_not_invited(self):
        self.refused(token("eve@example.org"), "not_invited")
        self.refused(token(email=None), "not_invited")
        self.refused(token(""), "not_invited")

    def test_nonsense(self):
        for text in ("a.b", "a.b.c", "é.b.c", "x" * 9000, "%s.%s.%s" % ((b64(b"[1]"),) * 3)):
            self.refused(text, "malformed")

    def test_signature_padding_is_compared_whole(self):
        """The classic forgery: short padding, the digest, then rubbish."""

        message = b"m"
        tail = access._SHA256_PREFIX + hashlib.sha256(message).digest()
        block = b"\x00\x01" + b"\xff" * 8 + b"\x00" + tail
        block += b"\x00" * (256 - len(block))
        bad = pow(int.from_bytes(block, "big"), KEY[1], KEY[0]).to_bytes(256, "big")
        self.assertFalse(access.signature_is_valid(message, bad, KEY[0], 65537))

    def test_an_empty_configuration_admits_nobody(self):
        gate = access.Gate("", "", [ANA], fetch=self.fetch)
        with self.assertRaises(access.Refused):
            gate.admit(token())

    def test_keys_are_cached_and_a_rotated_key_is_fetched(self):
        self.call("GET", "/api/session")
        self.call("GET", "/api/session")
        self.assertEqual(self.fetches, ["https://%s/cdn-cgi/access/certs" % TEAM])
        self.now += 120
        self.keys = jwks("k2", OTHER_KEY)
        fresh = token(key=OTHER_KEY, header={"kid": "k2"})
        self.assertEqual(self.call("GET", "/api/session", jwt=fresh)[0], 200)
        self.assertEqual(len(self.fetches), 2)

    def test_unknown_key_ids_cannot_cause_a_flood_of_fetches(self):
        for number in range(20):
            self.call("GET", "/", jwt=token(header={"kid": "x%d" % number}))
        self.assertEqual(len(self.fetches), 1)

    def test_an_outage_keeps_known_keys_and_admits_nobody_without_them(self):
        self.call("GET", "/api/session")
        self.keys = OSError("down")
        self.now += 7200
        self.assertEqual(self.call("GET", "/api/session")[0], 200)
        self.now += 90000
        self.assertEqual(self.call("GET", "/api/session")[0], 503)


class PageTests(ApiTestCase):
    def test_the_page_is_served_with_its_policy(self):
        with contextlib.redirect_stdout(self.log):
            answer = self.service.handle({
                "requestContext": {"http": {"method": "GET"}}, "rawPath": "/",
                "headers": {"cf-access-jwt-assertion": token()}})
        self.assertEqual(answer["statusCode"], 200)
        self.assertEqual(base64.b64decode(answer["body"]), b"<p>index.html</p>")
        policy = answer["headers"]["Content-Security-Policy"]
        self.assertIn("connect-src 'self' https://b.s3.us-east-1.amazonaws.com;", policy)
        self.assertNotIn("unsafe", policy)
        self.assertNotIn("*", policy)

    def test_no_path_leaves_the_folder(self):
        for path in ("/../app.py", "/..%2fapp.py", "//etc/passwd", "/web/../index.html"):
            self.assertEqual(self.call("GET", path)[0], 404, path)

    def test_the_notices_are_the_tools_own(self):
        _, answer = self.call("GET", "/api/session")
        self.assertEqual(answer["notices"]["confidence_is"], constraints.CONFIDENCE_IS)
        self.assertEqual(answer["notices"]["confirmation"], constraints.CONFIRMATION)
        self.assertEqual(answer["usage"],
                         {"used": 0, "limit": 5, "resets_on": "2027-01-01"})


class CreateTests(ApiTestCase):
    def rejected(self, status, code, **changes):
        answer = self.call("POST", "/api/runs", self.request(**changes))
        self.assertEqual((answer[0], answer[1]["error"]["code"]), (status, code), changes)
        self.assertEqual(self.s3.posts, [])
        self.assertEqual(self.table.items, {}, "a refused request is not counted")

    def test_the_signed_upload_fixes_the_size(self):
        self.create()
        (key, conditions, seconds), = self.s3.posts
        self.assertRegex(key, r"^uploads/[0-9a-f]{32}/r1$")
        self.assertEqual(conditions, [["content-length-range", 10, 10]])
        self.assertEqual(seconds, 3600)

    def test_the_limit_is_on_the_sum(self):
        def pair(second):
            return [{"role": "r1", "name": "a.fq", "size": 120 * MB},
                    {"role": "r2", "name": "b.fq", "size": second}]
        self.rejected(413, "too_large", files=pair(80 * MB + 1))
        self.create(files=pair(80 * MB))

    def test_what_is_refused(self):
        def one(**changes):
            return [dict({"role": "r1", "name": "a.fastq", "size": 5}, **changes)]
        self.rejected(400, "confirmation_needed", not_lab_material="yes")
        self.rejected(400, "invalid", catalogue="thesis")
        self.rejected(400, "invalid", catalogue="own")
        self.rejected(400, "invalid", files=[])
        self.rejected(400, "invalid", files=one(role="../r1"))
        self.rejected(400, "invalid", files=one() + one())
        self.rejected(400, "invalid", files=one(role="r2"))
        self.rejected(400, "file_type", files=one(name="a.exe"))
        self.rejected(400, "file_type", files=one(name=7))
        for size in (0, -1, 1.5, True, "9", None):
            self.rejected(400, "file_empty", files=one(size=size))

    def test_an_own_reference(self):
        self.create(catalogue="own", files=[
            {"role": "reference", "name": "refs.gb.gz", "size": 5},
            {"role": "r1", "name": "C:\\data\\a.fastq", "size": 5}])
        about = json.loads(next(i for k, i in self.table.items.items()
                                if k.startswith("run#"))["about"]["S"])
        self.assertEqual([f["name"] for f in about["files"]], ["a.fastq", "refs.gb.gz"])

    def test_another_site_cannot_ask(self):
        self.assertEqual(self.call("POST", "/api/runs", self.request(), headers={})[0], 403)
        self.assertEqual(self.call("DELETE", "/api/runs/" + "0" * 32, headers={})[0], 403)

    def test_one_unfinished_run_each(self):
        self.create()
        status, answer = self.call("POST", "/api/runs", self.request())
        self.assertEqual((status, answer["error"]["code"]), (409, "run_in_progress"))
        self.create(BEN)
        self.assertEqual(self.table.items["month#2026-12"]["used"], {"N": "2"})

    def test_an_unreadable_body(self):
        for body in ([1], "x", {"label": "x" * 20000}):
            self.assertEqual(self.call("POST", "/api/runs", body)[0], 400)


class CountTests(ApiTestCase):
    limit = 2

    def test_the_month_fills_and_deleting_gives_nothing_back(self):
        for _ in range(2):
            self.call("DELETE", "/api/runs/" + self.create())
        status, answer = self.call("POST", "/api/runs", self.request())
        self.assertEqual((status, answer["error"]["code"]), (429, "month_full"))
        self.assertEqual(len(self.s3.posts), 2)
        self.now += 3 * 86400  # January
        self.create()

    def test_two_requests_for_the_last_place(self):
        """Both read "one left"; the condition on the write lets one through."""

        self.call("DELETE", "/api/runs/" + self.create())
        with mock.patch.object(self.service, "list_runs", return_value=[]):
            answers = [self.call("POST", "/api/runs", self.request())[0] for _ in range(2)]
        self.assertEqual(answers, [201, 429])

    def test_no_upload_is_signed_when_the_count_cannot_be_taken(self):
        with mock.patch.object(self.table, "update_item", side_effect=AwsError("Throttled")):
            self.assertEqual(self.call("POST", "/api/runs", self.request())[0], 500)
        self.assertEqual(self.s3.posts, [])


class RunTests(ApiTestCase):
    def state(self, run, who=ANA):
        status, answer = self.call("GET", "/api/runs/" + run, who=who)
        self.assertEqual(status, 200, answer)
        return answer["run"]

    def test_start_waits_for_the_files(self):
        run = self.create()
        for size in (None, 9):
            if size:
                self.s3.objects["uploads/%s/r1" % run] = size
            status, answer = self.call("POST", "/api/runs/%s/start" % run)
            self.assertEqual((status, answer["error"]["code"]), (409, "upload_incomplete"))
        self.assertEqual(self.batch.submitted, [])

    def test_the_job_receives_the_contract(self):
        run = self.started()
        request, = self.batch.submitted
        variable, = request["containerOverrides"]["environment"]
        self.assertEqual(variable["name"], "JOB_SPEC")
        self.assertEqual(json.loads(variable["value"]), {
            "id": run, "catalogue": "demo",
            "files": [{"role": "r1", "name": "secret_R1.fastq.gz"}]})

    def test_starting_twice_submits_once(self):
        run = self.started()
        self.assertEqual(self.call("POST", "/api/runs/%s/start" % run)[0], 409)
        self.assertEqual(len(self.batch.submitted), 1)

    def test_starting_twice_at_the_same_moment_submits_once(self):
        run = self.create()
        self.s3.objects["uploads/%s/r1" % run] = 10
        inner = []

        def second():
            self.batch.on_submit = None
            inner.append(self.call("POST", "/api/runs/%s/start" % run)[0])

        self.batch.on_submit = second
        self.assertEqual(self.call("POST", "/api/runs/%s/start" % run)[0], 202)
        self.assertEqual(inner, [409])
        self.assertEqual(len(self.batch.submitted), 1)

    def test_deleted_while_being_submitted(self):
        run = self.create()
        self.s3.objects["uploads/%s/r1" % run] = 10
        self.batch.on_submit = lambda: self.call("DELETE", "/api/runs/" + run)
        self.assertEqual(self.call("POST", "/api/runs/%s/start" % run)[0], 404)
        self.assertEqual(self.batch.terminated, ["job-1"])

    def test_a_refused_submission_fails_the_run_and_deletes_the_upload(self):
        run = self.create()
        self.s3.objects["uploads/%s/r1" % run] = 10
        with mock.patch.object(self.batch, "submit_job", side_effect=AwsError("Denied")):
            self.assertEqual(self.call("POST", "/api/runs/%s/start" % run)[0], 503)
        self.assertEqual(self.s3.objects, {})
        self.assertEqual(self.state(run)["state"], "failed")

    def test_from_queued_to_finished(self):
        run = self.started()
        self.assertEqual(self.state(run)["state"], "queued")
        self.batch.jobs["job-1"]["status"] = "RUNNING"
        self.assertEqual(self.state(run)["state"], "running")
        self.finish(run)
        shown = self.state(run)
        self.assertEqual((shown["state"], shown["result"]), ("finished", {"viruses": []}))
        self.assertEqual([d["name"] for d in shown["downloads"]], ["report.txt", "results.zip"])
        self.assertTrue(shown["downloads"][0]["url"].endswith("?600"))
        _, listed = self.call("GET", "/api/runs")
        self.assertIsNone(listed["runs"][0]["result"])
        for name in ("outcome.json", "summary.json", "report.txt", "results.zip"):
            del self.s3.objects["results/%s/%s" % (run, name)]
        self.assertIn("deleted", self.state(run)["message"])

    def test_a_job_that_died_is_reported_and_its_upload_deleted(self):
        for reason, words in (("Job attempt duration exceeded timeout", "60 minutes"),
                              ("Essential container exited", "before it produced")):
            run = self.started()
            self.batch.jobs["job-%d" % len(self.batch.submitted)].update(
                status="FAILED", statusReason=reason)
            shown = self.state(run)
            self.assertEqual(shown["state"], "failed")
            self.assertIn(words, shown["message"])
            self.assertEqual(self.s3.objects, {})

    def test_an_outcome_written_just_before_the_job_ended_wins(self):
        run = self.started()
        describe = self.batch.describe_jobs

        def late(jobs):
            self.finish(run)
            self.batch.jobs[jobs[0]]["status"] = "SUCCEEDED"
            return describe(jobs)

        with mock.patch.object(self.batch, "describe_jobs", side_effect=late):
            self.assertEqual(self.state(run)["state"], "finished")

    def test_an_abandoned_upload_stops_blocking(self):
        run = self.create()
        self.s3.objects["uploads/%s/r1" % run] = 10
        self.now += 4000
        self.create()
        self.assertEqual(self.state(run)["state"], "failed")
        self.assertEqual(self.s3.objects, {})

    def test_somebody_elses_run_does_not_exist(self):
        run = self.started()
        absent = self.call("GET", "/api/runs/" + "0" * 32, who=BEN)
        for method, path in (("GET", ""), ("DELETE", ""), ("POST", "/start")):
            answer = self.call(method, "/api/runs/" + run + path, who=BEN)
            self.assertEqual(answer, absent)
        self.assertEqual(self.call("GET", "/api/runs", who=BEN)[1], {"runs": []})
        self.assertEqual(self.batch.terminated, [])
        self.assertIn("uploads/%s/r1" % run, self.s3.objects)

    def test_deleting_stops_the_job_and_removes_everything(self):
        run = self.started()
        self.finish(run)
        self.assertEqual(self.call("DELETE", "/api/runs/" + run), (204, ""))
        self.assertEqual(self.batch.terminated, ["job-1"])
        self.assertEqual(self.s3.objects, {})
        self.assertEqual(self.call("GET", "/api/runs/" + run)[0], 404)

    def test_records_expire(self):
        run = self.create()
        item = self.table.items["run#" + run]
        self.assertEqual(int(item["expires"]["N"]), NOW + 3 * 86400)
        self.now += 3 * 86400 + 1
        self.assertEqual(self.call("GET", "/api/runs")[1], {"runs": []})

    def test_the_log_names_nobody_and_no_file(self):
        self.started()
        with mock.patch.object(self.table, "scan", side_effect=ValueError(ANA + " secret_R1")):
            self.assertEqual(self.call("GET", "/api/runs")[0], 500)
        self.call("GET", "/", jwt=token("eve@example.org"))
        written = self.log.getvalue()
        self.assertIn('"event": "started"', written)
        for private in (ANA, "eve@", "secret_R1", "leaf 3"):
            self.assertNotIn(private, written)


class SigningTests(unittest.TestCase):
    """The real library, when it is installed: addresses must match the policy."""

    def test_the_signed_upload_goes_where_the_policy_allows(self):
        try:
            import boto3  # noqa: F401
        except ImportError:
            self.skipTest("boto3 is not installed")
        env = {"BUCKET": "beta-bucket", "TABLE": "t", "JOB_QUEUE": "q", "JOB_DEFINITION": "d",
               "RUNS_PER_MONTH": "1", "MAX_TOTAL_BYTES": "9", "MAX_MINUTES": "1",
               "ACCESS_TEAM_DOMAIN": TEAM, "ACCESS_AUD": AUD, "INVITED_EMAILS": ANA,
               "AWS_REGION": "us-east-1"}
        with mock.patch.dict(os.environ, {"AWS_ACCESS_KEY_ID": "test",
                                          "AWS_SECRET_ACCESS_KEY": "test"}):
            service = app.build_service(env)
            form = service.s3.generate_presigned_post(
                Bucket="beta-bucket", Key="uploads/x/r1",
                Conditions=[["content-length-range", 5, 5]], ExpiresIn=60)
            link = service.s3.generate_presigned_url(
                "get_object", Params={"Bucket": "beta-bucket", "Key": "k"}, ExpiresIn=60)
        origin = "https://beta-bucket.s3.us-east-1.amazonaws.com/"
        self.assertEqual(form["url"], origin)
        self.assertTrue(link.startswith(origin), link)
        policy = json.loads(base64.b64decode(form["fields"]["policy"]))
        self.assertIn(["content-length-range", 5, 5], policy["conditions"])


if __name__ == "__main__":
    unittest.main()
