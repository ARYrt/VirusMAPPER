"""The beta's infrastructure, checked without an AWS account.

What matters most here is the arithmetic: the monthly number of runs times the
longest a run may take has to stay under the ceiling. That is
checked with the defaults written in the template and an invented ceiling: the
real one is a setting, and deploy.sh refuses to run without it.
"""

import importlib.util
import os
import re
import shutil
import subprocess
import sys
import types
import unittest
import zipfile
from io import BytesIO

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BETA = os.path.join(REPO, "online_beta")
SCRIPTS = os.path.join(BETA, "scripts")


def read(*parts):
    with open(os.path.join(BETA, *parts), encoding="utf-8") as handle:
        return handle.read()


def load(name, *parts):
    spec = importlib.util.spec_from_file_location(name, os.path.join(BETA, *parts))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


cost = load("online_beta_cost", "scripts", "cost.py")
TEMPLATE = read("infra", "beta.yaml")


def default(parameter):
    """A parameter's default. Read as text: the tests need no YAML library."""

    block = re.search(r"(?m)^  %s:\n((?:    .*\n)+)" % parameter, TEMPLATE).group(1)
    return re.search(r"(?m)^    Default: (\S+)", block).group(1)


def resource(name):
    return re.search(r"(?m)^  %s:\n((?:    .*\n|\s*\n|  +#.*\n)+)" % name, TEMPLATE).group(1)


class SpendingTests(unittest.TestCase):
    #: Invented for these tests.
    CEILING = 100.0

    def setUp(self):
        self.vcpu = int(default("Vcpu"))
        self.memory = int(default("MemoryMb"))
        self.minutes = int(default("MaxMinutes"))
        self.runs = int(default("RunsPerMonth"))
        self.stop_at = 50.0

    def problems(self, memory=None, runs=None, stop_at=None):
        return cost.problems(self.vcpu, memory or self.memory, self.minutes, runs or self.runs,
                             stop_at or self.stop_at, self.CEILING)

    def test_the_ceiling_and_the_stop_are_settings_with_no_default(self):
        example = read("scripts", "beta.env.example")
        deploy = read("scripts", "deploy.sh")
        required = re.search(r"(?m)^for name in (.*); do$", deploy).group(1).split()
        for name in ("CEILING_USD", "STOP_AT_USD"):
            self.assertRegex(example, r"(?m)^%s=$" % name)
            self.assertIn(name, required)
        self.assertIn('--ceiling "$CEILING_USD"', deploy)
        block = re.search(r"(?m)^  StopAtUsd:\n((?:    .*\n)+)", TEMPLATE).group(1)
        self.assertNotIn("Default:", block)

    def test_a_month_under_the_ceiling_is_accepted(self):
        self.assertEqual(self.problems(), [])

    def test_too_many_runs_are_refused(self):
        hour = cost.per_hour(self.vcpu, self.memory)
        self.assertTrue(self.problems(runs=int(self.CEILING / hour)))

    def test_a_budget_stop_that_a_day_of_delay_takes_past_the_ceiling_is_refused(self):
        late = self.CEILING - cost.one_day(self.vcpu, self.memory)
        self.assertEqual(self.problems(stop_at=late - 0.01), [])
        self.assertTrue(self.problems(stop_at=late + 0.01))

    def test_a_machine_that_is_not_offered_is_refused(self):
        self.assertTrue(self.problems(memory=2048))

    def test_the_time_limit_defaults_agree(self):
        self.assertEqual(int(default("TimeoutSeconds")), self.minutes * 60)

    def test_the_example_settings_match_the_template(self):
        example = dict(re.findall(r"(?m)^([A-Z_]+)=(.*)$", read("scripts", "beta.env.example")))
        for name, parameter in (("VCPU", "Vcpu"), ("MEMORY_MB", "MemoryMb"),
                                ("MAX_MINUTES", "MaxMinutes"),
                                ("RUNS_PER_MONTH", "RunsPerMonth"),
                                ("BUDGET_SCOPE", "BudgetScope")):
            self.assertEqual(example[name], default(parameter), name)


class TemplateTests(unittest.TestCase):
    def test_one_job_at_a_time_with_a_limit_and_no_retry(self):
        self.assertIn("MaxvCpus: !Ref Vcpu\n", resource("ComputeEnvironment"))
        job = resource("JobDefinition")
        self.assertIn("AttemptDurationSeconds: !Ref TimeoutSeconds", job)
        self.assertIn("Attempts: 1\n", job)

    def test_the_budget_acts_by_itself_and_calls_the_stop(self):
        action = resource("BudgetAction")
        self.assertIn("ApprovalModel: AUTOMATIC", action)
        self.assertIn("ActionType: APPLY_IAM_POLICY", action)
        self.assertIn("Roles: [!Ref ApiRole]", action)
        budget = resource("Budget")
        self.assertIn("{SubscriptionType: SNS, Address: !Ref StopTopic}", budget)
        self.assertIn("IncludeCredit: false", budget)

    def test_the_budget_counts_the_whole_account_unless_told_otherwise(self):
        self.assertEqual(default("BudgetScope"), "account")

    def test_uploads_and_results_expire(self):
        bucket = resource("DataBucket")
        for prefix in ("uploads/", "results/"):
            self.assertRegex(bucket, r"Prefix: %s\n\s+ExpirationInDays: 1\n" % prefix)
        self.assertIn("BlockPublicPolicy: true", bucket)

    def test_nothing_can_connect_to_a_job(self):
        self.assertNotIn("Ingress", TEMPLATE)

    def test_a_job_cannot_list_or_read_results(self):
        role = resource("JobRole")
        self.assertNotIn("ListBucket", role)
        self.assertIn('Action: s3:PutObject\n                Resource: !Sub '
                      '"${DataBucket.Arn}/results/*"', role)

    def test_cfn_lint_finds_nothing(self):
        if not shutil.which("cfn-lint"):
            self.skipTest("cfn-lint is not installed")
        for name in ("registry.yaml", "beta.yaml"):
            answer = subprocess.run(["cfn-lint", os.path.join(BETA, "infra", name)],
                                    capture_output=True, text=True)
            self.assertEqual(answer.returncode, 0, answer.stdout)


class FakeAws:
    """Just enough of each client for the stop function, recording each call."""

    def __init__(self, broken=()):
        self.broken = set(broken)
        self.calls = []

    def __call__(self, _service):
        return self

    def _call(self, name, detail=None):
        self.calls.append((name, detail))
        if name in self.broken:
            raise RuntimeError(name + " refused")

    def put_function_concurrency(self, FunctionName, ReservedConcurrentExecutions):  # noqa: N803
        self._call("concurrency", ReservedConcurrentExecutions)

    def update_function_url_config(self, FunctionName, AuthType):  # noqa: N803
        self._call("url", AuthType)

    def update_job_queue(self, jobQueue, state):  # noqa: N803
        self._call("queue", state)

    def terminate_job(self, jobId, reason):  # noqa: N803
        self._call("terminate", jobId)

    def delete_objects(self, Bucket, Delete):  # noqa: N803
        self._call("delete", [item["Key"] for item in Delete["Objects"]])
        return {}

    def get_paginator(self, operation):
        def paginate(**arguments):
            if operation == "list_jobs":
                status = arguments["jobStatus"]
                return [{"jobSummaryList": [{"jobId": "job-" + status}]}]
            assert arguments["Prefix"] == "uploads/"
            return [{"Contents": [{"Key": "uploads/a/r1"}]}, {}]

        return types.SimpleNamespace(paginate=paginate)


class StopTests(unittest.TestCase):
    ENV = {"JOB_QUEUE": "queue", "API_FUNCTION": "api", "BUCKET": "data"}

    @classmethod
    def setUpClass(cls):
        # boto3 comes with Lambda and is not a dependency of this project.
        real = sys.modules.get("boto3")
        sys.modules["boto3"] = types.SimpleNamespace(client=None)
        try:
            cls.stop = load("online_beta_stop", "infra", "stop", "stop.py")
        finally:
            if real is None:
                del sys.modules["boto3"]
            else:
                sys.modules["boto3"] = real

    def test_it_closes_the_door_before_it_clears_the_room(self):
        aws = FakeAws()
        self.stop.handler({}, None, aws=aws, env=self.ENV)
        names = [name for name, _detail in aws.calls]
        self.assertEqual(names, ["concurrency", "queue"] + ["terminate"] * 5 + ["delete"])
        self.assertEqual(aws.calls[0], ("concurrency", 0))
        self.assertEqual(aws.calls[1], ("queue", "DISABLED"))

    def test_a_refused_step_does_not_stop_the_others_and_is_reported(self):
        aws = FakeAws(broken=["queue"])
        with self.assertRaisesRegex(RuntimeError, "disable_queue"):
            self.stop.handler({}, None, aws=aws, env=self.ENV)
        self.assertIn(("delete", ["uploads/a/r1"]), aws.calls)

    def test_if_concurrency_is_refused_the_address_is_closed_instead(self):
        aws = FakeAws(broken=["concurrency"])
        self.stop.handler({}, None, aws=aws, env=self.ENV)
        self.assertIn(("url", "AWS_IAM"), aws.calls)


class PackageTests(unittest.TestCase):
    def test_the_api_carries_the_engines_own_wording(self):
        package = load("online_beta_package", "scripts", "package.py")
        packed = package.packages()
        self.assertEqual(packed, package.packages(), "same input, same bytes")
        with zipfile.ZipFile(BytesIO(packed["api"])) as archive:
            names = archive.namelist()
            with open(os.path.join(REPO, "virusmapper", "core", "constraints.py"), "rb") as own:
                self.assertEqual(archive.read("constraints.py"), own.read())
        self.assertIn("app.py", names)
        self.assertTrue(any(name.startswith("web/") for name in names))
        with zipfile.ZipFile(BytesIO(packed["stop"])) as archive:
            self.assertEqual(archive.namelist(), ["stop.py"])


class ScriptTests(unittest.TestCase):
    def test_the_filled_in_settings_file_is_never_committed(self):
        self.assertIn("beta.env\n", read("scripts", ".gitignore"))

    @unittest.skipIf(sys.platform == "win32", "the scripts run in AWS CloudShell")
    def test_every_script_parses(self):
        for name in sorted(os.listdir(SCRIPTS)):
            if name.endswith(".sh"):
                answer = subprocess.run(["bash", "-n", os.path.join(SCRIPTS, name)],
                                        capture_output=True, text=True)
                self.assertEqual(answer.returncode, 0, answer.stderr)


if __name__ == "__main__":
    unittest.main()
