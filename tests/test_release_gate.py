"""The gate in front of ``master`` is three things that have to agree: the CI
jobs, the rulesets entered in GitHub, and the workflow that promotes. The
thesis version on its own branch is held here too.

GitHub reads its own settings, not the files in ``.github/rulesets/``, so
nothing here can prove the settings are right. What it can do is keep the
written record, the workflow and the CI jobs saying the same thing, so that
whoever enters or checks the settings is working from something true. See
docs/project/release-gate.md.
"""

import json
import os
import re
import unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORKFLOWS = os.path.join(REPO, ".github", "workflows")
RULESETS = os.path.join(REPO, ".github", "rulesets")
GATE_DOC = os.path.join(REPO, "docs", "project", "release-gate.md")

GITHUB_ACTIONS_APP = 15368

#: The thesis version of 2020: the commit that the branch ``thesis-v1.0`` holds.
THESIS_COMMIT = "206cb4d303da65cda91a9d041d818520a145e668"


def read(path):
    with open(path, encoding="utf-8") as handle:
        return handle.read()


def ruleset(name):
    with open(os.path.join(RULESETS, name), encoding="utf-8") as handle:
        return json.load(handle)


def rule_types(record):
    return [rule["type"] for rule in record["rules"]]


def ci_job_names():
    """The names GitHub gives the CI jobs, worked out from the matrix.

    Written for the matrix as it is: two lists, pairs taken out, pairs put in.
    If the shape of the matrix changes this refuses to guess.
    """

    text = read(os.path.join(WORKFLOWS, "ci.yml"))
    template = re.search(r"(?m)^    name: (.+)$", text).group(1)
    if template != "${{ matrix.os }} / Python ${{ matrix.python }}":
        raise AssertionError(
            "the CI job is named %r now: teach ci_job_names() the new name, then update "
            "the required checks in .github/rulesets/ and in GitHub" % template)
    matrix = text.split("      matrix:\n", 1)[1].split("    steps:\n", 1)[0]

    def listed(key):
        inner = re.search(r"(?m)^        %s: \[([^\]]+)\]" % key, matrix).group(1)
        return [item.strip().strip('"') for item in inner.split(",")]

    def pairs(key):
        block = re.search(r"(?ms)^        %s:\n((?:          .*\n)+)" % key, matrix)
        if not block:
            return set()
        return set(re.findall(r'- os: (\S+)\n\s+python: "([^"]+)"', block.group(1)))

    jobs = {(system, python) for system in listed("os") for python in listed("python")}
    jobs = (jobs - pairs("exclude")) | pairs("include")
    return sorted("%s / Python %s" % job for job in jobs)


class RulesetFileTests(unittest.TestCase):
    def setUp(self):
        self.checks = ruleset("master-history-and-checks.json")
        self.lock = ruleset("master-promotion-only.json")
        self.working = ruleset("dev-qa-history.json")

    def test_the_matrix_is_read_as_six_jobs(self):
        self.assertEqual(len(ci_job_names()), 6, ci_job_names())

    def test_every_ruleset_is_an_active_branch_ruleset_named_by_branch(self):
        for record in (self.checks, self.lock, self.working):
            self.assertEqual(record["target"], "branch", record["name"])
            self.assertEqual(record["enforcement"], "active", record["name"])
            include = record["conditions"]["ref_name"]["include"]
            self.assertEqual(record["conditions"]["ref_name"]["exclude"], [], record["name"])
            for ref in include:
                # By name, so the rules stay put if the default branch changes.
                self.assertRegex(ref, r"^refs/heads/(master|dev|qa)$", record["name"])
        self.assertEqual(sorted(os.listdir(RULESETS)),
                         ["dev-qa-history.json", "master-history-and-checks.json",
                          "master-promotion-only.json", "thesis-kept.json"])
        for record in (self.checks, self.lock):
            self.assertEqual(record["conditions"]["ref_name"]["include"], ["refs/heads/master"])
        self.assertEqual(sorted(self.working["conditions"]["ref_name"]["include"]),
                         ["refs/heads/dev", "refs/heads/qa"])

    def test_the_rules_nobody_bypasses_have_an_empty_bypass_list(self):
        self.assertEqual(self.checks["bypass_actors"], [])
        self.assertEqual(self.working["bypass_actors"], [])
        self.assertEqual(sorted(rule_types(self.checks)),
                         ["deletion", "non_fast_forward", "required_status_checks"])
        self.assertEqual(sorted(rule_types(self.working)), ["deletion", "non_fast_forward"])

    def test_master_requires_exactly_the_ci_jobs(self):
        rule = [r for r in self.checks["rules"] if r["type"] == "required_status_checks"][0]
        checks = rule["parameters"]["required_status_checks"]
        required = sorted(check["context"] for check in checks)
        self.assertEqual(
            required, ci_job_names(),
            "the checks master requires and the jobs CI runs differ. Update "
            ".github/rulesets/master-history-and-checks.json, docs/project/release-gate.md and the "
            "ruleset in GitHub together, or promotions will wait on a check that never runs.")

    def test_a_required_check_only_counts_when_github_actions_reports_it(self):
        rule = [r for r in self.checks["rules"] if r["type"] == "required_status_checks"][0]
        for check in rule["parameters"]["required_status_checks"]:
            self.assertEqual(check["integration_id"], GITHUB_ACTIONS_APP, check["context"])
        # A tested commit is fast-forwarded, so "up to date with the base" has no meaning here.
        self.assertFalse(rule["parameters"]["strict_required_status_checks_policy"])

    def test_the_bypass_covers_one_rule_and_one_kind_of_actor(self):
        self.assertEqual(rule_types(self.lock), ["update"])
        self.assertEqual(
            self.lock["bypass_actors"],
            [{"actor_id": None, "actor_type": "DeployKey", "bypass_mode": "always"}])

    def test_no_ruleset_on_master_carries_a_rule_that_would_refuse_every_promotion(self):
        for record in (self.checks, self.lock):
            for refused in ("pull_request", "required_signatures", "required_linear_history",
                            "merge_queue"):
                self.assertNotIn(refused, rule_types(record), record["name"])


class ThesisVersionTests(unittest.TestCase):
    """The thesis version stays where it is: a ruleset file, a CI step, the page."""

    def setUp(self):
        self.kept = ruleset("thesis-kept.json")
        self.ci = read(os.path.join(WORKFLOWS, "ci.yml"))
        self.doc = " ".join(read(GATE_DOC).split())

    def test_the_ruleset_lets_nobody_change_or_delete_the_branch(self):
        self.assertEqual(self.kept["target"], "branch")
        self.assertEqual(self.kept["enforcement"], "active")
        self.assertEqual(self.kept["bypass_actors"], [])
        self.assertEqual(self.kept["conditions"]["ref_name"],
                         {"include": ["refs/heads/thesis-v1.0"], "exclude": []})
        self.assertEqual(sorted(rule_types(self.kept)),
                         ["deletion", "non_fast_forward", "update"])

    def test_ci_compares_the_branch_with_its_commit_on_every_run(self):
        step = self.ci.split("- name: The thesis version is where it was", 1)[1]
        step = step.split("\n      - name:", 1)[0]
        self.assertIn("git ls-remote", step)
        self.assertIn("refs/heads/thesis-v1.0", step)
        self.assertIn('test "$found" = "%s"' % THESIS_COMMIT, step)
        # A step that may fail without failing the job would hold nothing.
        self.assertNotIn("continue-on-error", self.ci)
        self.assertNotIn("|| true", step)
        self.assertNotIn("|| echo", step)

    def test_the_page_names_the_same_commit_and_says_what_is_in_force(self):
        self.assertIn("`%s`" % THESIS_COMMIT, self.doc)
        self.assertIn("### What is in force today", self.doc)
        for needle in ("`Ary's Approval` (id 30905785)",
                       "`dev and qa: history kept` (id 30915199)",
                       "| 2, on `master` | not entered |",
                       "| 4, on `thesis-v1.0` | not entered |"):
            self.assertIn(needle, self.doc)

    def test_a_checkout_that_knows_the_branch_has_it_at_that_commit(self):
        import subprocess

        if not os.path.exists(os.path.join(REPO, ".git")):
            self.skipTest("not a git checkout")
        try:
            known = subprocess.run(
                ["git", "-C", REPO, "rev-parse", "--verify", "--quiet",
                 "refs/remotes/origin/thesis-v1.0"],
                capture_output=True, text=True, timeout=60)
        except (OSError, subprocess.SubprocessError):
            self.skipTest("git could not be run")
        if known.returncode != 0:
            self.skipTest("this checkout did not fetch thesis-v1.0; the CI step asks GitHub")
        self.assertEqual(known.stdout.strip(), THESIS_COMMIT)


class PromotionWorkflowTests(unittest.TestCase):
    def setUp(self):
        self.text = read(os.path.join(WORKFLOWS, "promote-to-master.yml"))
        self.code = "\n".join(
            line for line in self.text.split("\n") if not line.lstrip().startswith("#"))

    def test_the_actions_token_cannot_write(self):
        self.assertIn("permissions:\n  contents: read\n", self.code)
        self.assertNotRegex(self.code, r":\s*write\b")

    def test_the_push_is_made_with_the_key_the_ruleset_lets_past(self):
        self.assertIn("ssh-key: ${{ secrets.PROMOTE_DEPLOY_KEY }}", self.code)
        promote = self.code.split("\n  promote:\n", 1)[1]
        self.assertIn("environment: release", promote)
        self.assertIn("needs: check", promote)
        # The key is named only in the job that waits for the reviewer.
        self.assertNotIn("PROMOTE_DEPLOY_KEY", self.code.split("\n  promote:\n", 1)[0])

    def test_master_is_only_ever_fast_forwarded_to_the_commit_that_was_checked(self):
        promote = self.code.split("\n  promote:\n", 1)[1]
        self.assertIn('SHA="${{ needs.check.outputs.sha }}"', promote)
        self.assertIn('git merge --ff-only "${SHA}"', promote)
        self.assertIn("git push origin master", promote)
        self.assertNotRegex(self.code, r"push[^\n]*(--force|-f\b|\+)")

    def test_it_promotes_only_when_started_by_hand_from_qa(self):
        check = self.code.split("\n  check:\n", 1)[1].split("\n  promote:\n", 1)[0]
        self.assertIn("if: github.event_name == 'workflow_dispatch'", check)
        self.assertIn("if: github.ref != 'refs/heads/qa'", check)
        self.assertIn("if: inputs.confirm != 'promote'", check)
        self.assertIn('SHA="${GITHUB_SHA}"', check)

    def test_a_change_to_the_file_runs_it_once_so_github_lists_it(self):
        """Without this the workflow cannot be started until master holds it."""

        trigger = self.code.split("\non:\n", 1)[1].split("\npermissions:", 1)[0]
        self.assertIn("workflow_dispatch:", trigger)
        self.assertRegex(trigger, r"push:\n\s+branches: \[dev, qa\]\n\s+paths:\n\s+- "
                                  r"\.github/workflows/promote-to-master\.yml")
        registered = self.code.split("\n  registered:\n", 1)[1].split("\n  check:\n", 1)[0]
        self.assertIn("if: github.event_name != 'workflow_dispatch'", registered)
        self.assertNotIn("git ", registered)
        self.assertNotIn("checkout", registered)

    def test_it_asks_for_the_same_checks_the_ruleset_requires(self):
        prefixes = re.findall(r'startswith\("(\w+)"\)', self.code)
        self.assertEqual(sorted(prefixes), ["macos", "ubuntu", "windows"])
        for name in ci_job_names():
            self.assertTrue(name.startswith(tuple(prefixes)), name)

    def test_it_refuses_an_environment_with_no_reviewer(self):
        self.assertIn("required_reviewers", self.code)


class GateDocumentTests(unittest.TestCase):
    def setUp(self):
        self.doc = read(GATE_DOC)
        self.flat = " ".join(self.doc.split())

    def test_the_page_gives_every_value_the_files_hold(self):
        for name in sorted(os.listdir(RULESETS)):
            record = ruleset(name)
            self.assertIn("`%s`" % record["name"], self.doc, name)
        for job in ci_job_names():
            self.assertIn("- `%s`" % job, self.doc)
        for label in ("Restrict deletions", "Block force pushes", "Restrict updates",
                      "Require status checks to pass", "Deploy keys", "Include by pattern"):
            self.assertIn(label, self.flat)

    def test_the_page_names_the_rules_that_must_stay_off(self):
        section = self.doc.split("### Rules that must stay off", 1)[1].split("\n## ", 1)[0]
        for label in ("Require a pull request before merging", "Require signed commits",
                      "Require linear history"):
            self.assertIn(label, section)

    def test_the_page_gives_the_one_time_setup(self):
        for needle in ("PROMOTE_DEPLOY_KEY", "Allow write access", "Required reviewers",
                       "ssh-keygen -t ed25519", "environment secret", "Delete both files"):
            self.assertIn(needle, self.flat)

    def test_every_refusal_the_workflow_can_give_is_explained(self):
        workflow = read(os.path.join(WORKFLOWS, "promote-to-master.yml"))
        table = self.doc.split("## 4. What a refusal means", 1)[1].split("\n## ", 1)[0]
        refusals = re.findall(r'echo "::error::([^"]+)"', workflow)
        self.assertGreaterEqual(len(refusals), 8)
        quoted = re.findall(r"`([^`]+)`", table)
        for message in refusals:
            self.assertTrue(
                any(phrase in message for phrase in quoted),
                "docs/project/release-gate.md section 4 has no row for: %s" % message)

    def test_the_page_says_what_has_not_been_tried(self):
        self.assertIn("has not yet run end to end", self.flat)
        self.assertIn("not reproduced here", self.flat)

    def test_the_other_documents_point_here(self):
        readme = read(os.path.join(REPO, "README.md"))
        decisions = read(os.path.join(REPO, "docs/project/DECISIONS.md"))
        self.assertIn("docs/project/release-gate.md", readme)
        self.assertIn("docs/project/release-gate.md", decisions)
        record = decisions.split("## ADR-015", 1)[1].split("\n## ADR-", 1)[0]
        for needle in ("ruleset", "deploy key", "Amended"):
            self.assertIn(needle, record)


if __name__ == "__main__":
    unittest.main()
