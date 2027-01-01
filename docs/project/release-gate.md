# How `master` is protected, and how work reaches it

`master` is the release branch. Since 30 December 2026 it holds the rework, put
there by its author; the thesis version is kept on the branch `thesis-v1.0`
(commit `206cb4d`). This page is the whole of the gate in front of `master`: what GitHub enforces, what the maintainer
sets up once, how a promotion is run, and what each refusal means.

Three branches carry the work.

| Branch | What it is | How it moves |
| --- | --- | --- |
| `dev` | Development. Everything lands here first. | Ordinary pushes and pull requests. |
| `qa` | A commit of `dev` put forward as a release candidate. | A fast-forward push of a `dev` commit: `git push origin dev:qa`. |
| `master` | The release. | Only by the promotion below. |

## 1. What GitHub enforces: four rulesets

They are set under **Settings, Rules, Rulesets**. The same values are kept as
files in [`.github/rulesets/`](../../.github/rulesets/), which is where the tests
read them, so this page, the files and the CI jobs cannot drift apart.

### What is in force today

Read from GitHub on 30 December 2026, with the command of section 5.

| Ruleset of this page | Its name in GitHub | In force |
| --- | --- | --- |
| 1, on `master` | `Ary's Approval` (id 30905785) | **Yes**, since 30 December 2026: no deletion, no force push, the six checks. |
| 2, on `master` | not entered | **No.** It is entered when the next promotion is prepared, because it needs the deploy key and the environment of section 2. |
| 3, on `dev` and `qa` | `dev and qa: history kept` (id 30915199) | **Yes**, since 30 December 2026: no deletion, no force push. |
| 4, on `thesis-v1.0` | not entered | **No.** A CI job compares the branch with its commit on every run (see ruleset 4). |

So today `master` takes only a commit that has passed the six checks, and it
cannot be deleted or rewritten. Without ruleset 2, a person with write access
can still push such a commit to `master` directly, without the promotion of
section 3.

Ruleset 1 has another name in GitHub than in its file. A name is a label: the
rules are the ones of the table below.

`master` has **two** rulesets and that is deliberate. A bypass applies to every
rule of the ruleset it is on. The promotion has to be let past one rule, the
restriction on updates, and must not be let past the others. So the rules
nobody may bypass sit in a ruleset with an empty bypass list, and the one rule
the promotion is let past sits alone in a second ruleset.

### Ruleset 1: `master: history kept, tested commits only`

| Field | Value |
| --- | --- |
| Ruleset Name | `master: history kept, tested commits only` |
| Enforcement status | Active |
| Bypass list | empty |
| Target branches | Include by pattern: `master` |
| Rules | **Restrict deletions**, **Block force pushes**, **Require status checks to pass** |

Under *Require status checks to pass*, both sub-options stay unticked ("Require
branches to be up to date before merging" and "Do not require status checks on
creation"), and these six checks are added, each with GitHub Actions as its
source:

- `ubuntu-latest / Python 3.10`
- `ubuntu-latest / Python 3.13`
- `windows-latest / Python 3.9`
- `windows-latest / Python 3.13`
- `macos-latest / Python 3.9`
- `macos-latest / Python 3.13`

They are the jobs of `.github/workflows/ci.yml`. A commit that has passed them
on `qa` is accepted on `master` as the same commit; GitHub asks only that the
checks have passed on the commit, wherever it was first pushed.

### Ruleset 2: `master: promotion only`

| Field | Value |
| --- | --- |
| Ruleset Name | `master: promotion only` |
| Enforcement status | Active |
| Bypass list | **Deploy keys**, always |
| Target branches | Include by pattern: `master` |
| Rules | **Restrict updates** ("Allow fork syncing" unticked) |

With this active, nobody can push to `master`: not the maintainer, not a
collaborator, not an app or an agent with write access. The only thing let
past is a deploy key, and section 2 puts the only deploy key where one job
alone can read it, after an approval.

### Ruleset 3: `dev and qa: history kept`

| Field | Value |
| --- | --- |
| Ruleset Name | `dev and qa: history kept` |
| Enforcement status | Active |
| Bypass list | empty |
| Target branches | Include by pattern: `dev`, and `qa` |
| Rules | **Restrict deletions**, **Block force pushes** |

Lighter on purpose. The working branches cannot be deleted or rewritten, and
everything else about them stays as it is.

### Ruleset 4: `thesis-v1.0: kept as it is`

| Field | Value |
| --- | --- |
| Ruleset Name | `thesis-v1.0: kept as it is` |
| Enforcement status | Active |
| Bypass list | empty |
| Target branches | Include by pattern: `thesis-v1.0` |
| Rules | **Restrict deletions**, **Block force pushes**, **Restrict updates** ("Allow fork syncing" unticked) |

The branch `thesis-v1.0` is the thesis version of 2020, at commit
`206cb4d303da65cda91a9d041d818520a145e668`. Nothing is added to it, so with
this ruleset nobody can push to it at all.

One thing holds the branch whether the ruleset is entered or not: on every run,
a CI job asks GitHub where `thesis-v1.0` points and fails when the answer is not
that commit. So a branch that was moved or deleted turns the next run red. The
job cannot stop the change; the ruleset can.

### Rules that must stay off

Each of these would refuse every promotion, so they are left unticked on
`master`:

- **Require a pull request before merging.** The promotion fast-forwards
  `master` to the commit that was tested. A pull request cannot do that:
  merging one always writes a new commit, so `master` would never be the
  commit that passed.
- **Require signed commits.** The project's commits are not signed.
- **Require linear history.** A merge commit on `dev` would then block the
  promotion that carries it.

The branch is targeted by name and not as "the default branch", so the rules
stay on `master` if the default branch is ever changed.

## 2. What the maintainer sets up once, before the first promotion

None of this is in the repository, because none of it can be: it is settings
and one secret.

**The `release` environment** (Settings, Environments, New environment, name
`release`):

1. Tick **Required reviewers** and add the approver.
2. Under **Deployment branches and tags**, choose *Selected branches and tags*
   and add `qa`. A run started from any other branch is then refused by GitHub
   before it can read the key.

**The promotion key.** On any computer, in an empty folder:

```
ssh-keygen -t ed25519 -C "virusmapper promotion" -f promote_key
```

Press Enter twice when it asks for a passphrase; the key must have none. Two
files appear.

3. `promote_key.pub`, the public half: Settings, Deploy keys, **Add deploy
   key**. Title `promotion`, paste the one line of the file, tick **Allow write
   access**.
4. `promote_key`, the private half: Settings, Environments, `release`,
   **Add environment secret**. Name `PROMOTE_DEPLOY_KEY`, value the whole file
   including its first and last lines.
5. Delete both files. The only copy of the private half is now the one GitHub
   releases to the approved job.

It must be an **environment** secret and not a repository secret. A repository
secret is readable by any workflow on any branch; an environment secret is
released only to a job that names the environment, and that job waits for the
reviewer.

Keep it the only deploy key with write access. The bypass in ruleset 2 names
deploy keys as a kind and cannot name one key.

## 3. Running a promotion

1. Move `qa` to the commit to be released and wait until all six CI jobs are
   green on it.
2. Start **Promote qa to master** from the `qa` branch, with `promote` typed as
   the confirmation.
   - `master` holds the workflow since 30 December 2026, so that is Actions,
     *Promote qa to master*, **Run workflow**, Branch `qa`.
   - From the command line or the API it is
     `gh workflow run promote-to-master.yml --ref qa -f confirm=promote`.
3. The run checks everything it can and then waits. The reviewer opens the run,
   chooses **Review deployments**, and approves.
4. `master` is fast-forwarded to the commit that was checked. If `qa` has moved
   on in the meantime, the commit approved is still the one promoted.

## 4. What a refusal means

| It says | It means | What to do |
| --- | --- | --- |
| `input 'confirm' must be exactly: promote` | The confirmation was mistyped. | Start it again. |
| `start this from the qa branch` | The run was started on another branch. | Start it again with Branch `qa`. |
| `qa has moved since this run was started` | A push landed on `qa` in between. | Start it again. |
| `qa has nothing master does not already have` | There is nothing to promote. | Nothing. |
| `master has commits qa does not` | A fast-forward is impossible. | Rebase `qa` on `master`. This should never happen while ruleset 2 is active. |
| `no 'release' environment` or `has no required reviewer` | Section 2, step 1 is missing. | Do it. The gate refuses to exist without a reviewer. |
| `CI is not uniformly green`, or `no CI check runs found` | A CI job failed, was cancelled, is still running, or never ran on that commit. | Wait, or fix it on `dev` and move `qa` again. If GitHub itself cancelled a job because it had no machine free, which it reports as "The job was not acquired by Runner" and which happens to the macOS jobs, open the CI run and choose **Re-run failed jobs**. |
| `no PROMOTE_DEPLOY_KEY secret` | Section 2, steps 3 and 4 are missing. | Do them, then start again. |
| `GH013: Repository rule violations` on the push | GitHub's own rules refused what the workflow accepted. | Read which rule it names. It means this page and the settings disagree; fix whichever is wrong. |

## 5. Keeping it true

- **To see what is actually in force**, open Settings, Rules, Rulesets, or ask
  GitHub which rules apply to the branch:
  `gh api repos/ARYrt/VirusMAPPER/rules/branches/master`. An empty list means
  nothing protects it. Each rule it returns should be one from section 1.
- **If the CI jobs change** (an operating system, a Python version, the job
  name), the six names in ruleset 1 change with them, in GitHub and in
  `.github/rulesets/master-history-and-checks.json`. `tests/test_release_gate.py`
  fails until the file matches `ci.yml`. If the setting in GitHub is forgotten,
  promotions wait for ever on a check that no longer runs.
- **The files in `.github/rulesets/` do not configure anything by being
  there.** GitHub reads its settings, not these files. They can be loaded under
  Rulesets, New ruleset, *Import a ruleset*; that route has not been tried on
  this repository, and the tables above are the values to enter by hand.
- **The whole path has not yet run end to end.** The first promotion, on 30
  December 2026, was made by hand, because none of section 2 had been set up
  and no ruleset had been entered: `qa` and then `master` were fast-forwarded
  to a commit of `dev` that had passed all six CI jobs, on the author's
  instruction, with no forced push and no merge commit. That is the same end
  state the workflow produces, reached without its checks on who approved. The
  second promotion, on 31 December 2026, was made by hand in the same way,
  because section 2 had still not been set up. Ruleset 1 was in force by then,
  and GitHub took the push because the commit had passed the six checks. So
  the next promotion is still the first time the key, the two rulesets of
  `master` and the workflow meet. Each part rests on what is written in section 6. If GitHub
  refuses the push, the last row of the table in section 4 applies, and nothing
  has been changed on `master`.
- **Rulesets 1 and 3 have been in force since 30 December 2026; rulesets 2 and
  4 are not entered.** Earlier on that day nothing but habit protected
  `master`: a pull request was merged into it ahead of any decision, and was
  undone by a forced push. GitHub refuses both of those now. The command at
  the top of this section shows what is in force at any moment, and the table
  "What is in force today" in section 1 is corrected when that changes.
- **A repository administrator can always edit or disable a ruleset.** The gate
  stops accidents and anything acting with ordinary write access. It is not a
  control on the owner.

## 6. Why it is built this way

Three facts about GitHub decided it. They are dated 30 December 2026, each says
how it is known, and they are the first things to check again if this ever
stops working.

1. **The built-in Actions token cannot be exempted from a ruleset on a personal
   repository.** Other personal repositories report GitHub answering "Actor
   GitHub Actions integration must be part of the ruleset source or owner
   organization" when it is added to a bypass list. *Known from those reports
   and not reproduced here.* So the push that updates `master` is made with a
   deploy key, which GitHub's documentation does list as something a bypass
   list can hold, and the workflow asks for no write permission at all.
2. **A workflow can be started by hand only if its file is on the default
   branch, or if it has already run once.** GitHub's documentation states the
   first half. *Both halves were tested on this repository:* starting this
   workflow before it had ever run was answered "Not Found", and starting the
   project-page workflow, which had run and was not on `master` either at the
   time, was accepted. So a change to this workflow's own file runs it once, promoting
   nothing, which is enough for GitHub to list it.
3. **A required check is satisfied by the commit, not by the branch.** GitHub's
   documentation says that once the checks have passed, a commit may be merged
   or "pushed directly to the protected branch". *Known from the documentation
   and not yet exercised here.* It is what lets a tested commit be
   fast-forwarded onto `master` without a pull request and without bypassing
   the checks.

The decision itself is ADR-015 in [`docs/project/DECISIONS.md`](DECISIONS.md).
