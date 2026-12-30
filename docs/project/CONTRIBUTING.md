# Contributing to VirusMAPPER 2.0

This tool is **co-maintained**. It has to stay usable and changeable by someone
other than whoever made the last change: its author, a student who inherits it
in the laboratory, or an assistant working with either of them. That is a
design requirement (ADR-020 in [`docs/project/DECISIONS.md`](DECISIONS.md)), and most of what
follows is checked by the build rather than left to memory.

Work happens on `dev`; `qa` is where the bundles are built and tried; `master`
is the release branch, and a promotion to it is a workflow that asks for a
human approval ([`docs/project/release-gate.md`](release-gate.md)). `master` has
held this rework since 30 December 2026.

**The code is open source under the MIT licence** (the `LICENSE` file). A
contribution is offered under the same licence. The `NOTICE` file says where
each part of the code comes from: keep it true when you add something that is
not your own work, and add nothing whose licence does not allow it.

**The tool uploads nothing.** A person's sequence data stays on the computer
where the tool runs. The installed tool contacts nothing during a run and needs
no service to work, and no change that would alter that is accepted, whatever
it would add. BLAST+ is started with its own usage report to NCBI turned off
(ADR-037).

## Where things are

The top of the repository is what a person sees after they extract the
download, so it stays short, and `tests/test_layout.py` fails when a new name
appears there.

- A guide for somebody who uses the program goes in `docs/`.
- A document about the project (a plan, a record, a rule) goes in
  `docs/project/`.
- Notes about how the project is run are not kept in the repository: who is
  reviewing what, what is still to be decided and by whom, and proposals that
  have not been accepted. The pages here say what the tool does and how to
  change it. `tests/test_public_pages.py` holds them to that.
- A picture goes in `docs/images/`, and a script makes it.
- A file that only a test reads goes under `tests/`.

GitHub's "Download ZIP" leaves out `tests/`, `scripts/`, `benchmarks/`, `site/`
and `.github/` (the `export-ignore` lines in `.gitattributes`). **To change the
code, use `git clone`**, which gets everything. Anything the program needs at
run time must therefore live in `virusmapper/`, `packaging/` or `testdata/`.

---

## The rule

**A change that alters behaviour updates, in the same change:**

| What | When | Where |
| --- | --- | --- |
| **Tests** | always | `tests/` |
| **The three walkthroughs** | anything a user types or sees has changed | [`docs/walkthrough-windows.md`](../walkthrough-windows.md), [`docs/walkthrough-linux.md`](../walkthrough-linux.md), [`docs/walkthrough-macos.md`](../walkthrough-macos.md) |
| **The option reference** | an option was added, removed or changed | [`docs/arguments.md`](../arguments.md) |
| **A decision record** | a decision was taken or reversed | [`docs/project/DECISIONS.md`](DECISIONS.md) |
| **The changelog** | always | [`docs/project/CHANGELOG.md`](CHANGELOG.md) |
| **The README** | install, commands, outputs or status changed | [`README.md`](../../README.md) |

A fix comes with a test that names the defect. A new behaviour comes with a test
that pins it. If a change cannot be tested, say why in the change itself.

## What is not accepted

- **A large edit to one file that arrives without tests.** The thesis version
  was one file of 1,640 lines that one person understood. An assistant can
  write a plausible replacement faster than anyone can read it, and a change
  nobody has verified is how the result-changing defects in
  [`docs/project/AUDIT_REPORT.md`](AUDIT_REPORT.md) got there. Break the change up, test each
  part, and say what was verified and how.
- **Any performance claim without the measurement behind it.** No sensitivity,
  no specificity, no false positive rate, no limit of detection, no accuracy
  figure, in code, in an output or in a document. None has been measured. A test
  searches the documents, the code and the files of a run for the usual words
  of such a claim and fails the build. It knows the words on its list
  (`tests/wording.py`), so a claim in other words still needs a reader.
- **Any wording that turns an alignment into a diagnosis.** A record means that
  reads aligned to a reference. It does not mean a plant is infected, and it
  does not establish the species. The words come from
  `virusmapper/core/constraints.py`; change them there or not at all.
- **Showing the score on its own.** `confidence_percent` is a read-distribution
  score, not a probability. Any interface that shows it shows the call, the
  identity and the flags with it. `demo_divergent` is the reason.
- **Silently dropping anything.** If the pipeline discards, clips or
  down-weights something, it raises a named flag (`core/flags.py`) and the
  report shows it.
- **A committed derived file.** No BLAST index, no build output, no result.
  The bundled test files and the README pictures are generated by scripts and
  the scripts are what is reviewed.
- **A secret, or a personal address.** No API key, no token, no password. The
  one e-mail address in the code is the address that bug reports are written
  to.
- **A new third-party dependency in the engine.** `virusmapper/core/` uses the
  standard library only, and imports no UI toolkit. That is what lets it run
  from a bundle on a laboratory computer and be tested without a display.
- **A way to the network in the engine.** No module of `virusmapper/core/`
  imports one. The two places that may start another program are listed by
  name in `tests/test_base.py`.

## Before you push

```sh
python -m pip install -e ".[dev]"

ruff check .
python -m pytest -q
```

The window's tests need no display. One of them drives the page in a real
browser, needs Node with Playwright, and is skipped, saying so, without it:

```sh
npm install --no-save playwright && npx playwright install chromium
VIRUSMAPPER_PAGE_TEST=1 python -m pytest -q tests/test_gui.py
```

The end-to-end tests need `blastn` and `makeblastdb`
(`virusmapper doctor` says whether they work). Without them those tests are
skipped on your computer, so **read the skip count**: a run that skipped the
integration tests has not tested the pipeline. On CI a job without BLAST+
fails.

Then, if you touched what they are generated from:

```sh
python scripts/make_testdata.py        # the bundled samples and their expected calls
git status --short testdata            # the committed bytes must not have moved by accident

python scripts/make_readme_images.py   # the README's terminal captures, from real runs
python scripts/build_site.py --out _site   # the project page; open _site/index.html
```

`make_testdata.py` is deterministic. If `testdata/` changes, either the
simulator changed, which is a result-changing change and needs saying, or the
expected calls did, which needs a test.

## What the checks protect

The rules below are the base of the tool. Each is held by a test, so a change
that breaks one turns the build red, whoever made the change. CI runs all of
them on every push and every pull request, on Windows, Linux and macOS.

| The rule | What holds it |
| --- | --- |
| A run opens no connection, the engine has no way to the network, and BLAST+ is started with its usage report turned off. | `tests/test_base.py` runs the three bundled samples with every connection refused. |
| The engine needs the standard library only. | `tests/test_base.py` |
| No performance figure, no word of diagnosis, and the score is never called a probability: in the documents, in the code and in every file a run writes. | `tests/wording.py`, used by `test_constraints.py`, `test_docs_sync.py`, `test_site.py` and `test_public_pages.py` |
| The confirmation notice is in every output that a person reads. | `tests/test_constraints.py`, `tests/test_pdfreport.py` |
| [`DATA_CONTRACT.md`](DATA_CONTRACT.md) lists what a run writes: every key, column and file. | `tests/test_contract.py` compares the page with real runs, in both directions. |
| The three bundled samples give the numbers they gave before. | `tests/test_contract.py` with `tests/golden/demo_numbers.json`; `tests/test_testdata.py` |
| Every failure is said in plain words, and `--json` prints JSON and nothing else. | `tests/test_base.py`, `tests/test_first_run.py` |
| A first run from a downloaded copy works by itself. | `tests/test_first_run.py` |
| No reads or results of a laboratory, no key and no password are tracked. | `tests/test_base.py` |
| The pages say what the tool does, not how the project is run. | `tests/test_public_pages.py` |
| One name, one version line, the licence and the credits. | `tests/test_name.py`, `tests/test_licence.py`, `tests/test_base.py` |
| The download is short, and every link between the documents leads to a file. | `tests/test_layout.py` |
| The walkthroughs show real commands, and every option is documented. | `tests/test_docs_sync.py` |
| Every function and class starts with one plain line. | `tests/test_docstrings.py` |
| The project page states no performance figure and offers no download. | `tests/test_site.py`; its rules are in [`site/README.md`](../../site/README.md) |
| The thesis version is where it was. | A step of `.github/workflows/ci.yml` asks GitHub on every run; `tests/test_release_gate.py` |
| `master` takes tested commits only. | [`release-gate.md`](release-gate.md), `tests/test_release_gate.py` |

CI also runs the commands of the walkthroughs for real (`doctor`, `db index`
and the three bundled samples), starts the program from its start file, and
writes the bundled test data again to compare it byte for byte with what is
committed.

**If you change a number on purpose**, say so. `python scripts/make_golden.py`
writes `tests/golden/demo_numbers.json` again; commit it with the change and
name the reason in the changelog. A number that moved without a reason is a
fault.

**What no check holds.** These still need a person:

- A claim made in words that are not on the list of `tests/wording.py`.
- Whether a link to another website still works.
- What a picture shows.
- That a change came with its changelog entry and its decision record.
- The settings in GitHub. The tests hold the written record of the rulesets,
  not the rulesets themselves ([`release-gate.md`](release-gate.md), section 5).
- What BLAST+ does by itself. The tests read how it is started, and ask it
  whether its usage report is off. They do not watch its connections.

A red build is a fact about the code, not an obstacle. Do not skip, disable or
loosen a test to get past it; fix what it found, or change the test in the same
change with the reason written down.

## Commits

- Commit to `dev`. Keep one concern per commit where you can.
- Say what changed and why, and what you ran to check it.
- Work done with an assistant is credited to both: the author's line is the
  person's, and the assistant is named in a `Co-Authored-By` trailer.

## Changing what the tool may claim

If a validation study is ever run — characterised material, an independent
assay, a design agreed beforehand — then measured figures belong in
the tool, with the study cited beside each one. That is a change to
`virusmapper/core/constraints.py`, to its tests, to ADR-018, and to every
document that currently says nothing has been measured. It is made deliberately,
in one change, by someone who has read the study. It is never made by editing a
sentence in the README.
