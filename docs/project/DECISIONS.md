# Architecture Decision Records

Each record states the decision, why, and what would change it. Dates are when the decision was
taken, not when it was implemented.

---

## ADR-001 — The CLI is the native interface; the desktop window is optional
**2026-12-30. Accepted.**

The pipeline moves into `virusmapper.core`, which imports no UI toolkit. The CLI is the reference
interface; the Tk window becomes a thin optional client over the same engine.

*Why.* Requested by the project owner. It is also what the audit's worst engineering defects
demand: `threading.Thread(target=self._collapse_and_align())` calls its target immediately and
hands the thread `None`, so the whole pipeline runs inside a Tk callback, and `progress.pump()`
pumps the Tk event loop once per FASTQ line. Neither is fixable while the UI owns the pipeline. A
CLI is also the only interface that can be tested in CI and scripted by a lab.

*What would change it.* Nothing short of the owner reversing the requirement.

---

## ADR-002 — Tk is kept for the optional UI
**2026-12-30. Superseded by ADR-030.**

Rather than React/FastAPI, Tauri or Electron.

*Why.* It is already written, adds no dependency to the installer, works offline, and the UI is
explicitly secondary. Tauri would add a Rust toolchain to the build and still not solve bundling
the BLAST+ toolchain; Electron costs the same with a larger baseline.

*What would change it.* A requirement for a web-served or multi-user interface, or for a visual
standard Tk cannot meet. Because the engine has no UI import after ADR-001, replacing the front end
later is additive.

---

## ADR-003 — BLAST+ and Magic-BLAST are bundled; Bowtie2 is not
**2026-12-30. Accepted.**

minimap2 is offered as an optional additional backend.

*Why.* NCBI states that BLAST is public domain, so it redistributes with no licence friction, and
Magic-BLAST is the aligner the existing pipeline and its parameters were built around. minimap2 is
MIT. Bowtie2 is GPL-3, and nothing in the pipeline requires it, so bundling it would take on
copyleft obligations for no gain.

*What would change it.* A measured need for Bowtie2's behaviour. The licence consequence would then
have to be accepted deliberately.

---

## ADR-004 — The reference catalogue is built or fetched, never bundled or committed
**2026-12-30. Accepted.**

`db build` builds it locally; releases may carry it as a versioned, checksummed asset. The
installer contains only a small demo catalogue for the walkthrough.

*Why.* The intake form asked for a modular build script and no large bundled database. A
production plant-virus index is hundreds of megabytes, GitHub Releases caps a file at 2 GB, and the
`dev` branch already commits binary BLAST index files — which must not continue, because git keeps
them forever. Separating the catalogue also lets it be updated without reshipping the application
and makes its version a manifest field.

*What would change it.* A requirement for a fully offline first run with no download at all, which
would mean a second, larger installer variant rather than a change to the default.

---

## ADR-005 — Thresholds are explicit, overridable, and never silently drop a hit
**2026-12-30. Accepted.**

`COVERAGE_FRACTION = 0.1` is replaced by named thresholds, each a CLI argument. Anything with a
retained hit is reported; thresholds set `call` to `detected`, `weak` or `below_threshold`.
Overriding any default prints a warning before the run and raises `threshold_overridden` on the
report.

*Why.* The intake form chose flagging weak hits over dropping them, and custom thresholds behind a
warning. The audit found the opposite everywhere: a bare 10% breadth gate with no depth, identity,
E-value or read floor, plus four places where data was dropped with no record — single-read
references, reads spanning the reference terminus, tie positions, and secondary alignments slipping
past a string comparison against `"256"`.

*What would change it.* Validation data justifying different defaults. The mechanism stays.

---

## ADR-006 — The PVDP statistic is implemented as "confidence", never as "probability"
**2026-12-30. Accepted. Supersedes the 2026-12-30 draft that reserved these fields unimplemented.**

Evenness, dispersion and the logistic score from Gutiérrez et al. 2021 §2.4 are implemented as
`evenness`, `dispersion` and `confidence_percent`, with a `confidence_basis` field naming the fit.
No field is called `probability`.

*Why.* The paper gives the derivation in full: `E` is Shannon's index over 100 relative-position
bins normalised by ln(100), `D` measures the cumulative-sum vector's divergence from uniform, and
the score is `logit(P) = −4.43 + 14.64·E − 0.08·D` fitted to twelve characterised datasets. So the
figure is an empirical confidence that the hit distribution along a reference looks like a true
positive, and "100.0" is the logistic saturating. It is not a probability that the plant is
infected. Presenting it as a probability on a document a laboratory may treat as diagnostic would be
the unverified claim the project brief forbids; presenting it as confidence, with the basis named
and the paper cited, is accurate and still useful.

*What remains open.* Two scaling details in `D` — whether `CS` is on a 0–1 or 0–100 scale, and
whether `N` is dataset reads or per-reference hits — which the paper leaves open. Until
`outputTables.py` settles them the computed value is flagged as unverified scaling, so no output
claims to reproduce the paper's numbers when it may not.

*What would change it.* `outputTables.py`, which would clear the flag. Nothing would make the field
be called probability.

---

## ADR-007 — Reinforcement learning is not used
**2026-12-30. Accepted.**

No RL, and no bandit policy, in v1 or planned.

*Why.* RL needs a real sequential decision problem. The only candidate here is adaptively
prioritizing NCBI queries or reference panels under an API budget — and a throttled client with a
content-addressed cache and a fixed, documented query list solves that completely, reproducibly,
and in a way a reviewer can audit. A learned policy would make the database build non-deterministic,
which directly contradicts the provenance goal: a rebuild must produce the same catalogue from the
same queries. Detection itself is not sequential; it is alignment, and deterministic alignment is
the source of truth.

*What would change it.* A genuine budget-constrained sequential problem with a measurable reward
and a deterministic baseline to beat. The baseline would have to exist and be measured first.

---

## ADR-008 — Confirmation by an independent assay is always stated
**2026-12-30. Accepted.**

`confirmation_required` is fixed `true` in the evidence record and rendered on every report. It
cannot be switched off.

*Why.* EPPO PM 7/151 and VALITEST D2.2 both hold that HTS detection does not establish causality
and must be confirmed by a targeted assay. The tool may be used on regulated material. A field that
cannot be disabled is the cheapest available guard against the tool's output being read as a
diagnosis.

*What would change it.* Nothing. If a future version is formally validated against reference control
material, that validation is reported alongside this, not in place of it.

---

## ADR-009 — The licence is MIT, and no source file of PVDP is included
**2026-12-30. Accepted.**

The source code is released under the MIT licence. The `LICENSE` file is at the top of the
repository, and `NOTICE` says where each part of the code comes from.

The method of the published PVDP article is written again in this code, and the article is cited.
No source file and no database of that pipeline is included. `NOTICE` names the numeric constants
of the method and gives the credit for them.

*What would change it.* A part added later under another licence, which `NOTICE` would then name.

---

## ADR-010 — The run manifest is mandatory and written even on failure
**2026-12-30. Accepted.**

*Why.* Reproducibility is the differentiator against the cloud tools, and it is cheap: pin the tool
versions, the catalogue version and checksum, the ICTV MSL, the resolved parameters and which were
overridden. Today a result records neither the database it came from nor the thresholds that
produced it, and the database has not been rebuilt since June 2020. Writing the manifest on failure
too makes a failed run as auditable as a successful one, which matters when the failure is an NCBI
429 or a checksum mismatch.

*What would change it.* Nothing.

---

## ADR-011 — The portable bundle ships BLAST+, and that is what makes one-step install possible
**2026-12-30. Accepted.**

*Why.* "Install and first use as simple as possible" is incompatible with "first, install BLAST+
yourself". BLAST+ is in the public domain by NCBI's own statement, so the released binaries can be
redistributed unmodified inside a bundle. `packaging/fetch_blast.py` downloads them from NCBI,
verifies the published md5, and extracts only the four executables this tool uses — `blastn`,
`makeblastdb`, `dustmasker`, `windowmasker` — out of a release that is over 200 MB and mostly
protein search.

The bundle appends its `blast` folder to `PATH` rather than prepending it, so a BLAST+ the user
installed themselves still wins and the run manifest records which binary actually ran. Overriding
a user's deliberate choice of version, invisibly, would be worse than the convenience is worth.

Magic-BLAST is **not** bundled and is no longer a required tool. The default search is
dc-megablast, which needs only `blastn`; listing Magic-BLAST as required made `virusmapper doctor`
report a working installation as broken.

*What would change it.* NCBI changing the licence status of BLAST+, which would mean falling back to
a package-manager dependency and a longer first page in each walkthrough.

---

## ADR-012 — The bundles are unsigned, and each walkthrough documents the consequence
**2026-12-30. Accepted.** Supersedes nothing; records a decision already taken.

*Why.* There is no code-signing certificate and none is being bought: an EV certificate for Windows
is several hundred dollars a year and an Apple Developer account is 99 dollars a year, and a
research group with no distribution agreement cannot justify either. The consequence is not
uniform across the three systems and the walkthroughs say so rather than glossing it:

- **Linux** — nothing blocks it. Costs the user nothing.
- **Windows** — SmartScreen on download and again on first run, plus Mark of the Web on the archive,
  plus occasional antivirus heuristics against PyInstaller-packed binaries. All clickable past.
- **macOS** — Gatekeeper *refuses*, and the message on macOS 15 reads like a malware finding
  ("Apple could not verify ... is free of malware"). The fix is `xattr -dr com.apple.quarantine` on
  the unpacked folder, which has to cover the bundled BLAST+ binaries too.

Two things follow. A SHA-256 is published beside every archive, because a checksum is the only
integrity check available without a signature. And **no `.app` is shipped for macOS**: an
unsigned, un-notarized `.app` is harder for a user to get past than an unsigned command-line
program, so shipping one would make the experience worse, not better.

*What would change it.* Someone paying for the certificates. That is a budget decision, not a
technical one, and macOS is where it would buy the most.

---

## ADR-013 — `virusmapper db build` reads GenBank files from disk and never fetches
**2026-12-30. Accepted.**

*Why.* The user asked for users to be able to bring their own databases. The build step takes
GenBank flat files that are already on disk — what NCBI's "Send to: File, GenBank" button produces
— and needs no network access and no API key. A database build that requires a live API fails on
the day the internet is down, which on a lab machine is the day it is needed. Fetching stays a
separate, optional step with its own throttle and cache (`docs/project/NCBI_CLIENT.md`).

This folds in `ARYrt/Genbank-Info-Extractor`, which is where the repository's
`Databases/database_viral.tsv` came from: its output columns are exactly `catalogue.LEGACY_COLUMNS`,
in order. It is MIT licensed and the same author's, so there is no licence question. It is
**rewritten rather than copied**, because of one defect that silently attaches metadata to the wrong
accession: it collects each field into a parallel list and zips them at the end, so a record with a
second `/host` qualifier on a feature other than `source` shifts every later record by one, and the
table comes out with the right columns against the wrong accessions with nothing to show for it.
Four smaller defects are fixed with it — an unstripped family column (every family value in the
shipped TSV carries a leading space), a two-line lineage window that loses the genus, a GC
calculation that only counts lowercase bases, and `a+` output that doubles the database on a second
run. All five are covered by tests in `tests/test_genbank.py`.

The rewrite also captures **topology**, which the old table had no column for. Every reference
loaded from the legacy TSV is assumed linear; circular genomes — geminiviruses, nanoviruses — have
alignments that wrap the origin, and treating them as linear truncates their coverage at both ends.

*What would change it.* Nothing. Fetching can be added beside this, not in place of it.

---

## ADR-014 — The bundled test files are generated, and assert their own answers
**2026-12-30. Accepted.**

*Why.* The download has to contain test files. Committing opaque FASTQ would mean nobody could say
what was in them or regenerate them. Instead `scripts/make_testdata.py` generates all of
`testdata/` from the five reference genomes, using `virusmapper.simulate` — which is
`ARYrt/Reads-Simulator`, the same author's, folded in as a sub-package — with a fixed seed, so a
rebuild is byte-identical. CI rebuilds them and fails on any difference, so the committed bytes and
the generator cannot drift apart.

Three samples, because one is not enough to show the tool works:

- `demo_positive` — PVY and PVX at 97% identity. Both must come back `detected`, and the other three
  references in the catalogue must not be reported at all.
- `demo_negative` — a synthetic non-viral sequence. Nothing must be reported. A detection tool that
  cannot report nothing is not telling you anything when it reports something.
- `demo_divergent` — PVY at 85% identity, below the species demarcation. Must come back `weak` with
  `ref_below_species_demarcation`, never `detected` against a named species.

Each expected answer is written in `testdata/testdata.json` and asserted in
`tests/test_testdata.py`. Writing `demo_divergent` is what found that the identity floor was in the
threshold table and on the command line but was **never applied** to the call, so a sample simulated
at 85% identity was being reported as "Potato virus Y, detected".

These are simulated reads. They exercise the pipeline and pin the coordinate arithmetic. They are
not evidence of sensitivity or specificity on real material, and no such claim is made from them.

*What would change it.* Real characterised samples with known content, which would be better and
which the group may have.

---

## ADR-015 — Promotion to `master` is gated on a human approval in GitHub, not on a convention
**2026-12-30. Accepted.**

*Why.* `master` is the official release branch, and what reaches it has to be approved by a
person. A convention that people remember is not a gate.
`.github/workflows/promote-to-master.yml` requires a typed confirmation, refuses unless `qa` is
actually ahead of `master`, refuses unless CI is uniformly green on that exact commit, and then
waits on a **required reviewer** on a GitHub `release` environment before fast-forwarding. The merge
is `--ff-only`, so a promotion can never rewrite `master` or create a merge commit on it; if it
refuses, `qa` needs rebasing first, which is a deliberate stop rather than something to work
around.

*What would change it.* Nothing. The required reviewer has to be configured in repository settings
for the gate to exist at all, which is the one part of this that is not in the repository.

*Amended 2026-12-30: the branch is locked from GitHub's side as well, and the workflow was changed
to agree with the lock.* The workflow was the only thing standing in front of `master`; a direct
push by anyone or anything with write access went around it. Three rulesets now hold the line
(`.github/rulesets/`, entered under Settings, Rulesets). On `master`, one that nobody bypasses
forbids deletion and force pushes and accepts only a commit that has passed all six CI jobs, and a
second restricts updates to a deploy key. They are two because a bypass covers every rule of the
ruleset it is on, and the promotion must be let past the update restriction and nothing else.
`dev` and `qa` get the lighter rule: no deletion, no force push.

Writing the rules to match the workflow found two faults in the workflow. It pushed with the
built-in Actions token, which a personal repository cannot exempt from a ruleset, so any rule
strict enough to matter would have refused the promotion itself. And it could not be started at
all: GitHub runs a workflow by hand only when its file is on the default branch or it has run
before, and `master` does not hold it until the first promotion. Asking GitHub to start it was
answered "Not Found". So the push is now made with the deploy key, held as a secret of the
`release` environment and therefore released only after the reviewer approves, the Actions token
has no write permission, and a change to the workflow file runs it once, promoting nothing, so
that it can be started from `qa`.

Rejected: requiring a pull request into `master`, the usual way to protect a branch. Merging a pull
request always writes a new commit, so `master` would never be the commit that was tested, which
is the property the fast-forward exists to keep. Rejected: letting the administrator role bypass,
which is one click and would leave the maintainer's own mistaken push as open as it is today.
`docs/project/release-gate.md` has the values, the one-time setup and every refusal.

---

## ADR-016 — Floors for reads per million, read count and evenness are this tool's own choice
**2026-12-30. Accepted.** Refines ADR-005 and ADR-006.

*Why.* Reading PVDP's own script settled every open point in the statistics — the cumulative sum is
on a 0–100 scale, `N` is the hit count for the virus being scored, the residual is taken from a
one-based index, and the logistic coefficients are `−4.43302 + 14.64103·E − 0.08278·D`. Both
readings VirusMAPPER had already chosen from the paper turned out to be the ones the script uses, so
`confidence_scaling_unverified` is retired. The group's own output table heads that column
`Certainty`, which independently confirms the naming in ADR-006.

VirusMAPPER applies floors for reads per million, read count and evenness beside the score and the
mean identity. They are set at PVDP's documented defaults (RPM 0.1, evenness 0.5) except the read
floor, which is 10 rather than 1 because one collapsed read is not evidence and the audit found
single reads being reported as detections.

The consequence for how this is described: a VirusMAPPER result **does not reproduce** a PVDP
result, and the two tools can call the same sample differently. That is stated in
`docs/project/DATA_CONTRACT.md` §4.2.1, so that nobody reads the two as interchangeable.

*What would change it.* A reason to leave these floors out, so that results can be compared with
PVDP's.

---

## ADR-017 — Withdrawn
**2026-12-30. Withdrawn the same day. Superseded by ADR-024.** The number is kept so that the
records stay numbered without gaps.

---

## ADR-018 — This is a screening and triage tool, and one module says what it may claim
**2026-12-30. Accepted. Directed by the thesis author.**

VirusMAPPER is a **screening and triage** tool. It is not a diagnostic, it has had no wet-lab
validation, and it states no performance metric of any kind — no sensitivity, no specificity, no
false positive rate, no limit of detection — because none has been measured.

*Why.* The earlier records each settled one piece of this: ADR-006 the name of the statistic,
ADR-008 the confirmation notice. What was missing was a single place that owned the wording. The
same sentence had been typed separately into the text report, the README and the walkthroughs, and
three copies of a caveat drift until one of them is wrong. A consensus FASTA or a summary table
that had been copied out of its results folder carried nothing at all.

So `virusmapper/core/constraints.py` holds the statements — the scope, what a reported record
means, what `confidence` is, the confirmation requirement, the absence of any performance claim —
and every interface takes them from there: the `--help` epilog, the banner and the foot of the text
report, a `constraints` block in the results JSON and in `run_manifest.json`, comment lines in the
summary TSV, the header of every consensus record, the title of every coverage figure, the window.

The wording is neutral on purpose. A record says that reads aligned to a reference, the column is
headed `CLOSEST REFERENCE`, and the call, the identity, the read-distribution score and the flags
are printed together, because the bundled `demo_divergent` sample shows what happens otherwise: a
score of one hundred beside a virus that is not the one named.

*How it is held.* `tests/test_constraints.py` runs the pipeline and reads every file it wrote. The
same module carries a detector for a performance term standing next to a figure, and
`tests/test_docs_sync.py` runs it over every document in the repository, so an accuracy claim
cannot be merged by accident — including by an assistant that was asked to make the README sound
better.

*What would change it.* A validation study on characterised material, with a design agreed
beforehand and its data in the repository. Then the measured figures go in, with the study
cited beside each one, and the detector learns to allow exactly those.

---

## ADR-019 — The April 2020 snapshot is a thesis test database; bringing your own is the supported path
**2026-12-30. Accepted. Directed by the thesis author.**

The group's reference database — 37,019 sequences, 112,542,625 bases, built 27 April 2020 — is
labelled everywhere as a **thesis test database**: built for the university thesis and, by the
thesis author's account, exercised during that work against real laboratory NGS sequencing
outputs. It is not presented as an audited reference catalogue.

*Why.* That is what it is. No build script for it survives, so which records were selected, and
how unverified records, duplicates and segments were handled, cannot be reconstructed (ROADMAP,
"where it is weak"). A database whose curation nobody can
describe cannot be offered as the reference for anyone else's screening, however well it served the
work it was built for. Its use on real sequencing runs is recorded as history, in the author's own
words, and no performance figure is derived from it.

The decision has two halves, and the second matters more.

1. **The snapshot is stamped, not assumed.** `virusmapper db import STEM --thesis-test-db` writes a
   catalogue with `catalogue_class: thesis_test`, the statement above, and a comparison of what was
   actually imported against the documented size, so a different file cannot borrow the label. Every
   report run against it prints the class and the warning above the result.
2. **A custom database is first-class.** `db build` reads GenBank or FASTA, told apart by content;
   `--metadata` supplies what a FASTA header cannot say; `--description` and `--query` record what
   the catalogue is for and how it was chosen; `db import` adopts a thesis-format table or an
   existing BLAST database. The result is a folder with a manifest, `catalogue.json`, whose id,
   version, class and checksums are copied into every run's manifest.

Catalogue classes are `custom`, `demo`, `thesis_test` and `legacy_table`. A report always names the
class, because a reader of an empty result needs to know what was searched.

*What would change it.* The curation of the 2020 snapshot being documented by whoever built it, or
— better — a rebuilt catalogue with a recorded query and a build that anyone can repeat. This
extends ADR-004 and ADR-013; it reverses neither.

---

## ADR-020 — Co-maintenance is a design requirement, and the build enforces it
**2026-12-30. Accepted. Directed by the thesis author.**

The tool is maintained jointly: by its author, by whoever inherits it in the laboratory, and by an
assistant working with either. **Co-maintenance** is treated as a requirement on the design, the
same way running offline is.

*Why.* The thesis version was one file of 1,640 lines that one person understood, and it stopped
changing the month that person moved on. The rework fixes nothing if it reproduces that with more
files. The risk is sharper now, not milder: an assistant can produce a large, plausible change
faster than anyone can read it, and a change nobody has verified is how the five result-changing
defects in the audit got there in the first place.

So a change that alters behaviour carries, in the same change, its tests, the three walkthroughs
when anything a user types or sees has moved, and a decision record when a decision was taken. A
large edit to one file that arrives without tests is not accepted, whoever wrote it.
`docs/project/CONTRIBUTING.md` states the rules.

*How it is held.* Not by review alone. `tests/test_docs_sync.py` parses every command in the three
walkthroughs against the real command line, checks the result table they show against what the tool
prints, checks that every option is documented and every documented option exists, that the README
keeps its required sections and that its pictures are the generated ones, and that these records
are numbered without gaps. CI then runs the walkthrough commands for real on Windows, Linux and
macOS and regenerates the bundled test files to compare them byte for byte.

*What would change it.* Nothing foreseeable. If the checks become a burden, the answer is to make
them cheaper, not to drop them.

---

## ADR-021 — Withdrawn
**2026-12-30. Withdrawn the same day. Superseded by ADR-024.** The number is kept so that the
records stay numbered without gaps.

---

## ADR-022 — A BLAST index is built where it is used, and a tool is trusted only after it has run
**2026-12-30. Accepted.**

Two rules that came out of the first installation on a real Windows machine and out of reading CI.

**No BLAST index is committed.** The repository carries sequences; the index over them is built on
the machine that will search it — by the first run that needs it, or by `virusmapper db index`.
*Why:* the `.ndb` file of a version 5 index is an LMDB file, and one written by one build of BLAST+
is not reliably readable by another. The index that was committed under `Databases/` could not be
opened by Homebrew's BLAST+ on macOS, which is why CI had been failing there. A derived file that
is only valid on the machine that made it does not belong in version control. Rebuild the thesis
demo index with `makeblastdb -in Databases/viral_refseqs.fasta -dbtype nucl -out
Databases/viral_refseqs -parse_seqids`.

**Finding a program is not evidence that it works.** `doctor`, `packaging/fetch_blast.py` and the
release check each start the program and look at the result. *Why:* on Windows `blastn.exe` needs
the DLLs NCBI ships beside it. The vendoring script kept only the executables, so the file was
found, was reported as present, and could not start. `doctor` now runs each tool, then indexes a
short sequence and searches it; the vendoring script keeps the DLLs and finishes by starting what
it fetched with nothing else on `PATH`; the release check runs the bundle the same way, because the
build machine had those libraries elsewhere on its own `PATH` and that is what hid the fault.

*What would change it.* Nothing for the second rule. For the first, an index format that is
portable across BLAST+ builds — and even then there is little to gain, since building one takes
seconds for a catalogue of this size.

---

## ADR-023 — The project page is public before any release, and says so first
**2026-12-30. Accepted. Decided by the thesis author.**

The page at `aryrt.github.io/VirusMAPPER` is rebuilt from `site/` on `dev` and published before a
release exists.

*Why.* The repository is public and always has been, so the page publishes nothing that was not
already readable. The earlier page showed the thesis version's README, which described a tool this
branch no longer contains.

*What keeps it honest.* The first words on the page are that this is a development version with no
release. It offers no download and links no release, because none exists. It runs nothing and
accepts no data. Its statements about what the tool may claim are not typed into the page: the
build takes them from `virusmapper/core/constraints.py`. Search engines are asked not to index it.
`tests/test_site.py` checks each of these, and the workflow that deploys the page runs those tests
first.

*What would change it.* A release: the notice comes off, the `noindex` line goes, and the download
appears, in one change, with the tests changed in the same change.

---

## ADR-024 — The tool uploads nothing: sequence data stays on the computer where the tool runs
**2026-12-30. Accepted. Decided by the thesis author. Supersedes ADR-017 and ADR-021.**

1. **The installed tool uploads nothing.** It contacts nothing during a run and needs no service
   to work. A person's sequence data stays on the computer where the tool runs.
2. **No online version of the tool is offered.** The project page runs nothing and accepts no
   data.
3. **The licence is MIT** (ADR-009).

*Why.* Reads from a field sample can concern a regulated organism on a named grower's land. A tool
that leaves them where they were produced needs no agreement about where they go, and it still
works on the day the internet is down, which is usually the day it matters. It is the difference
between this tool and the hosted services it is compared with in `docs/project/ROADMAP.md`.

*What guards it.* The window's own server answers on 127.0.0.1 only (ADR-030). A bug report is
written for the person to send and is not sent by the program. `docs/project/CONTRIBUTING.md`
states the rule for every change: no change that would alter it is accepted, whatever it would add.

*What would change it.* Nothing that keeps this tool's purpose.

---

## ADR-025 — `master` holds the rework since 30 December 2026, and that is not a release
**2026-12-30. Accepted. Decided by the thesis author. Amends ADR-015.**

1. **`master` was fast-forwarded to a commit of `dev` that had passed all six CI jobs on `qa`.**
   No forced push and no merge commit. The thesis commit `206cb4d` stays in `master`'s history
   and is kept by name on the branch `thesis-v1.0`.
2. **Being on `master` is not a release and not an endorsement.** No installer has been published
   and no version has been tagged, and no laboratory has reviewed or endorsed this version. Every
   status line says so.

*How it was done.* By hand, along the path the workflow of ADR-015 takes: `dev` to `qa` to
`master`, fast-forward only, with all six CI jobs green on the exact commit before `master` moved.
The workflow's `release` environment and its deploy key had not been set up yet. The workflow
remains the route for every later promotion, and `docs/project/release-gate.md` describes it.

*31 December 2026.* `master` was moved forward a second time, to what `dev` held that day, in the
same way and for the same reason: by hand, fast-forward only, after all six CI jobs had passed on
that commit on `qa`. It is still not a release.

*Why the status lines changed before the code moved.* `master` is the repository's default branch,
so its README is what any visitor reads first, knowing nothing else. A README there that still
described the thesis version would have been false on the page that says it.
`tests/test_docs_sync.py` and `tests/test_site.py` pin the wording.

*Rejected.* Rewriting `docs/project/AUDIT_REPORT.md`: it is a dated audit of the thesis version and
carries a note instead.

*What would change it.* A release, which is a tag and published bundles, made through the gate of
ADR-015. Moving `master` back to the thesis version stays possible, because the branch
`thesis-v1.0` and this history are kept.

---

## ADR-026 — A run's folder is named for the person who has to find it
**2026-12-30. Accepted. Asked for by the thesis author; the fields were chosen here.**

A run wrote into `run_<12 hex>`. Nobody looking at a directory listing could tell which sample,
which database or which day a folder was, and a test run looked like a real one. The author asked
for `results-{}-{}-{}-{}-{}-{}`, readable by a person, with test runs easy to see.

**Decided.** `results-{kind}-{sample}-{database}-{date}-{time}-{id}`.

1. **`kind` comes first and is `TEST` or `RUN`.** `TEST` is a run against the bundled demo
   catalogue (`catalogue_class: demo`), `RUN` every other. It is first so that a sorted listing
   groups the test runs together and a person sees the word before anything else.
2. **Hyphens separate the six fields, so no field holds one.** Inside a field everything that is
   not a letter, a digit, `.` or `_` becomes `_`. The result is safe on Windows, macOS and Linux:
   no separator, no reserved character, no space, nothing outside ASCII.
3. **Date and time are when the run started, local time**, the same moment as `started_at` in the
   manifest. `id` is the first six characters of the run id, which stays whole in the files.
4. **The name is for people and the files are for programs.** The same facts are in
   `results_folder` in the manifest and in the `run` block of the results JSON, so nothing has to
   take a folder name apart. A folder named `run_<id>` by an earlier build is still read.

*Rejected.* The aligner as a field: it is `dc-megablast` in nearly every run and tells a person
nothing. A field for the call or the number of detections: a folder name that says "positive" is
a diagnosis in a file listing, which is what this tool does not give. Spaces or local characters
in the name: readable on one system and broken on another.

*What would change it.* A laboratory naming rule for samples that the fields should follow.

---

## ADR-027 — The PDF reports are drawn by the program itself, from the standard library
**2026-12-30. Accepted. The requirement is the thesis author's: every run has a PDF report in its
folder, there is a consolidated report over several runs, and it is Python only. The means was
chosen here.**

PVDP's report is an R Markdown document knitted in RStudio. The author asked for the same kind of
report, improved, without R, written for every run on Windows, Linux and macOS, and for the
dependency to be chosen deliberately.

**Decided.** VirusMAPPER carries its own small PDF writer, `virusmapper/core/pdfcanvas.py`
(PDF 1.4, the 14 standard fonts with their real widths, rectangles, lines, polylines, circles,
wedges, text and links), and `core/pdfreport.py` draws the pages with it. No package is added.

*Why.* The tool's rule so far is that the engine installs nothing (the README: "It installs no
third-party packages"), and a report that every run must write cannot depend on something that
may be absent. Three consequences were weighed:

1. **It is always written.** A report behind an optional extra is a report most installs do not
   have, and "every run" would be untrue.
2. **The download does not grow and nothing new is pinned.** matplotlib with numpy adds tens of
   megabytes to each of three bundles and two more things to keep current and to trust.
3. **The same run gives the same bytes.** There are no embedded fonts, no timestamps other than
   the one passed in, and no library version in the file, so a report can be checked by checksum
   and tested by reading its text back.

The cost is real and accepted: about 800 lines of drawing code that this project now maintains,
only the charts written for it (ring, scatter, bars, histogram, tables), and Latin text only,
because the standard fonts cover Windows-1252. Sample names outside it are shown with `?` in the
PDF and stay exact in the JSON.

*Rejected.* **matplotlib**: the natural choice for charts, already an optional extra for coverage
figures, and the wrong one for a file every run must write, for the three reasons above.
**reportlab** and **fpdf2**: smaller, but still a dependency to bundle, pin and review, for a
document with five kinds of mark. **HTML converted to PDF**: needs a browser or a converter on
the bench computer. **R**: excluded by the request.

*What the report may show* is bound by ADR-018 like every other output: neutral wording, call,
identity, score and flags together, the confirmation notice on every page, the score never shown
without what it is, and no performance figure. The call is carried by the shape of a mark and not
by its colour, and never by green. `tests/test_pdfreport.py` reads the text back out of the PDFs
and checks each of these.

*What would change it.* A need the writer cannot meet without becoming a library: text outside
Latin scripts, or charts beyond the handful it has.

---

## ADR-028 — No graphics card option; `--threads` shares the reads or the database, by size
**2026-12-30. Accepted. The author asked whether a graphics card could be chosen for heavy work.
The answer and the change that came out of measuring it were decided here.**

**Decided.**

1. **There is no graphics card option, and the tool says why.** The search is BLAST+, which runs
   on the processor only. Offering a switch that did nothing would be a false promise; swapping
   the search for a program that does use a graphics card would change what the tool finds and
   would undo the calibration this tool takes from the PVDP paper (`docs/project/DATA_CONTRACT.md` §4.3). The
   manifest records
   `gpu_used: false`, and the PDF report, the stage diagram and `docs/stress-test.md` say it in
   words.
2. **With `--threads`, the virus search shares the reads on a small reference and the database
   on a large one.** Under 4 million bases BLAST+ is told to share the queries (`-mt_mode 1`).
   From there up it is left to share the database between threads, which is its own way. The
   host step always shares the queries. *Amended the day it was written; see below.*

*Evidence, measured on the 4-processor Linux container this was written in, BLAST+ 2.12.0, on
about 196,000 distinct synthetic sequences against the five-genome demo catalogue.* One thread:
23.9 seconds. Four threads shared by database, which is what `--threads 4` did before: 25.4
seconds. Four threads shared by query: 8.8 seconds. The three output files were identical, byte
for byte. The host step went from 24.1 to 13.0 seconds the same way. These are speed measurements
on synthetic reads and say nothing about detection.

*Amended the same day: the first version was wrong for a large reference.* It shared the queries
for every search, on the strength of the measurement above, which used a catalogue of five
genomes. A second measurement, against larger references, found the search slower that way.
It was repeated here before anything was changed: same container, BLAST+ 2.12.0, 60,000
synthetic reads of 150 bases, random references of 3,100 bases each, four threads. Seconds for
one thread, four threads sharing the database, four threads sharing the queries:

| Reference | One thread | Shared by database | Shared by query |
| ---: | ---: | ---: | ---: |
| 0.02 Mb | 4.5 | 4.7 | 1.9 |
| 1 Mb | 5.4 | 5.0 | 2.7 |
| 5 Mb | 8.2 | 5.6 | 6.0 |
| 10 Mb | 11.7 | 6.6 | 10.5 |
| 20 Mb | 19.4 | 8.4 | 19.1 |
| 40 Mb | 33.5 | 12.0 | 34.0 |
| 113 Mb | 85.0 | 24.1 | 89.4 |

The output was the same file at every size. Sharing the queries is about twice as fast up to
1 Mb and no better than one thread from 20 Mb up; the two cross between 3 and 5 Mb, so the limit
is 4 (`tools.QUERY_THREADING_BELOW_MB`). 113 Mb is the size of the April 2020 thesis test
database, which the first version would have searched nearly four times slower than BLAST+'s
own way. The earlier sentence that BLAST+ shares threads "by database volume" was also wrong: it
shares the sequences of one volume too, and a small catalogue simply has too little to share.

The host step was measured the same way with its own settings, 200,000 reads, 60% of them from
the reference, against references of 5, 50, 200 and 800 Mb. Shared by database: 12.3, 12.6, 15.2
and 22.0 seconds. Shared by query: 6.4, 7.1, 9.4 and 17.1. So it keeps sharing the queries. A
real host genome has repeats that a random reference does not, so this is worth measuring again
on a real one.

The size is read from the database's `.nsq` files (four bases to a byte), which costs nothing
and needs no extra program. A reference whose size cannot be read is treated as large, because
sharing the database is the way that was never slower than one thread. The manifest records the
choice for the search and for the host step (`resources.threads_shared`,
`resources.threads_shared_host`). The limit was measured with one read length, one BLAST+
version and four threads, and may sit elsewhere with others.

*What it costs.* More memory in the search program when queries are shared (about 1.1 GB against
0.6 GB in the host step of that measurement). The option exists from BLAST+ 2.12.0; an older
BLAST+ is given the thread count alone and the manifest records `by database`.

*Not decided here.* The default stays one processor when `--threads` is not given. Using every
processor by default would be faster on a large sample and heavier on a small computer, and it
is the author's call.

*Rejected.* Cutting the reads into pieces and starting several `blastn` processes: it works on
any BLAST+ but adds code for what BLAST+ 2.12 already does.

---

## ADR-029 — The speed table holds measured runs only, and a benchmark says nothing about detection
**2026-12-30. Accepted. Asked for by the thesis author: the table of runs on different desktops
was "what I had in hand back then", and should become a benchmark.**

The README carried three timings measured once in 2020, on the thesis version, on the computers
at hand, with no record of the workload. They could not be repeated and did not describe the
current code.

**Decided.**

1. **`virusmapper benchmark` is the only source of the table.** It writes a fixed, seeded
   workload, runs `virusmapper run` three times as separate processes (one processor; all
   processors; all processors with host reads removed) and writes one small JSON file: the time
   of each stage, the peak memory, the reads, and the processor, system, processor count, memory
   and tool versions. No computer name, user name or path.
2. **The table is generated.** `scripts/make_benchmark_table.py` builds it from the files in
   `benchmarks/`, between two markers in the README, and `tests/test_benchmark.py` fails if the
   two disagree. A number cannot be typed into the table and stay there.
3. **Rows say where they were measured.** The first rows come from GitHub's hosted machines
   (`.github/workflows/benchmark.yml`), labelled as such, with the same BLAST+ release on all
   three systems. They are small shared machines; a person's own row is added with one command.
4. **A benchmark is a speed measurement and says so everywhere it appears.** The reads are
   synthetic. No figure in a measurement file or in the table is a statement about how well
   viruses are found, and the guardrail of ADR-018 applies to this text as to all other.
5. **The 2020 figures stay**, as a dated historical note saying what they were and why they
   cannot be compared with the table.

*Rejected.* Estimating rows for typical desktops: an invented number in a table of measurements.
Running the benchmark inside CI on every push: it would slow every check and its numbers move
with the load on shared machines; it runs when asked and when the benchmark itself changes.

*What would change it.* Real reads the laboratory is willing to time on. That would be a second
workload, kept on the laboratory's computers like all its data (ADR-024), never a replacement
for the seeded one.

---

## ADR-030 — The window is a local page in whatever window the computer already has
**2026-12-30. Accepted. Supersedes ADR-002.**

The optional window is HTML, CSS and JavaScript in `virusmapper/gui/web/`, served by the standard
library's HTTP server on 127.0.0.1 and shown in the best window available: pywebview if it is
installed, then Edge or Chrome in app mode, then a tab in the default browser.

*Why.* ADR-002 named the condition that would change it, a visual standard Tk cannot meet, and the
request for a Mac-like interface is that condition. A page meets it with no new dependency: the
core install stays standard library only, the same files draw the same window on three systems, and
the bundle grows by the size of the page. Electron would add a browser of its own to every
download, Tauri a Rust toolchain to the build, and Qt a large library under a licence to track.

*What guards it.* The server binds to 127.0.0.1 only, asks for a random token on every call, checks
the Host header, and sends a policy that stops the page loading anything from elsewhere. The
typeface is in the package, so the window works offline. The window calls the same
`pipeline.run` as the command line, and `virusmapper/core/` still imports no UI.

*One theme, dark.* Decided by the thesis author. The colours are in one file,
`virusmapper/gui/web/palette.css`, which the project page copies.

*What it costs.* The look depends on the browser engine present, and without pywebview file dialogs
are the page's own. The coverage figures drawn with matplotlib are gone; the window draws depth
from the run's own files, and the same numbers remain in the outputs.

*The progress animation* is a separate file with a small contract, `web/loader/README.md`, so the
character can be redrawn without touching the rest.

*It manages files only in its own folders.* The Files view reaches the results, the databases and
one folder for the person's own files. A path that leaves them, a link, a taken name and a change
inside a result or a database are refused, and removing is a move to a bin (`gui/files.py`).

*Playful actions can be put away.* Launching the rocket and dragging a database each have a plain
way that is always there, and a switch in Settings, because the window is also used by people who
want none of it.

*What would change it.* A signed macOS app with a budget for a developer account, or a need for the
window to be used from another computer, which this server refuses by design.

---

## ADR-031 — A long report is shown by name group, and every reference stays in the tables
**2026-12-30. Accepted.**

A run that reports more than 20 references (`groups.SUMMARY_ABOVE`) is shown by name group in its
PDF, in the consolidated PDF and in the text report: one row for each group, at most 40 rows
(`groups.GROUP_LIMIT`), with the group's leading reference. The summary TSV, the results JSON and
the consolidated TSV keep one row for every reference. `report RUN --full` and
`report RUN --pdf --full` show every row.

*Why.* A run against a catalogue of 36,521 references gave a PDF of 56 pages whose chart could not
be read. The cause is the counting and not the report: a read is counted for every reference it
aligns to, up to 50 of them (`blast.MAX_TARGET_SEQS`), so a catalogue with many records of one
virus reports many of them for the same reads. Counting each read once, for its best reference, is
the real answer. It is item 5 of `docs/project/ROADMAP.md` and it is not done. Name groups change
what is shown and nothing that is computed.

*How a group is made.* From the names in the catalogue: the name up to the word virus, viroid or
phage and the one letter or number after it; the ICTV species when the record has one. The leading
reference of a group is the one with the strongest call, then the most reads, then breadth, then
identity.

*What it must not say.* A name group is not a species assignment, and the tool does not decide
which record of a group is in the sample. Both sentences are printed with every grouped report
(`groups.RULE`, `groups.WHY_MANY`).

*What is not known.* The limits 20 and 40 were chosen while building it and were tried on a made-up
catalogue only, never on a real one of that size.

*What would change it.* Best-hit assignment of reads, after which most long lists become short.

---

## ADR-032 — The top of the repository is what a user sees, and the download leaves out the rest
**2026-12-30. Accepted.**

The top of the repository holds the README, the licence and its notice, the two start files,
`pyproject.toml`, `CITATION.cff` and the folders. The project's documents are in `docs/project/`,
the pictures in `docs/images/`, and the thesis
version's demonstration files in `tests/thesis_demo/`. `.gitattributes` marks `.github/`, `tests/`,
`scripts/`, `benchmarks/`, `site/`, the two git settings files and `CITATION.cff` as
`export-ignore`, so GitHub's "Download ZIP" holds ten names.

*Why.* The README's first part tells a person to download the ZIP, extract it and double-click a
start file. The thesis author did that and found a folder of more than thirty names, most of them for
developers, and asked for it to be put in order for people who do not program.

*Why not only a release bundle.* `packaging/` builds one, and it is the proper download. No release
is published yet, so the ZIP of a branch is what people get today.

*The single file `VirusMAPPER.py` is removed from the top.* It only opened the window, which the
start files and `python -m virusmapper gui` do. The thesis version of that file stays unchanged on
the branch `thesis-v1.0`, as the baseline.

*What guards it.* `tests/test_layout.py` lists the names allowed at the top and the names in the
download, checks that the download holds the whole program and what the start files need, and
follows every link between the documents to a file.

*What it costs.* The web address of each moved document changed, so a link from outside to the old
one no longer works. A person who downloads the ZIP cannot run the tests;
`docs/project/CONTRIBUTING.md` says to use `git clone`. `git log --follow` is needed to read a
moved file's history.

*What would change it.* A published release whose bundles become what the README offers first.

---

## ADR-033 — The name is "VirusMAPPER 2.0" where it is a title, and nothing else is renamed
**2026-12-30. Accepted.**

Decided by the thesis author: this rework is called VirusMAPPER 2.0, and no link may break for it.

Where the name stands as a title or a label it is "VirusMAPPER 2.0": the title of a page, the head
and foot of a report, the title of the window. It comes from one constant,
`virusmapper.DISPLAY_NAME`. Inside a sentence the plain name is used ("VirusMAPPER is a screening
and triage tool"), so the scope statement and the confirmation notice are unchanged. The thesis
version of 2020 is "VirusMAPPER" wherever a text is about it.

*What is not renamed.* The repository and its address, the `virusmapper` command and package, the
start files, every folder and file, the names of result folders and the program's data folder
(`paths.APP_NAME`). A rename of any of these would break a link, a command that somebody has
written down, or the place where a computer already keeps its results.

*The name and the version are two things.* "2.0" in the name is the name. The version is
`2.0.0`, on the author's word the same day, and a report writes both: "VirusMAPPER 2.0, v2.0.0".
The number says which version this is; it does not say that a release is published. The name
does not follow the version by itself; a test fails if the first number of the two ever differs.

*What guards it.* `tests/test_name.py`.

---

## ADR-034 — A long command prints one line per step, in VirusMAPPER's own form
**2026-12-30. Accepted.**

Decided by the thesis author: the terminal must not look frightening, the output is plain text
with no colour, and its look and its words are VirusMAPPER's own.

*What a long command prints.* Three things before its result.

1. **Its name**: `VirusMAPPER 2.0, v2.0.0`. A run adds one line under it, "Screening and triage.
   Not a diagnosis.", the same words as the title of the notice in the PDF report.
2. **A short settings block**: what the command is going to work on, as the person gave it (the
   reads, the catalogue, the host database, the results folder), and every setting the person
   changed. A wrong file is seen before the work starts. A default that was left alone is not
   listed.
3. **One line for each step**, numbered `[1/5]`. The name of the step is written when the step
   starts. What the step did and how long it took close the line when the step ends, so a long
   search shows which step is running and not an empty screen. A step that was left out is still
   a line and says why: a run without a host database prints `skipped (no host database)`, so
   that it is seen to have been left out and not forgotten. `Finished in` gives the time of the
   whole command.

Numbers are grouped (`4,800 reads`), a time under a minute is given in seconds and a longer one
in minutes and seconds, and a step line is laid out for a terminal 80 characters wide.

*A step that fails.* Its line ends with `stopped`, and only the error follows. No later step is
printed and no report: a report over an empty list reads as a sample in which nothing was found.

*How an error is said.* In three short lines, by every command: `Not done.` with what happened in
words that need no knowledge of the program, `What to do:` with one action and not a list to
choose from, and `Detail:` with the exact message, for the person who is asked for help. The
names of programs, exit statuses and search paths appear only in that last line. An error that
was not foreseen says that it is a fault in the program and not in what the person did. A run
that reached its end prints `Done. The run finished without errors.`, so that a finished run and
a stopped one cannot be taken for each other. The first wording named a search path and a
program, and on a real first run it was read as a harmless note. The words are in
`virusmapper/core/problems.py`.

*BLAST+ on a first run.* A program is looked for where the computer looks, and then in the
`blast` folder at the top of a downloaded copy, which is where the start files download BLAST+.
Every program is started by the path that this lookup found, in one place
(`tools.execute`), and never by its bare name: a bare name is searched by the computer on its
own search path only, which is how a first run built its index and then could not start the
search. So the check and a plain command always find the same programs. A message that names a
command names the one that works in the copy it is printed in (`python -m virusmapper` in a
downloaded copy). When BLAST+ is missing and a
person is at the terminal, the command offers to make that download and starts again; nothing is
downloaded without a yes, and nothing is asked under `--json` or where no person can answer.
A download that fails is said in the same form by the script that makes it
(`packaging/fetch_blast.py`), with words for each reason and an exit code for each, after three
tries; the command and the start files then add nothing, so the person reads one message and it
does not send them back to the same download.
BLAST+ cuts a database name at a space. Quoting does not help `makeblastdb`, and starting it
inside the folder helps BLAST+ 2.12 but not 2.16 or 2.17, which open a new index again by its
full path. So BLAST+ is only ever given a second name of the folder that has no space: the short
name Windows already keeps for it (`VIRUSM~1`), and elsewhere a link in the temporary folder
that is removed when the command ends. The folder itself is never renamed or moved, and no file
keeps the second name. A copy in `VirusMAPPER-dev (2)`, or under a user name with a space,
works. Where a Windows disk keeps no short names the command stops in plain words and asks for
a folder without a space; a link is not made there, because an ordinary user may not make one.

*Where it is printed.* The name, the settings and the steps go to the error stream and the result
to the standard output, so `virusmapper run ... > report.txt` holds the report and nothing else.
`--json` prints JSON only.

*What keeps its form.* The text report: the notice in its first lines, the table with the call,
the mean identity and the score on one row, the QC flags, the constraints in full. A run adds two
lines after it, where the files are and which one to open first. `doctor`, `storage`, `report`
and `consolidate` print as before, and so does a command whose whole answer is a line or two
(`db index`, `db verify`, `db info`, `db links`, `db template`, `bug`). `simulate` prints only
paths, for scripts to read.

*Which commands.* `run` (five steps), `db build` (four), `db import` (three), `stress` (two or
three) and `benchmark` (five).

*Where the idea comes from.* That a run is told in steps, each with numbers a person can read, is
how the PVDP pipeline reports its work. Only that idea is used. No line, label or separator of
its output is.

*How it is built.* The form is in one module, `virusmapper/core/console.py`. The engine already
reported its stages; its events also carry the counts a step line needs. Nothing is invented to
fill a wait: the search programs report nothing until they end, so there is no percentage.
Scoring reports about twenty progress lines on a large catalogue and not one for each reference.

*What guards it.* `tests/test_console.py` and `tests/test_first_run.py`.

*What would change it.* A wish for progress inside the longest step. An elapsed-time line on a
real terminal is the most that could be added without inventing a figure.

---

## ADR-035 — The mask of a catalogue is carried in its search index, and asked for by name
**2026-12-30. Accepted.**

`db build --mask` runs DustMasker and WindowMasker and writes what they find as lower case in
`sequences.fasta`. Until this record that was all it did. `makeblastdb` does not read the case of
its input, and `blastn -soft_masking true` is about the reads, so a catalogue that said "masked"
was searched in full. The guide said that a masked region "cannot seed a hit", and it could.

*The decision.* Lower case in the catalogue stays the record of the mask, and the mask takes
effect through the index. For a catalogue whose `catalogue.json` says it is masked, `core/index.py`
builds the index in three steps: the sequences are written again with `lcl|` before every name,
`convert2blastmask` turns their lower case into mask data, and `makeblastdb -mask_data` stores it
under the name `vm_mask`. `blastn` is then run with `-db_soft_mask vm_mask`. What was done is
written beside the index in `sequences.nmask.json`, and the search passes the option only where
that file and the mask files say the index holds the mask.

*Why `lcl|`.* With bare names the two programs disagree. `makeblastdb -parse_seqids` reads
`NC_001616.1` as a RefSeq accession, `convert2blastmask -parse_seqids` reads it as a local name,
no interval finds its sequence, and `makeblastdb` says so in one line and exits with status 0. A
name that is local for both cannot be read two ways. `blast.normalize_accession` already turns
either form into the accession, so reports are unchanged. The index is also read back with
`blastdbcmd`, when it is installed: the number of masked bases in it must be the number of lower
case bases in the catalogue, or the build is an error.

*Lower case alone is never a mask.* A catalogue built from GenBank files is lower case from end
to end. Only a catalogue that says it is masked is given a mask, and one that says so and is
lower case throughout is refused, because the mask would hide every reference.

*Nothing is built without the mask.* If `convert2blastmask` is missing, a masked catalogue is not
indexed and the message says why. `db build --mask` asks for it before the masking starts.

*What stays as it was.* A catalogue that is not masked is indexed and searched exactly as before.
An index from an earlier version has no `sequences.nmask.json`; it is searched without the option
and finds what it found. If its catalogue is masked, the run says in one line that the mask is
not in use, the index counts as not current, and `virusmapper db index` builds it again with the
mask. A run does not rebuild it by itself: an index is never changed in the middle of a run.

*Two faults corrected on the way.* The regions of the two maskers are now joined by the tool.
WindowMasker reads a sequence whatever its case and writes its own regions only, so the catalogue
held WindowMasker's regions and had lost DustMasker's. And `db import` now keeps the mask of a
BLAST database: `blastdbcmd` writes upper case unless it is asked for a mask by its number, so the
regions are read from the database and written back as lower case.

*Consequences.* A masked catalogue finds less than it did: reads that lie wholly inside a masked
region no longer align, which is the purpose of a mask and a change in results all the same. Runs
on a masked catalogue from before and after this record are not comparable. The mask is used by
the default search only. Magic-BLAST accepts the option, and in the one version it was tried with
(the 1.6.0 binary) the option changed nothing, so it is not passed and a Magic-BLAST run on a
masked catalogue says that the mask is not in use. `convert2blastmask` joins the programs the
bundles carry. Masking stays off by default.

*What was checked, and what was not.* On Linux with BLAST+ 2.12.0 and again with 2.17.0: reads
from inside a masked region find nothing, reads from outside find the same matches as without the
mask, and the same holds after `db import`. Not checked: Windows, macOS, a built bundle, and a
catalogue of more than a few thousand bases per record or more than one index volume.

The run manifest says whether the mask took part in a search (`catalogue_mask`).

*What guards it.* `tests/test_mask.py`.

---

## ADR-036 — Several databases in the window are several runs
**2026-12-30. Accepted.**

New analysis takes up to four databases. Each is a complete run with its own folder, manifest and
results, one after the other in one job. When there are two or more, the consolidated report is
written over them at the end.

*Why.* A run searches exactly one catalogue, and its manifest names it. Searching several together
would count the reads of a virus once for each catalogue that holds it and show it in two rows, and
the figures would belong to no database that can be named. A person who wants one search over
everything can build one database from several files.

*Consequences.* Two databases take about as long as two analyses, because the reads are grouped again
for each. If one database fails, the job stops there, the message names the database, and what was
finished before it stays in History. Four is a limit of the page, not of the engine: `virusmapper
consolidate` takes any number of runs.

*What would change it.* A search over several catalogues in the engine that counts each read once.

*What guards it.* `tests/test_gui.py` compares the figures with those of a run started alone.

---

## ADR-037 — A base rule is held by a test, and BLAST+ is started with its usage report off
**2026-12-30. Accepted.**

The rules that make this tool what it is are each held by a test that fails when the rule is
broken: a run opens no connection, the engine needs the standard library only, no output and no
page states a performance figure or a diagnosis, the score is never called a probability, the data
contract lists what a run writes, the bundled samples give the same numbers, every failure is said
in plain words, and nothing of a laboratory is tracked. `docs/project/CONTRIBUTING.md` lists each
rule with the test that holds it, and what no test holds.

*Why.* Several of these rules were held by a sentence and by nothing else. A sentence does not
fail when somebody breaks it. The first run of the new checks showed it: the data contract listed
keys that no run wrote, a report written again left the manifest out of date, and BLAST+ was
started with its usage report left on.

*BLAST+'s usage report.* NCBI's BLAST+ can send a short usage report to NCBI when a search ends
(NCBI's manual, "Configuring BLAST": <https://www.ncbi.nlm.nih.gov/books/NBK569858/>). The tool
says that it contacts nothing during a run, so every program is started with
`BLAST_USAGE_REPORT=false`, the switch that the manual names, whatever the user's own shell says.
There is no option to turn the report back on.

*What was checked, and what was not.* With the builds of BLAST+ 2.16.0 and 2.17.0 that were
tried, `blastn` and `makeblastdb` say "Phone home enabled" when they are started plainly and
"Phone home disabled" when VirusMAPPER starts them. The build of Debian and Ubuntu (2.12.0) keeps
the report off by itself. On Linux, one small search with the report left on was watched with
`strace` for each of the three builds, and none opened a connection, so it is not known whether a
run of VirusMAPPER ever sent a report. NCBI's own builds for Windows and macOS were not watched.
The tests do not watch what BLAST+ does on the network: they read how it is started and ask it
which state it is in.

*Consequences.* A number of a bundled sample cannot change without `tests/golden/demo_numbers.json`
being written again on purpose. A new key or file in a results folder fails until the data
contract lists it. A new sentence with a word from the lists of `tests/wording.py` fails until it
is reworded, or until it is entered in that file as said on purpose, with the reason.

*What would change it.* A measured validation study changes what may be claimed (ADR-018), and
with it the lists of words.

*What guards it.* `tests/test_base.py`, `tests/test_contract.py`, `tests/wording.py` and the
tests that use it, and `tests/test_release_gate.py` for the thesis branch.

---

## ADR-038 — A read is counted for one reference, and a tie is named
**2026-12-30. Accepted.**

A sequence is counted for one reference: the reference of its alignment with the highest bit
score. When several references share that score, the references are taken in turn, each time the
one that the most of the remaining reads fit best, and it takes all of those reads; when two are
equal, the accession that sorts first. The rule is `virusmapper/core/assign.py`.

*Why.* The search keeps up to 50 references for one sequence, and each of them counted it. On a
catalogue of 36,521 references the bundled sample gave a report of 56 pages, one row for every
isolate the reads aligned to. Two records of one genome gave two findings with the same reads,
and the RPM of one run added up to more than a million. That is counting, not evidence.

*What the rule does not do.* It does not decide which of several tied references is in the
sample. Reads that fit two records equally well carry no information about which one it is, and
the order of two accessions carries none either. So the record of the reference that took the
reads says how many of its reads were tied and names the other references, a flag is raised, and
the reports print it under the row. A reference that lost every read to another one has no
record of its own; its alignments stay in the hits file, marked as not counted.

*Consequences.* The sum of the reads of the records of a run is the number of reads that aligned,
and the RPM of a run cannot pass a million. Figures of runs made before and after this record are
not comparable where a read aligned to more than one reference, so the manifest is version 1.3
and a report over several runs says when it joins both kinds. The name groups of ADR-031 stay: a
catalogue with many isolates of one virus can still report many of them, because different reads
fit different isolates best. With `--aligner magicblast` nothing changes, because that program
gives one alignment for a sequence.

*What was checked, and what was not.* On made-up catalogues that hold Potato virus Y under two
and under four records (the same genome twice, and copies changed at 2% and 10% of the
positions), with the bundled reads. Not checked: a real catalogue with hundreds of isolates, and
how long the choice takes there. Near-ties are not marked: a sequence whose second reference
scores one point less is counted for the first with no note.

*What would change it.* A count per genus (roadmap, item 5), or a rule that shares tied reads
out between references, which would need a reason that this one does not have.

*What guards it.* `tests/test_assign.py`, and `tests/test_contract.py`, which runs a catalogue
with one genome under two names.

---
