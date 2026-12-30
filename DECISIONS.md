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
**2026-12-30. Accepted.**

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
whether `N` is dataset reads or per-reference hits — which as printed are mutually inconsistent with
the paper's own statement that `D` tends to zero for uniform data. Until `outputTables.py` settles
them the computed value is flagged as unverified scaling, so no output claims to reproduce the
paper's numbers when it may not.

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

## ADR-009 — No LICENSE file is added, and no PVDP code is reused, pending author approval
**2026-12-30. Accepted.**

*Why.* The project owner chose to keep the repositories private with no redistribution until legal
sign-off, and nothing reaches the release branch without the principal author's approval. Neither
VirusMAPPER nor PVDP carries a `LICENSE` file today; VirusMAPPER declares MIT only as a string in a
Python module, which grants nothing. PVDP's published scripts are distributed through Google Drive,
and neither of its GitHub repositories contains source code, so the implementation has not been
read. Questions are recorded in `PVDP_REVIEW_QUESTIONS.md`.

*What would change it.* The principal author's answer, relayed by the project owner.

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
