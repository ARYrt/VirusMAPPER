# VirusMAPPER — Phase 1 Audit Report

**Scope:** Discovery and gap matrix for the rework and modernization of VirusMAPPER.
**Branches reviewed:** `master` (commit `206cb4d`, the thesis version) and `dev` (commit `3d0f173`, current status).
**Companion repository reviewed:** `ARYrt/Plant-Virus-Detection-Pipeline` (PVDP).
**Date:** 2026-12-30.
**Read with its date in mind.** This is the audit as written before the rework. Where it says
`master` it means the thesis version, which since 30 December 2026 is kept on the branch
`thesis-v1.0`; `master` now holds the rework (ADR-025 in `docs/project/DECISIONS.md`).
**Status:** Phase 1 of 5. No code was refactored, no configuration was changed, and no branch, workflow or protection rule was created. Everything below is a finding or a proposal.

A note on evidence. Every defect in section 3 cites a file and line on `dev`. Nothing in this report asserts detection accuracy, sensitivity, specificity or clinical/diagnostic validity for VirusMAPPER, because no such measurement exists in the repository and none was produced here.

---

## 1. What the tool is today

### 1.1 `master` — the thesis version

`master` holds five files: `README.md`, a single 1,640-line `VirusMAPPER.py`, `_config.yml` (Jekyll `minimal` theme for the GitHub Pages site), and two images. The program is a Tkinter desktop application that:

1. takes single or paired Illumina FASTQ (optionally gzipped) chosen through a file dialog;
2. collapses reads to a non-redundant FASTA, recording a multiplicity and a mean Phred per distinct sequence;
3. aligns that FASTA with **Magic-BLAST** against a local BLAST database of viral reference sequences (`Databases/viral_refseqs`);
4. filters the SAM, then for every surviving collapsed read runs a **pairwise `blastn`** against the matching reference;
5. paints a 12-row coverage/consensus matrix, takes a per-position majority base, and emits a scaffold;
6. writes a consensus FASTA, a summary TSV, per-reference coverage plots and a rendered summary image, shown in a Tk gallery.

The reference database and the test FASTQ files are **not in the repository on `master`**; the README points to a Google Drive folder, and states the last database update was **June 2020**.

### 1.2 `dev` — the current status

`dev` is two commits ahead and does two things:

- **`bfcbd74`** splits the monolith into a `virusmapper/` package of thirteen modules (`config`, `state`, `fastq`, `sequences`, `references`, `alignment`, `sam`, `scaffold`, `reporting`, `ui`, `workflow`, `app`, `__main__`), with `VirusMAPPER.py` reduced to a 36-line launcher. It adds `tests/test_refactor.py` (436 lines, 20 tests).
- **`3d0f173`** adds `scripts/make_pvy_pvx_demo.py`, a tiny PVY/PVX demo dataset (`testfile_1.fastq`, `testfile_2.fastq`, 2 records in `Databases/database_viral.tsv`, and a committed BLAST index), and switches `subprocess.Popen` from a command string to an argument list.

**This refactor is a genuine improvement and is the right foundation to build on.** Module boundaries are sensible, names are honest, and the docstrings are unusually candid about what the original code did. It is, however, explicitly a *behaviour-preserving* refactor: the test suite asserts the legacy behaviour, including behaviour that is wrong (see 3.1 and 5.1).

**Test run in a clean container:** 18 of 20 tests pass. The 2 failures (`InterfaceTests::test_tabs_read_layout_and_file_selection`, `EntryPointTests::test_script_exposes_package_main`) are both `ModuleNotFoundError: No module named 'tkinter'` — an environment gap in the container, not a logic failure. I could not verify those two.

### 1.3 Inventory of what is missing from the repository

| Expected | Present? |
| --- | --- |
| `LICENSE` file | **No** — only `__license__ = "MIT"` as a string in two modules |
| `pyproject.toml` / `setup.py` / `requirements.txt` | **No** — dependencies are prose in the README |
| Pinned dependency versions | **No** |
| `.gitignore` | **No** — `Results/` and temp files are not excluded |
| CI workflow | **No** — `.github/` does not exist |
| Containerfile / environment spec | **No** |
| `docs/project/CHANGELOG.md`, `docs/project/DECISIONS.md`, `MIGRATION_GUIDE.md` | **No** |
| CLI entry point / argument parser | **No** — the only interface is the Tk GUI |
| Any NCBI client in the application | **No** — only the demo-builder script touches NCBI |
| Database version / date / checksum metadata | **No** |
| Logging | **No** — `print()` to stdout and a Tk status bar |
| Run manifest / provenance record | **No** |

---

## 2. Target architecture

The requirement stated for this rework is that **the CLI is the native interface and the UI is an extra**, and that installation and first use are as simple as possible on Windows, Linux and macOS, with user-supplied databases supported and test files shipped in the download. That inverts the present design, in which the Tk window owns the event loop and the pipeline is driven from a button handler. It is the single most consequential change in the backlog.

```mermaid
flowchart TB
    subgraph Interfaces
      CLI["virusmapper CLI (native)<br/>argparse/typer subcommands"]
      GUI["Desktop UI (optional extra)<br/>thin client over the engine"]
    end

    subgraph Engine["virusmapper.core — no UI imports"]
      IO["io: FASTQ/FASTA readers,<br/>IUPAC-safe, streaming"]
      DEDUP["dedup: canonical reverse-complement<br/>collapse + quality aggregation"]
      HOST["hostfilter: optional host subtraction<br/>(user-supplied host DB)"]
      SCREEN["screen: aligner adapters<br/>Magic-BLAST | dc-megablast | minimap2"]
      CALL["consensus: CIGAR-aware pileup,<br/>majority call, depth/breadth"]
      STATS["evidence: RPM, identity, evenness,<br/>E-value, coverage, flags"]
      REPORT["report: FASTA/TSV/CSV/JSON/HTML"]
    end

    subgraph Data
      REFDB["Reference set<br/>plant viruses + viroids + satellites<br/>versioned, checksummed"]
      USERDB["User-supplied BLAST DB<br/>(own virus DB or host DB)"]
      CACHE["On-disk NCBI cache<br/>ETag + checksum"]
    end

    subgraph Provenance
      MANIFEST["run_manifest.json<br/>tool + DB + MSL versions,<br/>parameters, checksums, timings"]
    end

    NCBI["NCBI E-utilities / Datasets v2<br/>api_key, tool, email, throttle, backoff"]

    CLI --> Engine
    GUI --> Engine
    IO --> DEDUP --> HOST --> SCREEN --> CALL --> STATS --> REPORT
    REFDB --> SCREEN
    USERDB --> SCREEN
    USERDB --> HOST
    NCBI --> CACHE --> REFDB
    Engine --> MANIFEST
    REPORT --> MANIFEST
```

Current vs target, condensed:

| Dimension | Current (`dev`) | Target |
| --- | --- | --- |
| Primary interface | Tk GUI only | CLI with subcommands; GUI is an optional front end |
| Engine/UI coupling | `workflow.py` imports UI callbacks; `sam.py` calls `progress.pump()` (a Tk `update()`) inside the per-read loop | Engine has no UI import; progress is a callback interface |
| Concurrency | `threading.Thread(target=self._collapse_and_align())` — the target is *called*, the thread gets `None`; all work runs on the Tk thread | Engine runs synchronously under the CLI; GUI runs it in a real worker process/thread with a queue |
| Alignment | Magic-BLAST + one `blastn` subprocess *per collapsed read* | One aligner invocation per sample; CIGAR-aware pileup, no per-read subprocess |
| Scope | 2 demo accessions on `dev`; a June-2020 potato-virus set on Drive | Curated plant/crop/vegetable viruses, viroids and satellites, pinned to an ICTV MSL release, with host and vector metadata |
| Database | TSV with full genomes + committed BLAST index, no version | Versioned, checksummed release asset, fetched on first run; user DBs supported as first-class |
| Reference acquisition | Manual Google Drive download | `virusmapper db` subcommand over NCBI Datasets/E-utilities with caching |
| Output | FASTA + TSV + PNGs | FASTA, TSV/CSV, JSON, HTML/PDF report, `run_manifest.json` |
| Reproducibility | None | Manifest with every version, parameter and checksum; locked environment |
| Packaging | "install Python, BLAST+, Magic-BLAST yourself", code on Drive | One installer or portable archive per OS from GitHub Releases, aligner binaries bundled, test files included |
| Tests | 20 behaviour-preserving tests, 2 unrunnable here | Unit + integration with recorded fixtures, golden outputs, CI on all three OSes |

---

## 3. Defects found

Severity: **S1** wrong results that look right · **S2** crash or data loss · **S3** blocks a stated goal · **S4** quality.

### 3.1 Scientific and statistical defects

**S1 — The read collapse uses the complement, not the reverse complement.**
`virusmapper/sequences.py:17-20` defines `complement()` and its own docstring says "does not reverse the sequence". `_consume` (`sequences.py:100-109`) canonicalizes each read as `min(read, complement(read))`. The complement of a read read 5'→3' is not the same molecule; the reverse complement is. The consequence is that reads from opposite strands of the same locus are **not** collapsed together, so multiplicity — which is the weight used throughout the consensus matrix (`sam.py:200-228`) and reported as "Associate reads" — is wrong in a strand-dependent way. `tests/test_refactor.py:48` (`test_complement_does_not_reverse`) asserts this behaviour, so the test suite will resist the fix.

**S1 — A tie in the majority-base vote silently deletes a genome position.**
`sam.py:283-364` emits a `codes`/`depths` entry only when one of seven mutually exclusive conditions holds: one base strictly greater than all others, or all six counters exactly equal. A two-way tie (for example match == A, both non-zero) satisfies none of them, so nothing is appended and **`codes` becomes shorter than the genome**. `ScaffoldCoder.translate` (`scaffold.py:20-42`) then indexes `reference[index]` by position *in `codes`*, so every base after the tie is paired with the wrong reference base. One tie frame-shifts the rest of the consensus. This is the most serious correctness defect in the codebase.

**S1 — Breadth of coverage is computed from that same truncated list.**
`sam.py:247` computes `covered_fraction = (length - depths.count(0)) / length`. When `depths` is short (previous defect), uncovered positions are undercounted and the fraction is overstated, so references pass the 10% gate that should not.

**S1 — Alignment gaps shift the reference coordinate frame.**
`sam.py:200-228` walks the subject and query alignment strings in lockstep, incrementing `position` and `query_index` together on every character. A gap on the subject side (an insertion in the read) should advance the query index but **not** the reference position. It advances both, so every base downstream of an insertion is painted onto the wrong reference coordinate.

**S1 — CIGAR is discarded.**
`sam.py:32-56` keeps only QNAME, multiplicity, Phred, RNAME, POS and SEQ from each SAM record, then uses POS as a plain offset. Soft-clipping, indels and Magic-BLAST's spliced alignments are therefore invisible to the pileup. The per-read `blastn` in `alignment.py:81-105` is what the code uses instead of reading the CIGAR — an expensive and lossy substitute.

**S1 — "Avg. Identity" is not identity.**
`scaffold.py:62-74` computes identity as `1 - (covered - exact_matches) / covered`, where `exact_matches` is the count of upper-case characters, i.e. positions that matched the reference. So the figure reported to the user as "Avg. Identity" is the fraction of *covered* positions matching the reference — it says nothing about the uncovered remainder, and it is labelled in a way a reader will take as genome-wide identity. `int()` truncates rather than rounds.

**S2 — Division by zero in those metrics.**
Same function: `covered / length` and `(covered - exact_matches) / covered` both divide by values that are zero for an empty or fully ambiguous trimmed scaffold. No guard.

**S1 — The detection threshold is a single unqualified number.**
`config.py:19` sets `COVERAGE_FRACTION = 0.1`. A reference is reported if more than 10% of its length is covered — with **no minimum depth, no minimum read count, no E-value or bit-score floor, no identity floor, no normalization for genome length or library size, and no negative control**. Ten percent breadth of a potyvirus genome drawn from conserved regions is a plausible false positive, and nothing in the output would distinguish it from a real infection.

**S1 — The quality filter is a mean, and the threshold is hardcoded.**
`sam.py:41` keeps records where `float(fields[2]) > 30`. `fields[2]` is the *mean* Phred of the collapsed read, carried through the FASTA header. A mean-Phred cut discards nothing on modern Illumina output and discards everything from long-read platforms; per-base quality is never consulted, and no trimming step exists.

**S1 — The SAM FLAG is compared as a string to `"256"`.**
`sam.py:41` tests `fields[3] != "256"`. FLAG is a bit field: 272 (256+16, secondary on the reverse strand), 2048 and 2304 (supplementary), 258, and so on all pass this test. Secondary and supplementary alignments therefore enter the pileup and inflate depth.

**S1 — References with exactly one collapsed read are dropped silently.**
`sam.py:132-133`: `if len(rows.index) == 1: continue`. No log, no flag, no appearance in the output. For a low-titre sample that is a silent false negative.

**S1 — Reads overlapping the 3' end are dropped silently.**
`sam.py:178-179`: `if (start + len(read)) > length: return`. Every read spanning the reference terminus is discarded, biasing coverage downward at the 3' end. Circular genomes (for example geminiviruses, and viroids, which are circular by definition) have no handling at all.

**S3 — Viroids and satellites are not representable.**
The reference table schema (`references.py:9-23`) has no field for molecule topology, genome type, or virus/viroid/satellite class, and the pipeline assumes linear reference coordinates throughout. Expanding scope to plant viroids and satellites — which the mission brief requires — needs a schema change, not a data addition.

**S4 — No host or vector metadata model.**
There is a single free-text `host` column, carrying `-` for both demo records. Nothing links a reference to a crop species, a family (*Solanaceae*, *Brassicaceae*, *Cucurbitaceae*, *Fabaceae*), or a vector taxon.

**S4 — `NC_001616.1` is labelled "partial".**
`Databases/database_viral.tsv` on `dev` carries two 360-nt *windows* of RefSeq genomes with `status = partial` and `long = 360`. That is correct for a demo, but the table has no field distinguishing "a demo slice" from "a real reference", so a demo database and a production database are indistinguishable to the tool and to the user.

### 3.2 NCBI compliance risks

**S1 — The one NCBI call in the repository violates E-utilities etiquette on every count.**
`scripts/make_pvy_pvx_demo.py:57-64` builds an `efetch.fcgi` URL with **no `api_key`, no `tool`, no `email`, no rate limiting, no retry and no backoff**, and calls it through a bare `urllib.request.urlopen`. NCBI's published guidance is 3 requests/second per IP without an API key and 10 with one, with `tool` and `email` encouraged on every request so NCBI can contact a developer before blocking the IP. A 429, 502 or 503 raises and the script dies; a partial body is parsed as if complete. There is no checksum on the fetched sequence and no cache, so re-running the script re-downloads.

**S3 — The application itself never contacts NCBI.** The database is obtained by the user manually downloading a Google Drive folder. There is no `db fetch`, no update path, no record of which RefSeq release the sequences came from, and no way to tell a stale database from a current one.

**S1 — Database provenance is absent.** `database_viral.tsv` carries no version, no build date, no source accession list, no RefSeq or ICTV release, and no checksum. The README states June 2020 for the production set. A result produced today against a 2020 database, with the database version absent from the output, is not reproducible and not auditable.

**S4 — No ICTV taxonomy pin.** Family and genus are free-text columns. ICTV renames species with each Master Species List release — the current release is **MSL41 (announced 20 March 2026, 17,554 species)** — so any taxonomy field must record which MSL it was mapped against.

### 3.3 Engineering, crash and security defects

**S2 — The worker threads do nothing; all work runs on the UI thread.**
`workflow.py:32` is `threading.Thread(target=self._collapse_and_align())` and `workflow.py:57` is `threading.Thread(target=self.sam.process())`. The parentheses call the method immediately, on the calling thread, and hand `Thread` the return value `None`. The module docstring states this is deliberate preservation of the original behaviour. The effect is that the entire pipeline — including `time.sleep(5)` at `alignment.py:36` — runs inside the Tk callback, the window is unresponsive for the whole run, and the OS reports it as not responding.

**S2 — `progress.pump()` calls `root.update()` once per FASTQ line.**
`sequences.py:97` pumps the Tk event loop for **every line of every input file**, and `sam.py:136` pumps once per alignment row. On a real library this is tens of millions of recursive `update()` calls and is the dominant cost of the run. `update()` inside a callback also re-enters the event loop, so a second click of Process during a run is possible.

**S2 — `blastn` is spawned once per collapsed read, writing the full reference genome to disk each time.**
`alignment.py:81-105` writes `tempSubject.fasta` (the entire reference sequence), writes `tempQuery.fasta` (one read), spawns a process, waits, parses, and `sam.py:187` deletes all three. For *n* collapsed reads mapping to a reference of length *L* this is *n* process spawns and *n*×*L* bytes written. This single design choice accounts for most of the 9–19 minute runtimes in the README.

**S2 — Those temp files are fixed paths in a shared directory.**
`config.py:30-32` resolves `tempQuery.fasta`, `tempSubject.fasta` and `tempOut.txt` to one location under `Results/`. Two concurrent runs, or any future parallelism, silently corrupt each other's alignments.

**S2 — A no-hit `blastn` writes out of bounds.**
`alignment.py:109` initialises `start_subject = 2000000` as a sentinel and returns it unchanged when nothing parses. `sam.py:203` then sets `position = start_subject - 1` and `matrix.iat[0, position]` indexes a DataFrame with `length + 10` columns. That is an unhandled exception on the Tk thread, i.e. the application dies.

**S2 — `complement()` raises on any IUPAC ambiguity code except N.**
`sequences.py:8-20` maps only `A T G C N`, upper-case. Real FASTQ contains `R Y S W K M B D H V` and, from some pipelines, lower-case bases. Each is an unhandled `KeyError` on the UI thread. The mission brief names ambiguous IUPAC bases as an edge case to verify; this is where it fails.

**S2 — Missing external tools are unhandled.**
Nothing checks that `magicblast` and `blastn` are on `PATH`. `subprocess.Popen` raises `FileNotFoundError`, uncaught, from inside a Tk callback.

**S2 — Magic-BLAST completion is inferred from file mtime, and its exit status is ignored.**
`alignment.py:40-72`: the aligner is declared finished when the SAM file's mtime has been unchanged across roughly 41 five-second polls. A slow flush, a coarse-granularity filesystem, or buffered output gets this wrong in both directions. `process.poll() is not None` is also treated as success **regardless of the exit code**, so a crashed Magic-BLAST is reported as a completed run with whatever partial SAM exists. `os.path.getmtime` at `alignment.py:63` raises `FileNotFoundError` if the SAM was never created.

**S2 — Output files are opened `a+`, so re-running a sample appends to stale results.**
`sequences.py:143` (inside the per-sequence loop, so one open/close per record), `reporting.py:98` and `reporting.py:166`. A second run over the same sample produces a FASTA and a summary TSV containing both runs' records, concatenated, with no separator.

**S3 — The install directory is also the output directory.**
`config.py:34-43` sets the root to the directory containing `VirusMAPPER.py` and creates `Results/` inside it. In any packaged build — Program Files, `/usr`, a read-only AppImage mount, a macOS `.app` bundle — that directory is not writable, and the application cannot start. This blocks the installer goal outright. `os.mkdir` (not `makedirs`) is also used, so a missing parent fails.

**S2 — Database/table desynchronization crashes.**
`sam.py:128-129`: `length = catalog.length.get(accession)` returns `None` for any accession present in the BLAST index but absent from the TSV, and `range(length + 10)` then raises `TypeError`. Nothing reconciles the index against the table.

**S4 — Binary BLAST index files are committed to git.**
`dev` carries `Databases/viral_refseqs.{ndb,nhr,nin,nog,nos,not,nsq,ntf,nto}`. They are small now (a 2-record demo) but a production plant-virus index is hundreds of megabytes and must never enter git history.

**S4 — Reference genomes are stored in a TSV column.**
`references.py:35` loads the entire `seq` column into a dict in memory, duplicating what the BLAST index already holds.

**S4 — Path handling is hand-rolled.**
`fastq.py:20` detects gzip with `self.primary[::-1].split(".")[0][::-1]`; `fastq.py:36` and `ui.py:312` split basenames on `/` only, which is wrong on Windows paths; `config.py:45-52` relies on `os.path.join` discarding earlier components because `path_to_sr` happens to be absolute, and documents that reliance.

**S4 — Gzip detection follows file 1 only.**
`fastq.py:18-32`: if the primary mate is plain and the second is `.gz`, the second is opened as text and read as binary garbage. No error.

**S4 — No logging, no exit codes, no machine-readable errors.** Diagnostics are `print()` to a console the GUI user never sees, plus three `messagebox` dialogs.

**S4 — No secrets are present in the repository.** I checked; this one is clean. It needs to stay clean once an NCBI API key is introduced — the key belongs in an environment variable or a user config file outside the repo, never in a committed default.

**S4 — FASTA headers are not sanitized.** `reporting.py:99-148` interpolates the database `description`, `host` and `country` fields straight into the FASTA header, separated by tabs. Output filenames are built from the input basename (`sequences.py:68`) with no sanitization.

**S4 — `reporting.py:99-104` prints to stdout, not the file.** The first `print()` in `ScaffoldReportWriter.append` — the "scaffold, has a coverage greater than N percent" line — has no `file=` argument, so it goes to the console instead of the FASTA. Harmless, but it shows the FASTA is not covered by a golden-output test.

---

## 4. PVDP and the "mini PVDP"

### 4.1 What was actually found

`ARYrt/Plant-Virus-Detection-Pipeline` contains **only** `README.md`, `_config.yml` and an `assets/` folder of screenshots. **There is no source code in the repository.** As with VirusMAPPER, the scripts are distributed through a Google Drive folder. I could not read, assess or reuse PVDP's implementation, only its documented behaviour.

The paper is published: Gutiérrez P., **Rivillas A.**, Tejada D., Giraldo S., Restrepo A., Ospina M., Cadavid S., Gallo Y., Marín M. (2021) "PVDP: A portable open source pipeline for detection of plant viruses in RNAseq data. A case study on potato viruses in Antioquia (Colombia)", *Physiological and Molecular Plant Pathology*, 101604. DOI [10.1016/j.pmpp.2021.101604](https://doi.org/10.1016/j.pmpp.2021.101604).

**The full text is paywalled and I could not read it from this session.** ScienceDirect served the abstract, the opening of the Introduction and the "Section snippets" fragments only. From those fragments: the plant virus database was built from the complete set of plant viral genomes in NCBI's virus genome resource, downloaded in GenBank format and converted to FASTA with headers carrying accession, species, segment, genus, family, isolate, host and PubMed ID, with taxonomy standardized to ICTV guidelines. The abstract states the pipeline was calibrated on twelve earlier potato datasets and validated on new field samples of *S. tuberosum* and *S. phureja* from eastern Antioquia, and reports viral loads in reads per million; it gives no accuracy or error-rate figures. **Not obtainable from the preview, and still required:** the definition and derivation of the "Probability" score, the evenness and residual calculations, the certainty thresholds applied in `outputTables.py`, and the database sequence count, download date and masking method. A copy of the PDF, or the `outputTables.py` source, would close all of these.

### 4.2 PVDP's documented architecture

Four Python scripts behind one driver (`PVDP.py`):

1. `nonRedundantSequences.py` — collapse to non-redundant FASTA, ranked by abundance, identifier encoding rank and count. (VirusMAPPER does this too, with the strand defect in 3.1.)
2. `genomeBLAST.py` — **optional host subtraction against a user-supplied host BLAST database**. A masked potato database (*S. tuberosum*, *S. phureja*) ships with the test files. VirusMAPPER has no equivalent.
3. `virusBLAST.py` — **dc-megablast** against a curated, masked, non-redundant plant virus database (`PlantVirusesDB_0420v4_masked`) with standardized titles. VirusMAPPER uses Magic-BLAST against an unmasked RefSeq set.
4. `outputTables.py` — removes low-certainty hits and emits per-virus **reads per million, counts, median E-value, average percent identity, evenness, residual standard deviation, and a "Probability"**. VirusMAPPER reports only breadth, a mislabelled identity and a raw read count.

Plus `VirusReport.Rmd`, knitted in RStudio to an HTML report. CLI arguments: `-seq1`, `-seq2`, `-hostdb`, `-num_threads`, `-subset`, `-remove_bad_reads`, `-top`, `-threshold`.

### 4.3 What a "mini PVDP" inside VirusMAPPER should mean

Taking PVDP's *design* rather than its code is both feasible and the right call. In order of value:

1. **Optional host subtraction with a user-supplied database.** This directly serves the stated requirement that users bring their own databases, removes endogenous viral-like plant sequences, and is the single biggest runtime win. Cost: moderate — one aligner stage and a database-selection argument.
2. **A masked, curated, non-redundant virus database with standardized titles**, replacing the unmasked RefSeq slice. Cost: this is a data-curation project, not a coding task, and is the long pole.
3. **PVDP's evidence table in place of VirusMAPPER's single breadth gate** — reads per million, counts, median E-value, mean percent identity, evenness, residual spread. These are exactly the fields needed to replace `COVERAGE_FRACTION = 0.1`. Cost: low to moderate; they are computable from alignment output the engine already has.
4. **The subset / top / threshold arguments**, which make a large library tractable on a laptop. Cost: low.
5. **The HTML report.** Cost: low *if* reimplemented in Python (Jinja2 + a plot library) rather than carried over as R/RMarkdown. Requiring RStudio in a one-click installer is not compatible with "as simple as possible".

Two cautions. First, the derivation of PVDP's **"Probability"** value had not been read when this audit was written. It must not be reproduced in a VirusMAPPER report until its definition is read from the paper or the source and documented, with its assumptions stated — printing an unexplained figure of one hundred under the heading "Probability", where a reader will take it for the chance that the plant is infected, is precisely the kind of unverified claim the mission brief forbids. Second, PVDP's database is dated **April 2020** (`0420v4`), the same vintage as VirusMAPPER's, so folding PVDP in does not solve the staleness problem.

### 4.4 Licensing blocker

Neither repository contains a `LICENSE` file. VirusMAPPER declares MIT in a Python string; PVDP declares nothing. Reusing PVDP code or its database inside a redistributed VirusMAPPER installer needs an explicit licence from the PVDP authors, and the database may carry its own terms. **This is a prerequisite to any code reuse, not a cleanup task.** It is also worth resolving for VirusMAPPER itself before shipping binaries.

---

## 5. Where VirusMAPPER sits among current tools

Research performed 2026-12-30; sources listed in section 9. Where a maintenance status could not be verified from this container, it is marked unverified.

**Plant-virus-specific tools are scarce and mostly dormant.** VirusDetect (Perl, sRNA/RNA-seq, the field's de-facto reference implementation) and Kodoja (Python, MIT, Kraken + Kaiju; last release 0.0.10, 2018) are the main open-source options, and neither appears actively developed. PVDP itself is in this group. GA-VirReport (Galaxy-based, built for regulated quarantine virus and viroid screening) and the VSD toolkit are the closest existing things to a diagnostics-grade plant-virus pipeline and are worth reading before scoping Phase 2.

**The actively developed virus tools target discovery, not diagnostics.** geNomad, VirSorter2, CheckV, Cenote-Taker 3 and Virushunter/Virusgatherer are built to find novel viruses in assembled metagenomic contigs on HPC. They are better at that than VirusMAPPER will ever be, and they answer a different question than "is this certified seed lot infected with PVY".

**The usable GUIs are commercial.** CLC Genomics Workbench, Geneious and DNASTAR Lasergene are what diagnostic labs actually run; a 2024 review of HTS plant-virus diagnostics names cost as the drawback. Viroscope (2025) markets itself as a cloud solution specifically for plant virus and viroid diagnostics and is the most direct competitor to a modernized VirusMAPPER; Genome Detective and CZ ID are adjacent hosted services. Any cloud service is a non-starter for labs that may not send regulated-sample data to third parties — which is PVDP's own stated design premise and is VirusMAPPER's strongest structural advantage.

**Standards exist and should shape the output format.** EPPO **PM 7/151**, "Considerations for the use of high throughput sequencing in plant health diagnostics" (version 1 approved September 2022; whether a revised version is now current should be confirmed on gd.eppo.int), and the VALITEST D2.2 guidelines on validating non-targeted techniques, both set out the same skeleton: per-step requirements, validation evidence, controls, and a separate confirmation and reporting step. Their consistent position is that HTS detection does not establish causality and must be confirmed by an independent targeted assay, with positive and negative process controls and recorded pipeline and database versions. That skeleton is a ready-made specification for `run_manifest.json` and the report schema, and adopting it costs nothing but discipline.

**Positioning.** The defensible niche is a free, installable, offline-capable tool for small plant-health and seed-certification laboratories: deterministic pinned tools, a curated plant/crop/vegetable virus–viroid–satellite reference set with recorded curation decisions, and a report shaped like PM 7/151 so a result is auditable rather than merely printed — with data never leaving the machine. VirusMAPPER should not compete on virus discovery from large metagenomes, on novel classification algorithms, or on cloud scale. It should also not claim diagnostic validation it has not earned: PM 7/151 and VALITEST require validation against reference control material, which is a wet-lab programme, not a software release.

### 5.1 One consequence for the test suite

`tests/test_refactor.py` was written to prove the refactor changed nothing, and it succeeds at that. Several tests therefore assert defective behaviour — `test_complement_does_not_reverse` (line 48) is the clearest case, and `test_filter_drops_headers_secondary_hits_and_low_phred` (line 243) pins the string-compare FLAG filter and the mean-Phred cut. Those tests were correct for Phase 1 and must be **rewritten, not extended**, in Phase 3. The replacement suite should assert biology (reverse-complement canonicalization, CIGAR-aware pileup coordinates, tie handling, IUPAC tolerance, circular references) against small golden fixtures, plus recorded NCBI responses for the client.

---

## 6. Prioritized rework backlog

### P0 — Correctness and the architecture inversion (Phase 2–3)

| # | Item |
| --- | --- |
| 1 | Make the CLI the native interface: a `virusmapper` package with `run`, `db`, `report` subcommands and a documented argument set; move all pipeline code out of UI callbacks into `virusmapper.core` with no Tk import |
| 2 | Replace `min(read, complement(read))` with reverse-complement canonicalization, and rewrite the affected tests |
| 3 | Replace the per-position majority vote with a function that emits exactly one call per reference position, with an explicit, documented tie rule (IUPAC ambiguity code or `n`) |
| 4 | Build the pileup from the CIGAR string, with correct gap handling; delete the per-read `blastn` subprocess entirely |
| 5 | Parse the SAM FLAG as a bit field (`flag & 0x100`, `flag & 0x800`) instead of comparing to `"256"` |
| 6 | Replace the single `COVERAGE_FRACTION` gate with PVDP-style evidence: depth, breadth, reads per million, median E-value, mean identity, evenness, plus explicit minimum-read and minimum-depth floors — and make every threshold a CLI argument with a documented default |
| 7 | Relabel "Avg. Identity" to what it measures, guard the divisions by zero, and stop truncating with `int()` |
| 8 | Handle the full IUPAC alphabet and lower-case input without raising |
| 9 | Separate the install directory from the output directory; write to a user-chosen path or an OS data directory, with `makedirs` |
| 10 | Check for `magicblast`/`blastn`/aligner binaries at startup and fail with a clear message; check Magic-BLAST's exit code and capture its stderr instead of watching mtime |
| 11 | Open output files `w`, not `a+`; make temp files per-run unique |
| 12 | Stop dropping single-read references and 3'-terminal reads silently; count and report what was filtered, at every stage |
| 13 | Reconcile the BLAST index against the reference table at load and fail loudly on mismatch |

### P1 — Data contract, NCBI client and provenance (Phase 2–3)

| # | Item |
| --- | --- |
| 14 | Lock schemas for references, hits, QC flags and `run_manifest.json`; add molecule topology (linear/circular), genome type, and virus/viroid/satellite class |
| 15 | Add host, crop and vector metadata fields linked to NCBI Taxonomy IDs, and pin taxonomy to an ICTV MSL release (currently MSL41) |
| 16 | Write a real NCBI client: `api_key`, `tool`, `email`, throttling to the correct tier, exponential backoff with jitter, `Retry-After`, on-disk cache with checksums. Keys from environment or user config, never committed |
| 17 | `virusmapper db` subcommand: build, update, verify and list reference sets; emit a version, a build date, a source accession list and a SHA-256 for every database |
| 18 | Curate the plant/crop/vegetable virus, viroid and satellite reference set, masked and non-redundant, with curation decisions recorded; replace the June-2020 set |
| 19 | Add optional host subtraction against a user-supplied host database (the first half of the mini PVDP) |
| 20 | Support circular references in the pileup |

### P2 — Interfaces, reporting and distribution (Phase 4)

| # | Item |
| --- | --- |
| 21 | **Bring-your-own-database as a first-class feature**: CLI arguments to select a virus database and a host database, a `db install` path for a user's own FASTA or BLAST index, validation of what the user supplies, and documentation covering download, select, install and run |
| 22 | Exporters: sanitized FASTA, TSV/CSV, JSON, and an HTML report (Jinja2, no RStudio dependency) shaped along PM 7/151 — parameters, controls, coverage and depth evidence, accessions, database and MSL versions, pipeline version |
| 23 | Rebuild the Tk GUI as a thin optional client over the engine, with a real worker thread, a job queue, a log pane and cancel. Drop the `update()`-per-line progress model |
| 24 | Ship test files in every download, and write a per-OS command walkthrough — Windows 11, Linux, macOS — that runs the pipeline end to end over those test files and introduces each argument |
| 25 | Package per OS from GitHub Releases: bundle the aligner binaries (BLAST+ is public domain; minimap2 is MIT; Bowtie2 is GPL-3, which constrains a bundled installer), ship databases as separate versioned checksummed release assets fetched on first run rather than inside the installer, and publish SHA-256 for every artifact. Candidate routes: conda `constructor` or `pixi`/`pixi-pack` for the scientific stack, AppImage for Linux, Inno Setup for Windows, a signed `.app`/`.dmg` for macOS. Expect SmartScreen warnings on Windows and Gatekeeper refusal on macOS without code signing |
| 26 | Add `LICENSE`, `pyproject.toml` with pinned dependencies, `.gitignore`, structured logging, and non-zero exit codes |

### P3 — Optional AI layers, behind feature flags (Phase 3, after the deterministic core is correct)

| # | Item |
| --- | --- |
| 27 | Structured RAG over curated ICTV/NCBI metadata for annotation lookups, every field carrying an accession |
| 28 | LLM-drafted report narrative under strict schema validation, every claim linked to a record ID or a computed output, with confidence and uncertainty flags |
| 29 | Anomaly triage over QC flags, as a suggestion layer only |
| 30 | Record in `docs/project/DECISIONS.md` why reinforcement learning is **not** used: adaptive query or panel prioritization under an API budget is the only plausible sequential decision problem here, and a deterministic heuristic plus a cache is the correct baseline until there is evidence it is insufficient |

### P4 — Verification and handoff (Phase 5)

| # | Item |
| --- | --- |
| 31 | Rewrite the test suite: biology-first unit tests on golden fixtures, integration tests on the shipped test files, recorded NCBI fixtures for the client |
| 32 | Verify the edge cases the brief names: empty hits, truncated sequences, NCBI 429/503, ambiguous IUPAC bases — plus circular genomes, single-read references and non-ASCII paths |
| 33 | CI on Windows, Linux and macOS; build and smoke-test the installers in CI |
| 34 | `MIGRATION_GUIDE.md` from the thesis version, `docs/project/CHANGELOG.md`, and an architecture diagram in the README |

---

## 7. Proposed branch and CI model

This is a proposal. Nothing below has been created.

### 7.1 Branches

| Branch | Role |
| --- | --- |
| `dev` | Active development. All feature work branches from and merges here. |
| `qa` | Release candidate. Receives `dev` only when the full test matrix is green; this is where the installers are built and manually exercised on all three systems. |
| `master` | Official release. Receives `qa` **only after Ary's explicit approval**, and every merge is tagged and attached to a GitHub Release. |

`master` currently holds the thesis version. Before any of this takes effect, **tag the present state** — `git tag -a v1.0-thesis 206cb4d` — so the thesis baseline is permanently addressable regardless of what happens to the branch. The mission brief requires preserving working thesis baselines before destructive refactors, and this costs one command.

Note on naming: the brief and earlier notes referred to `main`; this repository's default branch is in fact `master`, and the request is for `master` to be the official release branch. No rename is proposed.

### 7.2 Workflows

Four GitHub Actions workflows:

1. **`ci.yml`** — on push and PR to `dev`, `qa`, `master`. Matrix over `{ubuntu-latest, windows-latest, macos-latest}` × supported Python versions. Lint, type check, unit and integration tests over the shipped test files. No network access to NCBI; the client is tested against recorded fixtures.
2. **`release-candidate.yml`** — on push to `qa`. Runs `ci.yml`, then builds the three installers and uploads them as workflow artifacts with SHA-256 sums. A smoke test runs each built artifact over the shipped test files on its own OS.
3. **`release.yml`** — on push to `master` or on a tag. Builds, signs where a certificate is available, and publishes a GitHub Release with the three artifacts, their checksums, and the database asset reference.
4. **`db-check.yml`** — scheduled. Verifies the published database assets still resolve and their checksums match; opens an issue if not.

### 7.3 How `qa` → `master` requires explicit approval

Two mechanisms, used together, because either alone can be bypassed:

- **Branch protection on `master`:** no direct pushes; require a pull request; require one approving review from Ary; require the `ci.yml` and `release-candidate.yml` checks to pass; require the branch to be up to date; disallow force pushes and deletions; include administrators. (With a private repository on the Free plan, branch protection may not be available — see the open questions.)
- **A GitHub Actions `production` environment** on the `release.yml` job, with Ary as a **required reviewer**. The release job then pauses and sends a notification, and no artifact is published until that approval is given. This mechanism works regardless of plan and is the stronger of the two, because it gates the *publish*, not just the merge.

Promotion is therefore: `dev` → PR → `qa` (CI green, installers built and smoke-tested) → PR → `master` (review approved) → tag → `release.yml` pauses for environment approval → GitHub Release published.

---

## 8. Open questions and doubts

See the checklist delivered alongside this report. The blocking items are: the PVDP source and licence, the UI stack now that the CLI is native, the compute and API budget, the desired NCBI screening criteria, the crop and virus scope, and whether code-signing certificates are available for Windows and macOS.

---

## 9. Sources

Repository: `ARYrt/VirusMAPPER` branches `master` (`206cb4d`) and `dev` (`3d0f173`); `ARYrt/Plant-Virus-Detection-Pipeline` (`README.md`, documentation only).

Literature and standards:
- Gutiérrez et al. (2021) PVDP, *Physiol. Mol. Plant Pathol.* 101604 — https://doi.org/10.1016/j.pmpp.2021.101604
- HTS plant virus diagnostics review (2024), *Frontiers in Horticulture* — https://www.frontiersin.org/journals/horticulture/articles/10.3389/fhort.2024.1388028/full
- EPPO PM 7/151 scope and status — https://www.eppo.int/media/uploaded_images/MEETINGS/Meetings_2023/labs/102-Trontin.pdf
- VALITEST D2.2, guidelines for validation of non-targeted techniques — https://zenodo.org/records/7113284
- ICTV MSL41 release announcement (20 March 2026) — https://ictv.global/node/3419 and https://ictv.global/msl
- Euphresco Plant Health Bioinformatics Network — https://zenodo.org/records/7143203
- Viroscope (2025), *Frontiers in Microbiology* — https://www.frontiersin.org/journals/microbiology/articles/10.3389/fmicb.2025.1609663

Tools:
- Kodoja — https://github.com/abaizan/kodoja
- geNomad — https://github.com/apcamargo/genomad
- Cenote-Taker 3 — https://github.com/mtisza1/Cenote-Taker3
- Lazypipe 2 — https://pmc.ncbi.nlm.nih.gov/articles/PMC9960287/
- Genome Detective — https://pmc.ncbi.nlm.nih.gov/articles/PMC6524403/
- VirusDetect for Windows — https://gender.cgiar.org/publications/virusdetect-windows

NCBI:
- E-utilities rate limits, 3/s and 10/s with a key, per service — https://support.nlm.nih.gov/knowledgebase/article/KA-05316/en-us
- E-utilities `tool`/`email`, off-peak timing, batch sizes — https://dataguide.nlm.nih.gov/eutilities/utilities.html
- NCBI Datasets v2 REST API — https://www.ncbi.nlm.nih.gov/datasets/docs/v2/api/rest-api/
- BLAST public-domain statement and BLAST URL API etiquette — https://blast.ncbi.nlm.nih.gov/doc/blast-help/developerinfo.html

Packaging:
- pixi, reproducible multi-platform environments — https://arxiv.org/html/2511.04827v1
- Tauri v2 sidecar binaries — https://v2.tauri.app/develop/sidecar/
- Bioconda — https://bioconda.github.io

Items I could not verify from this session, and that should be confirmed before being relied on: current last-commit and release dates for VirusDetect, Kodoja, Virtool, geNomad, VirSorter2, CheckV and DeepVirFinder; whether EPPO PM 7/151 has been formally revised past version 1; and the exact authentication parameter name in the NCBI Datasets v2 API.
