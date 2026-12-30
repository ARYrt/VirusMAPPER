# VirusMAPPER

Reference-guided detection of plant viruses in sequencing reads, for a computer
on a laboratory bench. It takes Illumina FASTQ, searches it against a reference
catalogue you control, and reports — per reference — how much of the genome was
covered, how deeply, with what identity, and a consensus sequence reconstructed
from the reads that aligned.

It runs offline. There is no account, no upload, and no service deciding what is
in the database.

![Running](/images/VirusMAPPER.gif)

> *The animation above is the thesis version's desktop window. The command line
> is now the native interface and the window is an optional extra.*

---

## Status — read this first

**This is branch `dev`, version `2.0.0.dev0`. It is a proposal awaiting review.**

| | |
| --- | --- |
| **Under review** | By Pablo Gutiérrez and Mauricio Marín. Nothing reaches `master` without their approval. [`PROPOSAL.md`](PROPOSAL.md) is the document to read. |
| **Licence** | **None yet.** `LICENSE.txt` exists in the group's own PVDP copies and is MIT, copyright the Universidad Nacional de Colombia sede Medellín and the Universidad CES. No `LICENSE` file is added here until Pablo confirms, so **nothing here is licensed for redistribution yet**. |
| **Validation** | **No wet-lab validation.** Everything verified so far is simulated or arithmetic. Nothing in this tool states a detection rate, a false positive rate or a limit of detection, because those numbers do not exist. |
| **Reference database** | The group's production database is from **April 2020** and no build script for it survives, so its curation criteria are not recorded anywhere. Build a current one — see [below](#bring-your-own-database). |
| **`master`** | Still holds the thesis version, unchanged. |

Honest summary of where the value is, and where it is overstated, plus what is
worth adding next: [`ROADMAP.md`](ROADMAP.md).

## What changed from the thesis version

The thesis version was a single 1,640-line file with a Tkinter window, no tests,
no CI and no command line, distributed as a Google Drive zip. A
[Phase 1 audit](AUDIT_REPORT.md) found several defects that changed reported
results. All are fixed, each with a test that names it. The ones that mattered
most:

- Reads were collapsed against their **plain complement without reversing**, so
  opposite-strand reads never collapsed together and every multiplicity, depth
  and read count was wrong in a strand-dependent way.
- A **tie in the consensus vote appended nothing**, so the call list grew shorter
  than the genome and every base after the tie was paired with the wrong
  reference base.
- **Alignment gaps advanced reference and query together**, so one insertion
  displaced everything downstream.
- The **SAM FLAG was compared to the string `"256"`**, so every combined flag —
  272, 2048, 2304 — entered the pileup.
- Detection rested on a **bare 10% breadth gate** with no depth, read, identity
  or E-value floor.

Since then the engine has been checked against a known answer, which it never
had been: reads simulated from five complete genomes at a known 95% identity
reconstruct at 95.00–95.01% with zero tie positions. That run is what exposed a
defect in the *new* code, where a minus-strand BLAST hit was being painted as its
own complement.

Full list: [`CHANGELOG.md`](CHANGELOG.md).

## Install

### The portable download — nothing to install first

Bundles for Windows, Linux and macOS are published on this repository's releases
page. Each carries the Python runtime, the tool, the test files **and the BLAST+
binaries**, so there is no prerequisite at all. BLAST+ is in the public domain,
which is what makes that possible.

The bundles are **unsigned** — there is no code-signing certificate for this
project and none is being bought. Verify the `.sha256` published beside each
archive, and expect your operating system to object on first run. macOS is the
awkward one: Gatekeeper *refuses* rather than warns, and on macOS 15 the message
reads like a malware finding when it only means the file is not notarized.

**Your walkthrough explains exactly what you will see and what to do:**

| System | Walkthrough |
| --- | --- |
| Windows 11 | [`docs/walkthrough-windows.md`](docs/walkthrough-windows.md) |
| Linux | [`docs/walkthrough-linux.md`](docs/walkthrough-linux.md) |
| macOS | [`docs/walkthrough-macos.md`](docs/walkthrough-macos.md) |

Each one is a mini tutorial over the bundled test files: unpack, check, build
the demo index, run a positive sample, run a negative control, run a divergent
sample, then the arguments. About fifteen minutes, most of it reading.

### From source

Python 3.9 or later, and **BLAST+** on `PATH` (`blastn` and `makeblastdb`; plus
`dustmasker` and `windowmasker` if you want to build a masked database). Get it
from the [BLAST+ download page](https://blast.ncbi.nlm.nih.gov/Blast.cgi?CMD=Web&PAGE_TYPE=BlastDocs&DOC_TYPE=Download),
or on Debian and Ubuntu `sudo apt-get install ncbi-blast+`, or on macOS
`brew install blast`.

```sh
python -m pip install .
```

That gives you the `virusmapper` command. **It installs no third-party
packages** — the engine and the command line are standard library only. Two
optional extras exist and neither is needed for a run:

```sh
python -m pip install ".[report]"   # matplotlib, for coverage plots
python -m pip install ".[gui]"      # Pillow and matplotlib, for the window
```

Magic-BLAST is **optional** and only needed for `--aligner magicblast`. The
default search does not use it. If you want it, it is on the
[Magic-BLAST download page](https://ncbi.github.io/magicblast/doc/download.html).

Then check the installation:

```sh
virusmapper doctor
```

It resolves every external tool, prints its version, path and checksum, says
where results will be written, and ends with `Everything a run needs is
present.` if it does. Optional tools that are absent are shown as `none`, not as
a problem.

## Use

```sh
# build the BLAST index for the bundled demo catalogue, once
virusmapper db index testdata/catalogue

# run the bundled positive sample
virusmapper run --r1 testdata/reads/demo_positive_R1.fastq.gz \
                --r2 testdata/reads/demo_positive_R2.fastq.gz \
                --db testdata/catalogue --out results/

# a real sample, against your own database, with host reads subtracted first
virusmapper run --r1 sample_R1.fastq.gz --r2 sample_R2.fastq.gz \
                --db /path/to/my-catalogue --host-db /path/to/potato_host \
                --out results/

# re-print a finished run, or get it as JSON
virusmapper report results/run_<id>
virusmapper report results/run_<id> --json
```

Single-end data works too: give `--r1` alone. Gzip is detected per file by its
magic bytes, so a plain R1 with a gzipped R2 is fine.

### The commands

| Command | What it does |
| --- | --- |
| `run` | detect viruses in a sample |
| `doctor` | check the installation |
| `db build` | build a catalogue from GenBank files you supply |
| `db index` | build the BLAST index a catalogue needs |
| `db info`, `db verify` | what is in a catalogue, and whether it is intact |
| `report` | re-print a finished run |
| `simulate` | generate test reads at a known identity from any FASTA |
| `gui` | open the optional desktop window |

Every option is documented in **[`docs/arguments.md`](docs/arguments.md)**, which
the three walkthroughs share so they cannot drift apart. `virusmapper run
--help` prints the same thing.

The four arguments you will actually use are `--r1`, `--r2`, `--db` and `--out`.
`--host-db` is the one that matters most on real samples: host reads are
subtracted before the virus search, which makes the run both faster and cleaner,
because background that never reaches the virus database cannot produce a weak
hit in it.

Every threshold is an argument. Overriding one prints a warning, asks you to
confirm, and records the override on the report, so a tuned result cannot be
mistaken for a default one.

### What a run writes

```
results/run_<id>/
  <sample>_results.json      every number behind the table, per reference
  <sample>_summary.tsv       the same table, for a spreadsheet
  <sample>_hits.tsv/.jsonl   every retained alignment
  <sample>_consensus.fasta   the reconstructed genome per reported reference
  run_manifest.json          inputs, tool versions and checksums, every stage
```

`run_manifest.json` is the one to keep. It records which binary ran and its
checksum, the catalogue's version and checksum, every resolved threshold and
which were overridden, per-stage read counts, and a checksum for every output
file. It is written when a run fails as well as when it succeeds. The thesis
version recorded neither the database a result came from nor the thresholds that
produced it.

## How a result is judged

**A reference with any retained alignment is reported.** The thresholds decide
whether it is called `detected`, `weak` or `below_threshold`. They never decide
whether you get to see it, and everything the pipeline drops, clips or
down-weights raises a named flag on the report.

Alongside breadth of coverage, median depth, read count, identity and E-value,
the report carries three statistics reimplemented from the published PVDP method
(Gutiérrez et al. 2021, §2.4): coverage **evenness**, **dispersion** of the hits
against a uniform distribution, and a **confidence** derived from the two.

> **Confidence is not a probability of infection**, and is never labelled one. It
> is an empirical logistic fit, trained on twelve characterised datasets, that
> says how much the *distribution of hits along the reference* resembles a true
> positive. A sample can score 100 and contain nothing of the virus named beside
> it — the bundled `demo_divergent` sample does exactly that.

Below 90% mean identity — the species demarcation — a hit is reported as
**evidence of a virus in the genus, not of that species**, with a flag saying so.
Reads 85% identical to Potato virus Y are a potyvirus; they are not PVY, and a
tool that printed "Potato virus Y, detected" there would be wrong.

**High-throughput sequencing does not establish causality.** Every detection
needs confirmation by an independent targeted assay, as EPPO standard PM 7/151
requires. Every record carries a `confirmation_required` field that is always
true, and every report says so in plain text.

The derivation, the thresholds and their defaults are in
[`DATA_CONTRACT.md`](DATA_CONTRACT.md) §4.

## Test files

`testdata/` ships with every download and is **generated**, not committed as
opaque blobs: `python3 scripts/make_testdata.py` rebuilds all 936 KB of it from
the five reference genomes with a fixed seed, byte-identically, and CI fails if
the committed bytes and the generator disagree. The generator is
`virusmapper.simulate`, which is
[ARYrt/Reads-Simulator](https://github.com/ARYrt/Reads-Simulator) folded in.

| Sample | Simulated from | Identity | What it must produce |
| --- | --- | --- | --- |
| `demo_positive` | PVY `NC_001616.1`, PVX `NC_011620.1` | 97% | both `detected`; the other three references not reported at all |
| `demo_divergent` | PVY `NC_001616.1` | 85% | a divergent virus in the genus, **never** PVY |
| `demo_negative` | a synthetic non-viral sequence | — | nothing reported |

The negative control is there on purpose. A detection tool that cannot report
nothing is not telling you anything when it reports something.

Each expected answer is written in `testdata/testdata.json` and asserted in
`tests/test_testdata.py`. The demo catalogue in `testdata/catalogue/` holds five
complete potato virus genomes: PVY, PVS `NC_007289.1`, PLRV `NC_001747.1`, PVX,
and PYVV `NC_006062.1` (one segment of a segmented crinivirus).

**These are simulated reads.** They exercise the pipeline and pin the coordinate
arithmetic. They are not evidence of sensitivity or specificity on real material,
and no such claim is made from them.

## Bring your own database

**Five genomes cannot screen a real sample.** The demo catalogue exists so the
walkthrough works out of the box; anything else needs a database of your own.

```sh
# download a GenBank file from NCBI yourself, then:
virusmapper db build sequence.gb --out my-viruses --name potato-colombia-2026
```

No network access and no API key: the GenBank file is already on disk. That is
deliberate — a database build that needs a live API fails on the day the internet
is down, which on a lab machine is the day it is needed. Records NCBI has marked
`UNVERIFIED` are excluded by default and named, and `--mask` applies DustMasker
and WindowMasker with the parameters PVDP uses.

The whole path — which NCBI query to start from, RefSeq versus curated GenBank,
masking, building a host database for `--host-db`, and keeping a catalogue
current without breaking old results — is in
**[`docs/own-database.md`](docs/own-database.md)**.

The old 13-column `Databases/database_viral.tsv` is still read, so existing
installations keep working. It is loaded as linear topology with no version and
no checksum, and the tool says so. Two reasons to rebuild: it has **no topology
column**, so circular genomes were all treated as linear, which truncates their
coverage at both ends; and it has no version or checksum, so a result produced
with it cannot be tied to a specific database state.

## Supported input

Single or paired-end Illumina reads in FASTQ, plain or `.fastq.gz`. Four lines
per record: an identifier, the bases, a `+` separator, and Phred+33 quality
characters. The full IUPAC alphabet and lower-case bases are handled; a
truncated final record is an error rather than a silent truncation.

## Code structure

The command line is the native interface. The desktop window is an optional
front end over the same engine. Both call `virusmapper.core.pipeline.run`, which
**imports no UI toolkit** — that is what makes it testable.

| Module | Responsibility |
| --- | --- |
| `virusmapper/cli.py` | `run`, `doctor`, `db`, `report`, `simulate`, `gui` |
| `virusmapper/core/seqio.py` | FASTQ and FASTA input, IUPAC-safe, streaming |
| `virusmapper/core/dedup.py` | Reverse-complement canonical collapse |
| `virusmapper/core/catalogue.py` | Reference catalogue, JSON or the legacy TSV |
| `virusmapper/core/genbank.py` | Reading GenBank flat files |
| `virusmapper/core/build.py` | `db build`: GenBank to a catalogue, with masking |
| `virusmapper/core/blast.py` | dc-megablast search and its tabular hits |
| `virusmapper/core/aligner.py` | Magic-BLAST, as an alternative backend |
| `virusmapper/core/sam.py` | SAM parsing, CIGAR-aware |
| `virusmapper/core/pileup.py` | Per-position counts and the consensus call |
| `virusmapper/core/evidence.py` | Breadth, depth, RPM, evenness, dispersion, confidence |
| `virusmapper/core/report.py` | FASTA, TSV, JSON and the text report |
| `virusmapper/core/plots.py` | Coverage plots, when matplotlib is present |
| `virusmapper/core/manifest.py` | `run_manifest.json` |
| `virusmapper/core/flags.py` | The QC flag vocabulary |
| `virusmapper/core/tools.py` | Finding and checking the external binaries |
| `virusmapper/core/paths.py` | Install, data and output locations |
| `virusmapper/core/pipeline.py` | Stage order |
| `virusmapper/ui.py`, `workflow.py` | The optional Tk window and its worker thread |
| `virusmapper/simulate/` | Read simulator, for the bundled test files |

Supporting directories: `packaging/` (the portable bundle and the BLAST+
vendoring script), `docs/` (the walkthroughs, the option reference and the
database guide), `testdata/` (generated), `scripts/`, `tests/` (111 tests).

The program never writes into its own folder. Results go to the operating
system's data directory by default — `~/.local/share/virusmapper/results`,
`~/Library/Application Support/virusmapper/results`, or
`%LOCALAPPDATA%\virusmapper\results` — or wherever `--out` says, so the tool
works from a read-only or shared disk. `VIRUSMAPPER_HOME` overrides that
location, which is useful on a managed machine where the home directory is on a
slow network share. In the thesis version the install directory doubled as the
output directory, which is what blocked any packaged build.

### The search

The default is **dc-megablast** (`blastn -task dc-megablast`, `template_type`
coding/optimal, `template_length` 21, matching the group's own `virusBLAST`).
That is the search PVDP calibrated: the paper measured that 10% of simulated
reads are still detected at **68.9%** identity under dc-megablast against
**84.1%** under plain megablast. Magic-BLAST remains available with
`--aligner magicblast`.

### Branches

`dev` for development, `qa` where the bundles are built and tested on all three
systems, and `master` as the release branch. Promotion from `qa` to `master`
runs through `.github/workflows/promote-to-master.yml`, which requires a typed
confirmation, `qa` actually being ahead of `master`, CI uniformly green on that
exact commit, and a **required reviewer** on a GitHub `release` environment. The
merge is `--ff-only`, so a promotion can never rewrite `master`. The workflow
refuses to run if the environment has no reviewer configured, so the gate cannot
quietly become a no-op.

## Project documents

| Document | What it is |
| --- | --- |
| [`PROPOSAL.md`](PROPOSAL.md) | **Start here.** What was wrong, what was built, and what is being asked of the reviewers |
| [`ROADMAP.md`](ROADMAP.md) | Where the value is and is not, and ranked future work |
| [`AUDIT_REPORT.md`](AUDIT_REPORT.md) | The Phase 1 audit: defects, gaps, tool landscape, backlog |
| [`DATA_CONTRACT.md`](DATA_CONTRACT.md) | Schemas, thresholds, flag vocabulary, the PVDP statistics |
| [`DECISIONS.md`](DECISIONS.md) | Architecture decision records, including why RL is not used |
| [`CHANGELOG.md`](CHANGELOG.md) | Everything that changed, and why |
| [`PVDP_REVIEW_QUESTIONS.md`](PVDP_REVIEW_QUESTIONS.md) | The open questions for PVDP's principal author |
| [`NCBI_CLIENT.md`](NCBI_CLIENT.md) | The designed, not yet built, NCBI fetch client |
| [`PACKAGING.md`](PACKAGING.md) | The Phase 2 packaging plan, now largely superseded by `packaging/` |
| [`HOSTED_SERVICE.md`](HOSTED_SERVICE.md) | A proposal for an optional hosted service. **Nothing built** |

## Historical notes

**Scope.** The thesis version's description said its reference set was filtered
to pathogens "listed as a possible health risk according to the country's
authorities". That does not hold as written: checking **Resolución ICA 3593 of
2015**, as amended, **none of PVY, PVX, PVS, PVV, PLRV, PYVV or PMTV appears in
any of its three categories**. The PVDP paper instead cites Colombia's **seed
certification tolerances** — below 5% for PVX, PVS, PLRV and PVY, and 1% for
PYVV — which is the likelier source and a different kind of instrument: a
certification tolerance is not a quarantine listing. Which was meant is an open
question for Pablo ([`PVDP_REVIEW_QUESTIONS.md`](PVDP_REVIEW_QUESTIONS.md) §5),
and the sentence is not repeated here until it is settled.

**Timings.** The table below is from the thesis version, which spawned one
`blastn` process per collapsed read and rewrote the whole reference genome to
disk each time. That step is gone, so these do not describe the current code.
They are kept as the historical baseline.

| Operating system | Processor | RAM | Total execution time (min) |
| :---: | :---: | :---: | :---: |
| Windows 7 64-bit | Intel Core i5-2300 @ 2.80 GHz | 8 GB | 9.71 |
| Windows 10 64-bit | Intel Core i5-6200U @ 2.40 GHz | 4 GB | 18.77 |
| Windows 10 64-bit | Intel Core i5-8265U @ 1.80 GHz | 8 GB | 14.24 |

**Distribution.** The thesis version was distributed as a Google Drive zip
containing `VirusMAPPER.py`, a `Databases/` folder and two FASTQ test files, and
required BLAST+, Magic-BLAST and Python to be installed first. `master` still
holds it unchanged, and `testfile_1.fastq`, `testfile_2.fastq` and
`scripts/make_pvy_pvx_demo.py` are kept here so that it still runs. That
two-accession demo was built so its reads passed the broken read
canonicalization, so it stopped being representative once that was fixed — which
is why `testdata/` exists.

**The pipeline diagram** in `images/flow_chart2.png` describes the thesis
version's stage order. It is broadly still right but predates the command line,
the evidence table and the run manifest.

## Troubleshooting

Start with `virusmapper doctor` — most problems are a missing or shadowed BLAST+.
Then the troubleshooting table at the end of your system's walkthrough, which
covers the operating-system-specific traps: SmartScreen and Mark of the Web on
Windows, Gatekeeper and quarantine attributes on macOS, the executable bit on
Linux.

If `python` is not recognised, try `py` or `python3`. On Anaconda, use the
Anaconda prompt.

For anything else, open an issue on this repository.

## References

Gutiérrez P., **Rivillas A.**, Tejada D., Giraldo S., Restrepo A., Ospina M.,
Cadavid S., Gallo Y., Marín M. (2021) "PVDP: A portable open source pipeline for
detection of plant viruses in RNAseq data. A case study on potato viruses in
Antioquia (Colombia)", *Physiological and Molecular Plant Pathology* **113**:101604.
doi:[10.1016/j.pmpp.2021.101604](https://doi.org/10.1016/j.pmpp.2021.101604)

Boratyn G.M., Thierry-Mieg J., Thierry-Mieg D., Busby B., Madden T.L. (2019)
"Magic-BLAST, an accurate RNA-seq aligner for long and short reads",
*BMC Bioinformatics* **20**(1):405.

Camacho C., Coulouris G., Avagyan V., Ma N., Papadopoulos J., Bealer K., Madden
T.L. (2009) "BLAST+: architecture and applications", *BMC Bioinformatics*
**10**:421.

Ma B., Tromp J., Li M. (2002) "PatternHunter: faster and more sensitive homology
search", *Bioinformatics* **18**(3):440–445. — the discontiguous seeding
dc-megablast uses.

EPPO (2022) *PM 7/151 (1) Considerations for the use of high throughput
sequencing in plant health diagnostics*, EPPO Bulletin.

## Acknowledgements

Developed in the Biotecnología Microbiana research group, Universidad Nacional de
Colombia sede Medellín.

`virusmapper/simulate/` is [ARYrt/Reads-Simulator](https://github.com/ARYrt/Reads-Simulator),
and `core/genbank.py` with `core/build.py` replace
[ARYrt/Genbank-Info-Extractor](https://github.com/ARYrt/Genbank-Info-Extractor),
which is what produced the original `Databases/database_viral.tsv`. Both are the
same author's work.

The evidence statistics are reimplemented from the published PVDP method with
the paper cited; **no PVDP source code is used in this repository.**
