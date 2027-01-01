# VirusMAPPER 2.0

**Find out which known plant viruses the reads from your sequencer match. On your own computer, offline.**

![VirusMAPPER 2.0 in five steps along one line of light: identical reads are grouped, 4,800 to 4,097 different ones; BLAST+ searches your database on your own computer; the depth along Potato virus Y and Potato virus X; each call with its identity and flags; and the report. It ends with: Screening, not a diagnosis. Confirm every result with an independent assay](docs/images/window/opening.gif)

> **Screening, not a diagnostic.** VirusMAPPER says that reads match a
> reference. It does not say that a plant is infected. Confirm every result with
> an independent targeted assay, as EPPO PM 7/151 asks.
> [What it can and cannot tell you](#scope-and-disclaimer).

## Start here

You need no commands and no account. Three steps: get it, open it, try the
sample that comes with it. The first start downloads one free program, BLAST+,
from NCBI. After that it works without internet.

### Windows

1. Install **Python** from [python.org/downloads](https://www.python.org/downloads/).
   In its first window, tick **Add python.exe to PATH**.
2. On this page press the green **Code** button, then **Download ZIP**.
3. Right-click the ZIP and choose **Extract All**.
4. Open the new folder and double-click **Start VirusMAPPER**.
   If a blue box says *Windows protected your PC*, press **More info**, then
   **Run anyway**. It appears because the file is not signed.

### Linux

1. Python is already there on Linux Mint and Ubuntu.
2. On this page press the green **Code** button, then **Download ZIP**.
3. Right-click the ZIP and choose **Extract Here**.
4. Open the new folder, right-click an empty spot, choose **Open in Terminal**,
   type this and press Enter:

   ```sh
   sh start.sh
   ```

### macOS

1. Install **Python** from [python.org/downloads](https://www.python.org/downloads/).
2. On this page press the green **Code** button, then **Download ZIP**. If it
   does not unpack by itself, double-click it.
3. Open **Terminal**. Type `cd`, a space, drag the new folder onto the
   Terminal window and press Enter.
4. Type this and press Enter:

   ```sh
   sh start.sh
   ```

| Windows | Linux | macOS |
| --- | --- | --- |
| ![A result in the window on Windows](docs/images/window/interface-windows.png) | ![A result in the window on Linux](docs/images/window/interface-linux.png) | ![A result in the window on macOS](docs/images/window/interface-macos.png) |

A small black window opens too. Leave it open while you work.

### Your first result

![Choosing the bundled sample, pulling the rocket up to start, and the result: two references matched](docs/images/window/first-run.gif)

1. Beside **Try it with**, press **demo_positive**. It is a made-up sample that
   comes with the program.
2. On the left, **pull the rocket up and let go**. That starts the analysis.
   *Start without dragging* does the same. If the rocket is grey, press it: the
   window shows what is still missing.
3. In a few seconds you see two rows, **Potato virus Y** and **Potato virus X**.
   That is the right answer for this sample.

Then try **demo_divergent**. It gives a *Weak signal*: the reads resemble Potato
virus Y but are too different to be called that species, and the window says so.

**Read each row as a whole:** the call, the identity and the flags together.

### Your own samples

1. Press **Choose…** for *Reads 1* and *Reads 2* and pick your FASTQ files.
   `.gz` files are fine.
2. Under **Database**, press **Build new…**. The database that comes with the
   program has five potato viruses and is only for trying it out. The window
   shows how to get sequences from NCBI.
3. Pull the rocket up. Results are kept under **History**. The **Report** tab of a
   result shows the full report, **Open PDF** gives a file to share, and ticking several in History makes one report
   of them all.

Your reads never leave your computer.

**Stuck?** See the page for [Windows](docs/walkthrough-windows.md),
[Linux](docs/walkthrough-linux.md) or [macOS](docs/walkthrough-macos.md), or
[Troubleshooting](#troubleshooting).

---

### Something went wrong?

Press **Report a bug** at the foot of the side panel. Say what happened, and
press **Write the email**: your mail program opens with the report ready, and you
send it. No account is needed. Without a mail program, press **Copy** and paste
it in a message. The program sends nothing itself, and it leaves file names and
folders out. From the command line, `virusmapper bug` prints the same report.

### What is in the folder

After you extract the download you see ten things. You only ever need the
first one for your system.

| You see | What it is |
| --- | --- |
| **Start VirusMAPPER** | Opens the program on Windows. Double-click it. |
| **start.sh** | Opens the program on Linux and macOS. |
| **README** | This page. |
| **docs** | Guides, one step at a time, for each system; every option; how to build your own database. [`docs/README.md`](docs/README.md) lists them. |
| **testdata** | The made-up samples and the small catalogue that come with the program. |
| **virusmapper**, **packaging**, **pyproject.toml** | The program itself. Nothing in them needs opening. |
| **LICENSE**, **NOTICE** | The MIT licence, and where each part of the code comes from. Keep them with every copy you pass on. |

The download leaves out what only somebody who changes the code needs: the
tests, the scripts that draw the pictures and the project page. `git clone`
gets all of it; see [Contributing](docs/project/CONTRIBUTING.md).

### That's it

If the program opened and showed you a first result, you are done with this
page. The part above is all you need to use VirusMAPPER day to day.

---

# In detail

**From here on it is the long read: the novel, after the quick card above.**
This part is the reference. It is long and dense, and it is written to be
looked up when you have a question, not read in one sitting. It is also where
the important things are said in full, so do not skip it for good.

| If you want to know | Read |
| --- | --- |
| What a result means, and what it does not | [Scope and disclaimer](#scope-and-disclaimer), then [Interpreting results](#interpreting-results) |
| How to use the command line | [Use](#use) |
| How to search a database of your own | [Custom Databases](#custom-databases) |
| What comes with the program to try it | [Test files](#test-files) |
| What to do when something fails | [Troubleshooting](#troubleshooting) |
| Where the code and the method come from | [Licence and provenance](#licence-and-provenance), [Acknowledgements and references](#acknowledgements-and-references) |

**If you read only one part of it, read
[Interpreting results](#interpreting-results).** It says how to read a call, an
identity and a score together, and why one of them alone misleads.

Reference-guided screening of sequencing reads for plant viruses, for a computer
on a laboratory bench. It takes Illumina FASTQ, searches it against a reference
catalogue you control, and reports — per reference — how many reads aligned, how
much of the genome they cover, how deeply, at what identity, and a consensus
sequence reconstructed from them.

It runs offline. There is no account, no upload, and no service deciding what is
in the database.

## Scope and disclaimer

**VirusMAPPER is a screening and triage tool. It is not a diagnostic.**

- It reports that **reads align to a reference**. It does not report that a
  plant is infected, and its outputs are worded so they cannot be read that way.
- **Every reported record requires confirmation by an independent targeted
  assay**, as **EPPO PM 7/151** asks of any high-throughput sequencing result.
  `confirmation_required` is true on every record and no option turns it off.
- **There has been no wet-lab validation.** No sensitivity, no specificity, no
  false positive rate and no limit of detection (LoD) has been measured for
  this tool, so none is stated anywhere in it, and a test fails the build if
  one appears.
- `confidence` is a **read-distribution score**, not a probability of
  infection. See [Interpreting results](#interpreting-results).

![A run on the bundled positive sample, captured from the terminal](docs/images/terminal-run-positive.svg)

*A real run on the bundled `demo_positive` sample: what the program is going to
work on, one line for each step, and the report down to its table. The QC flags
and the constraints in full follow the table and are not in the picture. The
terminal pictures are
regenerated from actual runs by `scripts/make_readme_images.py`. The pictures of
the window are photographs of it running on each system, taken by
`scripts/capture_window.py`. None is a mock-up. In the animation at the top the
terminal is redrawn from a run's real output and only part of the report is
shown; the three windows are played at different speeds so that they end
together; and the larger window after them is one run on Linux, cut for length,
with simulated reads.*

## Status — read this first

**Version `2.0.0`, still in development. No release has been published.**
`master` has held this rework since 30 December 2026, and work continues on `dev`.

| | |
| --- | --- |
| **On `master`** | Since 30 December 2026. This version is one author's rework of the thesis tool, and **no laboratory has reviewed or endorsed it.** The thesis version is kept unchanged at commit `206cb4d`, on the branch [`thesis-v1.0`](https://github.com/ARYrt/VirusMAPPER/tree/thesis-v1.0). |
| **Release** | **None.** No installer has been published for download and no version has been tagged. |
| **Licence** | **MIT.** The [`LICENSE`](LICENSE) file was added on 30 December 2026. Its copyright lines repeat what the thesis version's source has declared since 2020 and add the author for this version. No PVDP source file or database is included. See [Licence and provenance](#licence-and-provenance) and [`NOTICE`](NOTICE). |
| **Validation** | **None in the laboratory.** Everything verified so far is simulated or arithmetic. See the disclaimer above. |
| **Reference database** | The group's 27 April 2020 snapshot is a **thesis test database**, not an audited reference catalogue. Bring your own: [Custom Databases](#custom-databases). |
| **Where your data goes** | **Nowhere.** The program runs on your own computer and uploads nothing. There is no online version. BLAST+ is started with its own usage report to NCBI turned off. |
| **Project page** | [aryrt.github.io/VirusMAPPER](https://aryrt.github.io/VirusMAPPER/) is built from `site/` on `dev`. It says at the top that this is a development version with no release, offers no download and runs nothing. |
| **Desktop window** | Works, and is an optional extra over the same engine. [What it looks like](#the-optional-window). |

Honest summary of where the value is, and where it is overstated, plus what is
worth adding next: [`docs/project/ROADMAP.md`](docs/project/ROADMAP.md).

## What changed from the thesis version

**The name.** The thesis version of 2020 is *VirusMAPPER*. This rework is
*VirusMAPPER 2.0*, and reports, the window and these pages carry that name. The
repository, the `virusmapper` command, the package and every folder and file
keep their names, so no link and no command changed.

The thesis version was a single 1,640-line file with a Tkinter window, no tests,
no CI and no command line, distributed as a Google Drive zip. A
[Phase 1 audit](docs/project/AUDIT_REPORT.md) found several defects that changed reported
results. All are fixed, each with a test that names it.

The thesis version miscounted reads, skipped bases, shifted the alignment out of
step, let mixed flags slip through, and called findings on evidence that was too
thin. In short, its author did not know how to program yet. The exact faults,
one by one, are in the audit and in the
[change log](docs/project/CHANGELOG.md).

Since then the engine has been checked against a known answer, which it never
had been: reads simulated from five complete genomes at a known 95% identity
reconstruct at 95.00–95.01% with zero tie positions. That run is what exposed a
defect in the *new* code, where a minus-strand BLAST hit was being painted as its
own complement.

Full list: [`docs/project/CHANGELOG.md`](docs/project/CHANGELOG.md).

## Install

### The portable download — nothing to install first

Bundles for Windows, Linux and macOS are built for this repository's releases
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
sample, the arguments, the optional window, and installing from source instead.
About fifteen minutes, most of it reading.

### From source

Python 3.9 or later, and **BLAST+** (`blastn` and `makeblastdb`; plus
`dustmasker`, `windowmasker` and `convert2blastmask` if you want to build a
masked database, and `blastdbcmd` to import an existing BLAST database).

```sh
git clone https://github.com/ARYrt/VirusMAPPER.git
cd VirusMAPPER
git checkout dev
python -m pip install -e .
```

That gives you the `virusmapper` command. **It installs no third-party
packages** — the engine, the command line and the window are standard library
only. One optional extra gives the window a native frame and file dialogs in
place of a browser's:

```sh
python -m pip install -e ".[gui]"   # pywebview
```

For BLAST+, either use your system's (`sudo apt-get install ncbi-blast+`,
`brew install blast`) or fetch NCBI's own build with the script the bundles use:

```sh
python packaging/fetch_blast.py --version 2.17.0 --platform linux --out blast
```

`--platform` is `linux`, `macos`, `macos-arm64` or `windows`. The script checks
the download against the checksum NCBI publishes and, on Windows, keeps the
`.dll` files that sit beside the executables — `blastn.exe` without them is
found and cannot start. It finishes by starting the fetched `blastn` with
nothing else on `PATH` to lean on. A `blast` folder at the top of the copy
needs nothing more: VirusMAPPER looks there by itself, after the computer's
own BLAST+ when there is one. If BLAST+ is not on the computer at all, the
first command that needs it offers to download it into that folder. The copy
may lie in a folder with a space in its name, such as the `VirusMAPPER-dev (2)`
that a second download makes on Windows. On a disk that keeps no short names
for its folders, which some external disks do not, the command says so and
asks for a folder without a space. Each walkthrough has the exact
commands for its system, including PowerShell.

Magic-BLAST is **optional** and only needed for `--aligner magicblast`.

Then check the installation:

```sh
virusmapper doctor
```

![virusmapper doctor, then indexing the demo catalogue](docs/images/terminal-doctor.svg)

`doctor` does not just look for the programs. It **starts** each one, then
indexes a small sequence and searches it, so `[ok  ]` means the pair worked on
this machine a moment ago. A program that is present but cannot start is shown
as `[FAIL]` with the reason, the last line reads `NOT READY`, and the exit
status is non-zero. Optional tools that are absent are shown as `none`, not as a
problem.

## Use

```sh
# run the bundled positive sample
virusmapper run --r1 testdata/reads/demo_positive_R1.fastq.gz \
                --r2 testdata/reads/demo_positive_R2.fastq.gz \
                --db testdata/catalogue --out results/

# a real sample, against your own database, with host reads subtracted first
virusmapper run --r1 sample_R1.fastq.gz --r2 sample_R2.fastq.gz \
                --db /path/to/my-catalogue --host-db /path/to/potato_host \
                --out results/

# re-print a finished run, or get it as JSON. A run's folder is named
# results-{kind}-{sample}-{database}-{date}-{time}-{id}
virusmapper report results/results-TEST-demo_positive_R1-virusmapper_demo-20261230-094501-a1b2c3
virusmapper report results/results-TEST-demo_positive_R1-virusmapper_demo-20261230-094501-a1b2c3 --json

# one PDF report and one table over every run in a folder
virusmapper consolidate results/
```

Single-end data works too: give `--r1` alone. Gzip is detected per file by its
magic bytes, so a plain R1 with a gzipped R2 is fine. A run builds the BLAST
index for a catalogue the first time it is used; `virusmapper db index` does the
same thing explicitly and is how a stale or unreadable index is rebuilt.

### What a run does

![The stages of a VirusMAPPER run, in order: 1. Read and collapse, 2. Remove host reads (optional), 3. Search, 4. Score, 5. Write the report.](docs/images/pipeline-stages.svg)

The five names are the ones the PDF report and the optional window use; they
come from one module, `virusmapper/core/stages.py`. The five step lines in the
terminal are the same five stages, in the same order. No stage uses a graphics
card: BLAST+ runs on the processor.

### The commands

| Command | What it does |
| --- | --- |
| `run` | screen a sample against a catalogue; leaves a PDF report in the results folder |
| `report` | re-print a finished run; `--pdf` writes its PDF report again |
| `consolidate` | one PDF report and one table over several finished runs |
| `doctor` | check the installation by actually running the tools |
| `bug` | a bug report with the version and system filled in, to send yourself |
| `storage` | how much disk space the program, its results and its databases take |
| `db links` | links that open a ready-made search on NCBI's own pages, with numbered steps |
| `db build` | build a catalogue from GenBank or FASTA files you supply |
| `db import` | adopt an existing table or BLAST database as a catalogue |
| `db index` | build, or rebuild, the BLAST index a catalogue needs |
| `db info`, `db verify` | what is in a catalogue, and whether it is intact |
| `benchmark` | measure how fast this computer runs a fixed workload |
| `stress` | write a large synthetic read set, to time this computer on something big |
| `simulate` | generate test reads at a known identity from any FASTA |
| `gui` | open the optional desktop window |

Every option is documented in **[`docs/arguments.md`](docs/arguments.md)**, which
the three walkthroughs share so they cannot drift apart. `virusmapper run
--help` prints the same thing.

The four arguments you will actually use are `--r1`, `--r2`, `--db` and `--out`.
`--host-db` is the one that matters on real samples. Reads that are plainly
host — at least 80% of the read aligned to the host database at 90% identity or
better — are removed before the virus search, counted, and reported:
background that never reaches the virus database cannot produce a weak hit in
it. The filter is conservative on purpose, because a virus read removed by
mistake is a missed detection, so some host reads get through. Without the
option the report says that no host subtraction was done.

Every threshold is an argument. Overriding one prints a warning, asks you to
confirm, and records the override on the report, so a tuned result cannot be
mistaken for a default one.

**`--threads` is the option that makes a large sample faster.** Without it the
search runs on one processor. BLAST+ can share a search between processors in
two ways, and VirusMAPPER picks by the size of your database. On a small
catalogue (under about 4 million bases) it shares the reads out
(`-mt_mode 1`), because there is too little database to share. On a large one
it shares the database, which is BLAST+'s usual way and is much the faster
there. The results are the same either way, byte for byte, and the run's record
says which way was used. There is no option for a graphics card, because BLAST+
does not use one:
[`docs/stress-test.md`](docs/stress-test.md) has the plain answer and what does
help.

### What a run prints

Plain text with no colour, in three parts:

1. **What it is going to work on.** The program's name, then the reads, the
   catalogue, the host database and the results folder as you gave them, and
   every setting you changed. A setting you left alone is not listed.
2. **One line for each of the five steps**: grouping identical reads, removing
   host reads, searching the catalogue, scoring each reference, writing the
   files. The name of a step appears when the step starts, and what it did and
   how long it took are added when it ends. A step that was left out is still a
   line and says why. `Finished in` gives the time of the whole run.
3. **The report**: the notice, the table, the QC flags and the constraints in
   full. Then `Done. The run finished without errors.`, where your files are
   and which one to open first.

The step lines of the bundled `demo_positive` sample:

```
  [1/5] Grouping identical reads ....... 4,800 reads, 4,097 different    0.05 s
  [2/5] Removing host reads ............ skipped (no host database)           -
  [3/5] Searching the catalogue ........ 4,097 alignments kept           0.58 s
  [4/5] Scoring each reference ......... 2 references                    0.13 s
  [5/5] Writing the files .............. 7 files                         0.02 s

  Finished in 0.82 s
```

The first two parts go to the error stream and the report to the standard
output, so `virusmapper run ... > report.txt` holds the report and nothing else,
and `--json` prints JSON only. **If a step fails, its line ends with `stopped`
and three short lines follow**: `Not done.` says what happened in plain words,
`What to do:` gives one thing to do, and `Detail:` keeps the exact message for
whoever helps you. No report is printed over an empty list, which would read as
a sample in which nothing was found, and only a run that reached its end says
`Done.`. Every command says its errors in that form. The other commands that
do long work (`db build`, `db import`, `stress`, `benchmark`) print their
steps in the same form.

### What a run writes

```
results/results-{kind}-{sample}-{database}-{date}-{time}-{id}/
  <sample>_results.json      every number behind the table, per reference
  <sample>_summary.tsv       the same table, for a spreadsheet
  <sample>_hits.tsv/.jsonl   every retained alignment
  <sample>_consensus.fasta   the reconstructed genome per reported reference
  <sample>_report.pdf        the report as pages: figures, tables, the run record
  run_manifest.json          inputs, tool versions and checksums, every stage
```

The folder's name says what is in it.
`results-TEST-demo_positive_R1-virusmapper_demo-20261230-094501-a1b2c3` is the
sample `demo_positive_R1` against the catalogue `virusmapper-demo`, started on
30 December 2026 at 09:45:01 local time. `TEST` marks a run against the bundled
demo catalogue and every other run is `RUN`; the last field is the start of the
run's id. Hyphens separate the fields, so a hyphen inside a name is written `_`,
as is anything else that is not a letter, a digit, `.` or `_`. A folder named
`run_<id>` by an earlier build is still read by `virusmapper report`.

**Every run leaves a PDF report in its own folder.** It shows where the reads
went, identity against abundance for each reference, the table of references
with call, identity, score and flags on one row, where the alignments fall along
each reference, the QC flags, and a run record with the time of every stage and
the peak memory. Every page carries the confirmation notice and says what the
score is. It is drawn by VirusMAPPER itself with nothing but the Python standard
library, so it is written on every system and adds nothing to install. A run
whose results are complete never fails because the PDF could not be written: the
manifest says so, and `virusmapper report RUN --pdf` writes it afterwards.
`--paper light` writes a second copy on white, for printing.

**Each read is counted once.** A read that aligns to several references is
counted for the one it fits best, so two records of one virus in a catalogue
are not two findings, and the RPM of a run cannot add up to more than a
million. When some reads of a reference fit another reference equally well,
the report says how many and names the other references. It does not decide
which of them is in the sample.

**A long list is shown by name group.** A run that reports more than 20
references is printed, and drawn in its PDF, with one row for each group of
references whose names start the same. Every reference stays in the summary
table and the results file, and `virusmapper report RUN --full` prints them
all. A name group is a way to read a long list, not a species assignment.

**Several runs, one report.** `virusmapper consolidate RUN [RUN ...]` takes
results folders, or a folder that holds several, and writes a new folder
`consolidated-<n>_runs-<date>-<time>` with `consolidated_report.pdf`, the
companion table `consolidated_table.tsv` (one row per sample and reference:
call, score, reads, RPM, breadth, identity, flags) and `consolidated.json`,
which names every run that went in and the checksum of the results file it was
read from. Nothing is searched again and no figure is computed that the runs did
not already hold. Runs that are not alike (different catalogues, host reads
removed in some and not others, test runs mixed with real ones) are named as
such on the first page.

`run_manifest.json` is the one to keep. It records which binary ran and its
checksum, the catalogue's id, version, class and the checksums of its two files,
every resolved threshold and which were overridden, per-stage read counts, the
threads asked for and the peak memory the run took, and a checksum for every
output file. It is written when a run fails as well as when
it succeeds. The thesis version recorded neither the database a result came from
nor the thresholds that produced it.

**The constraints travel with every file**, not just with the text report, so an
output that gets separated from the rest still says what it is:

| Output | How it carries them |
| --- | --- |
| text report | a notice at the top, the four constraint paragraphs at the foot |
| `*_results.json`, `run_manifest.json` | a `constraints` block: `tool_class: screening_triage`, `is_diagnostic: false`, `wet_lab_validation: false`, `confirmation_standard: EPPO PM 7/151` |
| `*_summary.tsv` | three `#` comment lines, and `confirmation_required` and `below_species_demarcation` columns |
| `*_consensus.fasta` | every header ends with a notice, because a consensus sequence is the output most likely to be pasted somewhere on its own |

One module, `virusmapper/core/constraints.py`, holds the wording, and every
interface takes it from there.

## Interpreting results

**The wording is neutral on purpose.** A row in the report says that reads
aligned to a reference. It does not say the plant is infected, and it does not
say the named species is what is in the sample. The column is headed
`CLOSEST REFERENCE`, not "virus", and the report reads "reads aligned to the
following references", not "viruses found".

**A reference with any retained alignment is reported.** The thresholds decide
whether it is called `detected`, `weak` or `below_threshold`. They never decide
whether you get to see it, and everything the pipeline drops, clips or
down-weights raises a named flag on the report.

**Read `CALL`, `IDENT`, `CONF` and the flags together.** They are printed on one
row so that you can, and no interface shows one without the others.

![The report for the bundled divergent sample](docs/images/report-divergent.svg)

*The report for the bundled `demo_divergent` sample, down to its QC flags. The
sample was simulated at 85% identity to Potato virus Y.*

That sample is the reason for the rule. Its `CONF` is 100.0 and its call is
still `weak`, because its identity is below the 90% species demarcation. The
reads are evidence of a virus in the genus *Potyvirus*; they are **not**
evidence of Potato virus Y, and the line under the row says so in words. A tool
that printed "Potato virus Y, detected" there would be wrong.

### What `confidence` is

`CONF` — `confidence_percent` in the JSON — is a **read-distribution score**, an
alignment-shape metric. It is an empirical logistic fit over two statistics
reimplemented from the published PVDP method (Gutiérrez et al. 2021, §2.4):
coverage **evenness** and the **dispersion** of the hits against a uniform
distribution. It was fitted on **twelve** characterised datasets. It answers one
question: does the way the reads are spread along this reference look like the
way they are spread in a true positive?

It is **not a probability of infection**, it is never labelled as one, and it
does not know which species it is looking at. A related virus covers a genome
just as evenly as the right one, which is exactly what `demo_divergent` shows.
`IDENT` is what tells them apart.

### What an empty report means

![The report for the bundled negative control](docs/images/report-negative.svg)

Nothing in *this catalogue* matched. A virus that is not in the catalogue cannot
be reported, so an empty table is not evidence that a sample is free of viruses.
The report says so every time, and names the catalogue and its class above the
result so that the reader knows what was searched.

### Confirmation

**High-throughput sequencing does not establish causality.** Every reported
record needs confirmation by an independent targeted assay, as EPPO standard
PM 7/151 requires. Every record carries a `confirmation_required` field that is
always true, and every output says so.

The derivation, the thresholds and their defaults are in
[`docs/project/DATA_CONTRACT.md`](docs/project/DATA_CONTRACT.md) §4.

## Test files

`testdata/` ships with every download and is **generated**, not committed as
opaque blobs: `python3 scripts/make_testdata.py` rebuilds all of it from the
five reference genomes with a fixed seed, byte-identically, and CI fails if the
committed bytes and the generator disagree. The generator is
`virusmapper.simulate`, which is
[ARYrt/Reads-Simulator](https://github.com/ARYrt/Reads-Simulator) folded in.

| Sample | Simulated from | Identity | What it must produce |
| --- | --- | --- | --- |
| `demo_positive` | PVY `NC_001616.1`, PVX `NC_011620.1` | 97% | both `detected`; the other three references not reported at all |
| `demo_divergent` | PVY `NC_001616.1` | 85% | `weak`, flagged below the species demarcation, **never** PVY |
| `demo_negative` | a synthetic non-viral sequence | — | nothing reported |

The negative control is there on purpose. A tool that cannot report nothing is
not telling you anything when it reports something.

Each expected answer is written in `testdata/testdata.json` and asserted in
`tests/test_testdata.py`; the release check reads the same file. The demo
catalogue in `testdata/catalogue/` holds five complete potato virus genomes:
PVY, PVS `NC_007289.1`, PLRV `NC_001747.1`, PVX, and PYVV `NC_006062.1` (one
segment of a segmented crinivirus). It is stamped `catalogue_class: demo` and
every report run against it says it is not a screening database.

**These are simulated reads.** They exercise the pipeline and pin the coordinate
arithmetic. They are not evidence of sensitivity or specificity on real material,
and no such claim is made from them.

## The thesis test database

The group's reference database is a snapshot built on **27 April 2020**:
**37,019 sequences, 112.5 million bases** (112,542,625), masked with DustMasker
and WindowMasker. It is a **university thesis test database**.

- It was built specifically for the thesis work.
- By the thesis author's account it was exercised during that work against real
  laboratory NGS sequencing outputs. That is a record of how it was used. It is
  not a validation, and no performance figure follows from it.
- **Its curation provenance is undocumented.** Which hosts and taxa were
  included, and how unverified records, duplicates and segments were handled,
  was not recorded, and no build script for it survives.
- It is **not an audited reference catalogue**, and it is more than six years
  behind the sequence databases.

If you have a copy and want to keep using it, import it so that it carries a
manifest saying what it is:

```sh
virusmapper db import /path/to/the/blast/database/stem --out pvdp-2020 --thesis-test-db
```

The result is stamped `catalogue_class: thesis_test`, carries the statement
above, records whether its size matches the documented snapshot rather than
assuming it does, and every report run against it prints the class and the
warning above the result. For screening, build your own.

## Custom Databases

**Bringing your own database is the supported path**, not an advanced option.
Five demo genomes cannot screen a real sample, and the thesis test database
should not be relied on for it either.

**From files you downloaded** — GenBank flat files, FASTA, or both, told apart by
their content rather than their extension:

```sh
virusmapper db build refseq.gb local-isolates.fasta \
    --out my-viruses --name potato-colombia-2026 \
    --metadata local-isolates.tsv \
    --description "Potato viruses, Antioquia, RefSeq plus our isolates" \
    --query "NCBI Virus: Virus = Viruses (taxid 10239); Host = Solanaceae (taxid 4070)"
```

**No files yet?** `virusmapper db links` prints links that open a ready-made
search on NCBI's own pages (virus sequences whose stated host is Solanaceae,
potato, or any green plant, and every virus reference sequence), and
`virusmapper db links solanaceae` prints the numbered steps from that page to
the command above. The links were written from NCBI's documentation and **have
not been opened by the people who wrote them**; each one says so, and the steps
say what to set by hand if a page opens without its filters.

- `--metadata` is a tab-separated table stating what the sequence files do not:
  `accession`, `name`, `family`, `genus`, `topology`, `host`, `country`,
  `segment`. A FASTA header cannot say that a genome is circular; this can. An
  unknown column, or a row for a sequence that is not there, is an error rather
  than something silently ignored.
- `--description` and `--query` record what the catalogue is for and how its
  sequences were chosen. Both are printed on every report, because in a year the
  only question that matters about a database is what was in it and why.

**From a database that already exists** — a table in the thesis version's
13-column format, or the stem of a BLAST nucleotide database:

```sh
virusmapper db import old/database_viral.tsv --out my-viruses --name lab-2023
virusmapper db import /data/blast/viral --out my-viruses --metadata topology-fixes.tsv
```

**The manifest.** Either way the result is a folder holding `catalogue.json` and
`sequences.fasta`. `catalogue.json` is the manifest: the id and version, the
`catalogue_class` (`custom`, `demo`, `thesis_test`), your description and
selection query, the source files, what was excluded and why, which records had
their topology assumed, and one record per sequence with its taxonomy and
provenance. Its id, version, class and checksums are copied into the
`run_manifest.json` of every run, so a result can always be traced to the exact
database behind it.

```sh
virusmapper db info my-viruses      # the manifest, without the records
virusmapper db verify my-viruses    # every stated length matches its sequence
virusmapper run --r1 reads_R1.fastq.gz --db my-viruses --out results/
```

No network access and no API key are needed at any point: the files are already
on disk. That is deliberate — a database build that needs a live API fails on
the day the internet is down, which on a lab machine is the day it is needed.
Records NCBI has marked `UNVERIFIED` are excluded by default and named, and
`--mask` applies DustMasker and WindowMasker with the parameters PVDP uses.

The whole path — which NCBI query to start from, RefSeq versus curated GenBank,
masking, building a host database for `--host-db`, and keeping a catalogue
current without breaking old results — is in
**[`docs/own-database.md`](docs/own-database.md)**.

## The optional window

![The command line reporting two matching references in one bundled sample and a weak, distant match in another, then the same engine in the window on Windows, Linux and macOS: a run being started, the laboratory animation, a weak result with its identity and flags, and the databases](docs/images/window/teaser.gif)

`virusmapper gui` opens a window over the same engine. It shows the same calls,
identity and flags together, and the same notice on every view. It names the
database before a run, keeps a history, and can add or build a database. It runs
on this computer only and adds nothing to the installation. A run starts by
pulling a small rocket up its pad, or with a plain button beside it. A database
is dragged from the side panel into a slot, or clicked. There are up to four
slots. Each filled one is a run of its own, and one report puts the results side
by side. Settings has a switch for the rocket and for the dragging. **Files** manages VirusMAPPER's own folders, with a bin, and never touches
any other.

![The window during a real run: a robot prepares samples while the tubes in a rack fill as the work is done](docs/images/window/interface-running.gif)

*The three pictures under [Start here](#start-here) show the bundled
`demo_positive` sample on each system. The Windows one was
taken on Windows Server 2025, and the macOS one on macOS 26, the versions
GitHub's build machines run.*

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
| `virusmapper/cli.py` | `run`, `report`, `consolidate`, `doctor`, `db`, `benchmark`, `stress`, `simulate`, `storage`, `bug`, `gui` |
| `virusmapper/core/stages.py` | The five stages of a run, named once |
| `virusmapper/core/constraints.py` | What the tool may and may not claim; the one source of that wording |
| `virusmapper/core/seqio.py` | FASTQ and FASTA input, IUPAC-safe, streaming |
| `virusmapper/core/dedup.py` | Reverse-complement canonical collapse |
| `virusmapper/core/hostfilter.py` | Host subtraction against a database you supply, conservative and counted |
| `virusmapper/core/catalogue.py` | Reference catalogue, JSON or the legacy TSV |
| `virusmapper/core/genbank.py` | Reading GenBank flat files |
| `virusmapper/core/build.py` | `db build` and `db import`: files or an existing database to a catalogue |
| `virusmapper/core/index.py` | The BLAST index over a catalogue, built where it is used |
| `virusmapper/core/blast.py` | dc-megablast search and its tabular hits |
| `virusmapper/core/aligner.py` | Magic-BLAST, as an alternative backend |
| `virusmapper/core/sam.py` | SAM parsing, CIGAR-aware |
| `virusmapper/core/pileup.py` | Per-position counts and the consensus call |
| `virusmapper/core/assign.py` | Each read is counted for one reference, the one it fits best; ties are named |
| `virusmapper/core/evidence.py` | Breadth, depth, RPM, evenness, dispersion, the read-distribution score |
| `virusmapper/core/report.py` | FASTA, TSV, JSON, the text report and the status line |
| `virusmapper/core/pdfcanvas.py` | A small PDF writer, standard library only |
| `virusmapper/core/pdfreport.py` | The PDF report of a run, and the consolidated report over several |
| `virusmapper/core/ncbi_links.py` | Ready-made NCBI searches and the steps printed with them |
| `virusmapper/core/benchmark.py` | The repeatable speed measurement, and the table built from its files |
| `virusmapper/core/manifest.py` | `run_manifest.json` |
| `virusmapper/core/flags.py` | The QC flag vocabulary |
| `virusmapper/core/tools.py` | Finding the external binaries, and proving they run |
| `virusmapper/core/paths.py` | Install, data and output locations |
| `virusmapper/core/pipeline.py` | Stage order |
| `virusmapper/gui/` | The optional window: a local page in `web/`, the server behind it, and the run history |
| `virusmapper/simulate/` | Read simulator, for the bundled test files; `stress.py` writes the large synthetic set |

Supporting directories: `packaging/` (the start script, the portable bundle and
the BLAST+ vendoring script), `docs/` (the walkthroughs, the option reference
and the database guide; the project's own documents in `docs/project/`; the
pictures, all generated, in `docs/images/`), `testdata/` (generated), and four
folders that "Download ZIP" leaves out: `tests/`, `scripts/`, `benchmarks/`
and `site/` (the project page, built by `scripts/build_site.py`).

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

The two promotions made so far, on 30 and 31 December 2026, did not go through
that workflow: its environment and key had not been set up yet. Each time
`master` was fast-forwarded by hand to a commit that had passed all six CI jobs
on `qa`, on the author's instruction, with no forced push and no merge commit.
Later promotions are meant to use the workflow.

The same line is meant to be held from GitHub's side by **rulesets** in the
repository's settings, which **are not in force until they are entered there**: `master` cannot be deleted or force-pushed, accepts only a commit
that passed every CI job, and can be updated by nothing except the promotion,
whose key is released only after the reviewer approves. Settings are not files,
so **[`docs/project/release-gate.md`](docs/project/release-gate.md)** gives the values, the
one-time setup, what each refusal means, and how to see what is actually in
force.

## Maintenance and contributions

**This tool is co-maintained, and that is a design requirement, not a hope.** It
has to stay usable and changeable by someone other than whoever wrote the last
change — its author, a student who inherits it, or an assistant working with
either. A tool one person understands stops being maintained the day that person
is busy. So the things that make it understandable are kept current by the build
rather than by good intentions.

**Any change that alters behaviour updates, in the same change:**

1. **The tests.** `python -m pytest` must pass. A fix comes with a test that
   names the defect; a new behaviour comes with a test that pins it.
2. **The three walkthroughs**, when anything a user types or sees has changed:
   [`docs/walkthrough-windows.md`](docs/walkthrough-windows.md),
   [`docs/walkthrough-linux.md`](docs/walkthrough-linux.md),
   [`docs/walkthrough-macos.md`](docs/walkthrough-macos.md), and the shared
   [`docs/arguments.md`](docs/arguments.md).
3. **The decision records**, when a decision was taken or reversed:
   [`docs/project/DECISIONS.md`](docs/project/DECISIONS.md).

**CI enforces it.** On every push, on Windows, Linux and macOS:

- `tests/test_docs_sync.py` parses every command in the three walkthroughs
  against the real command line, checks that the result table they show is the
  one the tool prints, that every option is documented and every documented
  option exists, that this README still has the sections above, and that the
  decision records are numbered without gaps.
- `tests/test_constraints.py` runs the pipeline and reads every file it wrote:
  the constraints must be there, the wording must be neutral, and **no document
  and no output may state a performance figure** — a sensitivity, a false
  positive rate, a limit of detection — because none has been measured.
- The walkthrough commands are run for real on all three systems, and the
  bundled test files are regenerated and compared byte for byte.

**What is not accepted:** a large change to a single file that arrives without
tests and that nobody can verify; an accuracy or validation claim without the
measurement behind it; wording about results that does not come from
`virusmapper/core/constraints.py`.

The full rules, and how to run the checks before pushing, are in
**[`docs/project/CONTRIBUTING.md`](docs/project/CONTRIBUTING.md)**.

## Licence and provenance

**The project's own code is open source under the MIT licence.** That is what
the thesis version's source has declared since 2020, and the
[`LICENSE`](LICENSE) file was added on 30 December 2026. It carries two
copyright lines. The first is the one the thesis
source has always declared: the Biotecnología Microbiana research group of the
Universidad Nacional de Colombia, Sede Medellín, 2020. The second is Ary
Rivillas, 2026, for this version. [`NOTICE`](NOTICE) says where each part of
the code comes from, and
[`CITATION.cff`](CITATION.cff) says how to cite the tool.

**Which parts are which.**

| Part | Where | What it is |
| --- | --- | --- |
| **The project's own code** | everything in `virusmapper/`, `tests/`, `scripts/`, `packaging/`, `site/` and `docs/`, and the documents beside this one | Written for the thesis and for this rework. `virusmapper/simulate/` and the catalogue builder (`core/genbank.py`, `core/build.py`) come from two earlier tools by the same author. This is what the MIT licence covers. |
| **Reimplemented from the published PVDP paper** | the read-distribution statistics in `core/evidence.py`; the read collapse rule in `core/dedup.py`; the search settings in `core/blast.py`; the masking settings in `core/build.py` | The project's own code, written from the method as published (Gutiérrez et al. 2021), with the paper cited in the source. The code is not the pipeline's. Its numeric constants are credited in the next row. Host subtraction in `core/hostfilter.py` follows the pipeline's idea with thresholds of its own. |
| **Taken from the PVDP pipeline** | three coefficients and one default, in `core/evidence.py` and `core/blast.py` | **Numeric constants only.** The full-precision coefficients of the logistic score and the template length of 21 come from PVDP's own scripts, which are under the MIT licence; [`NOTICE`](NOTICE) carries their copyright notice. No PVDP source file and no PVDP database is in this repository, and none will be without its authors' approval. The April 2020 database is described here and not distributed. |
| **Other people's work the tool uses** | not in the repository | BLAST+ is NCBI's, in the public domain, and is fetched from NCBI when a bundle is built. The five genomes in `testdata/catalogue/`, and the two short fragments in `tests/thesis_demo/` left from the thesis version's demonstration, are public NCBI RefSeq records, named by accession. |

## Project documents

| Document | What it is |
| --- | --- |
| [`LICENSE`](LICENSE), [`NOTICE`](NOTICE), [`CITATION.cff`](CITATION.cff) | The MIT licence, where each part of the code comes from, and how to cite the tool |
| [`docs/project/ROADMAP.md`](docs/project/ROADMAP.md) | Where the value is and is not, and ranked future work |
| [`docs/project/CONTRIBUTING.md`](docs/project/CONTRIBUTING.md) | How to change this tool without breaking what keeps it maintainable |
| [`docs/project/release-gate.md`](docs/project/release-gate.md) | How `master` is protected, and how approved work reaches it |
| [`docs/project/AUDIT_REPORT.md`](docs/project/AUDIT_REPORT.md) | The Phase 1 audit: defects, gaps, tool landscape, backlog |
| [`docs/project/DATA_CONTRACT.md`](docs/project/DATA_CONTRACT.md) | Schemas, thresholds, flag vocabulary, the PVDP statistics |
| [`docs/own-database.md`](docs/own-database.md) | Building your own catalogue, from a ready-made NCBI search to a first run |
| [`docs/stress-test.md`](docs/stress-test.md) | Timing a 10 GB sample on your own computer, and the plain answer about graphics cards |
| [`docs/benchmark.md`](docs/benchmark.md) | The repeatable speed measurement behind the table in Historical notes |
| [`docs/project/DECISIONS.md`](docs/project/DECISIONS.md) | Architecture decision records, including why RL is not used |
| [`docs/project/CHANGELOG.md`](docs/project/CHANGELOG.md) | Everything that changed, and why |
| [`docs/project/NCBI_CLIENT.md`](docs/project/NCBI_CLIENT.md) | The designed, not yet built, NCBI fetch client |
| [`docs/project/PACKAGING.md`](docs/project/PACKAGING.md) | The Phase 2 packaging plan, now largely superseded by `packaging/` |

## Historical notes

**Scope.** The thesis version's description said its reference set was filtered
to pathogens "listed as a possible health risk according to the country's
authorities". That does not hold as written: checking **Resolución ICA 3593 of
2015**, as amended, **none of PVY, PVX, PVS, PVV, PLRV, PYVV or PMTV appears in
any of its three categories**. The PVDP paper instead cites Colombia's **seed
certification tolerances** — below 5% for PVX, PVS, PLRV and PVY, and 1% for
PYVV — which is the likelier source and a different kind of instrument: a
certification tolerance is not a quarantine listing. The thesis does not say
which was meant, so the sentence is not repeated here.

**Speed, measured.** Every row below is one run of `virusmapper benchmark` on
one computer, and the table is built from the files in
[`benchmarks/`](benchmarks/README.md) and from nothing else; a test fails if the
two disagree. The workload is fixed and seeded, so the reads are the same on
every computer: synthetic read pairs, 2% of them cut from the five genomes of
the demo catalogue and the rest random background. It is run three ways: on one
processor, on all of them, and on all of them with host reads removed first.

<!-- benchmark-table:start -->
| Computer | Processors | Memory | Reads | One processor | All processors | All processors, host reads removed | Peak memory | Measured |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| GitHub-hosted runner, ubuntu-latest<br>AMD EPYC 9V45 96-Core Processor<br>Ubuntu 26.04.1 LTS | 4 | 15.6 GB | 3.9 million (1 GB) | 3 min 57 s | 2 min 26 s | 2 min 32 s | 3.1 GB | 2026-12-30<br>VirusMAPPER 2.0.0.dev0<br>BLAST+ 2.17.0+ |
| GitHub-hosted runner, windows-latest<br>INTEL(R) XEON(R) PLATINUM 8573C<br>Windows 2025Server | 4 | 16 GB | 3.9 million (1 GB) | 5 min 28 s | 3 min 01 s | 3 min 33 s | 1.7 GB<br>VirusMAPPER only | 2026-12-30<br>VirusMAPPER 2.0.0.dev0<br>BLAST+ 2.17.0+ |
| GitHub-hosted runner, macos-latest<br>Apple M1 (Virtual)<br>macOS 26.7.3 | 3 | 7 GB | 3.9 million (1 GB) | 5 min 59 s | 3 min 17 s | 4 min 04 s | 2.4 GB | 2026-12-30<br>VirusMAPPER 2.0.0.dev0<br>BLAST+ 2.17.0+ |
<!-- benchmark-table:end -->

**These are speed and memory measurements and nothing else.** A program wrote
every read. The table says how long a fixed workload takes on a computer; it
says nothing about how well viruses are found in real samples, and no such
figure exists for this tool. Rows labelled *GitHub-hosted runner* are the
shared machines GitHub lends for automated checks, measured by
`.github/workflows/benchmark.yml`; they are small and their speed varies from
one hour to the next, so read them as a rough guide. No row uses a graphics
card.

To add your own computer, which is what this table is for:

```sh
virusmapper benchmark --label "Lab desktop 2"
```

It takes a few minutes and leaves one small file in `benchmark_results/`. Copy
it into `benchmarks/`, run `python scripts/make_benchmark_table.py`, and the
row is in the table. [`docs/benchmark.md`](docs/benchmark.md) says what is
measured and how to read it, and [`docs/stress-test.md`](docs/stress-test.md)
is the guide to timing a 10 GB sample.

**Timings of the thesis version (2020).** The table below is from the thesis
version, measured by its author in 2020 on the three computers at hand, with
that version's own two test files. That version spawned one `blastn` process
per collapsed read and rewrote the whole reference genome to disk each time.
That step is gone, the workload was a different one, and the measurement cannot
be repeated, so these figures do not describe the current code and cannot be
compared with the table above. They are kept as the historical baseline.

| Operating system | Processor | RAM | Total execution time (min) |
| :---: | :---: | :---: | :---: |
| Windows 7 64-bit | Intel Core i5-2300 @ 2.80 GHz | 8 GB | 9.71 |
| Windows 10 64-bit | Intel Core i5-6200U @ 2.40 GHz | 4 GB | 18.77 |
| Windows 10 64-bit | Intel Core i5-8265U @ 1.80 GHz | 8 GB | 14.24 |

**Distribution.** The thesis version was distributed as a Google Drive zip
containing `VirusMAPPER.py`, a `Databases/` folder and two FASTQ test files, and
required BLAST+, Magic-BLAST and Python to be installed first. The branch
`thesis-v1.0` holds it unchanged, and that is where it still runs. Its two test
files and its two-accession catalogue are kept in `tests/thesis_demo/`, because
tests of the current engine still read them; `scripts/make_pvy_pvx_demo.py`
rebuilds them. That
two-accession demo was built so its reads passed the broken read
canonicalization, so it stopped being representative once that was fixed — which
is why `testdata/` exists.

**Pictures.** The thesis version's README carried an animation of its desktop
window and a diagram of its pipeline. Both showed a tool and outputs that no
longer exist, so they are not shown here; the branch `thesis-v1.0` still has
them, in `images/`. The pictures here are captures of real runs of the current command
line, regenerated by `scripts/make_readme_images.py`.

## Troubleshooting

Start with `virusmapper doctor`. It runs the tools rather than just finding
them, so most problems show up there with a reason: a missing BLAST+, a
`blastn.exe` without its DLLs, an index written by a different BLAST+ build.
Then the troubleshooting table at the end of your system's walkthrough, which
covers the operating-system-specific traps: SmartScreen and Mark of the Web on
Windows, Gatekeeper and quarantine attributes on macOS, the executable bit on
Linux.

If `python` is not recognised, try `py` or `python3`. On Anaconda, use the
Anaconda prompt.

For anything else, open an issue on this repository.

## Acknowledgements and references

**Where this code comes from.** VirusMAPPER is the code of Ary Rivillas's
degree work in the Biotecnología Microbiana research group, Universidad
Nacional de Colombia, Sede Medellín. That is version 1.0, of 2020, kept
unchanged on the branch
[`thesis-v1.0`](https://github.com/ARYrt/VirusMAPPER/tree/thesis-v1.0). This
repository is its current update: version 2, a rework by the same author.

**The article it follows.** The evidence statistics are reimplemented from the
method the group published as PVDP, the first entry under References below,
and that article is cited in the source files that follow it.

**The pipeline's repository.**
[ARYrt/Plant-Virus-Detection-Pipeline](https://github.com/ARYrt/Plant-Virus-Detection-Pipeline)
is the repository of the pipeline the article describes. It is referenced here.
**No PVDP source file is included in this repository**, and no PVDP database is
included. Three coefficients and one default value come from its scripts and are
credited in [`NOTICE`](NOTICE).

**What the MIT licence covers.** The licence in [`LICENSE`](LICENSE) applies to
the source code in this repository. It does not replace or change the rights
in the published article, which stay with its publisher and its authors. The
article is cited here and is not copied here. [`NOTICE`](NOTICE) has the
detail, and [`CITATION.cff`](CITATION.cff) is what GitHub's "Cite this
repository" button reads.

### References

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

### Acknowledgements

Developed in the Biotecnología Microbiana research group, Universidad Nacional de
Colombia sede Medellín.

`virusmapper/simulate/` is [ARYrt/Reads-Simulator](https://github.com/ARYrt/Reads-Simulator),
and `core/genbank.py` with `core/build.py` replace
[ARYrt/Genbank-Info-Extractor](https://github.com/ARYrt/Genbank-Info-Extractor),
which is what produced the original `Databases/database_viral.tsv`. Both are the
same author's work.

The evidence statistics are reimplemented from the published PVDP method with
the paper cited; **its numeric constants are credited to PVDP in
[`NOTICE`](NOTICE).**
