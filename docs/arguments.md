# The arguments

This is the one place the options are written down. The three walkthroughs
point here rather than each carrying their own copy, which would drift. Two
tests keep the page in step with the program. `tests/test_docs_sync.py` fails
the build if this page describes an option that does not exist.
`tests/test_contract.py` fails it if a command has an option that the part of
this page about that command does not name, or if a default written here is
not the default of the program. Each command has a heading with its name, and
its options are under that heading. A default is written as `(default 10)`, as
`dark` (the default), or in a column headed Default.

On Linux and macOS the command is `./virusmapper` inside the download folder,
or `virusmapper` once it is on your `PATH`. On Windows it is
`.\virusmapper.exe`. Everything after the command is the same on all three.

```bash
virusmapper run --help
```

> VirusMAPPER is a screening and triage tool, not a diagnostic. Nothing on this
> page changes that. No option turns off the confirmation notice, and no
> threshold makes a result a diagnosis. Every reported record needs an
> independent targeted assay (EPPO PM 7/151).

## `virusmapper` — before any command

| Argument | Meaning |
| --- | --- |
| `--version` | print the version of the program and stop |
| `--help` | print the commands and stop. Every command has its own, as in `virusmapper run --help` |

## `run` — the four you will actually use

| Argument | Meaning |
| --- | --- |
| `--r1` | your reads, or mate 1. `.gz` is fine |
| `--r2` | mate 2, only for paired-end data |
| `--db` | the reference catalogue. See [own-database.md](own-database.md) |
| `--out` | where results go. Defaults to the OS data directory. Each run makes its own folder inside it, named `results-{kind}-{sample}-{database}-{date}-{time}-{id}` |

And one that matters for real samples:

| Argument | Meaning |
| --- | --- |
| `--host-db` | a BLAST nucleotide database of host sequences, subtracted before the search |

Without `--host-db`, every plant read is searched against the virus database,
which is slower and gives the background a chance to produce weak hits. With a
host database, reads that are plainly host are removed first.

**What "plainly host" means.** A read is removed only when its best alignment
to the host database (megablast) covers at least 80% of the read at 90%
identity or better, with an E-value of 1e-10 or lower. A short or distant
resemblance leaves the read in. The filter errs that way on purpose: a host
read left in costs time, a virus read taken out costs a detection, and plant
genomes carry endogenous viral elements that a real virus can resemble. So
expect some host reads to get through; the filter reduces the background, it
does not promise its absence. These thresholds are this tool's own and are not
arguments.

**It is never silent.** Removing host reads is the second step line of every
run, and says how many reads were removed or `skipped (no host database)`. The
report prints `host subtraction: N of M reads removed against <name>`, or
`host subtraction: none`. The run manifest records
the database, the checksum of its sequence files, the thresholds, and the
number of sequences and reads removed and kept, as a `host` stage. The flag is
`host_reads_subtracted` when reads were removed and `host_filter_skipped` when
no host database was given. RPM is still per million reads of the sample, not
of what survived the filter.

`--host-db` takes the stem of the database (`potato-host` for
`potato-host.nin`), or a folder holding one. A path that is not a BLAST
database stops the run before it starts, with the `makeblastdb` command that
builds one.

## `run` — worth knowing

| Argument | Meaning |
| --- | --- |
| `--threads` | processors for the search and the host step, e.g. `--threads 8`. Without it they run on one processor. With it BLAST+ shares the work in the way that is faster for your database: the reads are shared out on a catalogue under about 4 million bases (BLAST+ `-mt_mode 1`, from BLAST+ 2.12), and the database is shared on a larger one. The host step shares the reads. The results are the same either way, byte for byte, and `run_manifest.json` says which was used. No option uses a graphics card: BLAST+ does not |
| `--json` | the full result to standard output and nothing else, for scripting. The step lines are not printed |
| `--keep-intermediates` | keep the collapsed FASTA, `SAMPLE_nr.fasta`, and with a host database also `SAMPLE_nr_nohost.fasta`. The raw BLAST table, `SAMPLE_hits.tsv`, is kept in every run |
| `--aligner` | `dc-megablast` (default) or `magicblast`, the old backend, which needs Magic-BLAST installed |
| `--yes` | skip the confirmation prompt when a threshold is overridden, for scripts |

## `run` — the thresholds

Every threshold is an argument, and overriding any of them prints a warning,
asks you to confirm, and records the override on the report and in
`parameters` of `run_manifest.json`. The defaults below are those of the
program (`Thresholds.DEFAULTS`), and a test compares the two.

| Argument | Default | What it gates |
| --- | --- | --- |
| `--min-breadth` | 0.50 | fraction of the reference covered |
| `--weak-breadth` | 0.10 | at or above this, a failing record is `weak`, not dropped |
| `--min-depth-median` | 10 | median depth over covered positions |
| `--min-reads` | 10 | reads aligned to the reference |
| `--min-identity` | 90.0 | mean alignment identity |
| `--min-confidence` | 50.0 | the read-distribution score, see below |
| `--min-rpm` | 0.1 | reads per million |
| `--min-evenness` | 0.5 | Shannon evenness of the hit distribution |
| `--max-evalue` | 1e-10 | E-value of a retained alignment |
| `--min-base-phred` | 20 | reads whose mean quality is below this are counted under the `input_quality_low` flag. Advisory on the default search, which takes no qualities |
| `--species-demarcation` | 90.0 | below this, a record is a virus in the genus, not the named species |

Lowering a threshold does not find more real viruses. It reports more records,
and you then have to judge them yourself. Everything below a threshold is
already reported as `weak` or `below_threshold` rather than silently dropped,
so the usual reason to change one is a specific, written-down question — not
a hope that something will show up.

### What `--min-confidence` is a threshold on

`CONF` in the result table is a **read-distribution score**. It is an empirical
logistic fit over how evenly the reads cover the reference, trained on the
twelve characterised datasets of Gutiérrez et al. 2021. It measures whether the
shape of the alignment distribution looks like a true positive.

It is not a probability that the plant is infected, and it does not know which
species it is looking at. The bundled `demo_divergent` sample scores 100.0 and
is still called `weak`, because its identity is below the species demarcation.
Read `CONF` together with `CALL`, `IDENT` and the flags. The tool prints them
on one row so that you can.

## `db` — reference catalogues

```bash
virusmapper db links [NAME]               # ready-made NCBI searches, with numbered steps
virusmapper db build FILE... --out DIR    # make a catalogue from GenBank or FASTA files
virusmapper db template [FILE...] --out CSV  # a metadata table to fill in
virusmapper db import SOURCE --out DIR    # adopt a legacy table or a BLAST database
virusmapper db index PATH                 # build the BLAST index
virusmapper db info PATH                  # what is in a catalogue, and what class it is
virusmapper db verify PATH                # check a catalogue's integrity
```

The whole path, from downloading sequences to running against them, is in
**[own-database.md](own-database.md)**.

### `db build`

| Argument | Meaning |
| --- | --- |
| `--out` | directory to write the catalogue into. Required |
| `--name` | the id recorded on every run. Defaults to the directory name |
| `--metadata` | a table, separated by tabs, commas or semicolons, stating what the sequence files do not: `accession`, `name`, `family`, `genus`, `topology`, `host`, `country`, `segment`. Needed for FASTA, optional for GenBank |
| `--description` | what the catalogue is for, in your own words. Recorded in the catalogue and printed on every report |
| `--query` | how the sequences were chosen, for example the NCBI query. Recorded so the catalogue can be rebuilt |
| `--ictv-msl` | the ICTV release you checked the taxonomy against, if you did |
| `--include-unverified` | keep records NCBI marked `UNVERIFIED`. Excluded by default |
| `--mask` | soft-mask with DustMasker and WindowMasker, as PVDP does. Off by default |
| `--no-index` | skip `makeblastdb`; run `db index` yourself later |

### `db template`

`virusmapper db template FILE... --out metadata.csv` writes a metadata table to
fill in, with a row for each record in the files and its accession in place.
Without files it writes the columns and an example. It never replaces a file.

### `db import`

Takes one source: a table in the thesis version's 13-column format, or the stem
of a BLAST nucleotide database (which needs `blastdbcmd`, included in the
download).

| Argument | Meaning |
| --- | --- |
| `--out` | directory to write the catalogue into. Required |
| `--name` | the id recorded on every run |
| `--metadata` | a table overriding what the source states, for example to mark circular genomes |
| `--description` | what the catalogue is for |
| `--thesis-test-db` | stamp the result as the 27 April 2020 thesis test database, with its provenance statement, and record whether its size matches the documented snapshot |
| `--no-index` | skip `makeblastdb` |

### `db index`

`--force` rebuilds the index even if it is already present and current.

### `db links`

`virusmapper db links` lists links that open a ready-made search on NCBI's own
pages, and `virusmapper db links NAME` prints the numbered steps for one of
them, ending in the `db build` command with its `--query` filled in. Nothing is
downloaded and NCBI is not contacted: you open the link in your browser. The
links were written from NCBI's documentation and have not been opened by the
people who wrote them; the command says so every time.

## The other commands

```bash
virusmapper bug                # a bug report to send, with the version filled in
virusmapper storage            # disk space VirusMAPPER takes; --json for scripts
virusmapper doctor             # check the installation; --db PATH also verifies a catalogue
virusmapper report DIR         # re-print a finished run; --json for the raw result
virusmapper report DIR --pdf   # write the run's PDF report again
virusmapper consolidate DIR... # one PDF report and one table over several runs
virusmapper benchmark          # measure how fast this computer runs a fixed workload
virusmapper stress --out DIR   # write a large synthetic read set, to time this computer
virusmapper simulate --help    # make your own test reads at a known identity
virusmapper gui                # the optional window
```

`DIR` for `virusmapper report` is the folder one run wrote, the one named
under `Your files are in` at the end of that run's output. A folder named
`run_<id>` by an earlier
build is read the same way.

### `doctor`

Checks that the programs VirusMAPPER needs are on this computer and start.

| Option | What it does |
| --- | --- |
| `--db` | also read this catalogue, and say how many records it has and whether a stated length differs from its sequence |
| `--json` | print the result of the check as JSON, for scripts |

### `storage`

Prints the size of VirusMAPPER's own folders: the program, its results and its
databases. Folders of your own are not counted.

| Option | What it does |
| --- | --- |
| `--json` | print the same figures as JSON, for scripts |

### `report`

| Option | What it does |
| --- | --- |
| `--json` | print the results file instead of the text report |
| `--pdf` | write `SAMPLE_report.pdf` into the results folder: the same file every run already leaves there |
| `--paper` | `dark` (the default), as on screen, or `light` for printing. The light one is written beside the dark one as `SAMPLE_report_light.pdf`, so the run's own report is kept |
| `--full` | for a run that reports more than 20 references. Such a run is printed, and drawn in its PDF, by *name group*: one row for the leading reference of each group of references whose names start the same. `--full` gives every reference its own row instead. With `--pdf` it is written beside the run's report as `SAMPLE_report_full.pdf` |

A name group is a way to read a long list. It is made from the names in the
catalogue and is not a species assignment. Every reference always has its own
row in `SAMPLE_summary.tsv`, summarised or not.

### `consolidate`

`virusmapper consolidate RUN [RUN ...]` reads results folders, or a folder that
holds several, and writes a folder `consolidated-<n>_runs-<date>-<time>` with
`consolidated_report.pdf`, `consolidated_table.tsv` and `consolidated.json`.
Nothing is searched again: every figure is read from the runs' own results
files, and the JSON names each one with its checksum.

| Option | What it does |
| --- | --- |
| `--out` | where the consolidated folder is made (default: beside the first run) |
| `--title` | a title for the first page |
| `--paper` | `dark` (the default) or `light` for printing |

The table has one row per sample and reference with the call, the score, the
reads, RPM, breadth, identity and flags. The score is the read-distribution
score, not a probability of infection, and the file's first lines say so.

### `benchmark`

A repeatable speed measurement of this computer: a fixed, seeded workload run
three ways, with the time of every stage. Speed and memory only. The whole
guide is [benchmark.md](benchmark.md).

| Option | What it does |
| --- | --- |
| `--workload` | `quick` (0.1 GB of reads), `standard` (1 GB, the default) or `large` (10 GB) |
| `--label` | what to call this computer in the table |
| `--out` | where the measurement file is written (default `benchmark_results`) |
| `--threads` | processors for the all-processor passes (default: all of them) |
| `--db` | another catalogue to cut the virus reads from and to search |
| `--keep` | keep the reads and the three results folders afterwards |

### `stress`

Writes a large synthetic read set on this computer, to time a run on something
the size of a real sample. A program writes every read, so a run on them
measures speed and memory and nothing else. The whole guide, with the plain
answer about graphics cards, is [stress-test.md](stress-test.md).

| Option | What it does |
| --- | --- |
| `--out` | where to write the files (required) |
| `--size-gb` | size of the two mixed files together (default 10) |
| `--virus-only-gb` | size of the two virus-only files together (default 1; 0 writes none) |
| `--seed` | the same seed gives byte-identical files (default 2026) |
| `--db` | catalogue whose genomes the virus reads are cut from (default: the demo catalogue) |
| `--virus-share` | share of the mixed read pairs that comes from the genomes (default 0.02) |
| `--identity` | identity of the genomes the virus reads are cut from (default 97) |
| `--background-mb` | length of the random background, in millions of bases (default 50) |

### `simulate`

`virusmapper simulate` writes Illumina-like paired FASTQ from a FASTA. It is
what generated the bundled test files. A program writes every read, so such
files show that the tool runs, and nothing about a real sample.

| Option | What it does |
| --- | --- |
| `--fasta` | the genomes to cut the reads from (required) |
| `--out-dir` | where to write the FASTQ files (default `.`, the folder you are in) |
| `--reads` | read pairs for each genome (default 3000) |
| `--identity` | identity, in percent, of the changed genome the reads are cut from (default 95) |
| `--read-length` | length of a read, in bases (default 101) |
| `--seed` | the same seed gives byte-identical output. Without it every call gives other reads |
| `--pool` | write the reads of all the genomes into one pair of files |

### `gui`

`virusmapper gui` opens the optional window over the same engine. It is a page
served to this computer only, on 127.0.0.1, and no reads or results leave the machine.

| Option | What it does |
| --- | --- |
| `--mode` | `auto` (the default) uses the best window this computer has: a native one if `pywebview` is installed, then Edge or Chrome without its tabs, then the default browser. `window` refuses the browser tab. `browser` goes straight to it. `serve` opens nothing and prints the address |
| `--port` | the port to use on 127.0.0.1 (default `0`, which takes any free one) |

The command line is the real interface and the window is a convenience;
anything the window can do, the command line can do. The
window shows the same constraints and the same wording as the text report.
