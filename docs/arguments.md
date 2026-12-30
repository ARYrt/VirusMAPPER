# The arguments

This is the one place the options are written down. The three walkthroughs
point here rather than each carrying their own copy, which would drift. A test
(`tests/test_docs_sync.py`) fails the build if an option exists that this page
does not describe, or if this page describes one that does not exist.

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

## `run` — the four you will actually use

| Argument | Meaning |
| --- | --- |
| `--r1` | your reads, or mate 1. `.gz` is fine |
| `--r2` | mate 2, only for paired-end data |
| `--db` | the reference catalogue. See [own-database.md](own-database.md) |
| `--out` | where results go. Defaults to the OS data directory |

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

**It is never silent.** The report prints `host subtraction: N of M reads
removed against <name>`, or `host subtraction: none`. The run manifest records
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
| `--threads` | processors for the search, e.g. `--threads 8`. Default is BLAST's own |
| `--json` | the full result to standard output, for scripting |
| `--keep-intermediates` | keep the collapsed FASTA and the raw BLAST table |
| `--aligner` | `dc-megablast` (default) or `magicblast`, the old backend, which needs Magic-BLAST installed |
| `--yes` | skip the confirmation prompt when a threshold is overridden, for scripts |

## `run` — the thresholds

Every threshold is an argument, and overriding any of them prints a warning,
asks you to confirm, and records the override on the report.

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
virusmapper db build FILE... --out DIR    # make a catalogue from GenBank or FASTA files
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
| `--metadata` | a tab-separated table stating what the sequence files do not: `accession`, `name`, `family`, `genus`, `topology`, `host`, `country`, `segment`. Needed for FASTA, optional for GenBank |
| `--description` | what the catalogue is for, in your own words. Recorded in the catalogue and printed on every report |
| `--query` | how the sequences were chosen, for example the NCBI query. Recorded so the catalogue can be rebuilt |
| `--ictv-msl` | the ICTV release you checked the taxonomy against, if you did |
| `--include-unverified` | keep records NCBI marked `UNVERIFIED`. Excluded by default |
| `--mask` | soft-mask with DustMasker and WindowMasker, as PVDP does. Off by default |
| `--no-index` | skip `makeblastdb`; run `db index` yourself later |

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

## The other commands

```bash
virusmapper doctor             # check the installation; --db PATH also verifies a catalogue
virusmapper report DIR         # re-print a finished run; --json for the raw result
virusmapper simulate --help    # make your own test reads at a known identity
virusmapper gui                # the optional window
```

`virusmapper simulate` writes Illumina-like paired FASTQ from a FASTA:
`--fasta`, `--out-dir`, `--reads`, `--identity`, `--read-length`, `--seed`
(the same seed gives byte-identical output) and `--pool`. It is what generated
the bundled test files.

### `gui`

`virusmapper gui` opens the optional window over the same engine. It is a page
served to this computer only, on 127.0.0.1, and no reads or results leave the machine.

| Option | What it does |
| --- | --- |
| `--mode` | `auto` (the default) uses the best window this computer has: a native one if `pywebview` is installed, then Edge or Chrome without its tabs, then the default browser. `window` refuses the browser tab. `browser` goes straight to it. `serve` opens nothing and prints the address |
| `--port` | the port to use on 127.0.0.1. The default, `0`, takes any free one |

The command line is the real interface and the window is a convenience;
anything the window can do, the command line can do. The
window shows the same constraints and the same wording as the text report.
