# The arguments

This is the one place the options are written down. The three walkthroughs
point here rather than each carrying their own copy, which would drift.

On Linux and macOS the command is `./virusmapper` inside the download folder,
or `virusmapper` once it is on your `PATH`. On Windows it is
`.\virusmapper.exe`. Everything after the command is the same on all three.

```bash
virusmapper run --help
```

## The four you will actually use

| Argument | Meaning |
| --- | --- |
| `--r1`, `--r2` | your reads. `--r2` only for paired-end data. `.gz` is fine |
| `--db` | the reference catalogue. See [docs/own-database.md](own-database.md) |
| `--out` | where results go. Defaults to the OS data directory |
| `--host-db` | a BLAST database of host sequences, subtracted before the search |

`--host-db` matters for real samples. Without it, every plant read is searched
against the virus database, which is slower and gives the background a chance
to produce weak hits. With a potato host database the search is both faster
and cleaner.

## Worth knowing

| Argument | Meaning |
| --- | --- |
| `--threads N` | processors for the search. Default is BLAST's own |
| `--json` | the full result to standard output, for scripting |
| `--keep-intermediates` | keep the collapsed FASTA and the raw BLAST table |
| `--aligner magicblast` | the old backend. Needs Magic-BLAST installed |

## The thresholds

Every threshold is an argument, and overriding any of them prints a warning,
asks you to confirm, and records the override on the report.

| Argument | Default | What it gates |
| --- | --- | --- |
| `--min-breadth` | 0.50 | fraction of the genome covered |
| `--weak-breadth` | 0.10 | at or above this, a failing hit is `weak`, not dropped |
| `--min-depth-median` | 10 | median depth over covered positions |
| `--min-reads` | 10 | reads mapped to the reference |
| `--min-identity` | 90.0 | mean alignment identity |
| `--min-confidence` | 50.0 | the coverage-distribution confidence |
| `--min-rpm` | 0.1 | reads per million |
| `--min-evenness` | 0.5 | Shannon evenness of the hit distribution |
| `--max-evalue` | 1e-10 | E-value of a retained hit |
| `--species-demarcation` | 90.0 | below this, a hit is a virus in the genus |

Lowering a threshold does not find more real viruses. It reports more hits,
and you then have to judge them yourself. Everything below a threshold is
already reported as `weak` or `below_threshold` rather than silently dropped,
so the usual reason to change one is a specific, written-down question — not
a hope that something will show up.

`--yes` skips the confirmation prompt, for scripts.

## The other commands

```bash
virusmapper doctor             # check the installation
virusmapper db info PATH       # what is in a catalogue
virusmapper db verify PATH     # check a catalogue's integrity
virusmapper db index PATH      # build the BLAST index
virusmapper report DIR         # re-print a finished run
virusmapper simulate --help    # make your own test reads
virusmapper gui                # the optional window
```

`virusmapper gui` opens a desktop window over the same engine. It needs
`tkinter`, which is in the bundle. The command line is the real interface and
the window is a convenience; anything the window can do, `run` can do.
