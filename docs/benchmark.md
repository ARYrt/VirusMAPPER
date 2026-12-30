# The benchmark

`virusmapper benchmark` answers one question in a way that can be repeated:
**how fast does this computer run a fixed workload?** It replaces the timing
table of the thesis version, which was measured once in 2020 on the computers
at hand and could not be measured again.

> **Speed only.** A program writes every read the benchmark uses. The result
> says how long a fixed workload takes on a computer and how much memory it
> needs. It says nothing about how well viruses are found in real samples, and
> no such figure exists for this tool.

## Run it

```
virusmapper benchmark --label "Lab desktop 2"
```

On Windows from the portable download that is `.\virusmapper.exe benchmark
--label "Lab desktop 2"`; on Linux and macOS `./virusmapper benchmark ...`.

It needs about 1.5 GB of free disk while it runs and leaves one small file,
`benchmark_results/benchmark-standard-<system>-<date>-<time>.json`. The reads
and the result folders are removed when it finishes; `--keep` keeps them.

| Option | What it does |
| --- | --- |
| `--workload quick` | 0.1 GB of reads, a minute or two. A first look. |
| `--workload standard` | 1 GB of reads, about 4 million. The default, and the one the README's table uses. |
| `--workload large` | 10 GB of reads, the size of a deep sequencing run. Needs 12 GB of free disk and patience. |
| `--label TEXT` | what to call this computer in the table |
| `--threads N` | processors for the two all-processor passes (default: all of them) |
| `--out DIR` | where the measurement file goes (default `benchmark_results`) |
| `--db PATH` | another catalogue to cut the virus reads from and to search |
| `--keep` | keep the reads and the three results folders |

## What it does

1. **Writes the workload.** Synthetic read pairs with a fixed seed (2026), 2%
   of them cut from the five genomes of the demo catalogue at 97% identity and
   the rest random background. The same on every computer.
2. **Builds a host database** from that background.
3. **Runs `virusmapper run` three times**, each as its own process, exactly as
   a person would type it:

   | Pass | Command | What it shows |
   | --- | --- | --- |
   | one processor | no `--threads`, no `--host-db` | what a plain run costs |
   | all processors | `--threads N` | what `--threads` buys |
   | all processors, host reads removed | `--threads N --host-db ...` | the shape of a real plant sample, where the host step does most of the work |

4. **Writes down** the time of every stage of every pass, the peak memory, the
   number of reads, and what the computer is: processor model, operating
   system, number of processors, memory, and the versions of Python and BLAST+.

The file does not hold the computer's name, a user name or a path. It is short;
read it before you share it.

## Add your computer to the table

1. Copy the file from `benchmark_results/` into `benchmarks/` in the
   repository.
2. Run `python scripts/make_benchmark_table.py`.
3. Commit the file and `README.md`.

The table is built from the files and from nothing else, and a test fails if a
row in the README has no file behind it. That is on purpose: a number in that
table is always something a computer measured.

## Reading a row

- **One processor against all processors** is the effect of `--threads`. On a
  small virus catalogue, such as the demo one this workload uses, it comes from
  sharing the reads between processors. On a catalogue above about 4 million
  bases VirusMAPPER shares the database instead, and this workload does not
  measure that; see [stress-test.md](stress-test.md).
- **Host reads removed** is usually a little slower than the pass before it on
  this workload, because here the host step has to look at every read and the
  virus catalogue is tiny. On a real catalogue of thousands of references the
  virus search is the expensive one, and removing host reads first is what
  keeps it short.
- **Peak memory** is the larger of VirusMAPPER itself and the search program,
  the highest of the three passes. On Windows only VirusMAPPER's own figure
  exists, and the row says *VirusMAPPER only*; do not compare it with a row
  that counts the search program too.
- **Rows labelled GitHub-hosted runner** are small shared machines. They are
  measured by `.github/workflows/benchmark.yml` so that the table has all three
  systems from the first day. Their speed moves from one hour to the next.
- **Two rows are comparable** when they have the same workload and the same
  BLAST+ release. The last column of the table gives both.

No pass uses a graphics card. BLAST+ runs on the processor.
