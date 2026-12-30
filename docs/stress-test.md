# Timing a large sample on your own computer

This guide is for one question: **how long does a big sample take on the
computer in front of me, and what makes it faster?** It writes about 10 GB of
reads on your own disk, runs VirusMAPPER on them, and shows where to read the
time of each stage and the memory the run needed.

> **What this is and is not.** A program writes every read in this guide. A run
> on them measures the speed and the memory of one computer and nothing else.
> It is not evidence about real samples, and no figure about how well viruses
> are found can be taken from it. VirusMAPPER is a screening and triage tool,
> not a diagnostic, and every reported record on a real sample needs
> confirmation by an independent targeted assay (EPPO PM 7/151).

## The plain answer about the graphics card

**VirusMAPPER does not use a graphics card, and there is no option to make it
use one.** The heavy work is done by BLAST+ (`blastn`), which NCBI builds for
the processor only. A fast graphics card makes no difference to a run, and a
computer without one loses nothing. The run manifest records
`"gpu_used": false` and the PDF report says the same on its last page.

Programs that search sequences on a graphics card exist, but they are other
programs with other results. Swapping the search program would change what the
tool finds, so it is not offered as a speed switch.

What does help, in the order it matters:

| What | Why | How |
| --- | --- | --- |
| **More processors for the search** | The search and the host step are most of the time. Without `--threads` they run on one processor. | `--threads 8` (use the number of processors you have) |
| **A host database** | On a plant sample nearly every read is host. Removing those reads first uses a fast exact-match search, and the slower virus search then sees only what is left. It also keeps host reads from giving weak virus hits. | `--host-db PATH` |
| **Enough memory** | The first stage keeps every *distinct* read in memory. Measured on the 1 GB benchmark workload, where nearly every read is distinct, VirusMAPPER needed about 1.5 GB of memory for 1 GB of reads. By that measure the 10 GB set here, which is also mostly distinct reads, needs about 15 GB for that stage alone. A real sample with many identical reads needs less. | start with `--size-gb 2`; read the peak memory on the report's last page before going bigger |
| **A fast disk** | Reads are read once and results written once. A solid-state disk helps a little; a network share slows everything. | put the reads and `--out` on a local disk |

BLAST+ can share a search between processors in two ways, and VirusMAPPER
picks by the size of the database. Left alone, BLAST+ shares the *database*,
and a small virus catalogue has too little of it to share: measured while this
was written, four processors took as long as one that way. So under about
4 million bases VirusMAPPER asks it to share the *reads* instead
(`-mt_mode 1`, BLAST+ 2.12 or later; the portable download carries a later
one). On a larger database sharing the reads is the slow way (against 113
million bases: 89 seconds, where sharing the database took 24), so there
BLAST+ is left to share the database. Both ways write the same results, byte
for byte, and the last page of the PDF report says which was used.

## 1. Write the reads

One command, about a minute, and about 11 GB of free disk:

**Windows (PowerShell), in the unpacked VirusMAPPER folder:**

```powershell
.\virusmapper.exe stress --out D:\vm-stress
```

**Linux Mint, or any Linux:**

```bash
./virusmapper stress --out ~/vm-stress
```

From a source install the command is `virusmapper stress --out DIR` on every
system. Choose a folder on a disk with room.

**Start smaller unless the computer has 32 GB of memory.** `--size-gb 2` writes
a 2 GB set. The 1 GB benchmark workload needed about 1.5 GB of memory in the
first stage (measured). By that measure a 2 GB set needs about 3 GB and the
full 10 GB set about 15 GB, because nearly all of its reads are different from
each other and that stage keeps every different read in memory. Those two
figures are worked out from the 1 GB measurement; the 10 GB run itself has not
been made. On a computer with 16 GB it would probably run out of memory or
become very slow. This is a limit of the current program and it is item 12 of
`docs/project/ROADMAP.md`.

What appears in the folder:

| File | What it is |
| --- | --- |
| `stress_mixed_R1.fastq`, `stress_mixed_R2.fastq` | 10 GB of read pairs: 2% cut from the genomes of the catalogue, 98% random background |
| `stress_virus_only_R1.fastq`, `stress_virus_only_R2.fastq` | 1 GB of virus read pairs only |
| `stress_background.fasta` | the background itself, to build a host database from |
| `stress_truth.json` | every setting, the seed, and how many pairs came from each genome |

The same command with the same `--seed` writes the same bytes again, so two
people can time the same reads without sending each other 10 GB.

The background is random letters with the GC content of a plant genome. It is
not a plant genome: it has no genes and no repeats. That makes it a fair load
for timing and a poor stand-in for anything else.

## 2. Build the host database, once

The command above prints this line with your own paths filled in:

```
makeblastdb -in "D:\vm-stress\stress_background.fasta" -dbtype nucl -out "D:\vm-stress\host\background"
```

`makeblastdb` is part of BLAST+ and sits in the `blast` folder of the portable
download.

## 3. Time a run

The `stress` command prints this line too, with your paths and your number of
processors:

```
virusmapper run --r1 stress_mixed_R1.fastq --r2 stress_mixed_R2.fastq --db testdata/catalogue --host-db host/background --threads 8 --out results
```

Try it three ways and compare:

1. without `--threads` and without `--host-db`: one processor, every read
   searched;
2. with `--threads N`: the same search on all processors;
3. with `--threads N --host-db ...`: host reads removed first.

`virusmapper benchmark` does exactly these three runs on a smaller, fixed
workload and writes the result down; see [benchmark.md](benchmark.md).

## 4. Read the result

Each run makes a folder named `results-TEST-stress_mixed_R1-...`. Two places
hold the timings:

- **The last page of the PDF report** (`stress_mixed_R1_report.pdf`): a table
  with the seconds of each stage (Read and collapse, Remove host reads, Search,
  Score, Write the report), the processors used, the peak memory, and the line
  "Graphics card: not used".
- **`run_manifest.json`**: the same figures under `stages` and `resources`, for
  a spreadsheet or a script.

How to read them:

- **Search, or Remove host reads, is most of the time.** That is BLAST+, and it
  is the part `--threads` shortens.
- **Read and collapse does not get faster with more processors.** It is one
  pass over the reads on one processor, and it is where the memory goes.
- **Peak memory has two numbers**: VirusMAPPER itself and the largest search
  program. They are not added together. On Windows the second one is not
  reported, because Windows does not keep it.

## What was measured while this was written

On the 4-processor Linux container this was written in, with BLAST+ 2.12, on
0.1 GB of these reads (about 392,000 reads):

| Run | Time | Where the time went |
| --- | ---: | --- |
| one processor, no host database | 30 s | search 24 s, read and collapse 4 s |
| `--threads 4`, no host database | 15 s | search 9 s, read and collapse 4 s |
| `--threads 4`, host reads removed | 18 s | host step 12 s, search under 1 s, read and collapse 4 s |

Peak memory was about 0.2 GB for VirusMAPPER and between 0.3 and 1.1 GB for
the search program. Writing the full 10 GB set took 30 seconds.

These three lines are one small measurement on one borrowed machine, given so
that you know what kind of answer to expect. Your own run is the measurement
that matters; `virusmapper benchmark` records it in a form that can be added
to the table in the README.

## When you are done

Delete the folder. Nothing else was changed on your computer: VirusMAPPER
writes only where `--out` says.
