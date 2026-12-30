# Measured runs

Each `.json` file here is one run of `virusmapper benchmark` on one computer, as
that command wrote it. The speed table in the main [`README.md`](../README.md)
is built from these files by `scripts/make_benchmark_table.py` and from nothing
else. A test fails if the table and the files disagree.

**These are speed and memory measurements of synthetic reads.** A program wrote
every read. They say how long a fixed workload takes on a computer and nothing
about how well viruses are found in real samples.

## Add your computer

```
virusmapper benchmark --label "Lab desktop 2"
```

That takes the `standard` workload (1 GB of reads) and leaves one small file in
`benchmark_results/`. Copy it into this folder, then:

```
python scripts/make_benchmark_table.py
```

and commit both the file and `README.md`. The file holds the processor's model
name, the operating system, the number of processors, the memory and the
versions of Python and BLAST+. It does not hold the computer's name, a user
name or any path. Read it before you commit it; it is short.

[`docs/benchmark.md`](../docs/benchmark.md) says what is measured and how to
read it.
