# VirusMAPPER on Linux — first run

Everything here uses the test files that come with the download. Nothing is
sent anywhere. No internet connection is needed after the download.

About ten minutes, most of it reading.

---

## 1. Unpack

```bash
tar -xzf virusmapper-<version>-linux-x64.tar.gz
cd virusmapper-<version>-linux-x64
```

Check the download first if you want to. The release page carries a
`.sha256` file beside each archive:

```bash
sha256sum -c virusmapper-<version>-linux-x64.tar.gz.sha256
```

There is **no signature**, because this project has no code-signing
certificate. The checksum is the only integrity check there is. See
[Why the download is unsigned](#why-the-download-is-unsigned).

## 2. Check that it works

```bash
./virusmapper doctor
```

You should see `blastn` and `makeblastdb` found, and the last line
`Everything a run needs is present.` They come inside the download, so you do
not have to install BLAST+ yourself. If you already have your own BLAST+ on
`PATH`, yours is the one that runs, and `doctor` shows you which.

`magicblast` and `minimap2` show as `none`. That is normal. The default search
does not use them.

`doctor` also prints where results go. On Linux that is
`~/.local/share/virusmapper/results`, following the XDG base directory
specification. The program never writes into its own folder, so you can keep
the download on a read-only or shared disk.

## 3. Build the index for the demo database

The download ships five reference genomes as a small demo catalogue. BLAST
needs an index over them, which is built once:

```bash
./virusmapper db index testdata/catalogue
```

```
indexed 5 records at testdata/catalogue/sequences
```

Run it again and it says the index is already current. It is not rebuilt
unless the sequences changed or you pass `--force`.

## 4. Run the positive sample

```bash
./virusmapper run \
  --r1 testdata/reads/demo_positive_R1.fastq.gz \
  --r2 testdata/reads/demo_positive_R2.fastq.gz \
  --db testdata/catalogue \
  --out ./my-first-run
```

It takes a few seconds. You should get:

```
ACCESSION      VIRUS              CALL        READS        RPM  BREADTH   CONF
NC_001616.1    Potato virus Y     detected     2400   500000.0    99.7% 100.0
NC_011620.1    Potato virus X     detected     2400   100.0% ...
```

Two viruses detected, and the other three references in the catalogue are not
reported at all. That is the right answer: this sample was simulated from PVY
and PVX only, at 97 percent identity. `testdata/testdata.json` records what
each sample was made from and what it should produce.

Look in `./my-first-run/run_<id>/`:

| File | What it is |
| --- | --- |
| `*_results.json` | every number behind the table, per reference |
| `*_summary.tsv` | the same table, for a spreadsheet |
| `*_hits.tsv`, `*_hits.jsonl` | every retained alignment |
| `*_consensus.fasta` | the reconstructed genome for each reference |
| `run_manifest.json` | inputs, tool versions and checksums, every stage |

`run_manifest.json` is the one to keep. It records which BLAST+ ran, the
checksum of the database, and every threshold in force, so a result can be
traced back later.

## 5. Run the negative control

```bash
./virusmapper run \
  --r1 testdata/reads/demo_negative_R1.fastq.gz \
  --r2 testdata/reads/demo_negative_R2.fastq.gz \
  --db testdata/catalogue --out ./my-first-run
```

```
No reference had a retained alignment.
```

That is the expected result, and it is worth running once. A detection tool
that cannot report nothing is not telling you anything when it reports
something.

## 6. Run the divergent sample

```bash
./virusmapper run \
  --r1 testdata/reads/demo_divergent_R1.fastq.gz \
  --r2 testdata/reads/demo_divergent_R2.fastq.gz \
  --db testdata/catalogue --out ./my-first-run
```

This one was simulated at 85 percent identity to PVY, below the 90 percent
species demarcation. The call comes back **`weak`**, not `detected`, with:

```
[warn] ref_below_species_demarcation - identity below the species demarcation:
       evidence of a virus in the genus, not of this species
```

Read that carefully, because it is the single most important thing this tool
does. The reads are evidence of *a potyvirus*. They are not evidence of Potato
virus Y. A tool that printed "Potato virus Y, detected" here would be wrong.

## 7. The arguments

Every option is written down in **[docs/arguments.md](arguments.md)**, which is
shared by all three systems. The short version:

```bash
./virusmapper run --help
```

The four you will actually use are `--r1`, `--r2`, `--db` and `--out`.
`--host-db` matters for real samples. Every threshold is an argument, and
overriding one prints a warning and is recorded on the report.

## 8. Put it on PATH

```bash
mkdir -p ~/.local/bin
ln -sf "$PWD/virusmapper" ~/.local/bin/virusmapper
```

Then `virusmapper` works from anywhere, as long as `~/.local/bin` is on your
`PATH`. Do not copy the executable out of its folder on its own — it needs the
files beside it.

For a desktop entry, write `~/.local/share/applications/virusmapper.desktop`:

```ini
[Desktop Entry]
Type=Application
Name=VirusMAPPER
Exec=/full/path/to/virusmapper gui
Terminal=false
Categories=Science;Biology;
```

## Why the download is unsigned

There is no code-signing certificate for this project, and buying one was
deliberately not done. On Linux this costs you almost nothing: there is no
Gatekeeper and no SmartScreen, so nothing blocks the program. You may need to
make it executable after an unusual unpack:

```bash
chmod +x virusmapper
```

Check the `.sha256` instead of trusting a signature, and get the archive from
the project's own releases page rather than a copy someone sent you.

## What this tool does not tell you

A detection is evidence that sequences matching a reference are present in the
reads. It is not a diagnosis. Sequencing does not establish causality, and
every report says so. EPPO standard PM 7/151 asks for confirmation of a
high-throughput result by an independent targeted assay, and so does this
tool, on every record, in a field called `confirmation_required` that is
always true.

The confidence percentage is a confidence that the *distribution of hits along
the reference* looks like a true positive. It is not a probability that the
plant is infected. See `DATA_CONTRACT.md` section 4.2 for the derivation.
