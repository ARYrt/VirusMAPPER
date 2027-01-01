# Bring your own database

The download ships a five-genome demo catalogue so that the walkthrough works
out of the box. **It is not a screening database.** Five references can only
find those five viruses, and a sample containing anything else comes back
with nothing reported. Before you use this on real material you need a database of your own.

This page covers the whole path: download, build, select, run.

---

## 1. What a catalogue is

A catalogue is a directory:

```
my-viruses/
  catalogue.json     the records: accession, taxonomy, topology, provenance
  sequences.fasta    the sequences, one accession per header
  sequences.n*       the BLAST index, built from sequences.fasta
```

`catalogue.json` and `sequences.fasta` are the catalogue. The `sequences.n*`
files are derived: a run builds them the first time a catalogue is used, and
`virusmapper db index --force my-viruses` rebuilds them. Do not copy them
between computers or commit them — an index written by one build of BLAST+ is
not always readable by another, and building one takes seconds.

`catalogue.json` is the catalogue's **manifest**. Beside the records it states
the id and version, a `catalogue_class`, your own description of what the
catalogue is for, the query the sequences were chosen with, the source files,
and what was excluded and why. The classes are:

| Class | What it is |
| --- | --- |
| `custom` | one you built or imported. This is the one to screen with |
| `demo` | the five genomes shipped with the download. Not a screening database |
| `thesis_test` | the group's April 2020 snapshot. See section 7 |
| `legacy_table` | a thesis-format table read directly, with no manifest |

Every report prints the class above the result.

You point a run at the directory:

```bash
virusmapper run --r1 reads_R1.fastq.gz --db my-viruses --out results
```

The catalogue's id, version, class and the checksums of its two files go into
`run_manifest.json` for every run, so a result can always be traced back to the exact database that produced
it. That is the reason the catalogue carries metadata at all, and the reason a
bare FASTA is not enough.

## 2. Get the sequences

You choose what goes in. Downloading them is a deliberate step and not
something the tool does behind your back.

### From the NCBI website, no account needed

This is the simplest route and the one to start with. You do not have to write
a query: `virusmapper db links` prints links that open a ready-made search on
NCBI's own pages, and `virusmapper db links NAME` prints numbered steps from
that page to a catalogue.

| Name | Opens | What it lists |
| --- | --- | --- |
| `solanaceae` | NCBI Virus | virus sequences whose stated host is in Solanaceae: potato, tomato, pepper, tobacco and their relatives. **Start here.** |
| `potato` | NCBI Virus | the same for potato (*Solanum tuberosum*) alone |
| `plants` | NCBI Virus | the same for any green plant |
| `refseq-viruses` | NCBI Nucleotide | every virus reference sequence (RefSeq), whatever its host |

> **The links have not been opened by the people who wrote them.** They were
> written from NCBI's published documentation, on a computer that could not
> reach `ncbi.nlm.nih.gov`. Every place that shows a link says so. The steps
> tell you what to set by hand if a page opens without its filters, so a link
> that opens the right page with the wrong filters still gets you there. Check
> that the filters on the page say what the name here says before you download.

**The steps for `solanaceae`**, as `virusmapper db links solanaceae` prints
them:

1. Open the link in your browser. It opens NCBI Virus with three filters set:
   Virus = Viruses, Host = Solanaceae, Sequence type = Nucleotide.
2. If the page opens without them, set them by hand on the left of the page:
   under **Virus** type `Viruses` and pick "Viruses, taxid:10239"; under
   **Host** type `Solanaceae` and pick the entry ending "taxid:4070"; under
   **Sequence Type** choose Nucleotide.
3. Look at the number of sequences above the table. If it is in the tens of
   thousands, narrow it: tick **complete** under "Nucleotide Completeness",
   and tick **RefSeq** if you want one curated reference per species.
4. Press **Download All Results** above the table.
5. In the box that opens choose **Nucleotide** (FASTA), then **Download All
   Records**, then keep **Use default** for the title line, and press Download.
6. The browser saves a file named like `sequences.fasta`. Move it into a folder
   of its own.
7. Build the catalogue (section 3), and record the query with `--query`: the
   command `db links` prints has it filled in.

No NCBI account and no API key are needed, and VirusMAPPER contacts nothing: it
reads the file you saved.

**Two things to know about that list.** The host is the one the submitter
wrote; many records state none, and those are left out by the filter. And the
file is FASTA, which states a name and a sequence and nothing else: family,
genus, host, country and whether a genome is circular are not in it. State them
with a metadata table (section 3), or use the GenBank route below.

**The GenBank route**, for `refseq-viruses` or any search of your own on
<https://www.ncbi.nlm.nih.gov/nuccore>:

1. Put the query in the search box. `refseq-viruses` is
   `Viruses[Organism] AND srcdb_refseq[PROP]`: `Viruses[Organism]` is every
   virus and `srcdb_refseq[PROP]` restricts to RefSeq, the curated subset. It
   is large; narrow it, for example with `AND Potyvirus[Organism]`.
2. **Send to**, then **Complete Record**, **File**, format **GenBank (full)**,
   then **Create File**.
3. You get a `sequence.gb`. That is the input to the next step, and it carries
   the taxonomy, the host and the topology that FASTA does not.

The Nucleotide search has no documented field for the host, which is why the
host presets use NCBI Virus. An earlier version of this guide put
`"Solanaceae"[Host]` in a Nucleotide query; that field is not in NCBI's list of
search fields and the clause is withdrawn.

A preset is a starting point, not a curated screening database. What NCBI
returns for it changes from week to week and nobody has reviewed the records
for you. Read the list before you build from it.

Keep the query. `--query` writes it into the catalogue, because in twelve
months the only question that matters about a database is what was in it and
why, and the query is the answer.

### RefSeq versus curated GenBank

RefSeq is curated, one record per species, and is where to start. It is also
incomplete: for a virus with no RefSeq entry, or for a local isolate that
matters to you, you will want GenBank records too.

The compromise this project settled on is **RefSeq plus curated GenBank**:
take RefSeq wholesale, then add GenBank records you have individually looked
at. Do not take GenBank wholesale. It contains misannotated records,
chimeras, and sequences whose stated host is wrong, and a screening database
is only as good as its worst reference.

Records NCBI has marked `UNVERIFIED` are excluded by default when you build.
That is deliberate: NCBI applies that keyword when it could not confirm the
sequence, and a reference you cannot trust gives a detection you cannot trust.
`--include-unverified` keeps them, and the catalogue records that you did.

## 3. Build the catalogue

```bash
virusmapper db build sequence.gb --out my-viruses --name potato-colombia-2026
```

The program repeats what you gave it, and then writes one short line for each
of its four steps, with what the step did and how long it took:

```
VirusMAPPER 2.0, v2.0.0

  sequences   sequence.gb
  catalogue   my-viruses

  [1/4] Reading the sequence files ..... 1,284 records kept, 2 left out  0.19 s
  [2/4] Masking ........................ skipped (not chosen)                 -
  [3/4] Writing the catalogue .......... 1,284 records, 9,847,122 bases  0.04 s
  [4/4] Building the search index ...... 1,284 records indexed           0.19 s

  Finished in 0.43 s

built potato-colombia-2026: 1,284 records, 9,847,122 bases
  not recorded: --description and --query. Say what this catalogue is for and how its sequences were chosen, or in a year nobody will know.
  excluded (unverified): MN812345.1, MT098765.1
indexed 1,284 records at my-viruses/sequences
```

A step you did not choose is still a line and says so, as `Masking` does here.
The lines after `Finished in` are the result: what was built, what was left out
and why, and what you did not record (the options for that are below). The file
in this example was made up for this page, so your numbers and times will
differ. If a step fails, its line ends with `stopped`, and three short lines
say what happened, what to do, and the exact message.

That is it. The index is built for you, so the catalogue is ready to use.

Several files at once, GenBank and FASTA mixed. Each file is recognised by its
content, not its extension:

```bash
virusmapper db build refseq.gb local-isolates.fasta --out my-viruses
```

Duplicate accessions across files are reported, not silently collapsed to one.

### FASTA, and the metadata table

A GenBank record states its own taxonomy, topology and host. A FASTA record
states an identifier and a sequence, and nothing else. For your own isolates,
or anything you only have as FASTA, say the rest in a table. This writes one to
fill in, with a row for each sequence:

```bash
virusmapper db template local-isolates.fasta --out local-isolates.csv
```

Excel and LibreOffice open it. Save it as CSV: tabs, commas and semicolons are
all read, and lines that start with `#` are ignored. In the window, *Build new*
has the same thing under *Virus names (annotation, metadata)*, **Get a
template**. Filled in, it holds:

```
accession	name	family	genus	topology	host	country
LAB_PVY_017	Potato virus Y isolate La Union 17	Potyviridae	Potyvirus	linear	Solanum tuberosum	Colombia
LAB_BGMV_02	Bean golden mosaic virus isolate 02	Geminiviridae	Begomovirus	circular	Phaseolus vulgaris	Colombia
```

```bash
virusmapper db build local-isolates.fasta --metadata local-isolates.csv --out my-viruses
```

The columns are `accession`, `name`, `family`, `genus`, `topology`, `host`,
`country` and `segment`; only `accession` is required. The table also overrides
what a GenBank record states, which is how a wrong topology gets corrected
without editing the file. A column the tool does not know, or a row for an
accession that is not among the sequences, stops the build with a message — a
typo in a column name should not silently leave every genome linear.

Without a table, a FASTA record is taken as linear and its taxonomy is left
empty, and the catalogue records which records had their topology assumed.

### Say what it is for

```bash
virusmapper db build refseq.gb local-isolates.fasta --out my-viruses \
    --name potato-colombia-2026 \
    --description "Potato viruses, Antioquia, RefSeq plus our isolates" \
    --query "NCBI Virus: Virus = Viruses (taxid 10239); Host = Solanaceae (taxid 4070)"
```

Both are written into the manifest and printed on every report. They cost one
line now. In two years they are the only record of what the database contained
and how it was chosen — which is exactly what is missing for the group's 2020
database (section 7).

### Options

| Option | What it does |
| --- | --- |
| `--out DIR` | where to write the catalogue. Required |
| `--name ID` | the id recorded on every run. Defaults to the directory name |
| `--metadata TABLE` | a table stating what the sequence files do not |
| `--description TEXT` | what this catalogue is for, in your own words |
| `--query TEXT` | how the sequences were chosen, so the catalogue can be rebuilt |
| `--include-unverified` | keep records NCBI marked `UNVERIFIED` |
| `--mask` | soft-mask with DustMasker and WindowMasker |
| `--ictv-msl MSL` | record which ICTV release you checked the taxonomy against |
| `--no-index` | skip `makeblastdb`; run `db index` yourself later |

### Masking

`--mask` marks the low-complexity and the repeated regions of the catalogue,
with the parameters PVDP uses: DUST at window 64, level 20, linker 1, and
WindowMasker at defaults (Gutiérrez et al. 2021, section 2.2). The regions of
both programs are joined and written as lower case in `sequences.fasta`, and
`catalogue.json` records how many bases, records and regions were marked.

The mask takes effect in the search index. When the index is built, the lower
case is turned into mask data and stored inside the index, and the default
search (dc-megablast) asks for it. A read then cannot start a match inside a
masked region. A match that starts outside one can still run into it.

It is **off by default**, because it changes what the search can find and that
should be your decision, recorded in the catalogue, rather than a default you
did not know about. Turn it on for a large database where low-complexity
background is producing junk hits; leave it off for a small curated set.

It needs `dustmasker`, `windowmasker` and `convert2blastmask`, which come
inside the download. If one of them is missing, the command stops and says
which one. An index for a masked catalogue is never built without its mask.

Four things to know:

- **A catalogue masked with an earlier version has to be indexed again.** Its
  index holds no mask, so a run on it searches the masked regions too, and
  says so in one line. This adds the mask:

  ```bash
  virusmapper db index my-viruses
  ```

  Earlier versions wrote only WindowMasker's regions into the catalogue and
  lost DustMasker's. To have both, build the catalogue again with `--mask`.
- **`--aligner magicblast` does not use the mask.** Only the default search
  does. A Magic-BLAST run on a masked catalogue says so.
- **Lower case is a mask only in a catalogue that says it is masked**: one
  built with `--mask`, or imported from a BLAST database that holds a mask. A
  catalogue built from GenBank files is lower case from end to end and is
  searched in full.
- **A read that is low-complexity from end to end finds nothing with or without
  the mask**, because the search also filters the reads themselves. What the
  mask adds is on the side of the references: above all the regions that are
  ordinary sequence and repeated across your set, which WindowMasker finds.

To see whether an index holds the mask, open `sequences.nmask.json` beside it.
It says whether a mask was stored and over how many bases.

### Checking what you built

```bash
virusmapper db info my-viruses     # metadata, counts, what was excluded
virusmapper db verify my-viruses   # every stated length matches its sequence
```

`db verify` is worth running once after a build. A length that disagrees with
its sequence means the file was truncated in transfer, and it would otherwise
surface much later as a coverage number that makes no sense.

## 4. A host database

For real samples, give the run a host database too:

```bash
virusmapper run --r1 reads_R1.fastq.gz --db my-viruses \
  --host-db potato-host --out results
```

Reads that are plainly host are removed before the virus search. For a plant
sample that is most of the data, so the search has less to do, and background
that never reaches the virus database cannot produce a weak hit in it.

A read is removed only when its best alignment to the host covers at least 80%
of the read at 90% identity or better. That is deliberately conservative — a
virus read removed by mistake is a missed detection, and plant genomes carry
endogenous viral elements — so some host reads get through. The report says how
many reads were removed and against which database, and the run manifest
records the database's checksum and the thresholds.

PVDP uses the potato genome SolTub_3.0 (assembly GCF_000226075.1) plus
mitochondrial genomes, masked. To build the equivalent:

1. Download the assembly's genomic FASTA from NCBI Datasets or the FTP site.
2. ```bash
   makeblastdb -in GCF_000226075.1_genomic.fna -dbtype nucl -out potato-host
   ```

A host database is a plain BLAST database, not a catalogue — nothing is
reported from it, so it needs no metadata.

This is a large download, around 800 MB, and it is the one part of the setup
that genuinely takes a while. It is also optional: without it, runs are slower
and noisier but not wrong, and the report says that no host subtraction was
done.

How much time it saves on a real sample has not been measured here; the
bundled test files contain no host reads.

## 5. Keeping it current

A catalogue is a snapshot. Rebuild it when:

- a virus you care about got a reference it did not have
- ICTV published a new release and you want the taxonomy to match it
- you added local isolates

Rebuild into a **new directory with a new name**, rather than over the old one.
Old results reference the old catalogue by id and checksum, and overwriting it
breaks that link. Disk is cheaper than an untraceable result.

```bash
virusmapper db build refseq-2027.gb --out potato-colombia-2027
```

## 6. What the tool will not do for you

**It will not fetch sequences on its own.** A database build that needs a live
API fails on the day the internet is down, which on a lab machine is the day
you need it. Downloading is yours.

**It will not decide what belongs in your database.** The scope of a screening
database is a scientific judgement about what you are screening for, in what
crop, in what region. Nothing in this tool can make that call.

**It will not assign ICTV species names.** `ictv_species` stays empty unless
you say which release you checked against, because an unverified species name
on a reference record is the kind of claim that ends up in a report as if it
were established.

## 7. If you already have a database

You do not have to start again. `virusmapper db import` adopts what exists and
gives it a manifest.

**A table in the thesis version's format** — 13 tab-separated columns with the
sequence inline, like the old `Databases/database_viral.tsv`:

```bash
virusmapper db import old/database_viral.tsv --out my-viruses --name lab-2023
```

**A BLAST nucleotide database** — give its stem, the path without the
`.nin`/`.nsq` endings. It needs `blastdbcmd`, which comes inside the download:

```bash
virusmapper db import /data/blast/viral --out my-viruses --metadata topology-fixes.tsv
```

A BLAST database knows identifiers, titles and sequences, and nothing about
taxonomy or topology, so the import records every genome as linear unless a
`--metadata` table says otherwise, and says in the manifest that it did.

If the database holds a mask (it was built with `makeblastdb -mask_data`), the
import keeps it: the masked regions are written as lower case, the catalogue
is recorded as masked, and its index carries the mask as described under
[Masking](#masking).

A thesis-format `.tsv` is also still read directly by `--db`, so an existing
installation keeps working; it is loaded as class `legacy_table`, linear, with
no version. Two reasons to import or rebuild rather than leave it:

- **Topology.** The old table had no topology column, so every reference was
  treated as linear. Circular genomes — geminiviruses, nanoviruses — have
  alignments that wrap the origin, and treating them as linear truncates
  coverage at both ends.
- **Provenance.** The old table had no version, no build date and no record of
  how it was chosen, so a result produced with it cannot be tied to a specific
  database state.

### The group's April 2020 database

The reference database the thesis and PVDP used is a snapshot built on
27 April 2020: 37,019 sequences, 112.5 million bases. It is a **thesis test
database**. It was built for the thesis work and, by the thesis author's
account, was exercised then against real laboratory NGS sequencing outputs.
That is a record of how it was used, not a validation. How it was curated was
never written down and no build script survives, so it is not an audited
reference catalogue, and it is now more than six years old.

If you have a copy and want to keep using it, import it with the flag that says
what it is:

```bash
virusmapper db import /path/to/the/blast/database/stem --out pvdp-2020 --thesis-test-db
```

The catalogue is stamped `catalogue_class: thesis_test`, carries the statement
above, and records whether what you imported matches the documented size, so a
different file cannot borrow the label. Every report run against it prints the
class and the warning above the result.

For screening, build your own with a query you have written down. Section 2
gives a starting point.
