# Bring your own database

The download ships a five-genome demo catalogue so that the walkthrough works
out of the box. **It is not a screening database.** Five references can only
find those five viruses, and a sample containing anything else comes back
clean. Before you use this on real material you need a database of your own.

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
files are derived and can be rebuilt at any time.

You point a run at the directory:

```bash
virusmapper run --r1 reads_R1.fastq.gz --db my-viruses --out results
```

The catalogue's id, version and checksum go into `run_manifest.json` for every
run, so a result can always be traced back to the exact database that produced
it. That is the reason the catalogue carries metadata at all, and the reason a
bare FASTA is not enough.

## 2. Get the sequences

You choose what goes in. Downloading them is a deliberate step and not
something the tool does behind your back.

### From the NCBI website, no account needed

This is the simplest route and the one to start with.

1. Go to <https://www.ncbi.nlm.nih.gov/nuccore>.
2. Put a query in the search box. A reasonable starting point for plant
   viruses, restricted to RefSeq:

   ```
   txid10239[Organism:exp] AND srcdb_refseq[PROP] AND "complete genome"[Title]
   AND viruses[filter] AND "Solanaceae"[Host]
   ```

   Adjust the host, or drop that clause for a wider net. `txid10239` is
   Viruses. `srcdb_refseq[PROP]` restricts to RefSeq, which is the curated
   subset.
3. **Send to → File**, format **GenBank**, then Create File.
4. You get a `sequence.gb`. That is the input to the next step.

Keep the query. Write it into a text file beside the catalogue, because in
twelve months the only question that matters about a database is what was in
it and why, and the query is the answer.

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

```
  reading sequence.gb
built potato-colombia-2026: 1284 records, 9847122 bases
  excluded (unverified): MN812345.1, MT098765.1 and 6 more
indexed 1284 records at my-viruses/sequences
```

That is it. The index is built for you, so the catalogue is ready to use.

Several files at once:

```bash
virusmapper db build refseq.gb local-isolates.gb --out my-viruses
```

Duplicate accessions across files are reported, not silently collapsed to one.

### Options

| Option | What it does |
| --- | --- |
| `--out DIR` | where to write the catalogue. Required |
| `--name ID` | the id recorded on every run. Defaults to the directory name |
| `--include-unverified` | keep records NCBI marked `UNVERIFIED` |
| `--mask` | soft-mask with DustMasker and WindowMasker |
| `--ictv-msl MSL` | record which ICTV release you checked the taxonomy against |
| `--no-index` | skip `makeblastdb`; run `db index` yourself later |

### Masking

`--mask` soft-masks low-complexity and repeated regions, with the parameters
PVDP uses: DUST at window 64, level 20, linker 1, then WindowMasker at
defaults (Gutiérrez et al. 2021, section 2.2). The search honours soft masking,
so masked regions can be part of an extension but cannot seed a hit.

It is **off by default**, because it changes what the search can find and that
should be your decision, recorded in the catalogue, rather than a default you
did not know about. Turn it on for a large database where low-complexity
background is producing junk hits; leave it off for a small curated set.

It needs `dustmasker` and `windowmasker`, which come inside the download.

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

Host reads are subtracted before the virus search. For a plant sample that is
most of the data, so this makes the run both faster and cleaner: background
that never reaches the virus database cannot produce a weak hit in it.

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
and noisier but not wrong.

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

## 7. If you are moving from the old database

The old `Databases/database_viral.tsv` — a 13-column tab-separated table with
the full sequence inline — is still read, so existing installations keep
working. It is loaded as linear topology with no version and no checksum, and
the tool says so when it loads one.

Two reasons to rebuild from GenBank rather than keep it:

- **Topology.** The old table had no topology column, so every reference was
  treated as linear. Circular genomes — geminiviruses, nanoviruses — have
  alignments that wrap the origin, and treating them as linear truncates
  coverage at both ends.
- **Provenance.** The old table had no version, no build date and no checksum,
  so a result produced with it cannot be tied to a specific database state.

Rebuilding needs the GenBank file the table was made from. If you no longer
have it, the accessions in the first column are enough to fetch the records
again from NCBI, and the sequences in the table let you check that what you
fetched matches what you had.
