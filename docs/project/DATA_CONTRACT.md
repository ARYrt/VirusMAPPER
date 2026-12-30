# VirusMAPPER 2.0 — Data Contract

This document describes the data that VirusMAPPER 2.0 reads and writes: the reference catalogue,
the alignment hits, the QC flags, the per-virus evidence record, `run_manifest.json`, and the
files of a results folder.

**A test compares this document with a real run.** `tests/test_contract.py` runs the bundled
samples and reads the parts of this page that follow a `contract:` mark in the page source: the
JSON examples of sections 2, 3, 4, 4.4, 5 and 5.1, and the tables of sections 3, 4.1, 5.2 and
5.6. A key, a column or a file that a run writes and this page does not list fails the test, and
so does one that this page lists and a run does not write. To change what a run writes, change
this page in the same commit. In a marked JSON example every key that is shown is written, with
the exceptions listed under the example; `{}` and `[]` stand for a block that is described in
another section. Section 1 is not compared with anything by a test.

Scope of v1: **potato and Solanaceae first, Colombia-focused**;
viroids and satellites deferred to v2 but their fields are reserved now so the schema does not
have to break later; **RefSeq plus curated GenBank**, weak hits flagged rather than dropped;
**local CPU**, and no graphics card is used (ADR-028); a **modular database build script** rather
than a bundled database.

## Conventions

- The examples on this page are JSON with comments. A comment is not part of a file, and no
  JSON Schema file is shipped. Files are UTF-8, LF, and JSON Lines where a stream of records is
  written.
- Every coordinate is **1-based inclusive**, matching SAM and BLAST. Any 0-based internal value
  is converted at the boundary and never written to a file.
- Every checksum is `sha256:<hex>`.
- Every timestamp is RFC 3339 with an explicit offset.
- `null` means "not determined". It never means zero.
- **Fields marked `PROVISIONAL`** are reserved with a name and a type but **no implementation and
  no default**, and the tool must refuse to emit them rather than guess.

**Revision 3 (2026-12-30): the statistics are closed.** The paper defined the evidence statistics in
full; the two scaling details and the parameter defaults it does not give have since been confirmed
against the group's own script. Nothing in §4.2 is provisional any more, and the
`confidence_scaling_unverified` flag is retired. See §4.2 for what changed and §4.2.1 for the two
places this tool deliberately diverges.

**Revision 4 (2026-12-30): result folders, and what a run records.** A run's folder is named
`results-{kind}-{sample}-{database}-{date}-{time}-{id}` (§5.2). The results JSON gains a
documented `run` block (§4.4), each evidence record gains `source` and `position_bins` (§4), and
the manifest becomes version 1.2 with `results_folder` and `resources` (§5, §5.3). Every change is
an addition: nothing an earlier reader used has moved.

**Revision 5 (2026-12-30): the PDF report, the consolidated report, and how threads are
shared.** Every run writes `<sample>_report.pdf` and the manifest gains `report_pdf` and a
`report` stage (§5, §5.4). `virusmapper consolidate` writes one report and one table over several
runs (§5.5). `resources` gains `threads_shared` and `threads_shared_host` (§5.3). A run that
reports more than 20 references is shown by name group in the reports, and `report_pdf` gains
`summarised` (§5.4). All of it is still manifest version 1.2,
which had not left the development branch, and all of it is an addition.

**Revision 6 (2026-12-30): this page says what a run writes, and a test holds it to that.**
Sections 2, 3, 4, 4.1, 4.4, 5, 5.1 and 5.2 listed keys and files as they were planned, and some
of them were never written. They now list what is written, and section 5.6 is new. No file
changed: only this page did. The keys that left the examples are named under each example.

**Revision 7 (2026-12-30): each read is counted for one reference. Manifest version 1.3.**
Until now a read was counted for every reference it aligned to, up to 50, so one virus held under
several records was reported several times and the RPM of a run could add up to more than a
million. A read is now counted for the one reference it fits best (§2). A hit line gains
`counted`, an evidence record gains `reads.tied` and `tied_with`, the flag `ref_reads_tied` is
new, and `dropped` of the `consensus` stage is the number of alignments that are not counted.
**The figures of a run from before this revision and of one from after it are not comparable**
when a read aligned to more than one reference. In the three bundled samples no read did, so
their figures are the same as before.

---

## 1. Reference catalogue

Replaces `Databases/database_viral.tsv`, whose 13 unnamed columns carry full genomes inline, no
version, no checksum, no topology and no way to tell a demo slice from a real reference
(`docs/project/AUDIT_REPORT.md` §3.1). Sequences move to a FASTA next to the catalogue; the catalogue carries
metadata only.

```jsonc
// one record per reference sequence, in `records` of catalogue.json
{
  "accession": "NC_001616.1",        // required, versioned NCBI accession
  "record_source": "refseq",         // refseq | genbank_curated | user
  "molecule": {
    "type": "ssRNA(+)",              // genome composition, free text from NCBI
    "topology": "linear",            // linear | circular   <- required, drives pileup wrap
    "length": 9704,                  // required, > 0
    "segment": null,                 // segment label, or null for unsegmented
    "segment_of": null               // accession group id when segmented
  },
  "agent_class": "virus",            // virus | viroid | satellite  <- reserved; v1 emits "virus" only
  "taxonomy": {
    "name": "Potato virus Y",        // as recorded by the source
    "ictv_species": "Potyvirus yituberosi",  // binomial, or null if unmapped
    "ictv_msl": "MSL41",             // required when ictv_species is set
    "genus": "Potyvirus",
    "family": "Potyviridae",
    "ncbi_taxid": 12216              // required; the join key, not the names
  },
  "hosts": [                         // replaces the single free-text host column
    { "name": "Solanum tuberosum", "ncbi_taxid": 4113, "crop": "potato", "evidence": "source_record" }
  ],
  "vectors": [                       // metadata only; never used to classify
    { "name": "Myzus persicae", "ncbi_taxid": 13164, "mode": "non-persistent", "evidence": "literature" }
  ],
  "geography": [                     // where isolates of this reference were reported
    { "country": "CO", "admin1": "Antioquia", "admin2": "La Unión", "citation": "doi:10.15446/agron.colomb.v34n3.59014" }
  ],
  "regulatory": [                    // see the note below; may be empty
    { "scheme": "ICA-3593-2015", "category": "quarantine_absent", "as_of": "2026-12-30" }
  ],
  "references": [ { "type": "pubmed", "id": "2732709" } ],
  "sequence": {
    "fasta_id": "NC_001616.1",       // id in the companion FASTA
    "sha256": "sha256:…",            // of the ungapped uppercase sequence
    "gc_percent": 38.33,
    "ambiguous_bases": 0             // count of non-ACGT
  },
  "curation": {                      // what a human decided, and why
    "included_because": "Reported in S. tuberosum, eastern Antioquia (Sierra Mejía et al. 2020)",
    "masked": false,                 // low-complexity / host-homology masking applied
    "masking_method": null,
    "is_demo_slice": false,          // true marks a truncated demo record <- fixes AUDIT §3.1
    "reviewed_by": null,
    "reviewed_at": null
  }
}
```

**`regulatory` carries a scheme identifier, never a bare "high risk" boolean.** The audit found
that VirusMAPPER's README claims its set was filtered to pathogens listed as a health risk by the
national authority, but none of PVY, PVX, PVS, PVV, PLRV, PYVV or PMTV appears in any category of
Resolución ICA 3593/2015 as amended. The PVDP paper points at a likelier source: its introduction
cites Colombia's **seed certification tolerances** — below 5% for PVX, PVS, PLRV and PVY, and 1% for
PYVV — which is a certification standard, not a quarantine listing. `scheme` therefore has to name
which instrument is meant, and until that is confirmed `regulatory` stays empty for those
references rather than asserting a status that cannot be cited.

### 1.1 Catalogue-level metadata

Shipped as `catalogue.json` beside the records, and referenced by every run manifest.

```jsonc
{
  "catalogue_id": "vm-solanaceae-co",
  "version": "2026.12.0",            // CalVer; a rebuild always bumps it
  "built_at": "2026-12-30T12:00:00-05:00",
  "built_by": "virusmapper db build 2.0.0",
  "scope": {
    "hosts": ["Solanaceae"],
    "countries": ["CO"],
    "agent_classes": ["virus"],
    "sources": ["refseq", "genbank_curated"]
  },
  "ictv_msl": "MSL41",
  "record_count": 0,
  "sequence_sha256": "sha256:…",     // of the companion FASTA
  "catalogue_sha256": "sha256:…",
  "blast_db": { "name": "viral_refseqs", "makeblastdb_version": null, "files_sha256": {} },
  "source_queries": [],              // the exact NCBI queries, verbatim and re-runnable
  "notes": ""
}
```

A run refuses to start if `catalogue_sha256` does not match the files on disk, or if the BLAST
index and the catalogue disagree on the accession set. That closes the `TypeError` crash at
`sam.py:128-129`, where an accession present in the index but absent from the table yields
`length = None`.

### 1.2 Catalogue classes

Every catalogue states what kind of thing it is, in `catalogue_class`, and every report prints the
class above the result. A reader of an empty table needs to know what was searched before deciding
what the emptiness means.

| `catalogue_class` | Written by | What it is |
| --- | --- | --- |
| `custom` | `db build`, `db import` | A catalogue somebody built from sequences they chose. `description` and `selection_query` say what for and how. |
| `demo` | `scripts/make_testdata.py` | The five genomes shipped for the walkthrough. Reports say it is not a screening database. |
| `thesis_test` | `db import --thesis-test-db` | The group's 27 April 2020 snapshot: 37,019 sequences, 112,542,625 bases. Built for the thesis; by the thesis author's account exercised during that work against real laboratory NGS outputs; curation provenance undocumented. **Not an audited reference catalogue.** |
| `legacy_table` | reading a 13-column thesis-format `.tsv` directly | A table with no manifest. Imported with `db import` it becomes `custom`. |

A `thesis_test` catalogue also carries a `thesis_snapshot` block recording the documented size, the
size actually imported and whether they match, so the label cannot be borrowed by a different
file. The class is a statement about provenance. It is never a statement about quality, and no
class implies a performance figure.

The implemented `catalogue.json` carries, beside the records: `catalogue_id`, `version`,
`catalogue_class`, `catalogue_class_description`, `built_by`, `description`, `selection_query`,
`sources`, what was `excluded` and why, which records had their topology assumed, `ictv_msl`,
`sequence_file` and `record_count`. The two checksums are **computed from the files when a
catalogue is loaded**, not read from it, and are what the run manifest records: a stored checksum
can be stale, a computed one cannot. The BLAST index is not part of the catalogue: it is derived,
built on the machine that searches it, and never committed (ADR-022).

A masked catalogue also carries `masking`: the two programs and their parameters, and how much is
written in lower case in the sequence file (`masked_bases`, `masked_records`, `masked_regions`).
A catalogue imported from a BLAST database that held a mask carries `kept_from` and the names of
its `masks` there instead. It is `null` for a catalogue that is not masked, and only a catalogue
where it is set is given a mask in its index: lower case alone is never taken for one. Beside the
index, `sequences.nmask.json` records whether the index holds the mask (`applied`), under which
name (`mask_id`) and over how many bases. The search asks for the mask only where that file says
the index holds it ([Masking](../own-database.md#masking)).

---

## 2. Alignment hits

`<sample>_hits.jsonl` holds one JSON Lines record per retained alignment, counted or not. A
result can be computed again from the lines of this file that are counted.

<!-- contract:hit-record -->
```jsonc
{
  "query_id": "SEQ_1",               // the non-redundant sequence, named by its rank after the collapse
  "query_multiplicity": 12,          // reads collapsed into it; reverse-complement canonical, per PVDP §2.3
  "reference": "NC_001616.1",
  "ref_start": 1,                    // 1-based, leftmost aligned reference base
  "ref_end": 150,                    // 1-based, rightmost aligned reference base
  "strand": "+",                     // + or -
  "identity_percent": 99.3,          // from the alignment, not from case in a consensus string
  "evalue": 1.2e-70,                 // null for a search program that does not report one
  "aligner": "dc-megablast",         // dc-megablast | magicblast
  "counted": true                    // false: the sequence is counted for another reference (below)
}
```

**What one line stands for.** A line is one alignment of one non-redundant sequence to one
reference. The sequence stands for `query_multiplicity` reads. With the default search
(dc-megablast) a sequence has at most one line for a reference (`-max_hsps 1`) and lines for at
most 50 references (`-max_target_seqs 50`), and an alignment is retained when its E-value is at
or under `--max-evalue`. With `--aligner magicblast` an alignment is retained when it is mapped
and is neither secondary nor supplementary. `--min-identity` is applied to the mean identity of
a reference (§4), not to a single alignment.

**A read is counted for one reference.** A sequence can have a line for up to 50 references, and
it is counted for one of them: the line with `counted: true`. The rule is that of
`virusmapper/core/assign.py`:

1. A sequence can only go to a reference of its alignment with the highest bit score. When one
   reference has that score, the sequence goes there.
2. When several references share that score, the sequence is *tied*. The references are taken in
   turn: each time the one that the most of the remaining reads fit best, and it takes all of
   those reads.
3. When two references are equal in that number, the one whose accession sorts first is taken.

For one reference, `reads.unique` of its evidence record (§4) is the number of its counted lines
in this file, and `reads.total` is the sum of `query_multiplicity` over those lines. So the sum of
`reads.total` over the records is `run.reads_aligned` (§4.4), and the RPM of the records of one
run cannot add up to more than a million. With `--aligner magicblast` a sequence has one line,
and every line is counted.

**A tie is written down, not decided.** `reads.tied` of a record is how many of its reads fit
another reference equally well, and `tied_with` names those references. Where the reads were
placed says nothing about which of the tied references is in the sample. A reference that every
one of its reads fits less well than another, or that lost all its tied reads to another
reference, has no counted line and no evidence record: its lines are in this file with
`counted: false`, and the record of the reference that took the reads names it.

**What is not in this file.** The length of the read, its quality figures, the SAM FLAG, the
CIGAR, the mapping quality, the aligned length, the mismatches, the gap openings and the bit score
are not written to `<sample>_hits.jsonl`. For the default search, `<sample>_hits.tsv` beside it
is the search program's own table and holds twelve of BLAST+'s columns and the two aligned
strings: `qseqid`, `sseqid`, `pident`, `length`, `mismatch`, `gapopen`, `qstart`, `qend`,
`sstart`, `send`, `evalue`, `bitscore`, `qseq`, `sseq`. The pileup is built from `qseq` and
`sseq`, which give the same mapping of read bases to reference positions that a CIGAR gives. For
`--aligner magicblast` the search program's own file is `<sample>.sam`: its CIGAR is kept and
used for the pileup, and its FLAG is read as an integer and tested bitwise (`flag & 0x100`,
`flag & 0x800`). No second search per read is made to recover an alignment.

---

## 3. QC flags

A closed vocabulary. Every flag carries a stage, a severity and a count, and **every flag that
suppresses or down-weights data must appear in the report**. The audit of the thesis version found
four places where data was dropped with no record at all: single-read references (`sam.py:132`),
reads overlapping the reference 3' end (`sam.py:178`), ties in the majority vote (`sam.py:283`),
and the `"256"` string comparison letting combined flags through (`sam.py:41`).

The table is the vocabulary of `virusmapper/core/flags.py`: the same names, stages and
severities. Three flags are in the vocabulary and are raised by no part of the program:
`db_stale`, `ncbi_throttled` and `ncbi_retried`.

<!-- contract:flags -->
| Flag | Stage | Severity | Meaning |
| --- | --- | --- | --- |
| `input_ambiguous_bases` | input | info | IUPAC codes beyond N present; count reported, never a crash |
| `input_quality_low` | input | warn | non-redundant sequences whose mean Phred is below `--min-base-phred`; a count, and nothing is removed |
| `input_mate_mismatch` | input | error | mates differ in compression or record count |
| `dedup_strand_collapsed` | dedup | info | reads collapsed by reverse complement |
| `host_filter_skipped` | host | info | no host database supplied |
| `host_reads_subtracted` | host | info | reads matching the host database were removed before the virus search; the count is reads, not unique sequences |
| `ref_low_breadth` | call | warn | breadth below the reporting floor |
| `ref_low_depth` | call | warn | median depth below the floor |
| `ref_single_read` | call | **warn** | exactly one collapsed read; **reported, not dropped** |
| `ref_terminal_reads_clipped` | call | info | reads spanning the reference terminus; count given |
| `ref_tie_position` | call | warn | positions where no base won the vote; count and positions |
| `ref_uneven_coverage` | call | warn | coverage concentrated in few regions |
| `ref_reads_tied` | call | warn | reads that fit another reference equally well; placed here by the tie rule |
| `ref_below_species_demarcation` | call | warn | mean identity below `--species-demarcation`: evidence of a virus in the genus, not of this species |
| `ref_circular_wrap` | call | info | alignments wrapped across the origin |
| `secondary_alignments_excluded` | filter | info | count excluded by `flag & 0x100` |
| `supplementary_alignments_excluded` | filter | info | count excluded by `flag & 0x800` |
| `threshold_overridden` | config | **warn** | a user threshold replaced a default; the values are recorded |
| `db_stale` | config | warn | catalogue older than the staleness window |
| `ncbi_throttled` | fetch | info | requests delayed by the rate limiter |
| `ncbi_retried` | fetch | warn | retries performed, with the status codes |
| `confidence_scaling_unverified` | call | warn | retired, and raised by no run: kept so that a report written by an earlier build still reads back (§4.2) |

`threshold_overridden` is the machine-readable half of the custom-threshold warning: the CLI
warns before running, and the flag makes the override visible on the report afterwards, so a
result produced with non-default thresholds cannot be mistaken for a default one.

A raised flag is written as one record, in `flags` of `<sample>_results.json` and of
`run_manifest.json`, sorted by name:

<!-- contract:flag-record -->
```jsonc
{
  "flag": "ref_low_breadth",
  "stage": "call",
  "severity": "warn",
  "description": "breadth of coverage below the reporting floor",
  "count": 1,                        // how many: reads, positions or references, by the flag's meaning
  "detail": ["NC_011620.1"]          // what it was raised for: accessions, or the changed thresholds
}
```

<!-- contract:flag-record-optional -->
| Optional key | When it is missing |
| --- | --- |
| `detail` | when the flag is about the run as a whole, as `dedup_strand_collapsed` is |

An evidence record (§4) carries only the names of its own flags, in its `flags` list.

---

## 4. Per-virus evidence record

The replacement for `COVERAGE_FRACTION = 0.1`. A reference is **reported** whenever it has any
counted hit (§2); the thresholds decide its `call`, they never decide whether it is visible. Weak
hits are flagged, not dropped without a word.

One record per reported reference, in `viruses` of `<sample>_results.json`, the reference with
the most reads first:

<!-- contract:evidence-record -->
```jsonc
{
  "reference": "NC_001616.1",
  "taxonomy": { "name": "Potato virus Y", "genus": "Potyvirus", "family": "Potyviridae",
                "ictv_species": "Potyvirus yituberosi", "ictv_msl": "MSL41" },
  "source": {                        // what the REFERENCE's record states; never the sample. See 4.5
    "host": "Solanum tuberosum", "country": "Colombia", "segment": null
  },
  "reads": {
    "unique": 418,                   // counted alignments to this reference: its counted lines in the hits file (2)
    "total": 5120,                   // the reads those sequences stand for: the sum of their multiplicities
    "rpm": 1678.0,                   // reads.total per million of run.total_reads (4.4), two decimals
    "tied": 0                        // of `total`, the reads that fit another reference equally well (2)
  },
  "tied_with": [],                   // the references those reads fit equally well, the one with the most
                                     // such reads first; at most five are named
  "coverage": {
    "breadth_fraction": 0.87,        // covered positions / reference length, four decimals
    "depth_mean": 14.2,              // the three depth figures are over the covered positions only
    "depth_median": 12,
    "depth_max": 96,
    "uncovered_positions": 1262
  },
  "identity": {
    "mean_percent": 98.2,            // mean over the retained alignments, two decimals; NOT the old "Avg. Identity"
    "basis": "alignment",            // states what it is measured over
    "below_species_demarcation": false   // true when mean_percent is under --species-demarcation
  },
  "evalue": { "median": 2.6e-43, "best": 1.1e-70 },
  "evenness": 0.97,                  // Shannon index over 100 position bins / ln(100), four decimals; see 4.2
  "dispersion": 6.74,                // agreement of the cumulative-sum vector with uniform, four decimals; see 4.2
  "position_bins": [3, 5, 4, 4],     // exactly 100 integers (four are shown): the cᵢ of 4.2. See 4.5
  "confidence_percent": 100.0,       // empirical logistic in (E, D), one decimal; see 4.2. NOT P(infection)
  "confidence_basis": "pvdp-2021-logistic",   // names the fit, so the figure is never read as a probability
  "consensus": {
    "length": 9676,                  // positions left when the uncovered ends are cut off
    "called_positions": 9704,        // MUST equal reference_length; a tie emits a code, never a gap
    "reference_length": 9704,
    "ambiguous_positions": 14,       // positions of `length` with no base called
    "tie_positions": 3,
    "coverage_percent": 99.86,       // positions of `length` that have a call, as a percentage
    "identity_percent": 97.0,        // called positions that match the reference, as a percentage
    "identity_basis": "covered_positions"   // states what identity_percent is measured over
  },
  "call": "detected",                // detected | weak | below_threshold
  "call_reasons": ["breadth=0.87 (floor 0.5)", "depth_median=12 (floor 10)"],   // the floors it met
  "call_failures": [],               // the floors it missed, in the same form; empty for `detected`
  "is_demo_slice": false,            // true for a reference the catalogue marks as a cut-down demo record
  "confirmation_required": true,     // always true; HTS detection does not establish causality
  "flags": ["ref_tie_position"]      // the names of this reference's own flags (3)
}
```

Every key of the example is in every record. Two keys that an earlier text of this page listed
are not written: `identity.median_percent` and `consensus.sha256`. `call_reasons` holds lines of
the form `breadth=0.87 (floor 0.5)`, not of the form `breadth>=0.5`.

**How the call is made.** Seven floors are tried: breadth, median depth, reads, the
read-distribution score, mean identity, RPM and evenness (§4.1). A record that meets all seven
is `detected`. A record that misses any of them is `weak` when its breadth is at or above
`--weak-breadth`, and `below_threshold` when it is under it. Each floor is written to
`call_reasons` or to `call_failures` as `name=value (floor value)`.

Two invariants. `consensus.called_positions` **must** equal the reference length: the thesis
version appended nothing on a two-way tie, so its call list grew shorter than the genome and every
later base was paired with the wrong reference base, which shifted the rest of the consensus. And
`coverage.breadth_fraction` is computed from the reference length, never from the length of the
call list, which in the thesis version overstated breadth whenever a tie had occurred.

`confirmation_required` is fixed `true` and is rendered on every report. EPPO PM 7/151 and
VALITEST D2.2 both hold that HTS detection must be confirmed by an independent targeted assay; a
field that cannot be switched off is the cheapest way to keep the tool honest.

### 4.1 Default thresholds

Defaults, not science. Every one is a CLI argument, and overriding any of them raises
`threshold_overridden` and prints a warning before the run starts. The values are those of
`Thresholds.DEFAULTS` in `virusmapper/core/evidence.py`, and a test compares this table with it.

<!-- contract:thresholds -->
| Parameter | Default | Note |
| --- | --- | --- |
| `--min-breadth` | 0.50 | was an unqualified 0.10, with nothing else |
| `--min-depth-median` | 10 | did not exist |
| `--min-reads` | 10 | did not exist |
| `--min-identity` | 90.0 | did not exist |
| `--max-evalue` | 1e-10 | did not exist |
| `--min-base-phred` | 20 | a sequence whose mean Phred is under it is counted in `input_quality_low`; no read and no base is removed by it |
| `--weak-breadth` | 0.10 | a record that misses a floor is `weak` at or above this breadth, and `below_threshold` under it |
| `--min-confidence` | 50.0 | PVDP's `-probability` default, applied |
| `--min-rpm` | 0.1 | PVDP's `-RPM` default, which PVDP parses and never applies |
| `--min-evenness` | 0.5 | PVDP's `-eveness` default, which PVDP parses and never applies |
| `--species-demarcation` | 90.0 | below this, a hit is a divergent virus in the genus |

A record that misses a floor is still reported, as `weak` or `below_threshold` with its reasons.
The thesis version reported every reference above a breadth of 0.10 with no mark, which is where
its silent false positives lived.

### 4.2 The PVDP evidence statistics, as published

From Gutiérrez et al. 2021 §2.4. These are specified, not provisional, and are implemented with the
paper cited for the coefficients.

Each hit is placed in one of 100 bins by its midpoint along the reference:

```
relative_position = 100 × (sstart + send) / (2 × slen)
```

`cᵢ` is the number of hits in bin `i`, and `pᵢ` the fraction of hits in bin `i`.

**Evenness** — homogeneity of coverage along the reference, Shannon's index normalised by ln(100):

```
E = −Σ[pᵢ · ln(pᵢ)] / 4.6
```

**Dispersion** — divergence of the cumulative-sum vector from the uniform case. As published:

```
CSᵢ = (1/N) · Σ₀..ᵢ cᵢ
D   = ( Σᵢ₌₀¹⁰⁰ (CSᵢ − i)² / 100 )^½
```

**As implemented**, after reading the script:

```
CSᵢ = (100/N) · Σ₀..ᵢ cᵢ          # N = hits for THIS reference
D   = ( Σᵢ₌₀⁹⁹ (CSᵢ − (i+1))² / 100 )^½    # zero-based i
```

The cumulative sum is on a 0–100 scale, the same scale as the bin index. `N` is the hit count for
the single virus being scored, over that species' own hundred-bin histogram; the dataset read total
appears only in RPM. The residual is written here with a zero-based index: `CSᵢ − (i+1)` is the
paper's one-based `CSᵢ − i`, so a uniform histogram gives **exactly** zero, as the text says it
should. Verified: for 100 bins of equal count, `D = 0.0` and `E = 1.0`.

**Confidence** — a logistic fit trained on the paper's twelve characterised datasets, carried at the
script's precision rather than the paper's rounded three figures:

```
logit(P) = −4.43302 + 14.64103·E − 0.08278·D
P        = e^logit / (1 + e^logit)
confidence_percent = 100 × P
```

The group's own output table heads this column **`Certainty`**, not probability. This document and
the implementation call it `confidence_percent` for the same reason, decided independently before
the script was read (ADR-006).

For uniformly distributed hits `D` is zero and `E` is one. PVDP's default cut-off is
`confidence_percent ≥ 50`, and its species-demarcation default is 90% identity, below which reads
are labelled a putative divergent virus within the genus. VirusMAPPER adopts both as defaults.

`confidence_basis` is now `"pvdp-2021-logistic"`. The flag `confidence_scaling_unverified` is
retired: it stays in the closed vocabulary of §3 so that a report written by an earlier build still
reads back, with its description changed to say it was retired.

#### 4.2.1 Where this tool deliberately diverges

**Floors.** VirusMAPPER applies floors for reads per million, read count and evenness beside the
score and the mean identity. That is this tool's own choice, so a VirusMAPPER result **does not
reproduce** a PVDP result: the two can call the same sample differently. PVDP's documented defaults
are RPM 0.1, counts 1, evenness 0.5, probability 50, species demarcation 90; this tool applies RPM
0.1 and evenness 0.5 as given, and uses **10** rather than 1 for the read floor, because one
collapsed read is not evidence and the audit found single reads being reported as detections.

**Template length.** The paper gives the range 18–21 nt. PVDP's search uses **21**, so 21 is the
default here, to keep a run comparable with the published results. It remains settable: a
shorter template lets an alignment start from a shorter exact match, which matters for a
divergent target.

### 4.3 Alignment parameters adopted from the paper

PVDP's calibration is directly usable and is adopted as the default for the BLAST backend:
**dc-megablast**, `template_type` coding/optimal, `template_length` 18–21 nt. The paper measured
that 10% of simulated reads are still detected at **68.9%** identity under dc-megablast against
**84.1%** under megablast, which is why `--max-evalue` and `--min-identity` must not be tightened
past the point that discards divergent isolates. These are cited measurements from the paper on
simulated data, not VirusMAPPER measurements, and are labelled as such wherever they appear.

### 4.4 `<sample>_results.json` and its `run` block

`<sample>_results.json` holds seven keys:

<!-- contract:results-json -->
```jsonc
{
  "run": {},                         // which run this is and where its reads went: the block below
  "catalogue": {},                   // the catalogue that was searched, as in the manifest (5)
  "thresholds": {},                  // the eleven thresholds in force, by name: `parameters.resolved` of 5
  "viruses": [],                     // the evidence records (4), the reference with the most reads first
  "flags": [],                       // the flag records of the run (3)
  "confirmation_required": true,     // always true
  "constraints": {}                  // what the tool may and may not claim (5.1)
}
```

The file holds no `outputs` key. `virusmapper run --json` prints the same object with one more
key, `outputs`, which gives the path of each file by its kind; the files themselves are listed in
`outputs` of the manifest (§5).

The `run` block says which run this is and where its reads went:

<!-- contract:results-run -->
```jsonc
{
  "run_id": "a1b2c3d4e5f6",          // 12 hexadecimal characters, the same as in the manifest
  "results_folder": "results-TEST-demo_positive_R1-virusmapper_demo-20261230-094501-a1b2c3",
                                     // the name of the folder this file was written into; see 5.2
  "kind": "TEST",                    // TEST | RUN; see 5.2
  "started_at": "2026-12-30T09:45:01-05:00",   // the manifest's started_at, unchanged
  "sample": "demo_positive_R1",      // the first reads file's name, up to its first dot
  "total_reads": 4800,               // reads read from the input files
  "collapsed_reads": 4097,           // non-redundant sequences after the collapse
  "reads_aligned": 4800,             // reads with at least one retained alignment to a reference
  "reads_unaligned": 0,              // total_reads − reads removed as host − reads_aligned
  "aligner": "dc-megablast",         // dc-megablast | magicblast
  "host_subtraction": {}             // null with no host database; if not, the host_database record of 5
}
```

`reads_aligned` counts **reads, not alignments**. It is the sum of the multiplicities of the
distinct non-redundant sequences that have at least one retained alignment (§2). A sequence that
aligned to five references is counted once, for as many reads as were collapsed into it. Since
manifest version 1.3 an evidence record counts it once too, so the sum of `reads.total` over the
evidence records is `reads_aligned`.

`reads_unaligned` is what is left: `total_reads` less the reads removed as host
(`host_subtraction.reads_removed`, zero when no host database was given) and less
`reads_aligned`. It is never negative. Reads removed as host are counted in neither figure, so
the three add up to the total. A read counted here had no retained alignment to a reference **in
this catalogue, under the thresholds in force**. The figure says nothing about what those reads
are.

### 4.5 `source` and `position_bins`

**`source` is what the reference's own record states** about the specimen it was sequenced from:
`host`, `country` and `segment`. They are copied from the catalogue record, which keeps them as
`specimen.host`, `specimen.country` and `molecule.segment` in a catalogue written by `db build` or
`db import`, and in the columns of the same names in a legacy table. Each is `null` where the
record does not say; the bundled demo catalogue states none of the three. **These describe the
reference, not the sample.** Reads that align to a reference isolated from potato in Colombia are
not thereby from potato or from Colombia, and no interface may present `source` as a property of
the sample that was screened.

**`position_bins` is the histogram of §4.2**: exactly 100 non-negative integers, the `cᵢ`, in
order along the reference. Each retained alignment adds one to the bin its midpoint falls in. An
alignment of a sequence that stands for many collapsed reads still adds one, so the hundred values
sum to `reads.unique` and not to `reads.total`. `evenness`, `dispersion` and therefore
`confidence_percent` are computed from exactly this list, so a reader holding the record can
recompute all three, or draw the distribution, without the hits file.

---

## 5. `run_manifest.json`

One per run. Written even when the run fails, so a failure is as auditable as a result.

<!-- contract:manifest -->
```jsonc
{
  "manifest_version": "1.3",                 // 1.1 added `constraints` and the catalogue class;
                                             // 1.2 added `results_folder`, `resources` and `report_pdf`;
                                             // 1.3: each read is counted for one reference (2)
  "run_id": "a1b2c3d4e5f6",                  // 12 hexadecimal characters
  "results_folder": {                        // the folder this file is in; see 5.2
    "name": "results-RUN-plot_7-vm_solanaceae_co-20261230-091402-a1b2c3",
    "pattern": "results-{kind}-{sample}-{database}-{date}-{time}-{id}",
    "kind": "RUN",                           // TEST | RUN
    "fields": { "kind": "RUN", "sample": "plot_7", "database": "vm_solanaceae_co",
                "date": "20261230", "time": "091402", "id": "a1b2c3" }
  },
  "started_at": "2026-12-30T09:14:02-05:00",
  "finished_at": "2026-12-30T09:41:55-05:00",
  "status": "completed",                     // completed | failed | cancelled
  "virusmapper": { "version": "2.0.0", "interface": "cli" },
  "platform": { "os": "Windows-11", "arch": "x86_64", "python": "3.12.7", "cpu_count": 8, "gpu_used": false },
  "external_tools": [                        // the search program of the run and makeblastdb:
                                             // resolved path and real -version output
    { "name": "blastn", "version": "blastn: 2.16.0+", "path": "/usr/bin/blastn", "sha256": "sha256:…",
      "error": "what went wrong when the program was started" }
  ],
  "catalogue": {                             // the catalogue's own metadata as it was read (1.2);
                                             // a catalogue can carry more keys than these
    "catalogue_id": "vm-solanaceae-co", "version": "2026.12.0",
    "catalogue_class": "custom",             // custom | demo | thesis_test | legacy_table; see 1.2
    "ictv_msl": "MSL41", "record_count": 412,
    "format": "json",                        // json | legacy-tsv
    "catalogue_sha256": "sha256:…",          // the two checksums are computed from the files
    "sequence_sha256": "sha256:…"            // when the catalogue is read, not read from it
  },
  "catalogue_mask": "none",                  // none | used | not in the index | not used by magicblast; see 5.3
  "host_database": {},                       // null with no host database; if not, the record below
  "inputs": [ { "role": "R1", "path": "/data/plot_7_R1.fastq.gz", "reads": 1000000, "bytes": 52428800,
                "sha256": "sha256:…" } ],     // `reads` of R1 is the count over all input files; null for R2
  "parameters": {
    "resolved": {                            // every threshold of 4.1, by name, with the value in force
      "min_breadth": 0.5, "weak_breadth": 0.1, "min_depth_median": 10, "min_reads": 5,
      "min_identity": 90.0, "max_evalue": 1e-10, "min_base_phred": 20, "min_confidence": 50.0,
      "species_demarcation": 90.0, "min_rpm": 0.1, "min_evenness": 0.5
    },
    "overridden": [ { "name": "min_reads", "default": 10, "value": 5 } ],   // empty for a default run
    "defaults_version": "1.0"
  },
  "stages": [                                // one entry per stage, with what it dropped
    { "name": "dedup", "duration_s": 25.6,
      "in": 1000000, "out": 417828, "dropped": 0, "flags": [] }
  ],
  "ncbi": { "requests": 0, "cache_hits": 0, "throttle_waits_s": 0.0, "retries": [], "api_key_used": false },
  "outputs": [ { "path": "/results/…/plot_7_summary.tsv", "kind": "summary_tsv", "bytes": 809,
                 "sha256": "sha256:…" } ],
                                             // kinds: summary_tsv, results_json, hits_jsonl,
                                             // consensus_fasta, report_pdf
  "report_pdf": { "written": true, "name": "plot_7_report.pdf", "seconds": 0.012,
                  "summarised": false, "error": "why the file could not be written" },   // see 5.4
  "flags": [],                               // the flag records of the run (3)
  "resources": {                             // what the run asked for and what it took; see 5.3
    "threads_requested": 8,                  // the --threads value; null when none was given
    "threads_shared": "by query",            // the virus search: one processor | by query | by database
    "threads_shared_host": null,             // the host step, the same words; null when there was none
    "peak_memory_mb": { "virusmapper": 412.6, "search_programs": null }   // null: not determined
  },
  "error": null,                             // null, or the message of the error that ended the run
  "constraints": {}                          // what the tool may and may not claim; see 5.1
}
```

<!-- contract:manifest-optional -->
| Optional key | When it is missing |
| --- | --- |
| `catalogue_mask` | when the run failed before the catalogue was read |
| `catalogue.*` | `catalogue` is `{}` when the catalogue could not be read, and can hold more keys than the example: whatever the catalogue's own metadata holds (§1.2) |
| `external_tools[].sha256` | when the program was not found |
| `external_tools[].error` | when the program was found and it started, which is the usual case |
| `report_pdf.name` | when the PDF could not be written |
| `report_pdf.seconds` | when the PDF could not be written |
| `report_pdf.summarised` | when the PDF could not be written |
| `report_pdf.error` | when the PDF was written, which is the usual case |

`report_pdf` is `null` on a run that failed or was stopped, and `host_database` is `null` when no
host database was given. Three keys that an earlier text of this page listed are not written:
`virusmapper.git_commit`, `started_at` in an entry of `stages`, and a `magicblast` entry in
`external_tools` on a run that used the default search. `<sample>_hits.tsv` and `<sample>.sam`
are the search program's own files and are not in `outputs`.

With `--host-db`, `host_database` here and `run.host_subtraction` in the results file (§4.4)
hold the same record:

<!-- contract:host-database -->
```jsonc
{
  "path": "/data/potato-host",               // the stem of the BLAST database
  "name": "potato-host",
  "parameters": { "task": "megablast", "min_identity_percent": 90.0,
                  "min_query_coverage_percent": 80.0, "max_evalue": 1e-10 },
  "sequences_removed": 1903,                 // non-redundant sequences
  "sequences_kept": 2194,
  "reads_removed": 2308,                     // the reads those sequences stand for
  "reads_kept": 2492,
  "files": [ { "name": "potato-host.nsq", "bytes": 1610, "sha256": "sha256:…" } ]
                                             // the sequence volumes of the host database
}
```

**Version 1.2 is additive.** Every key a 1.1 manifest had is still there, with the same meaning,
so a reader written for 1.1 or 1.0 still works. A manifest of either earlier version has no
`results_folder`, no `resources` and no `report_pdf`; a reader must treat all three as optional.

`stages` holds one entry per stage that ran, in order: `dedup`, `host` (only with a host
database), `search`, `consensus` and `report`. `virusmapper/core/stages.py` gives each key the
name a person sees: Read and collapse, Remove host reads, Search, Score, Write the report. The
`report` stage is the writing of the results files; the PDF is timed apart, in `report_pdf`,
because it is written after the manifest it prints. For the `consensus` stage, `in` is the
number of alignments the search kept, `out` the number of evidence records, and `dropped` the
number of alignments that are not counted because their sequence is counted for another
reference (§2).

Nothing here is cosmetic. Pinning the tool versions, the catalogue version and checksum, the ICTV
MSL, the resolved parameters and which of them were overridden is what makes a result
reproducible — and it is exactly the per-step record EPPO PM 7/151 expects a report to carry. It
is also what the thesis version could not produce at all: a result of that version records
neither which database it came from nor which thresholds produced it.

### 5.1 The `constraints` block, and where the same statements appear

What the tool may and may not claim is data, not prose. `virusmapper/core/constraints.py` is the
only place the wording lives (ADR-018), and the block below is written into both
`run_manifest.json` and `<sample>_results.json`:

<!-- contract:constraints -->
```jsonc
{
  "tool_class": "screening_triage",
  "is_diagnostic": false,
  "reports": "sequence_similarity_to_reference",
  "scope": "VirusMAPPER is a screening and triage tool, not a diagnostic. …",
  "detection_meaning": "A reported record means reads were found that align to that reference. …",
  "confidence_is": "Confidence is a read-distribution score … NOT a probability of infection …",
  "confirmation_required": true,
  "confirmation_standard": "EPPO PM 7/151",
  "confirmation_notice": "High-throughput sequencing does not establish causality. …",
  "wet_lab_validation": false,
  "performance_metrics_stated": false,
  "no_performance_claim": "No sensitivity, specificity, false positive rate, limit of detection or accuracy figure is stated …",
  "prohibited_metrics": ["sensitivity", "specificity", "limit of detection"]
                                             // the words no output may put beside a figure; nine of them
}
```

The same statements travel with every output a person reads, so that a file separated from its
results folder still says what it is:

| Output | Carries |
| --- | --- |
| text report | the scope notice and the confirmation notice above the table; the catalogue's id, version and class; the four paragraphs at the foot |
| `<sample>_results.json` | the `constraints` block; `confirmation_required` on the file and on every record |
| `run_manifest.json` | the `constraints` block, on a failed run too |
| `<sample>_summary.tsv` | three `#` comment lines ahead of the header: the scope, the confirmation notice, and what `confidence_percent` is; columns `below_species_demarcation` and `confirmation_required` |
| `<sample>_consensus.fasta` | each header: `reads= rpm= breadth= identity= confidence_read_distribution= call=`, then `below_species_demarcation=true` only for a record below the demarcation, then `screening-not-diagnostic confirm-by-independent-assay-EPPO-PM-7/151 no-validation-no-performance-metrics` |
| `<sample>_report.pdf` | the confirmation notice and the line on the score on every page; see 5.4 |
| `<sample>_hits.jsonl`, `<sample>_hits.tsv`, `<sample>.sam` | nothing. They hold alignments for a program to read: no call, no score and no name of a virus. Every line of the first is one record of §2, and the other two are written by the search program itself. The manifest beside them carries the block |
| `<sample>_nr.fasta`, `<sample>_nr_nohost.fasta` | nothing. They hold the reads of the sample and no result, and are kept only on request |
| the depth drawing in the window | the closest reference, call, identity, flags and read-distribution score of the same record, in the same panel |
| the window | the call, identity and flags in every row; the four paragraphs; the scope notice at the foot of every view; the same text report on request |

Three rules follow, and `tests/test_constraints.py` holds each of them:

- **The call, the identity, the read-distribution score and the flags are surfaced together.** No
  interface shows `confidence_percent` alone. A record below the species demarcation says, in
  words, that the reads are evidence at genus level and not of the species named.
- **The wording is neutral.** The table is headed `CLOSEST REFERENCE`; a record is "reads aligned
  to", never "virus found" and never a statement about the plant.
- **No performance figure appears anywhere**, in an output or in a document.

### 5.2 The results folder

Each run writes into one folder of its own, made inside the output directory (`--out`, or the
operating system's data directory when none is given):

```
<out>/
  results-{kind}-{sample}-{database}-{date}-{time}-{id}/
```

These are all the files a results folder can hold. `<sample>` is `run.sample` (§4.4):

<!-- contract:results-folder -->
| File | Written | What it is |
| --- | --- | --- |
| `run_manifest.json` | every run | section 5; written on a failed or stopped run too |
| `<sample>_results.json` | every completed run | the run block (4.4), the evidence records (4) and the constraints (5.1) |
| `<sample>_summary.tsv` | every completed run | one row per reported reference (5.6) |
| `<sample>_hits.jsonl` | every completed run | one record per retained alignment (2); empty when there is none |
| `<sample>_report.pdf` | every completed run | the PDF report (5.4); missing only when it could not be written, and the manifest then says why |
| `<sample>_hits.tsv` | with the default search | the table BLAST+ wrote (2); empty when there is no alignment |
| `<sample>.sam` | only with `--aligner magicblast` | the file Magic-BLAST wrote, in place of `<sample>_hits.tsv` |
| `<sample>_consensus.fasta` | only when a reference is called `detected` or `weak` | the consensus of each such reference: upper case where it matches the reference, lower case where it differs, an IUPAC code at a tie, `n` where there is no coverage |
| `<sample>_nr.fasta` | only with `--keep-intermediates` | the non-redundant sequences: `SEQ_<rank>`, the number of reads and the mean Phred in the header |
| `<sample>_nr_nohost.fasta` | only with `--keep-intermediates` and `--host-db` | the same, without the sequences removed as host |
| `<sample>_report_light.pdf` | only by `virusmapper report` | the report on white paper (5.4) |
| `<sample>_report_full.pdf` | only by `virusmapper report` | the report with a row for every reference (5.4) |
| `<sample>_report_full_light.pdf` | only by `virusmapper report` | both of the above |

A run that fails or is stopped part-way leaves the manifest and whatever it had written by then,
which can include `<sample>_nr.fasta`: a completed run removes that file as its last step.

The folder is named, for example,
`results-TEST-demo_positive_R1-virusmapper_demo-20261230-094501-a1b2c3`. The name
is `results` and six fields, separated by hyphens:

| Field | What it is | Limit |
| --- | --- | --- |
| `kind` | `TEST` when the catalogue's `catalogue_class` is `demo` (§1.2); `RUN` for every other | |
| `sample` | the sample name, as in `run.sample` | 40 characters |
| `database` | the catalogue's `catalogue_id` | 30 characters |
| `date` | the day the run started, local time, `YYYYMMDD` | |
| `time` | the time the run started, local time, `HHMMSS` | |
| `id` | the first six characters of `run_id` | |

`kind` says which catalogue was searched, never what was found: a `TEST` folder is a run against
the five bundled genomes, and holds nothing that should be read as a screening result.

**Hyphens separate the fields, so no field contains one.** Inside `sample` and `database` every
character outside `[A-Za-z0-9._]` is written `_`, the hyphen included; a run of `_` collapses to
one; `.` and `_` are stripped from both ends; the field is cut to its limit; and a field with
nothing left is `unnamed`. So the catalogue `vm-solanaceae-co` appears as `vm_solanaceae_co`, and a
name always splits on `-` into exactly seven parts. The name holds no character that Windows,
macOS or Linux refuses in a file name, never ends in a dot or a space, and is at most 107
characters long.

**The name is for people. A program reads the manifest.** `results_folder.fields` carries the six
fields already taken apart, and `run_id`, `started_at` (with its UTC offset, which the name does
not carry), `catalogue.catalogue_id` and `inputs` carry the full values the name abbreviates.
`virusmapper.core.paths.parse_results_folder(name)` returns the same six fields from a name, and
`None` for any name this pattern did not write.

**When the catalogue cannot be read**, the run still gets a folder and the folder still gets a
manifest. The catalogue is read before the folder is made, because the folder is named for it; if
that fails, `kind` is `RUN`, `database` is taken from the base name of the `--db` path, the
manifest written there has `status: "failed"`, the `error`, and an empty `catalogue`, and the
error is raised to the caller as before. A run that fails after the catalogue was read is named
for the catalogue in the ordinary way.

**Folders written before this pattern** are named `run_<run_id>`. Nothing reads a folder by its
name: `virusmapper report <folder>` looks for `*_results.json` and `run_manifest.json` inside it,
so those folders still print as they did. `parse_results_folder` returns `None` for them.

### 5.3 `resources`

What the run asked for and what it took, filled when the run finishes or fails.

- `catalogue_mask` says whether the catalogue's own mask took part in the search: `none` when the
  catalogue has no mask; `used` when the index holds the mask and the search asked for it;
  `not in the index` when the catalogue is masked and its index was built without the mask, so
  the masked regions were searched too; `not used by magicblast` for a masked catalogue searched
  with `--aligner magicblast` (ADR-035).
- `threads_requested` is the value given to `--threads`, or `null` when none was given and the
  search program ran with its own default, which is one processor. It is what was asked for, not
  what was used.
- `threads_shared` says how BLAST+ was told to share the virus search between those threads:
  `one processor` when there was one; `by query` when the reads were shared out (`-mt_mode 1`,
  BLAST+ 2.12 and later), which is chosen for a reference under 4 million bases; `by database`
  when the reference was shared, which is BLAST+'s own way and is chosen for a larger reference,
  for one whose size could not be read, and on an older BLAST+. It is `null` for
  `--aligner magicblast`. The size is read from the database's `.nsq` files, four bases to a
  byte. The setting changes the time a search takes and not what it writes (ADR-028).
- `threads_shared_host` says the same for the host step, in the same words, and is `null` when
  no host database was given. With several threads the host step shares the reads.
- `peak_memory_mb.virusmapper` is the peak resident memory of the VirusMAPPER process, in
  megabytes of 1024 × 1024 bytes, to one decimal place.
- `peak_memory_mb.search_programs` is the same for the largest single program VirusMAPPER started
  and waited for: `blastn`, `makeblastdb` or `magicblast`. It is a maximum over them, not a sum.

Three things a reader has to know before using these figures:

1. **`null` means not determined** (Conventions), never zero. A figure the operating system would
   not give is `null`, and a run never fails over it.
2. **Windows gives no figure for the search programs.** It keeps a peak for the running process
   (`PeakWorkingSetSize`) and none for the children that have finished, so `search_programs` is
   always `null` there.
3. **On Linux, `search_programs` is exact only when it is above `virusmapper`.** A program starts
   as a copy of the process that started it, and Linux counts that copy in the program's own
   peak. So the figure is never lower than VirusMAPPER was when it started the search. When it is
   not above `virusmapper`, it is an upper bound on the search programs and nothing more. This
   was observed on Linux and has not been checked on macOS; reading the macOS figure by the same
   rule is safe either way.

Both figures are the highest since the process started. From the command line that is one run.
In the window, which can do several runs without closing, they are the highest of the runs so
far, not the last run's alone.

### 5.4 The PDF report of a run

Every completed run writes `<sample>_report.pdf` into its results folder and lists it in `outputs`
with the kind `report_pdf`. `report_pdf` in the manifest says what happened:

```jsonc
{ "written": true,  "name": "plot_7_report.pdf", "seconds": 0.012, "summarised": false }
{ "written": false, "error": "OSError: [Errno 28] No space left on device" }
```

`summarised` is `true` when the run reports more than 20 references and the pages therefore show
one row per name group (below). A manifest written before this key existed has none; read a
missing key as `false`.

- **The PDF is a view of the run's own files and holds nothing they do not.** It is drawn from
  `<sample>_results.json` and `run_manifest.json` as they are on disk, by the same function that
  `virusmapper report RUN --pdf` calls later, so the two cannot differ. A run made by an earlier
  build, which recorded no `position_bins`, is drawn from its `*_hits.jsonl` instead.
- **It can never fail a run.** It is written last, after the results and the manifest. If it
  cannot be written the run stays `completed`, `report_pdf.written` is `false` with the reason,
  and no `report_pdf` entry is added to `outputs`.
- **Its own entry is not on its own last page.** That page lists the run's other files with
  their checksums, so a report written at the end of a run and one written again later list the
  same files.
- **The manifest follows a report that is written again.** `virusmapper report RUN --pdf`
  replaces the run's own report and corrects that file's size and checksum in `outputs`. Nothing
  else in the manifest changes. A white copy for printing and a `--full` copy have names of their
  own and are not listed.
- **What every page carries**: the confirmation notice (EPPO PM 7/151) and the line saying the
  score is the read-distribution score and not a probability of infection. The first page carries
  the screening notice, the results folder, the run id, the catalogue with its class, and a
  `TEST RUN` mark for a run against the demo catalogue.
- **What it shows**: where the reads went (aligned to a reference, not aligned, removed as host);
  mean identity against RPM for each reference, the call given by the shape of the mark and not by
  its colour; the table of references with call, identity, score and flags on one row; the
  100-bin position histogram of each reference (§4.5), which is the histogram the score is
  computed from; stated host and country of the reference records when the catalogue states
  them, labelled as what the submitter stated; the QC flags; the four constraint paragraphs; and
  the run record: thresholds, seconds per stage, processors, peak memory, "Graphics card: not
  used", and the output files with the start of their checksums.
- **A long list is shown by name group.** A read is counted for one reference, and different
  reads fit different records best, so a catalogue with many records of one virus can still
  report many of them. When a run reports more than 20
  references (`groups.SUMMARY_ABOVE`), the figure has one mark and the table one row for each
  *name group*, and the histograms are drawn for the same rows. A name group is every reported
  reference whose name starts the same, up to the word that ends in "virus" or "viroid" and the
  single letter or number after it; where the catalogue has an ICTV species for a record, that
  is its group. A group is shown by its *leading reference*, the one with the strongest call,
  then the most reads, breadth and identity, and that row is the reference's own row: accession,
  call, reads, RPM, breadth, identity, score and flags together. The line under it gives the
  number of references in the group, how many have each call, and the range of their mean
  identities. At most 40 groups have a row, and the page says how many there are.
  **A name group is a way to read a long list. It is made from the names in the catalogue, it is
  not a species assignment, no call is changed by it, and the tool does not decide which record
  of a group is the one in the sample.** The pages say all of this in words. Every reference
  keeps its own row in `<sample>_summary.tsv` and in `<sample>_results.json`, which are not
  summarised. `virusmapper report RUN --pdf --full` writes `<sample>_report_full.pdf` beside
  the run's report, with a row for every reference; like the light copy it is not listed in the
  manifest. The text report printed at the end of a run and by `virusmapper report RUN` is
  summarised by the same rule, and `--full` prints every row.
- **Paper.** The run's own report is the dark one. `--paper light` writes a second file,
  `<sample>_report_light.pdf`, with the same text on white, for printing. It is not listed in the
  manifest, which records what the run itself wrote.
- **The green marks the structure of a page and never a result.** The university green
  (`#94B43B`) is used for the line under the page header, the line over the footer, the bar
  before the title and before each section heading, and the rule under a table's header. It is
  there so that the eye finds the sections. No mark in a figure, no call, identity, score or
  flag and no word is drawn in it, because on a result green would read as healthy. On white
  paper the same green is darkened to `#76902F` so that a thin line still shows. The window
  follows the same rule.
- **How it is made.** `virusmapper/core/pdfcanvas.py` writes PDF 1.4 with the 14 standard fonts
  and no embedded files, from the Python standard library alone (ADR-027). The same run and the
  same moment give the same bytes.

### 5.5 The consolidated report

`virusmapper consolidate RUN [RUN ...]` writes a folder
`consolidated-<n>_runs-<YYYYMMDD>-<HHMMSS>` holding three files. It reads results folders and
searches nothing again.

| File | What it is |
| --- | --- |
| `consolidated_report.pdf` | the runs side by side: a table of the runs, where the reads went in each, a reference-by-run table whose cells give call, identity, score and flag count together, and the companion table |
| `consolidated_table.tsv` | the companion table, one row per sample and reference; `#` comment lines at the top carry the constraints |
| `consolidated.json` | every run that went in, the rows, the warnings, and the `constraints` block of §5.1 |

The window's "Open PDF printable version" adds `consolidated_report_light.pdf` to that folder, the
same report on white. It is not made if a results file has changed since the report was written.

When the runs name more than 20 references between them, the reference-by-run table of the PDF
becomes a name-group-by-run table: a cell is the group's leading reference in that run (§5.4),
with its accession and the number of references the group has there. A run that reports more
than 20 references has one row per name group in the PDF's companion table, and its histograms
are those of the leading references. `consolidated_table.tsv` and `consolidated.json` are never
summarised: they hold every reference of every run.

The table's columns, in order: `run_number`, `sample`, `run_id`, `results_folder`, `catalogue`,
`catalogue_version`, `reference`, `name`, `call`, `confidence_percent`, `reads`, `rpm`,
`breadth_fraction`, `identity_percent`, `below_species_demarcation`, `flags`,
`confirmation_required`. Every one is a field of the runs' own evidence records (§4), copied and
not recomputed. `confirmation_required` is `true` on every row.

- **No column compares, ranks or tests.** There is no p-value, no fold change between samples, no
  "positive" column and no performance figure, because none of those is something the runs
  measured. A dash in the reference-by-run table means no retained alignment in that run; the
  page says that this is not evidence that the virus is absent.
- **Each run in `consolidated.json`** has `run_number`, `run_id`, `sample`, `kind`,
  `results_folder`, `directory`, `results_json`, `results_sha256` (of that file as it was read),
  `catalogue` (id, version, class) and `read_shares`.
- **Runs that are not alike are named.** `warnings` lists, in words, when the runs searched
  different catalogues or versions, when some removed host reads and others did not, when
  thresholds differ, and when test runs are mixed with others. The same lines are on the first
  page, and a report with any `TEST` run is marked INCLUDES TEST RUNS.
- **Stopping.** A consolidation that is stopped part-way leaves no folder behind.

---

### 5.6 The summary table and the text report

Both show figures of the evidence records (§4) and compute nothing of their own. A test reads
the two tables below and compares every cell of a real run with the field it names.

**`<sample>_summary.tsv`** has three `#` comment lines (§5.1), then a header line, then one row
per evidence record in the order of `viruses`. Fields are separated by tabs. The columns, in
order:

<!-- contract:summary-columns -->
| Column | Field of the record | Written as |
| --- | --- | --- |
| `reference` | `reference` | text |
| `name` | `taxonomy.name` | text |
| `genus` | `taxonomy.genus` | text |
| `family` | `taxonomy.family` | text |
| `call` | `call` | text |
| `reads` | `reads.total` | number |
| `rpm` | `reads.rpm` | number |
| `breadth_fraction` | `coverage.breadth_fraction` | number |
| `depth_median` | `coverage.depth_median` | number |
| `identity_percent` | `identity.mean_percent` | number |
| `below_species_demarcation` | `identity.below_species_demarcation` | true or false |
| `evenness` | `evenness` | number |
| `dispersion` | `dispersion` | number |
| `confidence_percent` | `confidence_percent` | number |
| `tie_positions` | `consensus.tie_positions` | number |
| `confirmation_required` | `confirmation_required` | true or false |
| `flags` | `flags` | names joined by `;` |

A `number` is the figure of the results file with no further rounding. `true or false` is in
lower case. `flags` is empty when the record has none.

**The text report** is what `virusmapper run` prints at its end and what `virusmapper report RUN`
prints again from the results file. It is printed, not written to the folder. Its table has one
row per evidence record, or one row per name group for a run that reports more than 20 references
(§5.4). The columns, in order:

<!-- contract:text-report-columns -->
| Column | Field of the record | Shown as |
| --- | --- | --- |
| `ACCESSION` | `reference` | text |
| `CLOSEST REFERENCE` | `taxonomy.name` | text, 30 characters at most |
| `CALL` | `call` | text |
| `READS` | `reads.total` | number |
| `RPM` | `reads.rpm` | number |
| `BREADTH` | `coverage.breadth_fraction` | times 100, one decimal, then % |
| `IDENT` | `identity.mean_percent` | one decimal, then % |
| `CONF` | `confidence_percent` | one decimal |

So a breadth of `0.9971` is shown as `99.7%`, and an identity of `97.2` as `97.2%`. `IDENT` is
`n/a` when the record has no mean identity. `CONF` is the read-distribution score, not a
probability of infection.

---

## 6. What is deliberately not in v1

- **No field named `probability`.** The PVDP statistic is implemented as `confidence_percent`
  with `confidence_basis`, because the paper's own derivation shows it is an empirical logistic fit
  to twelve datasets measuring whether the hit distribution looks like a true positive — not a
  probability that the plant is infected. Written as "probability" it would be a claim that
  nothing supports; written as confidence, with its basis named and the paper cited, it is
  accurate.
- **Viroids and satellites** — `agent_class` and `molecule.topology` are in the schema so that
  adding them in v2 is data work, not a migration. v1 emits `"virus"` and refuses other values.
- **Vector-borne inference** — `vectors` is metadata, displayed and never used to classify.
- **Any AI-generated field** — none is written. If one is added, it is behind a feature flag, and
  every such field carries its source accession or computed output and a confidence.

## 7. What is not specified

1. **How the thesis test database was annotated.** The two scaling points of `CS` in §4.2 and
   all five parameter defaults were confirmed on 2026-12-30 against the group's own script,
   `outputTables.py` (§4.2). The reference database of the same folder is 37,019 sequences and 112,542,625 bases,
   built 27 April 2020, masked with DUST at window 64, level 20, linker 1 plus WindowMasker at
   defaults, covering 2,856 species across 137 genera of which 2,893 accessions are RefSeq. The
   folder holds no build script, so the curation criteria are not recorded anywhere.
   `virusmapper db build` therefore records its own criteria explicitly (§1.1) and inherits
   none. For the same reason that snapshot is treated as a **thesis test database**, never as an
   audited reference catalogue: `db import --thesis-test-db` stamps it
   `catalogue_class: thesis_test` (§1.2, ADR-019).
2. **Which instrument `regulatory.scheme` names for the potato viruses.** The README of the
   thesis version said its set was filtered to pathogens listed as a health risk. The sentence
   fits two instruments: the ICA list of regulated pests, and the seed certification tolerances
   that the PVDP paper cites (§1). No source says which one was meant, so `regulatory` is empty
   for those references.
3. **The accession list of v1.** The group's record gives the starting set for eastern
   Antioquia: PVS and PYVV at 100% of sampled *S. phureja* sprouts, then PLRV, PVY, PVX, PVV
   (Sierra Mejía et al. 2020), plus PMTV (PVDP 2021). **No accession in this document has been
   checked against NCBI.** `NC_001616.1` and `NC_011620.1` are carried over from the
   repository's own demo data. The accessions in the examples of this page are provisional
   until they are checked against NCBI's records.
