# VirusMAPPER 2.0 — Data Contract (Phase 2)

**Status:** draft for review. **Date:** 2026-12-30. **Branch:** `dev`.

This document locks the schemas that Phase 3 will implement: the reference catalogue, the
alignment hits, the QC flags, the per-virus evidence record, and `run_manifest.json`. No pipeline
code has been changed. The existing report output is untouched; the schemas below describe the
*new* machine-readable outputs that will be written alongside it.

Settled scope for v1, per the intake form: **potato and Solanaceae first, Colombia-focused**;
viroids and satellites deferred to v2 but their fields are reserved now so the schema does not
have to break later; **RefSeq plus curated GenBank**, weak hits flagged rather than dropped;
**local CPU** with an optional GPU path; a **modular database build script** rather than a
bundled database.

## Conventions

- All schemas are JSON Schema draft 2020-12. Files are UTF-8, LF, and JSON Lines where a stream
  of records is written.
- Every coordinate is **1-based inclusive**, matching SAM and BLAST. Any 0-based internal value
  is converted at the boundary and never written to a file.
- Every checksum is `sha256:<hex>`.
- Every timestamp is RFC 3339 with an explicit offset.
- `null` means "not determined". It never means zero.
- **Fields marked `PROVISIONAL`** are reserved with a name and a type but **no implementation and
  no default**, and the tool must refuse to emit them rather than guess.

**Revision 3 (2026-12-30): the statistics are closed.** The paper defined the evidence statistics in
full; the two scaling details and the parameter defaults it leaves open have since been confirmed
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

---

## 1. Reference catalogue

Replaces `Databases/database_viral.tsv`, whose 13 unnamed columns carry full genomes inline, no
version, no checksum, no topology and no way to tell a demo slice from a real reference
(`docs/project/AUDIT_REPORT.md` §3.1). Sequences move to a FASTA next to the catalogue; the catalogue carries
metadata only.

```jsonc
// reference_catalogue.schema.json — one record per reference sequence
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

One JSON Lines record per retained alignment, written before any aggregation. This is the first
artefact in VirusMAPPER's history from which a result can be recomputed.

```jsonc
{
  "query_id": "SEQ_1",
  "query_multiplicity": 12,          // collapsed copies; reverse-complement canonical, per PVDP §2.3
  "query_length": 150,
  "query_mean_phred": 36.2,
  "query_min_phred": 11,             // per-base minimum, which the old mean-only filter never saw
  "reference": "NC_001616.1",
  "flag": 0,                         // raw SAM FLAG, kept whole; filtering is flag & 0x100 / 0x800
  "ref_start": 1,                    // 1-based, leftmost aligned reference base
  "ref_end": 150,
  "cigar": "150M",                   // required, never discarded
  "strand": "+",
  "mapq": 60,
  "identity_percent": 99.3,          // from the alignment, not from case in a consensus string
  "aligned_length": 150,
  "mismatches": 1,
  "gap_opens": 0,
  "evalue": 1.2e-70,                 // null for aligners that do not report one
  "bitscore": 271.0,
  "aligner": "magicblast"
}
```

Changes this forces, all from `docs/project/AUDIT_REPORT.md` §3.1: the CIGAR is retained and the pileup is
built from it; the FLAG is kept as an integer and tested bitwise instead of compared to the string
`"256"`; per-base quality is available, so the mean-Phred-over-30 cut is no longer the only filter;
and no per-read `blastn` subprocess is needed to recover the alignment, because the alignment is
already here.

---

## 3. QC flags

A closed vocabulary. Every flag carries a stage, a severity and a count, and **every flag that
suppresses or down-weights data must appear in the report**. The audit found four places where
data was dropped with no record at all: single-read references (`sam.py:132`), reads overlapping
the reference 3' end (`sam.py:178`), ties in the majority vote (`sam.py:283`), and the
`"256"` string comparison letting combined flags through (`sam.py:41`).

| Flag | Stage | Severity | Meaning |
| --- | --- | --- | --- |
| `input_ambiguous_bases` | input | info | IUPAC codes beyond N present; count reported, never a crash |
| `input_quality_low` | input | warn | fraction of bases below the per-base floor |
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
| `ref_circular_wrap` | call | info | alignments wrapped across the origin |
| `secondary_alignments_excluded` | filter | info | count excluded by `flag & 0x100` |
| `supplementary_alignments_excluded` | filter | info | count excluded by `flag & 0x800` |
| `threshold_overridden` | config | **warn** | a user threshold replaced a default; the values are recorded |
| `db_stale` | config | warn | catalogue older than the staleness window |
| `ncbi_throttled` | fetch | info | requests delayed by the rate limiter |
| `ncbi_retried` | fetch | warn | retries performed, with the status codes |

`threshold_overridden` is the machine-readable half of the custom-threshold warning requested in
the intake form: the CLI warns before running, and the flag makes the override visible on the
report afterwards, so a result produced with non-default thresholds cannot be mistaken for a
default one.

---

## 4. Per-virus evidence record

The replacement for `COVERAGE_FRACTION = 0.1`. A reference is **reported** whenever it has any
retained hit; the thresholds decide its `call`, they never decide whether it is visible. That is
the "flag weak hits instead of silent drop" default from the intake form.

```jsonc
{
  "reference": "NC_001616.1",
  "taxonomy": { "name": "Potato virus Y", "genus": "Potyvirus", "family": "Potyviridae",
                "ictv_species": "Potyvirus yituberosi", "ictv_msl": "MSL41" },
  "source": {                        // what the REFERENCE's record states; never the sample. See 4.5
    "host": "Solanum tuberosum", "country": "Colombia", "segment": null
  },
  "reads": { "unique": 418, "total": 5120, "rpm": 1678.0 },
  "coverage": {
    "breadth_fraction": 0.87,        // covered positions / reference length
    "depth_mean": 14.2,
    "depth_median": 12,
    "depth_max": 96,
    "uncovered_positions": 1262
  },
  "identity": {
    "mean_percent": 98.2,            // mean over alignments; NOT the old "Avg. Identity"
    "median_percent": 98.6,
    "basis": "alignment"             // states what it is measured over <- fixes AUDIT §3.1
  },
  "evalue": { "median": 2.6e-43, "best": 1.1e-70 },
  "evenness": 0.97,                  // Shannon index over 100 position bins / ln(100); see 4.2
  "dispersion": 6.74,                // agreement of the cumulative-sum vector with uniform; see 4.2
  "position_bins": [3, 5, 4, 4, …],  // exactly 100 integers: the cᵢ of 4.2. Sums to reads.unique. See 4.5
  "confidence_percent": 100.0,       // empirical logistic in (E, D); see 4.2. NOT P(infection)
  "confidence_basis": "pvdp-2021-logistic",   // names the fit, so the figure is never read as a probability
  "consensus": {
    "length": 8442,
    "called_positions": 8442,        // MUST equal reference length; a tie emits a code, never a gap
    "ambiguous_positions": 1262,
    "tie_positions": 3,
    "sha256": "sha256:…"
  },
  "call": "detected",                // detected | weak | below_threshold
  "call_reasons": ["breadth>=0.5", "depth_median>=10", "rpm>=10"],
  "flags": ["ref_tie_position"],
  "confirmation_required": true      // always true; HTS detection does not establish causality
}
```

Two invariants the audit's worst defect makes necessary. `consensus.called_positions` **must**
equal the reference length: the current code appends nothing on a two-way tie, so `codes` shortens
and `ScaffoldCoder.translate` pairs every later base with the wrong reference base, frame-shifting
the rest of the consensus. And `coverage.breadth_fraction` is computed from the reference length,
never from the length of the call list, which today silently overstates breadth whenever a tie has
occurred.

`confirmation_required` is fixed `true` and is rendered on every report. EPPO PM 7/151 and
VALITEST D2.2 both hold that HTS detection must be confirmed by an independent targeted assay; a
field that cannot be switched off is the cheapest way to keep the tool honest.

### 4.1 Default thresholds

Defaults, not science. Every one is a CLI argument, and overriding any of them raises
`threshold_overridden` and prints a warning before the run starts.

| Parameter | Default | Note |
| --- | --- | --- |
| `--min-breadth` | 0.50 | was an unqualified 0.10, with nothing else |
| `--min-depth-median` | 10 | did not exist |
| `--min-reads` | 10 | did not exist |
| `--min-identity` | 90.0 | did not exist |
| `--max-evalue` | 1e-10 | did not exist |
| `--min-base-phred` | 20 | replaces the mean-Phred-over-30 cut |
| `--weak-breadth` | 0.10 | at or above this, below `--min-breadth` → `call: "weak"` |
| `--min-confidence` | 50.0 | PVDP's `-probability` default, applied |
| `--min-rpm` | 0.1 | PVDP's `-RPM` default, which PVDP parses and never applies |
| `--min-evenness` | 0.5 | PVDP's `-eveness` default, which PVDP parses and never applies |
| `--species-demarcation` | 90.0 | below this, a hit is a divergent virus in the genus |

Everything between `--weak-breadth` and `--min-breadth` is reported as `weak` with its reasons,
which is where the old tool's silent false positives lived.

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
default here, to keep a run comparable with the published results. It remains settable, and a
shorter template is the more sensitive choice against a divergent target.

### 4.3 Alignment parameters adopted from the paper

PVDP's calibration is directly usable and is adopted as the default for the BLAST backend:
**dc-megablast**, `template_type` coding/optimal, `template_length` 18–21 nt. The paper measured
that 10% of simulated reads are still detected at **68.9%** identity under dc-megablast against
**84.1%** under megablast, which is why `--max-evalue` and `--min-identity` must not be tightened
past the point that discards divergent isolates. These are cited measurements from the paper on
simulated data, not VirusMAPPER measurements, and are labelled as such wherever they appear.

### 4.4 The `run` block of `<sample>_results.json`

`<sample>_results.json` holds `run`, `catalogue` (§1.2), `thresholds` (§4.1), `viruses` (the
records of this section), `flags` (§3), `confirmation_required`, `constraints` (§5.1) and
`outputs`. The `run` block says which run this is and where its reads went:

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
  "aligner": "dc-megablast",
  "host_subtraction": null           // null, or the manifest's host_database record (§5)
}
```

`reads_aligned` counts **reads, not alignments**. It is the sum of the multiplicities of the
distinct non-redundant sequences that have at least one retained alignment (§2). A sequence that
aligned to five references is counted once, for as many reads as were collapsed into it. Summing
`reads.total` over the evidence records counts that sequence five times, so that sum can be
larger than `reads_aligned`, and larger than `total_reads`; `reads_aligned` cannot.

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

```jsonc
{
  "manifest_version": "1.2",                 // 1.1 added `constraints` and the catalogue class;
                                             // 1.2 added `results_folder`, `resources` and `report_pdf`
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
  "virusmapper": { "version": "2.0.0", "git_commit": "…", "interface": "cli" },
  "platform": { "os": "Windows-11", "arch": "x86_64", "python": "3.12.7", "cpu_count": 8, "gpu_used": false },
  "external_tools": [                        // resolved paths and real --version output
    { "name": "magicblast", "version": "1.7.0", "path": "…", "sha256": "sha256:…" },
    { "name": "blastn", "version": "2.16.0+", "path": "…", "sha256": "sha256:…" }
  ],
  "catalogue": { "catalogue_id": "vm-solanaceae-co", "version": "2026.12.0",
                 "catalogue_class": "custom",   // custom | demo | thesis_test | legacy_table; see 1.2
                 "catalogue_sha256": "sha256:…", "sequence_sha256": "sha256:…",
                 "ictv_msl": "MSL41" },
  "catalogue_mask": "none",                  // none | used | not in the index | not used by magicblast
  "host_database": null,                     // null, or: path, name, files[{name,bytes,sha256}], parameters
                                             // {task, min_identity_percent, min_query_coverage_percent, max_evalue},
                                             // sequences_removed/kept, reads_removed/kept
  "inputs": [ { "role": "R1", "path": "…", "bytes": 0, "sha256": "sha256:…", "reads": 0 } ],
  "parameters": { "resolved": {}, "overridden": [], "defaults_version": "1.0" },
  "stages": [                                // one entry per stage, with what it dropped
    { "name": "dedup", "started_at": "…", "duration_s": 25.6,
      "in": 1000000, "out": 417828, "dropped": 0, "flags": ["dedup_strand_collapsed"] }
  ],
  "ncbi": { "requests": 0, "cache_hits": 0, "throttle_waits_s": 0.0, "retries": [], "api_key_used": false },
  "outputs": [ { "path": "…_summary.tsv", "kind": "summary_tsv", "sha256": "sha256:…" } ],
                                             // kinds: summary_tsv, results_json, hits_jsonl,
                                             // consensus_fasta, report_pdf
  "report_pdf": { "written": true, "name": "plot_7_report.pdf", "seconds": 0.012,
                  "summarised": false },     // see 5.4
  "flags": [],
  "resources": {                             // what the run asked for and what it took; see 5.3
    "threads_requested": 8,                  // the --threads value; null when none was given
    "threads_shared": "by query",            // the virus search: one processor | by query | by database
    "threads_shared_host": null,             // the host step, the same words; null when there was none
    "peak_memory_mb": { "virusmapper": 412.6, "search_programs": null }   // null: not determined
  },
  "error": null,
  "constraints": { }                         // what the tool may and may not claim; see 5.1
}
```

**Version 1.2 is additive.** Every key a 1.1 manifest had is still there, with the same meaning,
so a reader written for 1.1 or 1.0 still works. A manifest of either earlier version has no
`results_folder`, no `resources` and no `report_pdf`; a reader must treat all three as optional.

`stages` holds one entry per stage that ran, in order: `dedup`, `host` (only with a host
database), `search`, `consensus` and `report`. `virusmapper/core/stages.py` gives each key the
name a person sees: Read and collapse, Remove host reads, Search, Score, Write the report. The
`report` stage is the writing of the results files; the PDF is timed apart, in `report_pdf`,
because it is written after the manifest it prints.

Nothing here is cosmetic. Pinning the tool versions, the catalogue version and checksum, the ICTV
MSL, the resolved parameters and which of them were overridden is what makes a result
reproducible — and it is exactly the per-step record EPPO PM 7/151 expects a report to carry. It is also the thing the current tool cannot produce at all: today a result records neither
which database it came from nor which thresholds produced it.

### 5.1 The `constraints` block, and where the same statements appear

What the tool may and may not claim is data, not prose. `virusmapper/core/constraints.py` is the
only place the wording lives (ADR-018), and the block below is written into both
`run_manifest.json` and `<sample>_results.json`:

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
  "no_performance_claim": "No sensitivity, specificity, false positive rate, limit of detection or accuracy figure is stated …"
}
```

The same statements travel with every other output, so that a file separated from its results
folder still says what it is:

| Output | Carries |
| --- | --- |
| text report | the scope notice above the table; the catalogue's id, version and class; the four paragraphs at the foot |
| `<sample>_summary.tsv` | three `#` comment lines ahead of the header; columns `below_species_demarcation` and `confirmation_required` |
| `<sample>_consensus.fasta` | each header: `reads= rpm= breadth= identity= confidence_read_distribution= call= below_species_demarcation=` then `screening-not-diagnostic confirm-by-independent-assay-EPPO-PM-7/151 no-validation-no-performance-metrics` |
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
    <sample>_results.json      the run block (4.4), the evidence records (4) and the constraints (5.1)
    <sample>_summary.tsv       one row per reported reference
    <sample>_hits.jsonl        one record per retained alignment (2)
    <sample>_hits.tsv          the search program's own table (dc-megablast; <sample>.sam for magicblast)
    <sample>_consensus.fasta   only when a reference is called detected or weak
    run_manifest.json          this section; written on a failed run too
```

for example `results-TEST-demo_positive_R1-virusmapper_demo-20261230-094501-a1b2c3`. The name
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
- **Its own entry is not on its own last page.** That page lists the run's files with their
  checksums, read from the manifest as it was before the PDF existed.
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
- **A long list is shown by name group.** A read is counted for every reference it aligns to, up
  to 50 of them, so a catalogue with many records of one virus reports many of them for the same
  reads: one virus can come back as several hundred references. When a run reports more than 20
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

## 6. What is deliberately not in v1

- **No field named `probability`.** The PVDP statistic is implemented as `confidence_percent`
  with `confidence_basis`, because the paper's own derivation shows it is an empirical logistic fit
  to twelve datasets measuring whether the hit distribution looks like a true positive — not a
  probability that the plant is infected. Emitting it as "probability" would be the unverified
  claim the brief forbids; emitting it as confidence, with its basis named and the paper cited, is
  accurate.
- **Viroids and satellites** — `agent_class` and `molecule.topology` are in the schema so that
  adding them in v2 is data work, not a migration. v1 emits `"virus"` and refuses other values.
- **Vector-borne inference** — `vectors` is metadata, displayed and never used to classify.
- **Any AI-generated field** — deferred to Phase 3 behind a feature flag. When it arrives, every
  such field carries its source accession or computed output and a confidence, per the brief.

## 7. Open items

1. ~~`outputTables.py`, for the two `CS` scaling points in §4.2 and the three missing parameter
   defaults.~~ **Closed 2026-12-30.** Both scaling points and all
   five defaults were confirmed against the group's own script. See §4.2.
   Still unknown from that folder: **how the reference database was annotated.** It is 37,019
   sequences and 112,542,625 bases, built 27 April 2020, masked with DUST at window 64, level 20,
   linker 1 plus WindowMasker at defaults, covering 2,856 species across 137 genera of which 2,893
   accessions are RefSeq — but no build script was in the folder, so the curation criteria are not
   recorded anywhere. `virusmapper db build` therefore records its own criteria explicitly
   (§1.1) rather than inheriting undocumented ones. For the same reason that snapshot is
   treated as a **thesis test database**, never as an audited reference catalogue: `db import
   --thesis-test-db` stamps it `catalogue_class: thesis_test` (§1.2, ADR-019).
2. Which instrument the README's "health risk" sentence meant — the ICA regulated-pest list or
   the seed certification tolerances the paper cites.
3. The v1 accession list itself. The group's record gives the starting set for eastern Antioquia —
   PVS and PYVV at 100% of sampled *S. phureja* sprouts, then PLRV, PVY, PVX, PVV (Sierra Mejía et
   al. 2020), plus PMTV (PVDP 2021). **No accession in this document has been verified against
   NCBI**, because this environment cannot reach `eutils.ncbi.nlm.nih.gov`; `NC_001616.1` and
   `NC_011620.1` are carried over from the repository's own demo data.
