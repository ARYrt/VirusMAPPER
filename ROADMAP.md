# Does this bring value, and what is worth adding

Written as an annex to [`PROPOSAL.md`](PROPOSAL.md), for the same two readers.

Two questions, answered in that order: whether the tool is worth having at all,
and what would make it worth more. Nothing here claims sensitivity, specificity
or diagnostic performance, because nothing in this project has measured any of
those and nothing in it should imply otherwise.

---

## Part 1 — The honest case

### Where the value actually is

**It runs offline, on a lab computer.** This is the structural advantage and it
is not a small one. The most direct comparable tool, Viroscope (2025), is a
cloud service: data leaves the building, there is an account, and the service
decides what is in the database. VirusMAPPER runs on a machine in the lab,
against a database the lab chose, with no account and no upload. For a
result that may concern a regulated organism on a named grower's field,
that is a difference in kind, not in convenience. It is also the difference
that still holds on the day the internet is down, which is usually the day it
matters.

It is now a rule and not only an advantage: **the laboratory's sequence data
does not leave the laboratory's computers** (ADR-024). Nothing on this list may
break it.

**It produces consensus scaffolds, which the group's own pipeline does not.**
PVDP states plainly that it is not an assembly tool. VirusMAPPER reconstructs a
consensus genome for every reference it reports. So the two are complementary
rather than duplicative: PVDP answers "is it there", VirusMAPPER answers "is it
there, and here is the sequence". That sequence is what a submission to GenBank
is made of, what a phylogeny is built from, and what a confirmatory primer is
designed against. It is the main reason this is not a worse PVDP.

**The engine is now checked against a known answer.** It never was. Reads were
simulated from five complete genomes at a known 95 percent identity, and all
five reconstruct at 95.00 to 95.01 percent with zero tie positions. That run is
what exposed the minus-strand defect. Three samples with written-down expected
answers now ship with the tool and are asserted on every commit, on all three
operating systems. This does not tell you how the tool performs on real
material. It tells you the arithmetic is right, which is the thing that was
most in doubt and is the precondition for everything else.

**A result can be reproduced and audited.** Every run writes a manifest: which
binary ran and its checksum, which catalogue and its checksum, every threshold
and which were overridden, per-stage read counts, a checksum per output file,
written on failure as well as success. The old tool recorded neither the
database a result came from nor the thresholds that produced it. In two years,
when someone asks what a 2026 call was based on, there is an answer.

**It reports what it suppressed.** Every stage that drops, clips or down-weights
data raises a named flag that reaches the report. The audit found four stages
that discarded data with no record at all. A reader can now tell what the
pipeline left out, which is the difference between a result and a number.

### Where the value is not, or is overstated

**The April 2020 reference database is a thesis test database, and nobody knows
how it was curated.** 37,019 sequences, 112.5 million bases, built 27 April
2020. It was built for the thesis and, by the thesis author's account, was
exercised during that work against real laboratory NGS sequencing outputs; that
is a record of use, not a validation. No build script survives in the group's
own folder, so the criteria — which hosts, which taxa, what was done about
UNVERIFIED records, duplicates and segments — are not written down anywhere.
That is the largest single weakness in the project and no amount of engineering
fixes it. The tool now says so itself: imported with `virusmapper db import
--thesis-test-db`, the snapshot is stamped as a thesis test database and every
report run against it prints that above the result. `virusmapper db build` is
the answer: it records its own criteria explicitly rather than inheriting
undocumented ones. But until somebody builds a current catalogue and writes down
what went into it, a screening run is only as good as a six-year-old snapshot of
unknown provenance.

**There is no wet-lab validation, and the tool must not imply any.** No sample
of known infection status has been run through this. Everything verified so far
is simulated or arithmetic. The tool therefore says, on every record, in a field
that is always true, that an independent targeted assay is required — which is
what EPPO PM 7/151 asks for anyway, and would be true even after validation.
Nothing in the reports, the documentation or any presentation of this work
should state or suggest a detection rate, a false positive rate, or a limit of
detection. Those numbers do not exist.

**A tool only one person understands dies when that person leaves.** This is the
real risk in a lab whose work is mostly molecular. It is why the 111 tests, the
three walkthroughs and the decision records are not padding: they are the part
that lets somebody else pick it up. A clever program with no tests and no
documentation is a liability on a shared computer, and the thesis version was
close to one — a single 1,640-line file, no tests, no CI, distributed as a
Drive zip. If the group adopts this, the thing to insist on is that the tests
and the walkthroughs stay current, not that the features grow.

**"Confidence" is not a probability of infection.** It is worth repeating here
because it is the number people will quote. It measures whether the
*distribution of hits along the reference* looks like a true positive, fitted to
twelve datasets. A sample can score 100 and contain no virus — the
`demo_divergent` sample scores 100 and the reads are not PVY. The call, the
flags and the identity are what carry the meaning.

### The honest summary

The tool brings real value as **an offline, auditable, reference-guided
detection and consensus-building tool for a lab that already knows what it is
looking for** — and it is now, for the first time, arithmetically trustworthy
and documented well enough for someone other than its author to run. It does
not bring value as a validated diagnostic, and it will not until somebody runs
known material through it and a current database exists.

---

## Part 2 — What is worth adding, ranked

Ranked by value against effort, and grounded in what the audit and the paper
actually showed rather than in what sounds impressive. Effort is in days of
work, roughly.

### Tier 1 — High value, low effort. Do these first.

**1. Say what could not have been found.** *Half a day.*
A report lists what was detected. It does not say what was searched, so a reader
cannot tell that a virus absent from the catalogue is absent from the result by
construction. Adding one block — the catalogue id, its version, the number of
references, the families and genera it covers, and the sentence "a virus not in
this catalogue cannot be reported" — costs almost nothing and is the single
most honest improvement available. Everything else on this list assumes the
reader knows the boundary of the search; nothing currently tells them.

**2. Batch runs over many samples, with a cross-sample table.** *Two to three days.*
*Partly done, 30 December 2026:* `virusmapper consolidate` writes one PDF, one
table and one record over finished runs. Starting many samples with one command
is still to do.
A lab does not process one sample, it processes a season. `virusmapper batch`
over a directory or a sample sheet, writing one row per sample and one column
per virus, with the per-sample runs and manifests kept underneath. The engine
already does a single sample correctly, so this is orchestration and a table,
not new science. It is also the prerequisite for item 3. Highest practical
value on this list.

**3. Make `--host-db` easy to get.** *One to two days.*
Host subtraction is the biggest single improvement to a real run — faster, and
background that never reaches the virus database cannot produce a weak hit in
it — and almost nobody will use it, because right now it means finding
SolTub_3.0, downloading 800 MB and getting `makeblastdb` right. A
`virusmapper db host --assembly GCF_000226075.1` that fetches, masks and
indexes, with the download cached, turns the most valuable option in the tool
from a project into a command.

**4. A one-page report per sample.** *Two days.*
*Done, 30 December 2026, as a PDF and not as HTML:* every run writes
`<sample>_report.pdf` into its own folder (ADR-027).
The coverage plots exist but are optional and scattered. One self-contained HTML
file per sample — the table, a coverage plot per reported reference, the flags,
the thresholds, the manifest summary — is what a supervisor actually looks at
and what gets attached to an email. No new computation; it is a template over
`results.json`. Low effort, high perceived value, and it is the "multi-report
export" the original brief asked for.

### Tier 2 — High value, real work.

**5. Best-hit assignment and genus-level aggregation.** *Three to five days.*
*Seen for real on 30 December 2026:* the demo sample against a catalogue of
36,521 references gave a 56-page report, one row for every isolate the reads
aligned to. The reports now show such a list by name group, which makes it
readable and changes nothing about the counting. This item is the counting.
This is a genuine gap, not a feature, and it is demonstrable in one command. A
read currently contributes to the pileup of every reference it hits, up to 50
targets. Building a catalogue with the same PVY genome under two accessions and
running `demo_positive` against it gives:

```
ACCESSION   VIRUS                            CALL        READS        RPM  BREADTH
ISO_A.1     Potato virus Y isolate ISO_A.1   detected     2400   500000.0    99.7%
ISO_B.1     Potato virus Y isolate ISO_B.1   detected     2400   500000.0    99.7%
```

The same 2,400 reads are counted twice, two detections are reported where there
is one virus, and the RPM column sums to 1,000,000 across two rows from a single
virus — which is itself the giveaway, since RPM across all references cannot
honestly exceed the reads in the sample. Any real catalogue holds several
isolates per species, so this is not a contrived case. Mixed infections are the norm in potato, so the tool has to distinguish
*five isolates of one virus* from *five viruses*, and right now it cannot. The
fix is to assign each read to its best hit and report per genus as well as per
accession, with ties and near-ties flagged rather than hidden. Until this is
done, a co-infection report would be misleading, so this ranks above item 8.

**6. Segmented viruses handled as viruses, not as segments.** *Two to three days.*
PYVV is a segmented crinivirus and the demo catalogue carries one of its
segments. "Breadth 95 percent" against one segment of a three-segment genome is
not breadth of that virus, and the catalogue has a `segment` field that nothing
reads. Grouping segments under one virus, requiring evidence on more than one
before calling it, and saying which segments were present is correct behaviour
that the tool currently does not have. It matters for criniviruses,
nanoviruses and bipartite begomoviruses, which is to say for a real plant virus
catalogue.

**7. A database fetcher that pins and records a version.** *Three to five days.*
Already designed in [`NCBI_CLIENT.md`](NCBI_CLIENT.md) and not built, because
this container cannot reach NCBI. Throttled, cached, API-key aware, with the
query and the fetch date recorded in the catalogue so a rebuild is reproducible.
The value is not convenience — `db build` already works from a manual download —
it is that the query becomes part of the record instead of living in someone's
memory. Worth doing properly rather than quickly.

**12. Collapse reads without holding them all in memory.** *Three to five days.*
Found by the first benchmark measurements: the first stage keeps every distinct
read in a Python dictionary, and on a workload of mostly distinct reads that is
about 1.5 GB of memory for each gigabyte of FASTQ. A deep sample of mostly
distinct reads does not fit on a 16 GB bench computer. Sorting on disk, or
hashing reads into pieces that are collapsed one at a time, would bound the
memory. It has to give the same counts as today, read for read, and the
benchmark is how to show that it does and what it costs in time.

### Tier 3 — Valuable, but reframed from how it was proposed.

**8. Seed certification reporting — as a lot-level feature, not a sample-level one.** *Three days, after item 2.*
The tolerances the paper cites — below 5 percent for PVX, PVS, PLRV and PVY,
1 percent for PYVV — are **incidence across a seed lot**: the proportion of
plants infected. A single high-throughput sample measures nothing against them.
What the tool can honestly do, once item 2 exists, is take *n* samples from a
named lot and report the proportion positive with a confidence interval against
the tolerance. That is genuinely the number a grower acts on, and it is worth
building — but it has to be built with the sample size stated, because
distinguishing 1 percent incidence from zero needs a few hundred plants and a
report that implies otherwise would be worse than no report. This is a
statistics feature wearing a reporting feature's clothes, and it should not be
started before someone agrees the sampling design.

**9. Candidate confirmation targets — regions, not primers.** *Three days for regions; much more for primers.*
The standards require independent confirmation, and the consensus sequence is
already in hand, so pointing at where to confirm is natural. But primer design
is its own discipline — melting temperature, dimers, specificity against the
host genome and against near neighbours in the same genus — and a half-done
primer suggestion is worse than none, because somebody will order the
oligonucleotides. The defensible version is to export the consensus regions that
are well covered, conserved within the species and divergent from the nearest
other reference in the catalogue, labelled as *candidate target regions for
primer design*, and leave the design to Primer3 or to a person. If full primer
design is wanted later, it should wrap Primer3 rather than reimplement it.

**10. GenBank submission export.** *Two to three days.*
The consensus scaffolds are exactly what a submission is made of, and turning a
detection into a deposited sequence is how this work becomes citable. A feature
table plus the metadata `table2asn` wants is mostly a formatting job over data
the run already has. Ranked here rather than higher only because it serves
publication rather than diagnosis, and the group may do it by hand often enough
that it does not hurt.

### Tier 4 — The most valuable thing on this list, and it is not code.

**11. Run known material through it.** *Not an engineering task.*
A set of samples whose infection status is known by an independent assay —
including true negatives, which are the harder half to get — would turn every
"the arithmetic is correct" statement in Part 1 into something stronger, and
would let the thresholds be chosen from evidence instead of from judgement. It
would also be the only honest route to ever stating a detection rate. The group
plausibly has this material or can get it. Nothing on the list above is worth as
much as this, and nothing on it substitutes for it.

Note what it does *not* require: the three bundled samples already provide a
standing regression check against drift, which is a different job. This is about
validation, not regression.

### Deliberately not on the list

**Language-model summaries of results.** Detection stays deterministic. A
summary that can rephrase a finding is a summary that can misstate one, and in
a report that may concern a regulated organism that is not a risk worth taking
for a paragraph of prose. If it is ever added it stays optional, off by default,
clearly marked, and confined to wording — never to a call, a threshold or a
number.

**De novo assembly.** PVDP is explicitly not an assembly tool and neither is
this. Reference-guided consensus is the scope, and a tool that half-assembles is
a tool whose results nobody can interpret. If assembly is needed, use SPAdes and
feed the contigs in as a query.

**A rebuilt graphical interface.** The command line is the native interface and
the window is a convenience. Effort spent on the window is effort not spent on
items 1 to 6, and the window is not what makes the tool trustworthy.

**A hosted version for the laboratory.** A page on a personal website that
would have run the laboratory's samples was proposed and has been withdrawn,
because the laboratory's sequence data does not leave the laboratory's
computers. If the laboratory ever needs more computing than a
bench computer has, the only thing on offer is computing it would own itself,
on resources the university controls: [`LAB_CLOUD.md`](LAB_CLOUD.md), a
proposal with nothing built, which puts a workstation in the room ahead of any
cloud.

**Anything that states diagnostic performance** before item 11 exists.

### If only three things get done

Items **1**, **2** and **5**: say what could not have been found, process a
whole season in one command, and stop reporting five isolates of one virus as
five viruses. Those three change what the tool can honestly be used for. The
rest make it nicer.
