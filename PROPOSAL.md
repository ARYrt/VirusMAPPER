# VirusMAPPER 2.0 — proposal

**For:** Pablo Gutiérrez and Mauricio Marín.
**From:** Ary Rivillas. **Date:** 2026-12-30.
**Asking for:** your reading, and your answers under
[What is being asked](#what-is-being-asked).

**Where this stands.** Since 30 December 2026 the rework described here is on
`master`, the repository's main branch, as development version `2.0.0.dev0`. It
was put there on its author's own decision, as the part of the work that is his
own code. **That step does not mean you have reviewed or endorsed it**, and the
README and the project page say so in those words. Nothing has been released:
no installer has been published and no version has been tagged. The thesis
version is kept unchanged on the branch `thesis-v1.0`. Three things are not on
`master` in any form and will not be without your answer: a licence file,
anything taken from PVDP, and computing for the laboratory beyond the installed
tool.

---

## What this is

VirusMAPPER was written as a thesis project: one Python file and a Tkinter
window, run from a folder downloaded from Google Drive, against a viral database
last updated in June 2020. It works, and it did what the thesis needed. It is
not something a laboratory can rely on, install on a bench computer, or cite the
output of two years from now.

This proposes turning it into a standalone program the laboratory can install
and use: a command-line tool with an optional window, installable on Windows,
Linux and macOS, that records exactly how every result was produced.

The work is done in five phases with your approval between them. Phases 1 to 4
are complete on `dev`. This document is the gate before anything is promoted.

**What it is, stated once so that nothing below can be read past it.**
VirusMAPPER is a **screening and triage tool, not a diagnostic.** It reports
that reads align to a reference; it does not report that a plant is infected.
It has had **no wet-lab validation**, and it states no sensitivity, no false
positive rate and no limit of detection, because none has been measured. Every
record it reports requires confirmation by an independent targeted assay, as
EPPO PM 7/151 asks. Those statements are printed by the tool itself, in every
report and every output file, from one module — they are not a paragraph in a
document that the outputs can drift away from.

## Why it needed more than tidying

A full audit is in [`AUDIT_REPORT.md`](AUDIT_REPORT.md). The short version is
that five defects changed the numbers the tool reported, and none of them were
visible from the interface.

1. **Reads were collapsed against their plain complement, not their reverse
   complement.** The complement of a read is a different molecule. Reads from
   opposite strands of the same locus therefore never collapsed together, so
   every read count and every depth the tool printed was wrong in a
   strand-dependent way. PVDP does this correctly — your paper's §2.3 keys a
   read by the lexicographically first of the sequence and its *reverse*
   complement — so VirusMAPPER had diverged from your own published method.
2. **A tie in the consensus vote deleted a genome position.** The code appended
   a base only when one candidate strictly beat all others, or when all were
   exactly equal. A two-way tie matched neither case, so nothing was appended,
   the list of calls became shorter than the genome, and every base after the
   tie was paired with the wrong reference base. One tie frame-shifted the rest
   of the consensus.
3. **Breadth of coverage was computed from that shortened list**, so it was
   overstated whenever a tie had occurred — and breadth was the only thing
   deciding what got reported.
4. **Alignment gaps shifted the reference coordinate frame.** The CIGAR string
   was discarded entirely and gaps advanced both the reference and the query, so
   a single insertion displaced everything downstream.
5. **Detection rested on a single unqualified number**: more than 10% of the
   reference covered, with no minimum depth, no read floor, no identity floor
   and no E-value floor. Ten percent of a potyvirus genome drawn from conserved
   regions is a plausible false positive, and nothing in the output would have
   told you.

Separately, the whole pipeline ran inside the Tkinter callback — both worker
threads were written as `Thread(target=f())`, where the parentheses call the
function immediately and hand the thread nothing to do — which is why the window
froze and why a run took as long as it did. And the tool wrote its results
inside its own install directory, which means it could never have been shipped
as an installer at all.

## What has been built

All of it on `master` and `dev`, with the thesis version kept unchanged on the
branch `thesis-v1.0`.

**The command line is now the interface.** `virusmapper run`, with every
threshold as a documented argument. The window still opens with
`python VirusMAPPER.py`, but it is now a front end over the same engine, running
on a real worker thread. The engine imports no UI toolkit at all, which is what
makes it testable.

**The defects above are fixed**, each with a test that names it. Ties resolve to
an IUPAC ambiguity code and are counted; the consensus is always exactly the
reference length; breadth comes from the reference length; the pileup is built
from the CIGAR or from the aligned sequences BLAST reports; and the SAM FLAG is
tested bitwise instead of compared to the string `"256"`, which had been letting
every secondary and supplementary alignment into the pileup.

**Detection is now evidence, not a gate.** Anything with a retained alignment is
reported. The thresholds — breadth, median depth, read count, identity, E-value,
confidence — decide whether it is called `detected`, `weak` or
`below_threshold`. They never decide whether you see it. A user may set their own
thresholds, but the tool warns before the run and marks the override on the
report, so a tuned result cannot be mistaken for a default one.

**The search is now dc-megablast**, with the parameters your paper calibrated:
`template_type coding/optimal`, template length 21 nt to match your own
`virusBLAST`, which still recovers ten percent of simulated reads at 68.9%
identity where plain megablast needs 84.1%. Magic-BLAST remains available as an
option but is no longer required.

**Every run writes `run_manifest.json`** — the tool versions and their
checksums, the catalogue version and its checksum, every parameter and which
were overridden, per-stage read counts, and a checksum for every output file. It
is written when a run fails as well as when it succeeds. This is the part that
makes a result from today still defensible in two years, and it is the thing the
old tool could not do at all: a result recorded neither the database it came
from nor the thresholds that produced it.

**Everything the pipeline drops is now counted and reported.** The old code
silently discarded references with one read, reads overlapping the 3' end, and
tie positions. Each of those is now a flag on the report.

The test suite was replaced. The previous one was written to prove the Phase 1
refactor changed nothing, so several of its tests asserted the defects above —
`test_complement_does_not_reverse` is the clearest. The new suite argues for
correct biology instead: more than two hundred tests, including end-to-end runs
over all three bundled test samples, and they pass on Windows, Linux and macOS.

**It is now an installable program.** Portable bundles for Windows, Linux and
macOS, each carrying the Python runtime, the tool, the test files and the BLAST+
binaries, so there is nothing to install first — BLAST+ is in the public domain,
which is what makes that possible. There is no code-signing certificate, so each
bundle is unsigned and each of the three walkthroughs documents exactly what
that operating system shows the user and what to check instead. A SHA-256 is
published beside every archive.

**There are test files, and they argue for themselves.** Three samples ship with
every download, generated from the five reference genomes by your group's own
read simulator — Ary's `Reads-Simulator`, folded in — with a fixed seed, so they
can be rebuilt byte-for-byte and CI fails if they drift. PVY and PVX at 97%
identity, which must both be detected and must not drag the other three
references in with them. A synthetic non-viral sample, which must report
nothing. And PVY at 85% identity, below the species demarcation, which must come
back as a divergent virus in the genus and never as PVY. Each expected answer is
written down and asserted.

Writing that third sample is what found that **the identity floor was in the
threshold table and on the command line and was never applied to the call**, so
a sample simulated at 85% identity to PVY was being reported as "Potato virus Y,
detected". That is now fixed, and a hit below the demarcation raises a flag that
reaches the text report rather than sitting in the JSON where nobody looks.

**Anyone can build their own database, and that is the supported path.**
`virusmapper db build` takes GenBank flat files or FASTA that are already on
disk — what NCBI's "Send to: File" button gives you, or the group's own
isolates — and writes a catalogue with provenance, optionally masked with
DustMasker and WindowMasker using your parameters. A small table supplies what a
FASTA header cannot say, such as that a genome is circular. `virusmapper db
import` adopts a database that already exists, a thesis-format table or a BLAST
database, so nobody has to start again. No network access and no API key: a
database build that needs a live API fails on the day the internet is down,
which on a lab machine is the day it is needed.

**The April 2020 database is labelled for what it is: a thesis test database.**
The group's snapshot — 37,019 sequences, 112.5 million bases, built 27 April
2020 — was built for the thesis and, by Ary's account, was exercised during that
work against real laboratory sequencing outputs. That is a record of how it was
used, not a validation. How it was curated is not written down anywhere and no
build script survives, so the tool does not present it as an audited reference
catalogue: imported, it is stamped as a thesis test database, and every report
run against it says so above the result.

This folds in Ary's `Genbank-Info-Extractor`, which turns out to be where the
repository's `database_viral.tsv` came from — its output columns are exactly the
13 the loader expects, in order. It is rewritten rather than copied, because it
has a defect that silently attaches metadata to the wrong accession: it builds
parallel lists and zips them at the end, so a record with a second `/host`
qualifier outside the `source` feature shifts every later record by one. It also
reads the taxonomic lineage two lines deep, which loses the genus; leaves a
leading space on every family value in the shipped table; counts GC on lowercase
bases only; and appends to its output, so running it twice doubles the database.
All five are now covered by tests. The rewrite also records **topology**, which
the old table had no column for — circular genomes were all being treated as
linear, which truncates their coverage at both ends.

## The engine has been checked against a known answer

This is the part worth dwelling on, because the tool had never been tested this
way before.

Ary's own read simulator (`ARYrt/Reads-Simulator`) generates Illumina-like
paired reads from a FASTA file at a chosen identity. Pointed at the five
complete genomes it ships — PVY, PVS, PLRV, PVX and PYVV — it was asked for
3,000 pairs per genome at **95% identity**, and VirusMAPPER was asked to
reconstruct them.

The first attempt returned consensus identities of 40 to 80 percent and 1,037
spurious tie positions. That was a defect in the *new* code, not the old: for a
reverse-strand hit BLAST reports `sstart > send` and writes both aligned
sequences in the query's orientation, so the query base has to be complemented
before it is placed on the reference. It was not being complemented, so every
base from a reverse-strand read was painted as its own complement — about half
of a paired library.

With that fixed, the five genomes reconstruct at **95.00, 95.01, 95.01, 95.00
and 94.99 percent** identity, with **zero** tie positions, in 3.5 seconds for
30,000 reads. That is the simulated value, recovered.

This is a test against simulated data, and it is reported as exactly that. It
says the engine reconstructs a genome it was given correctly; it says nothing
about sensitivity or specificity on real samples, and no such claim is made
anywhere. What it does establish is that there is now a way to detect this class
of error at all — the previous code had no test that could have caught either
the strand bug or the tie bug, and its test suite asserted the tie bug as
correct behaviour.

## What is deliberately not here

**No PVDP code, and no `LICENSE` file yet.** The detection statistics are
reimplemented from the published paper with the paper cited in the source.
Nothing was copied. The pipeline's scripts have since been read, in the group's
own Drive copies, only to settle the constants the paper prints ambiguously;
reading them changed nothing that had been implemented. VirusMAPPER's own code
is intended to be open source under the MIT licence, as its source has declared
since 2020, and the README says which parts are its own, which are
reimplemented from your paper, and that nothing is taken from the pipeline. The
licence file itself waits on one answer from you, in "What is being asked"
below. The questions about PVDP are in
[`PVDP_REVIEW_QUESTIONS.md`](PVDP_REVIEW_QUESTIONS.md).

**No hosted version for the laboratory outside the institution.** The
laboratory's sequence data does not leave the laboratory's computers. That is a
rule of this project and not a question for you. An earlier draft of this
proposal offered to run the laboratory's samples from a page on Ary's own
website; that offer has been withdrawn and nothing of it was built.

**No artificial intelligence of any kind, and no machine-learned model.**
Detection is deterministic: alignment, counting, and the published statistics.
The one place a learned policy was considered — adaptively prioritising NCBI
queries under a request budget — is better solved by a throttled client with a
cache, because a rebuild of the reference database must produce the same
database from the same queries, and a learned policy would make that
irreproducible. The reasoning is recorded as ADR-007 in
[`DECISIONS.md`](DECISIONS.md). If any language-model feature is ever added it
will be a flag that is off by default, and it will never touch a detection call.

**No claim of accuracy, sensitivity or diagnostic validity.** None has been
measured and none is asserted anywhere in the code, the report or these
documents. EPPO PM 7/151 and the VALITEST guidelines both require validation
against reference control material before a pipeline can be called a diagnostic
test, and that is wet-lab work, not a software release. Every report states that
HTS detection does not establish causality and must be confirmed by an
independent targeted assay.

## Two things found along the way

**The README's phytosanitary claim does not hold.** It says the reference set
was filtered to pathogens "listed as a possible health risk according to the
country's authorities". Checking Resolución ICA 3593 of 2015 as amended, none of
PVY, PVX, PVS, PVV, PLRV, PYVV or PMTV appears in any of its three categories —
what it lists as absent quarantine pests is Potato spindle tuber viroid, Potato
virus T and Potato yellow dwarf virus. The PVDP paper instead cites the **seed
certification tolerances** (below 5% for PVX, PVS, PLRV and PVY; 1% for PYVV),
which is almost certainly what was meant. If so the sentence should say so, since
a certification tolerance is not a quarantine listing. Which instrument did you
intend?

**The score is reported as a read-distribution score, not a probability.** Your
paper's §2.4 gives the derivation: an empirical logistic in coverage evenness
and dispersion, fitted to twelve datasets. So a value of 100 means the logistic
saturated because the reads were spread evenly, not that infection is certain.
The field is named `confidence_percent`, every output describes it as a
read-distribution score, and the report never prints it without the call, the
identity and the flags on the same row. The third test sample is why: reads
simulated at 85% identity to PVY cover the PVY genome perfectly evenly, the
score is 100, and the virus is not PVY. The two details of the formula that are
ambiguous as printed — the scale of the cumulative-sum vector, and whether N is
the dataset's reads or the hits for that reference — have been settled against
`selectionOfPositives.py`.

## What is being asked

1. **Read the audit and this proposal, and say whether the direction is right.**
2. **Say whose name goes on the copyright line.** VirusMAPPER's own code is
   intended to be open source under the MIT licence. That is not new: the
   thesis version's source has declared `__license__ = "MIT"` since 2020. What
   is not settled is who holds the copyright, and a licence file has to name
   someone. The evidence, as the sources themselves state it:
   - VirusMAPPER's thesis source gives `__author__ = "Ary Rivillas"` and
     `__copyright__ = "Copyright 2020, Biotecnologia Microbiana Research Group,
     Universidad Nacional de Colombia - Sede Medellín"`, and credits Pablo
     Gutierrez, Mauricio Marin, Yuliana Gallo, Daniel Tejada, Andrea Restrepo
     and Susana Giraldo.
   - PVDP's `LICENSE.txt`, in the group's own copies, reads "Copyright (c) 2020
     Universidad Nacional de Colombia sede Medellín" and "Universidad CES".

   **Does the copyright in the thesis code sit with Ary, with the university,
   or with both, and how should the line read?** No `LICENSE` file is added
   until you answer, because a wrong name on a licence is worse than a short
   wait, and until it is added no licence is formally granted. Nothing taken
   from PVDP is included, and none will be without your approval; those
   questions are separate and are in
   [`PVDP_REVIEW_QUESTIONS.md`](PVDP_REVIEW_QUESTIONS.md) §1.
3. **Settle the phytosanitary question** — which instrument the README's "health
   risk" sentence meant, the ICA regulated-pest list or the seed certification
   tolerances your paper cites. The dispersion scaling is no longer a question:
   it has been settled against `selectionOfPositives.py`, and both readings this
   implementation had already chosen from the paper turned out to be the ones
   your script uses. Details, including one erratum in the published paper and
   one observation about three thresholds PVDP parses but never applies, are in
   [`PVDP_REVIEW_QUESTIONS.md`](PVDP_REVIEW_QUESTIONS.md) §3.
4. **Say whether there should be a release.** The code is already on `master`
   as a development version, on its author's decision; see the note at the top.
   What has not happened is a release: a tagged version with installers for the
   three systems. Installers are redistribution, so a release cannot be
   published before item 2 is answered. The model for getting there is `dev`
   for development, a `qa` branch where the installers are built and tested on
   all three systems, and `master` as the release branch, with branch rules and
   a required reviewer on the promotion workflow so that it does not rely on
   anyone remembering ([`docs/release-gate.md`](docs/release-gate.md)).

5. **Read the value-and-roadmap annex**, [`ROADMAP.md`](ROADMAP.md). It sets out
   the honest case for the tool — where it brings value, and where it is
   overstated or weak — and a ranked list of what is worth adding next. The
   short version: the value is in running offline on a lab computer, in
   producing consensus sequences where PVDP only detects, and in a result that
   can be audited two years later. The weaknesses are that the April 2020
   reference database is a thesis test database whose curation criteria are not
   recorded anywhere, and the complete absence of wet-lab validation. The most
   valuable next step is not code: it is running material of known status
   through it.
6. **Say whether the laboratory wants computing of its own for heavy jobs.**
   This is a separate decision from the installed tool, and the tool needs
   none of it. The laboratory's sequence data does not leave the laboratory's
   computers, so the only thing that can be offered to it is something the
   laboratory itself would own: the annex, [`LAB_CLOUD.md`](LAB_CLOUD.md), sets out what it would take
   to run heavy jobs on resources the university controls, under its official
   accounts, with the laboratory deciding who may submit, paying only while a
   job runs and keeping nothing afterwards. **Nothing in it is built.** It puts
   three cheaper answers first, one of them a workstation in the room, and it
   asks more than it proposes: what the university offers, what agreements it
   has and what its rules for data say are unknown to us and are yours and the
   university's to state. If there is no need, the annex closes unbuilt and
   the installed tool already does everything the lab needs.

**One thing is already public, and you should know it.** The repository has
always been public on GitHub, this work included. Its project page,
<https://aryrt.github.io/VirusMAPPER/>, used to show the thesis version's README
and now describes this proposal. It says at the top that this is a development
version with no release, names you both as the reviewers whose reading is still
open, offers no download, and runs nothing. It is there so the work can be read in one place. If you would
prefer that it stay down until you have decided, it can be switched off in one
step.

What follows, once approved, is a reference catalogue rebuilt from NCBI with
its selection query and provenance recorded, to take the place of the thesis
test database. The installers, the test data and the per-system
walkthroughs are now done, and are in `docs/`.

The intention is for this to be something the group installs and keeps using,
in a laboratory whose work is mostly molecular — a tool on the bench computers
rather than a thesis in a drawer.
