# Questions for Pablo Gutiérrez — reusing PVDP inside VirusMAPPER

**Addressed to:** Pablo Gutiérrez (Pablo Andrés Gutiérrez Sánchez), first author of PVDP and
author of its software.
**Raised by:** Ary Rivillas, on the VirusMAPPER rework.
**Date:** 2026-12-30. **Revision 3** — rewritten after reading the paper *and* the pipeline source
and `LICENSE.txt` in the lab's own Drive copies. Every method question is now answered from the
source and has been dropped. What is left is four questions about permission, which the source
cannot answer because the copyright is the universities', and three about scope and credit.

---

## Why you are being asked

VirusMAPPER — the potato virus detection tool from the thesis work, currently a Tkinter desktop
application driven by Magic-BLAST — is being reworked into a maintained, installable tool. The
plan: a command-line program as the native interface with the graphical window as an optional
extra; installers for Windows, Linux and macOS published from GitHub, with test data included;
support for users bringing their own virus and host databases; a reference set rebuilt from NCBI
rather than the frozen June 2020 copy; and a report that records which database, which tool
versions and which parameters produced each result, so a call can be audited afterwards.

A Phase 1 audit of the existing code is in [`docs/project/AUDIT_REPORT.md`](docs/project/AUDIT_REPORT.md) on this branch. It
found several defects that change results. One of them is directly relevant to you: **VirusMAPPER
collapses a read against its plain complement, without reversing it**, whereas PVDP — as §2.3 of
your paper states — stores "a sequence and its reverse complement under a unique key, selected as
the string that comes first in lexicographical order". PVDP does this correctly and VirusMAPPER
does not, so VirusMAPPER's read multiplicities, and therefore every depth and read count it
reports, are wrong in a strand-dependent way. That will be fixed to match PVDP.

The audit also found that PVDP solves three things VirusMAPPER does not: optional host subtraction
against a user-supplied host database, a curated masked virus database, and a per-virus evidence
table in place of VirusMAPPER's single unqualified 10% coverage gate. The intention is to carry
that approach into VirusMAPPER, with credit, and possibly its code.

**Nothing from PVDP is being used until you agree.** As of today:

- **No PVDP code has been copied.** The source has now been read, in the Drive copies, to settle
  the two scaling questions below. Reading it changed nothing that was implemented: both readings
  VirusMAPPER had already chosen from the paper turned out to be the ones the script uses. The
  statistics in `docs/project/DATA_CONTRACT.md` §4.2 are still an independent implementation from the published
  formulas, now with the script's full-precision coefficients and with the paper's two
  transcription slips corrected.
- No PVDP database has been copied or redistributed.
- **`LICENSE.txt` exists in the Drive copies and is MIT**, copyright the Universidad Nacional de
  Colombia sede Medellín and the Universidad CES, with the same licence string in every script and
  Ary named as a contributor. It was simply never pushed to GitHub, which is why neither repository
  appears to carry one. So the licence question is largely answered: MIT permits reuse and
  redistribution with attribution.
- **Your word is still wanted**, because the copyright is the universities' and not yours or Ary's
  to reassign, and because section 1 below asks about the funding conditions, which a licence file
  does not cover. **No `LICENSE` file has been added to the PVDP repository, and none will be
  without your word.** VirusMAPPER's own repository is a different matter: its author added an MIT
  `LICENSE` file to it on 30 December 2026, for the thesis code and its rework, which hold no PVDP
  code. Section 1b below says what that file states.

Citation on record: Gutiérrez P., Rivillas A., Tejada D., Giraldo S., Restrepo A., Ospina M.,
Cadavid S., Gallo Y., Marín M. (2021) "PVDP: A portable open source pipeline for detection of plant
viruses in RNAseq data. A case study on potato viruses in Antioquia (Colombia)", *Physiological
and Molecular Plant Pathology* **113**:101604, DOI 10.1016/j.pmpp.2021.101604.

---

## What the paper already settled — no answer needed

Recorded here so you can see what is not being asked, and correct it if any of it is wrong.

**The confidence score.** §2.4 gives it in full. Hits are binned into 100 relative-position bins,
`relative position = 100 × (sstart + send) / (2 × slen)`. Evenness is Shannon's index over those
bins normalised by ln(100): `E = −Σ[pᵢ·ln(pᵢ)] / 4.6`. Dispersion compares the cumulative-sum
vector to the uniform case: `D = (Σᵢ₌₀¹⁰⁰ (CSᵢ − i)² / 100)^½`. The score is a logistic fit trained
on the twelve characterised datasets: `logit(P) = −4.43 + 14.64·E − 0.08·D`,
`P = e^logit / (1 + e^logit)`, reported as `P × 100`, default cut-off 50%.

This answers the original question 8. It also tells us what the figure is and is not: it is an
**empirical confidence that the hit distribution along the reference looks like a true positive**,
fitted to twelve datasets — not a probability that the plant is infected. "Probability: 100.0" is
the logistic saturating at high evenness and low dispersion. VirusMAPPER will therefore implement
it under the name **confidence**, cite your paper for the coefficients, and state the basis on the
report. It will not be presented as a probability of infection.

**Search parameters and their defaults.** dc-megablast with `template_type` coding/optimal and
`template_length` 18–21 nt. Ten percent of simulated reads are still detected at **68.9%** identity
with dc-megablast, against 84.1% for megablast. `-species_demarcation` defaults to **90%**, below
which reads are labelled a putative divergent virus within the genus. `-probability` defaults to
**50%**. This answers most of the original question 9.

**The host database.** SolTub_3.0 (`GCF_000226075.1`) plus mitogenomes from other projects, masked
and filtered with **WindowMasker** and **DustMasker**. This answers the masking half of the original
question 10, and most of question 7.

**The virus database's construction.** The complete set of plant viral genomes from NCBI's virus
genome resource, downloaded in GenBank format and converted to FASTA with a title carrying
accession, species, segment, genus, family, isolate, host and PubMed ID, with taxonomy standardised
to ICTV.

**Where the code lives.** §2.8 names the GitHub project page as the distribution point, which is
the repository that in fact carries no source — so the original question 3 stands, below.

**Funding, for the record.** Fondo de Ciencia, Tecnología e Innovación del Sistema General de
Regalías del Departamento de Antioquia, grant 1101-805-62787 (Convenio No. 4600007658–779), with
UNAL Medellín, Universidad CES and Fedepapa, supervised by the Secretaría de Agricultura de
Antioquia and Minciencias. The paper carries no data-availability or software-licence statement
and is "© 2021 Elsevier Ltd. All rights reserved.", which is why question 4 still matters: royalty
funds often carry their own conditions on what may be redistributed.

---

## 1. Permission and ownership — the remaining blocker

Finding `LICENSE.txt` answers most of this: MIT permits reuse and redistribution with attribution.
What it does not answer is whether the two universities that hold the copyright, and the funders,
are content with this particular use. Hence:

1. The copyright line names the **Universidad Nacional de Colombia sede Medellín and the Universidad
   CES**. Is anyone at either institution required to sign off before this is redistributed as an
   installer, or does the MIT licence already settle it as far as they are concerned?
2. Does the **Regalías / Secretaría de Agricultura de Antioquia / Minciencias** funding (grant
   1101-805-62787, convenio 4600007658-779), or any university or Elsevier agreement, place a
   condition on redistribution that the licence file does not mention?
3. **Should `LICENSE.txt` be pushed to the GitHub repositories?** It exists in the Drive copies but
   not on GitHub, which is why the repositories look unlicensed to anyone who finds them. That is a
   one-line fix with your go-ahead, and it would remove the blocker permanently rather than for this
   project alone.
4. Is the Google Drive copy the canonical source, or is there a newer version somewhere else?

### 1b. VirusMAPPER's own code — whose name goes on its copyright line

*For Pablo Gutiérrez and Mauricio Marín both. Added 2026-12-30.* This one is not about PVDP. It is
about the thesis code and the rework of it, none of which is taken from the pipeline.

VirusMAPPER's own code is open source under the MIT licence, and it runs only on the
laboratory's computers. The licence is not new: the thesis version's source file has declared it
since 2020. On 30 December 2026 its author added the `LICENSE` file, on the author's own decision and
before the questions below were answered. A licence file has to name a copyright holder, and that
is the part nobody here can settle alone. The file names two: "Copyright (c) 2020 Biotecnologia
Microbiana Research Group, Universidad Nacional de Colombia - Sede Medellín", as the thesis source
declares, and "Copyright (c) 2026 Ary Rivillas", for this version. What the sources themselves
declare:

| Source | What it declares |
| --- | --- |
| `VirusMAPPER.py`, thesis version, on `master` | `__author__ = "Ary Rivillas"` |
| | `__copyright__ = "Copyright 2020, Biotecnologia Microbiana Research Group, Universidad Nacional de Colombia - Sede Medellín"` |
| | `__credits__`: Pablo Gutierrez, Mauricio Marin, Yuliana Gallo, Daniel Tejada, Andrea Restrepo, Susana Giraldo |
| | `__license__ = "MIT"`, `__maintainer__ = "Ary Rivillas"` |
| PVDP's `LICENSE.txt`, in the group's Drive copies | MIT, "Copyright (c) 2020 Universidad Nacional de Colombia sede Medellín" and "Universidad CES" |

So the thesis source names the research group at the university, not the author, as the holder, and
the pipeline's licence names the two universities.

4a. **Who holds the copyright in the thesis code: Ary, the university, or both?** The work was done
    as a thesis inside a funded project of the group, which is why the answer may not be simply
    "the author".
4b. **How should the copyright line of the licence file read?** For example as the thesis source
    has it, or as PVDP's has it, or with the author named beside the institution.
4c. **Does the funding in question 2 above, or any university rule on work produced in a thesis,
    place a condition on publishing it under MIT?**

**If the answer to any of these means the copyright line should read differently, the file will
be corrected.** The author took the decision to publish under MIT now and to change the line
afterwards if you ask for it.

## 2. What exactly is reused

5. Would you prefer the whole pipeline embedded, or only the detection logic reimplemented with
   credit to the paper?
6. May the curated virus database be redistributed, or should VirusMAPPER build its own from NCBI
   and only follow your method?

## 3. The method points — all closed, recorded here for the record

These were questions in revision 2. `selectionOfPositives.py` answers all of them, and this section
is kept so that you can check the readings rather than take them on trust. **No answer is needed
unless one of these is wrong.**

7. **The scale of `CS`.** The paper's `CSᵢ = (1/N)·Σ cᵢ` is a mis-transcription of `(100/N)·Σ cᵢ`.
   The cumulative sum is on a 0–100 scale, the same scale as the bin index.
8. **What `N` is.** The hits for the single virus being scored, over that species' own hundred-bin
   histogram — not the dataset read total, which appears only in RPM.
9. **The residual offset.** The script computes `CSᵢ − (i+1)` over a zero-based index, which is the
   paper's `CSᵢ − i` over a one-based one. With that offset a uniform histogram gives exactly zero,
   as §2.4 says it should. Verified here: 100 bins of equal count give `D = 0.0`, `E = 1.0`.
10. **The coefficients**, at full precision: `logit(P) = −4.43302 + 14.64103·E − 0.08278·D`. These
    are now what VirusMAPPER uses, in place of the paper's rounded three figures.
11. **The defaults**: RPM 0.1, counts 1, evenness 0.5, probability 50, species demarcation 90.
12. **The database**: 37,019 sequences, 112,542,625 bases, built 27 April 2020, masked with DUST at
    window 64, level 20, linker 1 plus WindowMasker at defaults; 2,856 species across 137 genera, of
    which 2,893 accessions are RefSeq. So the virus database *was* masked, not only the host
    database.

One thing the Drive folder does **not** contain, and this is the one remaining method question:

13. **How was the reference database curated and annotated?** There is no build script in the
    folder. The 37,019 sequences are clearly a filtered set rather than all of GenBank's plant
    viruses, but the criteria — which hosts, which taxa, whether UNVERIFIED records were excluded,
    what was done about duplicates and segments — are not recorded anywhere we can find. If you
    still have the query or the script, it is the single most valuable thing left to recover.
    Without it, VirusMAPPER's `db build` records its own criteria explicitly rather than inheriting
    undocumented ones, which is the right thing to do regardless but means the two databases are not
    comparable. Until then VirusMAPPER treats the 2020 snapshot as a **thesis test database**
    — built for the thesis and, by Ary's account, exercised then against real laboratory sequencing
    outputs — and never presents it as an audited reference catalogue.

And one observation that is not a question but that you should know, because it affects how the
work is described:

> **`-RPM`, `-counts` and `-eveness` are parsed by PVDP and never applied**, and `counts` is
> overwritten before use. The effective gates are probability and mean identity. VirusMAPPER applies
> all of them, which means its thresholds are an *improvement on the published pipeline, not a
> reproduction of it*. It is labelled that way in `docs/project/DATA_CONTRACT.md` §4.2.1 and in `docs/project/DECISIONS.md`,
> so that nobody reads a VirusMAPPER result as reproducing a PVDP result. If you would rather this
> were described differently, say so.

Also: `virusBLAST` uses `template_length` 21 where the paper gives the range 18–21. VirusMAPPER now
uses 21 to match, so that a run stays comparable with the published results.

## 4. Scope and credit

14. Should the scope stay on potato and Solanaceae in Colombia first, and are there locations or
    hosts in your other articles that should be used? The current plan draws on the group's record
    for eastern Antioquia — PVY, PVX, PVS, PVV, PLRV, PYVV, PMTV — with Cundinamarca, Boyacá,
    Nariño and Norte de Santander next, and viroids and satellites deferred to a second version.
15. How do you want the work cited in the tool, in its reports and in its documentation?
16. Do you want to review the result before anything reaches the release branch, and should you be
    listed as a maintainer?

## 5. One question from the audit, and one erratum

17. VirusMAPPER's README states that its reference set was filtered to pathogens "listed as a
    possible health risk according to the country's authorities". Checking the Colombian
    regulated-pest list — **Resolución ICA 3593 of 9 October 2015**, as amended by 6630/2017,
    29064/2018, 00032/2020 and 79193/2020 — **none of PVY, PVX, PVS, PVV, PLRV, PYVV or PMTV
    appears in any of its three categories**. Its absent-quarantine-pest category lists Potato
    spindle tuber viroid, Potato virus T and Potato yellow dwarf virus; no potato virus is listed
    as a present quarantine pest, and no virus at all is a regulated non-quarantine pest. Your
    paper's introduction instead cites the **seed certification tolerances** — below 5% for PVX,
    PVS, PLRV and PVY, and 1% for PYVV, reference [20]. Is that certification standard what the
    README meant? If so the sentence should be reworded to say so, since a certification tolerance
    is not a quarantine listing. (A frequently circulated list of 24 "high-risk potato viruses" is
    Mexican, from SENASICA, and should not be cited as ICA.)
18. The paper names the scripts `plantVirusDetection.py` and `hostFilter.py`; the repository README
    names the same steps `PVDP.py` and `genomeBLAST.py`. Which naming is current? **Related, and
    worth knowing: the paper cites `outputTables.py`, which does not exist.** The script that
    computes the tables is `selectionOfPositives.py`; the paper appears to have taken the old name
    from a stale reference inside `PVDP.py`. That is a small erratum in a published paper, and it
    is your call whether it is worth doing anything about.
