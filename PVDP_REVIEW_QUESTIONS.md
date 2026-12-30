# Questions for Pablo Gutiérrez — reusing PVDP inside VirusMAPPER

**Addressed to:** Pablo Gutiérrez (Pablo Andrés Gutiérrez Sánchez), first author of PVDP and
author of its software.
**Raised by:** Ary Rivillas, on the VirusMAPPER rework.
**Date:** 2026-12-30. **Revision 2** — rewritten after reading the published paper. Six of the
original fourteen questions are now answered by the paper itself and have been dropped; the method
questions are narrowed to the three points the paper genuinely leaves open.

---

## Why you are being asked

VirusMAPPER — the potato virus detection tool from the thesis work, currently a Tkinter desktop
application driven by Magic-BLAST — is being reworked into a maintained, installable tool. The
plan: a command-line program as the native interface with the graphical window as an optional
extra; installers for Windows, Linux and macOS published from GitHub, with test data included;
support for users bringing their own virus and host databases; a reference set rebuilt from NCBI
rather than the frozen June 2020 copy; and a report that records which database, which tool
versions and which parameters produced each result, so a call can be audited afterwards.

A Phase 1 audit of the existing code is in [`AUDIT_REPORT.md`](AUDIT_REPORT.md) on this branch. It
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

- No PVDP code has been copied. The scripts are distributed through Google Drive; neither
  `ARYrt/Plant-Virus-Detection-Pipeline` nor
  `biotecnologiamicrobianaunalmed/Plant-Virus-Detection-Pipeline` contains source code, so the
  implementation has still not been read — only the paper.
- No PVDP database has been copied or redistributed.
- Neither repository carries a `LICENSE` file, so no licence is assumed in either direction.
  VirusMAPPER declares MIT only as a string inside a Python module, which grants nothing.
  **No `LICENSE` file is being added to either repository until this is settled**, and nothing
  reaches the release branch without your approval.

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

## 1. Permission and ownership — unchanged, and the real blocker

1. Do you agree that PVDP's code may be reused inside VirusMAPPER and distributed as an installer,
   and under what licence?
2. Who else holds rights in the code or in the curated database, and do they also need to agree?
3. Is the Google Drive copy the canonical source, or is there a newer version somewhere else? The
   paper points to the GitHub page, but neither GitHub repository contains any code.
4. Does the Regalías/Secretaría de Agricultura de Antioquia/Minciencias funding, or any university
   or Elsevier agreement, limit how this code may be redistributed?

## 2. What exactly is reused

5. Would you prefer the whole pipeline embedded, or only the detection logic reimplemented with
   credit to the paper?
6. May the curated virus database be redistributed, or should VirusMAPPER build its own from NCBI
   and only follow your method?

## 3. The three method points the paper leaves open

These are what `outputTables.py` would settle. They are narrow, and each is a scaling or value
question rather than a conceptual one.

7. **The scale of `CS` in the dispersion formula.** §2.4 defines `CSᵢ = (1/N)·Σ₀..ᵢ cᵢ`, which is a
   cumulative fraction between 0 and 1, but then subtracts `i`, which runs from 0 to 100. As
   printed, `D` cannot tend to zero for uniformly distributed data, as the text says it does, so
   `CS` must be on a 0–100 scale in the implementation — presumably `CSᵢ = (100/N)·Σ cᵢ`. **Is that
   right?** And relatedly: is `N` the total reads in the dataset, or the hits for that virus? For
   `CS₁₀₀` to reach 100 it has to be the latter, but the text says "the total number of reads".
   Getting this wrong changes `D`, and `D` feeds the confidence score.
8. **The default values of `-RPM`, `-counts` and `-eveness`.** Table 2 lists all three parameters
   but the paper gives a default only for `-probability` (50%) and `-species_demarcation` (90%).
   What are the other three set to?
9. **The database's sequence count and build date, and whether it has been updated since the
   paper.** `PlantVirusesDB_0420v4_masked` reads as April 2020; the masking method is now known,
   the size and date are not. Was the virus database masked as well, or only the host database?
   §2.1 describes masking under the potato genome, and it is not clear whether it was applied to
   both.

## 4. Scope and credit

10. Should the scope stay on potato and Solanaceae in Colombia first, and are there locations or
    hosts in your other articles that should be used? The current plan draws on the group's record
    for eastern Antioquia — PVY, PVX, PVS, PVV, PLRV, PYVV, PMTV — with Cundinamarca, Boyacá,
    Nariño and Norte de Santander next, and viroids and satellites deferred to a second version.
11. How do you want the work cited in the tool, in its reports and in its documentation?
12. Do you want to review the result before anything reaches the release branch, and should you be
    listed as a maintainer?

## 5. One question from the audit, and one from the paper

13. VirusMAPPER's README states that its reference set was filtered to pathogens "listed as a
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
14. The paper names the scripts `plantVirusDetection.py` and `hostFilter.py`; the repository README
    names the same steps `PVDP.py` and `genomeBLAST.py`. Which naming is current in the code you
    would hand over?
