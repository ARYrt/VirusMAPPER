# Questions for Pablo Gutiérrez — reusing PVDP inside VirusMAPPER

**Addressed to:** Pablo Gutiérrez (Pablo Andrés Gutiérrez Sánchez), principal author of PVDP.
**Raised by:** Ary Rivillas, on the VirusMAPPER rework.
**Date:** 2026-12-30. **Status:** awaiting your answer. Nothing is blocked on anyone else.

---

## Why you are being asked

VirusMAPPER — the potato virus detection tool from the thesis work, currently a Tkinter
desktop application driven by Magic-BLAST — is being reworked into a maintained, installable
tool. The plan is: a command-line program as the native interface with the graphical window as
an optional extra; installers for Windows, Linux and macOS published from GitHub, with test
data included; support for users bringing their own virus and host databases; a reference set
rebuilt from NCBI rather than the frozen June 2020 copy; and a report that records which
database, which tool versions and which parameters produced each result, so a call can be
audited afterwards.

A Phase 1 audit of the existing code is in [`AUDIT_REPORT.md`](AUDIT_REPORT.md) on this branch.
It found several defects that change results, and the fixes are in hand. It also found that
**PVDP already solves three problems VirusMAPPER does not**: optional host subtraction against a
user-supplied host database, a curated and masked non-redundant virus database, and an evidence
table per detected virus (reads per million, counts, median E-value, mean percent identity,
evenness, residual spread) in place of VirusMAPPER's single unqualified 10% coverage gate. That
evidence table in particular is the right replacement for a threshold the audit considers unsafe.

Hence this note. The intention is to carry PVDP's approach into VirusMAPPER, with credit, and
possibly its code.

**Nothing from PVDP is being used until you agree.** As of today:

- No PVDP code has been copied into VirusMAPPER. The published scripts are distributed through
  Google Drive; neither `ARYrt/Plant-Virus-Detection-Pipeline` nor
  `biotecnologiamicrobianaunalmed/Plant-Virus-Detection-Pipeline` contains source code, so the
  implementation has not even been read.
- No PVDP database has been copied or redistributed.
- Neither repository carries a `LICENSE` file, so no licence has been assumed in either
  direction. VirusMAPPER declares MIT only as a string inside a Python module, which is not a
  licence grant. **No `LICENSE` file is being added to either repository until this is settled**,
  and nothing will be merged to the release branch without your approval.

Citation on record: Gutiérrez P., Rivillas A., Tejada D., Giraldo S., Restrepo A., Ospina M.,
Cadavid S., Gallo Y., Marín M. (2021) "PVDP: A portable open source pipeline for detection of
plant viruses in RNAseq data. A case study on potato viruses in Antioquia (Colombia)",
*Physiological and Molecular Plant Pathology* 113:101604, DOI 10.1016/j.pmpp.2021.101604. Also
noted from the lab repository: plant samples were collected under permission RGE152-27 from the
Ministerio de Ambiente y Desarrollo Sostenible (Resolution 0208, 9 March 2020).

A yes or a no on each question below is enough to decide. Where you would rather answer in
conversation, any one of these can be left blank.

---

## 1. Permission and ownership

1. Do you agree that PVDP's code may be reused inside VirusMAPPER and distributed as an
   installer, and under what licence?
2. Who else holds rights in the code or in the curated database, and do they also need to agree?
3. Is the Google Drive copy the canonical source, or is there a newer version somewhere else?
4. Does any funder, university or journal agreement limit how this code may be redistributed?
   (The README names the Secretaría de Agricultura de Antioquia and Minciencias as funders, and
   the sampling permit above.)

## 2. What exactly is reused

5. Would you prefer the whole pipeline embedded, or only the detection logic reimplemented with
   credit to the paper?
6. May the curated virus database be redistributed, or should VirusMAPPER build its own from
   NCBI and only follow your method?
7. Is the host subtraction step something you want carried over, including the host sets you
   used? (The potato host database shipped with the PVDP test files is the specific case.)

## 3. Method details only you can settle

These four are the reason this note exists. They are currently recorded as **provisional** in the
VirusMAPPER data contract, because the paper's full text is paywalled and the preview does not
contain them. Either the `outputTables.py` script or the PDF would close all four.

8. How is the reported probability derived, and what does a value of 100 mean? VirusMAPPER will
   not display a probability figure until its derivation is documented, because an unexplained
   "100% probability" on a diagnostic report is not defensible.
9. How are evenness and the residuals computed, and what thresholds separate a confident call
   from a weak one?
10. What is the database's sequence count, build date and masking method, and has it been
    updated since the paper? (`PlantVirusesDB_0420v4_masked` reads as April 2020.)

## 4. Scope and credit

11. Should the scope stay on potato and Solanaceae in Colombia first, and are there locations or
    hosts in your other articles that should be used? The current plan draws on the group's
    record for eastern Antioquia — PVY, PVX, PVS, PVV, PLRV, PYVV, PMTV — with Cundinamarca,
    Boyacá, Nariño and Norte de Santander next, and viroids and satellites deferred to a second
    version.
12. How do you want the work cited in the tool, in its reports and in its documentation?
13. Do you want to review the result before anything reaches the release branch, and should you
    be listed as a maintainer?

## 5. One question the audit added

14. VirusMAPPER's README states that its reference set was filtered to pathogens "listed as a
    possible health risk according to the country's authorities". Checking the Colombian
    regulated-pest list — **Resolución ICA 3593 of 9 October 2015**, as amended by 6630/2017,
    29064/2018, 00032/2020 and 79193/2020 — **none of PVY, PVX, PVS, PVV, PLRV, PYVV or PMTV
    appears on any of its three categories**. Its absent-quarantine-pest category lists Potato
    spindle tuber viroid, Potato virus T and Potato yellow dwarf virus; no potato virus is listed
    as a present quarantine pest, and no virus at all is a regulated non-quarantine pest. So
    either that sentence refers to a different list — an ICA technical bulletin, a Secretaría de
    Agricultura de Antioquia document, or the Andean Community's Resolución 431 — or it should be
    reworded. **Which list was meant?** Note that a frequently circulated document listing 24
    high-risk potato viruses is Mexican (SENASICA), not Colombian, and should not be cited as ICA.
