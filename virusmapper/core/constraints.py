"""The limits of what this tool may claim, in one place.

Every interface -- the command line, the optional window, the text report, the
JSON payload, the summary table, the consensus FASTA and the run manifest --
takes its wording from here, so the same statement reaches a reader whichever
output they are holding and the wordings cannot drift apart.

Three rules, in force everywhere:

1. **This is a screening and triage tool, not a diagnostic.** It reports
   sequence similarity between reads and a reference. It does not report
   infection, and nothing in it may be phrased as though it did.
2. **No performance metric may be stated.** No sensitivity, no specificity, no
   false positive rate, no limit of detection, no accuracy. None of those has
   been measured for this tool and a number nobody measured is not a number.
   ``PROHIBITED_METRICS`` is checked by a test over every output file.
3. **Confirmation is always required.** EPPO PM 7/151 asks that a
   high-throughput result be confirmed by an independent targeted assay.
   ``confirmation_required`` is ``True`` on every record of every run, and is
   not a field any threshold or option can clear.
"""

#: What the tool is. Short enough to put on a banner.
SCOPE = (
    "VirusMAPPER is a screening and triage tool, not a diagnostic. It reports "
    "sequence similarity between reads and a reference catalogue."
)

#: The scope in one short line, for a place where the paragraph does not fit:
#: the title of the notice in the PDF report, and the line under the program's
#: name when a command starts. It never stands in for the notice itself.
IN_SHORT = "Screening and triage. Not a diagnosis."

#: What a reported record means, in neutral wording. Used verbatim in reports.
DETECTION_MEANING = (
    "A reported record means reads were found that align to that reference. It "
    "does not mean the plant is infected, and it does not establish that the "
    "named species is what is present."
)

#: What the confidence number is, and is not.
CONFIDENCE_IS = (
    "Confidence is a read-distribution score: an empirical logistic fit over "
    "coverage evenness and dispersion, trained on the twelve characterised "
    "datasets of Gutierrez et al. 2021 (PMPP 113:101604). It measures how much "
    "the shape of the alignment distribution along the reference resembles a "
    "true positive. It is NOT a probability of infection and must never be "
    "presented as one. Read it together with the call, the flags and the mean "
    "identity; a record can score 100 and still be a divergent virus in the "
    "genus rather than the species named beside it."
)

#: EPPO PM 7/151. Always true, on every record.
CONFIRMATION = (
    "High-throughput sequencing does not establish causality. Confirm every "
    "reported record with an independent targeted assay (EPPO PM 7/151)."
)

#: The claims this project does not make.
NO_PERFORMANCE_CLAIM = (
    "No sensitivity, specificity, false positive rate, limit of detection or "
    "accuracy figure is stated anywhere in this tool, because none has been "
    "measured for it. There is no wet-lab validation."
)

#: The vocabulary of claims this project cannot support. These words may appear
#: in an output ONLY inside a statement that denies them -- "no limit of
#: detection is stated" is fine, "limit of detection: 50 copies" is not. So
#: tests/test_constraints.py does not forbid the words; it forbids any of them
#: appearing near a number, which is what turns a disclaimer into a claim.
PROHIBITED_METRICS = (
    "sensitivity",
    "specificity",
    "false positive rate",
    "false-positive rate",
    "limit of detection",
    "limit-of-detection",
    "lod",
    "diagnostic accuracy",
    "probability of infection",
)

#: Machine-readable, for the JSON payload and the run manifest. A consumer that
#: never reads prose still receives the constraints.
def as_record():
    """Return the limits of the tool as a dictionary, for the JSON output and manifest."""

    return {
        "tool_class": "screening_triage",
        "is_diagnostic": False,
        "reports": "sequence_similarity_to_reference",
        "scope": SCOPE,
        "detection_meaning": DETECTION_MEANING,
        "confidence_is": CONFIDENCE_IS,
        "confirmation_required": True,
        "confirmation_standard": "EPPO PM 7/151",
        "confirmation_notice": CONFIRMATION,
        "wet_lab_validation": False,
        "performance_metrics_stated": False,
        "no_performance_claim": NO_PERFORMANCE_CLAIM,
        "prohibited_metrics": list(PROHIBITED_METRICS),
    }


def banner(width=79):
    """Return the short notice about the tool as text, wrapped to a line width.

    The short form, for the top of a text report or a terminal.
    """

    return "\n".join(_wrap(SCOPE + " " + CONFIRMATION, width))


def notice_lines(width=79):
    """Return the full notice about the tool as a list of wrapped lines.

    The full form, for the foot of a text report.
    """

    lines = []
    for paragraph in (DETECTION_MEANING, CONFIDENCE_IS, CONFIRMATION,
                      NO_PERFORMANCE_CLAIM):
        lines.extend(_wrap(paragraph, width))
        lines.append("")
    return lines[:-1]


def fasta_header_notice():
    """Return the short notice that goes in the header of a consensus FASTA.

    For a consensus FASTA, which travels further than any other output.

    A consensus sequence is the output most likely to end up in a submission, a
    phylogeny or an email with no surrounding context, so it carries the
    constraint on its own rather than relying on the report beside it.
    """

    return (
        "screening-not-diagnostic confirm-by-independent-assay-EPPO-PM-7/151 "
        "no-validation-no-performance-metrics"
    )


def _wrap(text, width):
    """Split a text into lines that are no longer than a width."""

    import textwrap

    return textwrap.wrap(text, width=width) or [""]
