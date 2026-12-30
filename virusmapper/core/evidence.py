"""Per-reference evidence, replacing the single 10 percent coverage gate.

``config.py`` set ``COVERAGE_FRACTION = 0.1`` and a reference was reported if
more than ten percent of its length was covered -- with no minimum depth, no
read floor, no identity floor and no E-value floor. Ten percent of a potyvirus
genome drawn from conserved regions is a plausible false positive and nothing
in the output distinguished it from a real infection.

The evenness, dispersion and confidence statistics are reimplemented from the
published method:

    Gutierrez P., Rivillas A., Tejada D., Giraldo S., Restrepo A., Ospina M.,
    Cadavid S., Gallo Y., Marin M. (2021) "PVDP: A portable open source
    pipeline for detection of plant viruses in RNAseq data. A case study on
    potato viruses in Antioquia (Colombia)", Physiological and Molecular Plant
    Pathology 113:101604, section 2.4. doi:10.1016/j.pmpp.2021.101604

No PVDP source code was used. The formulas are taken from the paper and
implemented here independently.

One point the paper leaves underdetermined is recorded in
``DATA_CONTRACT.md`` section 4.2 and surfaced as a QC flag rather than guessed
silently: the paper writes the cumulative-sum vector as a fraction in [0, 1]
and then subtracts a bin index running 0..100, which cannot give the stated
behaviour of D tending to zero for uniform coverage. This implementation puts
the cumulative sum on the same 0..100 scale as the index, which is the only
reading consistent with the paper's own statement, and flags the result as
using an assumed scale until ``outputTables.py`` confirms it.
"""

import math

BIN_COUNT = 100
#: ln(100), the maximum Shannon index over one hundred bins.
LOG_BINS = math.log(BIN_COUNT)

#: Logistic coefficients from Gutierrez et al. 2021 section 2.4.
LOGIT_INTERCEPT = -4.43
LOGIT_EVENNESS = 14.64
LOGIT_DISPERSION = -0.08

CONFIDENCE_BASIS = "pvdp-2021-logistic-unverified-scaling"


def position_bins(midpoints, reference_length):
    """Hit counts per relative-position bin.

    ``relative position = 100 * (sstart + send) / (2 * slen)`` from the paper;
    ``midpoints`` are the ``(sstart + send) / 2`` values.
    """

    counts = [0] * BIN_COUNT
    if not reference_length:
        return counts
    for midpoint in midpoints:
        relative = BIN_COUNT * midpoint / reference_length
        index = int(relative)
        if index >= BIN_COUNT:
            index = BIN_COUNT - 1
        if index < 0:
            index = 0
        counts[index] += 1
    return counts


def evenness(counts):
    """E = -sum(p_i * ln p_i) / ln(100). One for uniform coverage, zero for a spike."""

    total = sum(counts)
    if total <= 0:
        return 0.0
    shannon = 0.0
    for count in counts:
        if count:
            fraction = count / total
            shannon -= fraction * math.log(fraction)
    return shannon / LOG_BINS


def dispersion(counts):
    """D, the divergence of the cumulative-sum vector from the uniform case.

    The cumulative sum is scaled to 0..100 to match the bin index, for the
    reason given in this module's docstring.
    """

    total = sum(counts)
    if total <= 0:
        return 0.0
    cumulative = 0
    squared = 0.0
    for index in range(BIN_COUNT):
        cumulative += counts[index]
        scaled = BIN_COUNT * cumulative / total
        squared += (scaled - (index + 1)) ** 2
    return math.sqrt(squared / BIN_COUNT)


def confidence_percent(evenness_value, dispersion_value):
    """The paper's logistic, as a percentage.

    This is a confidence that the distribution of hits along the reference
    looks like a true positive, fitted to twelve characterised datasets. It is
    **not** a probability that the plant is infected, and must never be
    presented as one.
    """

    logit = (
        LOGIT_INTERCEPT
        + LOGIT_EVENNESS * evenness_value
        + LOGIT_DISPERSION * dispersion_value
    )
    if logit >= 0:
        probability = 1.0 / (1.0 + math.exp(-logit))
    else:
        scaled = math.exp(logit)
        probability = scaled / (1.0 + scaled)
    return round(100.0 * probability, 1)


class Thresholds:
    """Reporting thresholds. Every one is a CLI argument."""

    DEFAULTS = {
        "min_breadth": 0.50,
        "weak_breadth": 0.10,
        "min_depth_median": 10,
        "min_reads": 10,
        "min_identity": 90.0,
        "max_evalue": 1e-10,
        "min_base_phred": 20,
        "min_confidence": 50.0,
        "species_demarcation": 90.0,
    }

    def __init__(self, **overrides):
        self.values = dict(self.DEFAULTS)
        self.overridden = []
        for key, value in overrides.items():
            if value is None:
                continue
            if key not in self.DEFAULTS:
                raise KeyError("unknown threshold: " + key)
            if value != self.DEFAULTS[key]:
                self.overridden.append(
                    {"name": key, "default": self.DEFAULTS[key], "value": value}
                )
            self.values[key] = value

    def __getitem__(self, key):
        return self.values[key]

    def warning(self):
        """One line per override, for the warning printed before a run starts."""

        return [
            "%s = %s (default %s)" % (item["name"], item["value"], item["default"])
            for item in self.overridden
        ]


def build_record(reference, pileup, consensus_sequence, ties, identities, evalues,
                 total_reads, thresholds, flags=None):
    """The per-virus evidence record of DATA_CONTRACT.md section 4.

    A reference with any retained hit is always reported; the thresholds decide
    its ``call``, never whether it is visible.
    """

    from virusmapper.core import pileup as pileup_module

    counts = position_bins(pileup.hit_midpoints, reference.length)
    evenness_value = evenness(counts)
    dispersion_value = dispersion(counts)
    confidence = confidence_percent(evenness_value, dispersion_value)
    if flags is not None:
        flags.raise_flag("confidence_scaling_unverified")

    depth = pileup.depth_stats()
    breadth = pileup.breadth()
    rpm = (1_000_000.0 * pileup.reads / total_reads) if total_reads else 0.0
    trimmed = pileup_module.trim_terminal_ambiguous(consensus_sequence)
    metrics = pileup_module.consensus_metrics(trimmed)
    mean_identity = (sum(identities) / len(identities)) if identities else None
    finite_evalues = sorted(value for value in evalues if value is not None)
    median_evalue = (
        finite_evalues[len(finite_evalues) // 2] if finite_evalues else None
    )

    reasons = []
    failures = []
    for label, value, floor, ok in (
        ("breadth", breadth, thresholds["min_breadth"], breadth >= thresholds["min_breadth"]),
        ("depth_median", depth["median"], thresholds["min_depth_median"],
         depth["median"] >= thresholds["min_depth_median"]),
        ("reads", pileup.reads, thresholds["min_reads"],
         pileup.reads >= thresholds["min_reads"]),
        ("confidence", confidence, thresholds["min_confidence"],
         confidence >= thresholds["min_confidence"]),
    ):
        (reasons if ok else failures).append("%s=%s (floor %s)" % (label, value, floor))

    if not failures:
        call = "detected"
    elif breadth >= thresholds["weak_breadth"]:
        call = "weak"
    else:
        call = "below_threshold"

    if flags is not None:
        if breadth < thresholds["min_breadth"]:
            flags.raise_flag("ref_low_breadth", detail=reference.accession)
        if depth["median"] < thresholds["min_depth_median"]:
            flags.raise_flag("ref_low_depth", detail=reference.accession)
        if pileup.alignments == 1:
            flags.raise_flag("ref_single_read", detail=reference.accession)
        if ties:
            flags.raise_flag("ref_tie_position", count=len(ties), detail=reference.accession)
        if pileup.clipped_at_end:
            flags.raise_flag("ref_terminal_reads_clipped", count=pileup.clipped_at_end,
                             detail=reference.accession)
        if pileup.wrapped:
            flags.raise_flag("ref_circular_wrap", count=pileup.wrapped,
                             detail=reference.accession)
        if evenness_value < 0.5 and pileup.reads:
            flags.raise_flag("ref_uneven_coverage", detail=reference.accession)

    divergent = (
        mean_identity is not None and mean_identity < thresholds["species_demarcation"]
    )

    return {
        "reference": reference.accession,
        "taxonomy": {
            "name": reference.name,
            "genus": reference.genus,
            "family": reference.family,
            "ictv_species": reference.ictv_species,
            "ictv_msl": reference.ictv_msl,
        },
        "reads": {
            "unique": pileup.alignments,
            "total": pileup.reads,
            "rpm": round(rpm, 2),
        },
        "coverage": {
            "breadth_fraction": round(breadth, 4),
            "depth_mean": round(depth["mean"], 2),
            "depth_median": depth["median"],
            "depth_max": depth["max"],
            "uncovered_positions": depth["uncovered"],
        },
        "identity": {
            "mean_percent": round(mean_identity, 2) if mean_identity is not None else None,
            "basis": "alignment",
            "below_species_demarcation": divergent,
        },
        "evalue": {
            "median": median_evalue,
            "best": finite_evalues[0] if finite_evalues else None,
        },
        "evenness": round(evenness_value, 4),
        "dispersion": round(dispersion_value, 4),
        "confidence_percent": confidence,
        "confidence_basis": CONFIDENCE_BASIS,
        "consensus": {
            "length": metrics["length"],
            "called_positions": len(consensus_sequence),
            "reference_length": reference.length,
            "ambiguous_positions": metrics["length"] - metrics["covered"],
            "tie_positions": len(ties),
            "coverage_percent": metrics["coverage_percent"],
            "identity_percent": metrics["identity_percent"],
            "identity_basis": metrics["identity_basis"],
        },
        "call": call,
        "call_reasons": reasons,
        "call_failures": failures,
        "is_demo_slice": reference.is_demo_slice,
        "confirmation_required": True,
    }
