"""The closed QC flag vocabulary from docs/project/DATA_CONTRACT.md section 3.

Every place the pipeline suppresses, clips or down-weights data raises a flag
here. The audit found four stages that dropped data with no record at all, so
a flag is not decoration: it is the only reason a reader can tell what the
pipeline left out.
"""

INFO = "info"
WARN = "warn"
ERROR = "error"

# flag name -> (stage, severity, description)
VOCABULARY = {
    "input_ambiguous_bases": ("input", INFO, "IUPAC codes beyond N present in the reads"),
    "input_quality_low": (
        "input",
        WARN,
        "collapsed reads whose mean Phred is below the floor",
    ),
    "input_mate_mismatch": ("input", ERROR, "mates disagree on compression or record count"),
    "dedup_strand_collapsed": ("dedup", INFO, "reads collapsed with their reverse complement"),
    "host_filter_skipped": ("host", INFO, "no host database supplied"),
    "host_reads_subtracted": (
        "host",
        INFO,
        "reads matching the host database were removed before the virus search",
    ),
    "ref_low_breadth": ("call", WARN, "breadth of coverage below the reporting floor"),
    "ref_low_depth": ("call", WARN, "median depth below the floor"),
    "ref_single_read": ("call", WARN, "exactly one collapsed read; reported, not dropped"),
    "ref_terminal_reads_clipped": ("call", INFO, "alignments clipped at a linear reference end"),
    "ref_tie_position": ("call", WARN, "positions where no base won the vote"),
    "ref_uneven_coverage": ("call", WARN, "coverage concentrated in few regions"),
    "ref_reads_tied": (
        "call", WARN,
        "reads that fit another reference equally well; placed here by the tie rule",
    ),
    "ref_below_species_demarcation": (
        "call",
        WARN,
        "identity below the species demarcation: evidence of a virus in the genus, "
        "not of this species",
    ),
    "ref_circular_wrap": ("call", INFO, "alignments wrapped across the origin"),
    "secondary_alignments_excluded": ("filter", INFO, "excluded by FLAG & 0x100"),
    "supplementary_alignments_excluded": ("filter", INFO, "excluded by FLAG & 0x800"),
    "threshold_overridden": ("config", WARN, "a user threshold replaced a default"),
    "db_stale": ("config", WARN, "catalogue older than the staleness window"),
    "ncbi_throttled": ("fetch", INFO, "requests delayed by the rate limiter"),
    "ncbi_retried": ("fetch", WARN, "requests retried after a transient failure"),
    # Retired 2026-12-30: the scaling was confirmed against PVDP's own
    # script. Kept in the vocabulary so that a report written
    # by an earlier build still reads back, since the vocabulary is closed.
    "confidence_scaling_unverified": (
        "call",
        WARN,
        "retired: the cumulative-sum scale was an assumption and is now confirmed",
    ),
}


class FlagSet:
    """Accumulates flags with counts and optional detail."""

    def __init__(self):
        """Start with no flags raised."""

        self._counts = {}
        self._detail = {}

    def raise_flag(self, name, count=1, detail=None):
        """Add to the count of a flag and keep its detail, if one is given."""

        if name not in VOCABULARY:
            raise KeyError("unknown QC flag: " + name)
        self._counts[name] = self._counts.get(name, 0) + count
        if detail is not None:
            self._detail.setdefault(name, []).append(detail)

    def __contains__(self, name):
        """Return True if the flag with this name was raised."""

        return name in self._counts

    def names(self):
        """Return the names of the raised flags in alphabetical order."""

        return sorted(self._counts)

    def as_records(self):
        """Return one dictionary for each raised flag, sorted by flag name."""

        records = []
        for name in sorted(self._counts):
            stage, severity, description = VOCABULARY[name]
            record = {
                "flag": name,
                "stage": stage,
                "severity": severity,
                "description": description,
                "count": self._counts[name],
            }
            if name in self._detail:
                record["detail"] = self._detail[name]
            records.append(record)
        return records
