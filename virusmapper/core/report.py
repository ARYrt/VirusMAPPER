"""Output writers: FASTA, TSV, JSON.

Every writer carries the constraints from ``core.constraints``, so a reader
holding one file alone -- a consensus FASTA in a submission, a TSV in a
spreadsheet -- still receives them.

All of them open their file in ``w``. The legacy writers used ``a+``, so a
second run over the same sample produced a file containing both runs' records
concatenated with no separator.

FASTA headers are sanitized: the legacy writer interpolated the catalogue's
description, host and country straight into a tab-separated header line, which
breaks any downstream parser on a field containing a tab or a newline.
"""

import json
import re

from virusmapper import DISPLAY_NAME
from virusmapper.core import blast, console, constraints, groups

_UNSAFE = re.compile(r"[\s|>]+")


def sanitize_header_field(value):
    """Collapse whitespace and strip characters that break a FASTA header."""

    if value is None:
        return "NA"
    text = str(value).replace("\t", " ").replace("\n", " ").strip()
    text = _UNSAFE.sub("_", text)
    return text or "NA"


def sanitize_filename(value):
    text = re.sub(r"[^A-Za-z0-9._-]+", "_", str(value)).strip("._")
    return text or "sample"


def write_consensus_fasta(path, records, catalogue):
    """One record per reported reference, with a parseable header."""

    with open(path, "w") as handle:
        for record in records:
            accession = record["reference"]
            reference = catalogue.get(accession)
            consensus = record.pop("_consensus", "")
            # The constraint travels on the header because a consensus
            # sequence outlives the report beside it: it ends up in a
            # submission, a phylogeny or an email with no context at all.
            header = (
                ">%s %s reads=%s rpm=%s breadth=%s identity=%s "
                "confidence_read_distribution=%s call=%s%s %s" % (
                    sanitize_header_field(accession),
                    sanitize_header_field(reference.name),
                    record["reads"]["total"],
                    record["reads"]["rpm"],
                    record["coverage"]["breadth_fraction"],
                    record["identity"]["mean_percent"],
                    record["confidence_percent"],
                    record["call"],
                    " below_species_demarcation=true"
                    if record["identity"].get("below_species_demarcation") else "",
                    constraints.fasta_header_notice(),
                )
            )
            handle.write(header + "\n")
            for index in range(0, len(consensus), 70):
                handle.write(consensus[index:index + 70] + "\n")
    return path


SUMMARY_COLUMNS = (
    "reference", "name", "genus", "family", "call", "reads", "rpm",
    "breadth_fraction", "depth_median", "identity_percent",
    "below_species_demarcation", "evenness", "dispersion",
    "confidence_percent", "tie_positions", "confirmation_required", "flags",
)


def write_summary_tsv(path, records):
    with open(path, "w") as handle:
        # Comment lines before the header, so a spreadsheet or `cut` still
        # works but the file cannot be read without the constraint.
        handle.write("# %s\n" % constraints.SCOPE)
        handle.write("# %s\n" % constraints.CONFIRMATION)
        handle.write("# confidence_percent is a read-distribution score, "
                     "not a probability of infection.\n")
        handle.write("\t".join(SUMMARY_COLUMNS) + "\n")
        for record in records:
            handle.write("\t".join([
                record["reference"],
                str(record["taxonomy"]["name"]),
                str(record["taxonomy"]["genus"]),
                str(record["taxonomy"]["family"]),
                record["call"],
                str(record["reads"]["total"]),
                str(record["reads"]["rpm"]),
                str(record["coverage"]["breadth_fraction"]),
                str(record["coverage"]["depth_median"]),
                str(record["identity"]["mean_percent"]),
                str(record["identity"].get("below_species_demarcation", "")).lower(),
                str(record["evenness"]),
                str(record["dispersion"]),
                str(record["confidence_percent"]),
                str(record["consensus"]["tie_positions"]),
                str(record.get("confirmation_required", True)).lower(),
                ";".join(record.get("flags", [])),
            ]) + "\n")
    return path


def write_results_json(path, payload):
    with open(path, "w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2)
        handle.write("\n")
    return path


def write_hits_jsonl(path, hits):
    """One JSON object per retained alignment, per docs/project/DATA_CONTRACT.md section 2."""

    with open(path, "w", encoding="utf-8") as handle:
        for hit in hits:
            handle.write(json.dumps(hit, separators=(",", ":")) + "\n")
    return path


def below_demarcation_note(record):
    """The sentence that goes under a record whose identity is below the
    species demarcation, or ``None``. One wording, used by every interface."""

    if not record["identity"].get("below_species_demarcation"):
        return None
    return (
        "below the species demarcation: evidence of a virus in genus %s, "
        "NOT of %s." % (
            record["taxonomy"].get("genus") or "(unplaced)",
            str(record["taxonomy"]["name"])[:40],
        )
    )


def status_line(payload):
    """One line for a status bar. Never the call without the caveat beside it.

    The window's first status bar read "0 detected, 1 weak" for a sample below
    the species demarcation and said nothing else, which hid the one thing the
    reader most needed. The count of such records is part of the line.
    """

    records = payload.get("viruses", [])
    if not records:
        return "No reference in this catalogue had a retained alignment"
    counts = {}
    for record in records:
        counts[record["call"]] = counts.get(record["call"], 0) + 1
    parts = ["%d %s" % (counts[call], call.replace("_", " "))
             for call in ("detected", "weak", "below_threshold") if counts.get(call)]
    divergent = sum(
        1 for record in records if record["identity"].get("below_species_demarcation"))
    if divergent:
        parts.append("%d below the species demarcation (genus-level evidence only)"
                     % divergent)
    warnings = sum(1 for flag in payload.get("flags", []) if flag["severity"] != "info")
    if warnings:
        parts.append("%d QC warning%s" % (warnings, "" if warnings == 1 else "s"))
    return "Reads aligned to %d reference%s: %s" % (
        len(records), "" if len(records) == 1 else "s", ", ".join(parts))


def host_line(run):
    """What host subtraction did, in one line. Never silent either way."""

    host = run.get("host_subtraction")
    if not host:
        return "host subtraction: none (no --host-db given)"
    total = host.get("reads_removed", 0) + host.get("reads_kept", 0)
    share = (100.0 * host.get("reads_removed", 0) / total) if total else 0.0
    return "host subtraction: %d of %d reads (%.1f%%) removed against %s" % (
        host.get("reads_removed", 0), total, share, host.get("name", "?"))


def host_text(run):
    """The same, without its label: for a row that has the label already."""

    return host_line(run).split(": ", 1)[1]


def reference_block(record):
    """One reference, one fact to a line.

    The form is PVDP's result block. The order is this tool's: the call, the
    mean identity, the score and the flags come first and together, because
    any one of them read alone misleads, and a record below the species
    demarcation says so directly under its name. A fact the record does not
    carry is left out; nothing is printed as a guess.
    """

    taxonomy = record.get("taxonomy") or {}
    title = "%s, %s" % (taxonomy.get("name") or "(unnamed)", record.get("reference", "?"))
    placed = "/".join(str(taxonomy[key]) for key in ("genus", "family") if taxonomy.get(key))
    if placed:
        title += " (%s)" % placed
    lines = [title]
    note = below_demarcation_note(record)
    if note:
        lines.append("  ! " + note)

    identity = (record.get("identity") or {}).get("mean_percent")
    reads = record.get("reads") or {}
    coverage = record.get("coverage") or {}
    evalue = (record.get("evalue") or {}).get("median")
    facts = [
        ("Call", record.get("call")),
        ("Mean identity", "n/a" if identity is None else "%.1f%%" % identity),
        ("Confidence score", None if record.get("confidence_percent") is None else
         "%.1f (read distribution, not a probability)" % record["confidence_percent"]),
        ("Flags", ", ".join(record["flags"]) or "none" if "flags" in record else None),
        ("Reads", None if reads.get("total") is None else console.count(reads["total"])),
        ("Reads per million", None if reads.get("rpm") is None
         else "{:,.1f}".format(reads["rpm"])),
        ("Breadth of coverage", None if coverage.get("breadth_fraction") is None
         else "%.1f%%" % (100 * coverage["breadth_fraction"])),
        ("Median depth", None if coverage.get("depth_median") is None
         else "%.1f" % coverage["depth_median"]),
        ("Median E-value", None if evalue is None else "%.1e" % evalue),
        ("Evenness", None if record.get("evenness") is None else "%.2f" % record["evenness"]),
        ("Dispersion", None if record.get("dispersion") is None
         else "%.2f" % record["dispersion"]),
    ]
    lines.extend(console.block_row(label, value) for label, value in facts if value is not None)
    return lines


def _text_row(record):
    identity = record["identity"]["mean_percent"]
    return "%-14s %-30s %-16s %8s %10s %7.1f%% %6s%% %5.1f" % (
        record["reference"],
        str(record["taxonomy"]["name"])[:30],
        record["call"],
        record["reads"]["total"],
        record["reads"]["rpm"],
        100 * record["coverage"]["breadth_fraction"],
        "n/a" if identity is None else ("%.1f" % identity),
        record["confidence_percent"],
    )


def render_text_report(payload, full=False):
    """The plain-text summary the CLI prints. Deliberately unglamorous.

    The wording is neutral by design: a row says reads aligned to a reference,
    not that a plant is infected. The call, the mean identity and the flags are
    on the same line, because reading any one of them alone is how a divergent
    hit gets mistaken for the species named beside it.

    A run that reports more than ``groups.SUMMARY_ABOVE`` references is
    printed by name group, one row for each group's leading reference, and
    says where every reference is. ``full`` prints a row for each instead.
    """

    lines = []
    for line in constraints.banner().splitlines():
        lines.append("! " + line)
    lines.append("")
    run = payload.get("run", {})
    lines.append("%s, run %s" % (DISPLAY_NAME, run.get("run_id", "?")))
    lines.append(console.row("Sample", run.get("sample", "?")))
    catalogue = payload.get("catalogue", {})
    lines.append(console.row("Catalogue", "%s %s (%s references searched)" % (
        catalogue.get("catalogue_id", "?"),
        catalogue.get("version") or "(unversioned)",
        console.count(catalogue.get("record_count", "?")),
    )))
    # What kind of database stood behind this result is part of the result.
    catalogue_class = catalogue.get("catalogue_class")
    if catalogue_class:
        lines.append(console.row("Catalogue class", catalogue_class))
        note = catalogue.get("catalogue_class_description")
        if note and catalogue_class != "custom":
            for line in constraints._wrap(note, 75):
                lines.append("  ! " + line)
    lines.append(console.row("Reads", "%s total, %s non-redundant" % (
        console.count(run.get("total_reads", "?")),
        console.count(run.get("collapsed_reads", "?")))))
    lines.append(console.row("Host subtraction", host_text(run)))
    lines.append("")

    records = payload.get("viruses", [])
    header = "%-14s %-30s %-16s %8s %10s %8s %7s %6s" % (
        "ACCESSION", "CLOSEST REFERENCE", "CALL", "READS", "RPM", "BREADTH", "IDENT", "CONF")
    if not records:
        lines.append("No reference in this catalogue had a retained alignment.")
        lines.append(
            "A virus absent from the catalogue above cannot be reported, so this "
            "is not evidence that the sample is free of viruses."
        )
    elif groups.is_long(records) and not full:
        grouped = groups.groups_of(records)
        calls = {}
        for record in records:
            calls[record.get("call")] = calls.get(record.get("call"), 0) + 1
        lines.append("Reads aligned to %d references (%s) in %d name group%s." % (
            len(records), groups.calls_text(calls), len(grouped),
            "" if len(grouped) == 1 else "s"))
        lines.append("This is sequence similarity, not a diagnosis.")
        lines.append("")
        lines.extend(constraints._wrap(groups.WHY_MANY % blast.MAX_TARGET_SEQS, 79))
        lines.append("")
        lines.extend(constraints._wrap(
            "One row per name group: its leading reference, the one with the strongest "
            "call, then the most reads. " + groups.RULE, 79))
        lines.append("")
        lines.append(header)
        shown = grouped[:groups.GROUP_LIMIT]
        for group in shown:
            lines.append(_text_row(group["leader"]))
            lines.append("%-14s   -> %s" % ("", groups.line(group)))
            note = below_demarcation_note(group["leader"])
            if note:
                lines.append("%-14s   -> %s" % ("", note))
        lines.append("")
        if len(shown) < len(grouped):
            lines.append("The %d strongest name groups of %d are printed."
                         % (len(shown), len(grouped)))
        lines.extend(constraints._wrap(
            "Every one of the %d references has its own row in %s_summary.tsv, in the "
            "results folder. `virusmapper report RUN --full` prints them all."
            % (len(records), run.get("sample", "SAMPLE")), 79))
    else:
        lines.append(
            "Reads aligned to the following references. This is sequence "
            "similarity, not a diagnosis."
        )
        lines.append("")
        lines.append(header)
        for record in records:
            lines.append(_text_row(record))
            note = below_demarcation_note(record)
            if note:
                lines.append("%-14s   -> %s" % ("", note))
        # Under the table, the same records one fact to a line. A list long
        # enough to be printed in full with --full is a table and no more.
        if not groups.is_long(records):
            for record in records:
                lines.append("")
                lines.extend(reference_block(record))
    lines.append("")
    flags = payload.get("flags", [])
    if flags:
        lines.append("QC flags:")
        for flag in flags:
            lines.append("  [%s] %s x%s" % (flag["severity"], flag["flag"], flag["count"]))
            lines.append("  %s %s" % (" " * (len(flag["severity"]) + 2), flag["description"]))
        lines.append("")
    lines.extend(constraints.notice_lines())
    return "\n".join(lines)
