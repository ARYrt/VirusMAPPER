"""Output writers: FASTA, TSV, JSON.

All of them open their file in ``w``. The legacy writers used ``a+``, so a
second run over the same sample produced a file containing both runs' records
concatenated with no separator.

FASTA headers are sanitized: the legacy writer interpolated the catalogue's
description, host and country straight into a tab-separated header line, which
breaks any downstream parser on a field containing a tab or a newline.
"""

import json
import re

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
            header = ">%s %s reads=%s rpm=%s breadth=%s identity=%s confidence=%s call=%s" % (
                sanitize_header_field(accession),
                sanitize_header_field(reference.name),
                record["reads"]["total"],
                record["reads"]["rpm"],
                record["coverage"]["breadth_fraction"],
                record["identity"]["mean_percent"],
                record["confidence_percent"],
                record["call"],
            )
            handle.write(header + "\n")
            for index in range(0, len(consensus), 70):
                handle.write(consensus[index:index + 70] + "\n")
    return path


SUMMARY_COLUMNS = (
    "reference", "name", "genus", "family", "call", "reads", "rpm",
    "breadth_fraction", "depth_median", "identity_percent", "evenness",
    "dispersion", "confidence_percent", "tie_positions", "flags",
)


def write_summary_tsv(path, records):
    with open(path, "w") as handle:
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
                str(record["evenness"]),
                str(record["dispersion"]),
                str(record["confidence_percent"]),
                str(record["consensus"]["tie_positions"]),
                ";".join(record.get("flags", [])),
            ]) + "\n")
    return path


def write_results_json(path, payload):
    with open(path, "w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2)
        handle.write("\n")
    return path


def write_hits_jsonl(path, hits):
    """One JSON object per retained alignment, per DATA_CONTRACT.md section 2."""

    with open(path, "w", encoding="utf-8") as handle:
        for hit in hits:
            handle.write(json.dumps(hit, separators=(",", ":")) + "\n")
    return path


def render_text_report(payload):
    """The plain-text summary the CLI prints. Deliberately unglamorous."""

    lines = []
    run = payload.get("run", {})
    lines.append("VirusMAPPER run %s" % run.get("run_id", "?"))
    lines.append("sample: %s" % run.get("sample", "?"))
    lines.append("catalogue: %s %s" % (
        payload.get("catalogue", {}).get("catalogue_id", "?"),
        payload.get("catalogue", {}).get("version") or "(unversioned)",
    ))
    lines.append("reads: %s total, %s non-redundant" % (
        run.get("total_reads", "?"), run.get("collapsed_reads", "?")))
    lines.append("")

    records = payload.get("viruses", [])
    if not records:
        lines.append("No reference had a retained alignment.")
    else:
        lines.append("%-14s %-32s %-16s %8s %10s %8s %6s" % (
            "ACCESSION", "VIRUS", "CALL", "READS", "RPM", "BREADTH", "CONF"))
        for record in records:
            lines.append("%-14s %-32s %-16s %8s %10s %7.1f%% %5.1f" % (
                record["reference"],
                str(record["taxonomy"]["name"])[:32],
                record["call"],
                record["reads"]["total"],
                record["reads"]["rpm"],
                100 * record["coverage"]["breadth_fraction"],
                record["confidence_percent"],
            ))
    lines.append("")
    flags = payload.get("flags", [])
    if flags:
        lines.append("QC flags:")
        for flag in flags:
            lines.append("  [%s] %s x%s - %s" % (
                flag["severity"], flag["flag"], flag["count"], flag["description"]))
    lines.append("")
    lines.append(
        "Confidence is the empirical logistic of Gutierrez et al. 2021 (PMPP 113:101604) "
        "over coverage evenness and dispersion. It is NOT a probability of infection."
    )
    lines.append(
        "High-throughput sequencing does not establish causality. Confirm every detection "
        "with an independent targeted assay (EPPO PM 7/151)."
    )
    return "\n".join(lines)
