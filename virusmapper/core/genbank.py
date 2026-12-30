"""Read a GenBank flat file into catalogue records.

This replaces ARYrt/Genbank-Info-Extractor, which is where the 13-column
``Databases/database_viral.tsv`` in this repository came from: its output
columns are exactly ``catalogue.LEGACY_COLUMNS``, in order. It is MIT licensed
and the same author's, so it is folded in rather than depended on.

It is rewritten rather than copied, because the original has one defect that
silently attaches metadata to the wrong accession. It collects each field into
its own list and then does ``dict(zip(code, host_l))`` at the end, so the lists
only line up while every record contributes exactly one value to every list. A
record with two ``/host`` qualifiers -- a second one on a feature other than
``source`` -- appends twice, every later record shifts by one, and the table
comes out with the right columns against the wrong accessions, with nothing to
show that it happened. Here each record is a dict built and closed before the
next one starts, so a repeated qualifier can only affect its own record.

Four smaller defects from the original, also fixed here:

* The family was appended before stripping, so every value in that column of
  the shipped TSV carries a leading space and, where present, a trailing
  period. Reproduced by running the original over its own ``sequences_test.gb``.
* Only the two lines after ``ORGANISM`` were read, so a lineage that puts the
  family or genus further down came out as ``nd``. Several records in the
  original's own test file lose their genus this way.
* GC content counted lowercase ``acgt`` only, so an uppercase ``ORIGIN`` block
  gives zero and then divides by zero.
* Both outputs were opened ``a+``, so running it twice doubled the database.

Nothing here reaches the network. The GenBank file is downloaded by the user,
or by ``virusmapper db fetch``, which is a separate step with its own throttle
and cache. See docs/project/NCBI_CLIENT.md.
"""

import re

#: A record is closed on this line, not on the next LOCUS, so a truncated file
#: loses only its last record instead of merging two.
TERMINATOR = "//"

_SOURCE_QUALIFIERS = {
    "host": "host",
    "isolate": "isolate",
    "strain": "isolate",
    "country": "country",
    "geo_loc_name": "country",  # NCBI renamed /country to /geo_loc_name in 2023
    "segment": "segment",
}

_QUALIFIER = re.compile(r'^\s{15,}/([A-Za-z_]+)="?([^"]*)"?\s*$')
_FEATURE_KEY = re.compile(r"^\s{5}(\S+)\s")


class GenBankError(ValueError):
    """The error raised when a GenBank file is cut short or a record has no accession."""

    pass


def _lineage_fields(lineage):
    """Family and genus from the full taxonomic lineage.

    The lineage is the semicolon-separated list under ORGANISM. The family is
    the rank ending in ``viridae``; the genus is the last rank before the
    organism name, which for viruses conventionally ends in ``virus`` or
    ``viroid``. Either may be absent -- a great many virus records are placed
    only to order -- and absent is reported as ``None``, not as a guess.
    """

    ranks = [rank.strip().rstrip(".") for rank in lineage.split(";")]
    # "unclassified Foveavirus" is a holding rank for a species in Foveavirus
    # that has no species placement yet. The genus is Foveavirus.
    ranks = [
        rank[len("unclassified "):] if rank.startswith("unclassified ") else rank
        for rank in ranks
    ]
    ranks = [rank for rank in ranks if rank]
    family = next((rank for rank in ranks if rank.endswith("viridae")), None)
    genus = None
    for rank in reversed(ranks):
        if rank.endswith(("virus", "viroid", "satellite")) and rank != family:
            genus = rank
            break
    return family, genus


def gc_percent(sequence):
    """GC as a percentage of unambiguous bases, case-insensitively.

    Ambiguity codes are excluded from the denominator rather than counted as
    not-GC, which is the only reading that does not drift with sequence
    quality. Returns None for a sequence with no unambiguous base.
    """

    lowered = sequence.lower()
    g = lowered.count("g")
    c = lowered.count("c")
    a = lowered.count("a")
    t = lowered.count("t") + lowered.count("u")
    total = g + c + a + t
    if not total:
        return None
    return round(100.0 * (g + c) / total, 2)


def parse(path, encoding="utf-8"):
    """Yield one dict per record in a GenBank flat file.

    Keys: accession, definition, organism, family, genus, length, topology,
    molecule_type, host, isolate, country, segment, pubmed, is_refseq,
    is_unverified, sequence, gc_percent. Anything the record does not state is
    ``None``, never ``"nd"`` and never a guess.
    """

    with open(path, "r", encoding=encoding, errors="replace") as handle:
        record = None
        section = None
        feature = None
        lineage = []
        sequence = []

        for raw in handle:
            line = raw.rstrip("\n")

            if line.startswith("LOCUS"):
                record = {key: None for key in (
                    "accession", "definition", "organism", "family", "genus",
                    "length", "topology", "molecule_type", "host", "isolate",
                    "country", "segment", "pubmed", "sequence", "gc_percent",
                )}
                record["is_refseq"] = False
                record["is_unverified"] = False
                lineage = []
                sequence = []
                section = "header"
                feature = None
                fields = line.split()
                # LOCUS <name> <length> bp <mol> <topology> <division> <date>
                for index, field in enumerate(fields):
                    if field == "bp" and index:
                        try:
                            record["length"] = int(fields[index - 1])
                        except ValueError:
                            record["length"] = None
                        if index + 1 < len(fields):
                            record["molecule_type"] = fields[index + 1]
                        break
                if "circular" in fields:
                    record["topology"] = "circular"
                elif "linear" in fields:
                    record["topology"] = "linear"
                continue

            if record is None:
                continue

            if line.startswith(TERMINATOR):
                record["sequence"] = "".join(sequence)
                if record["sequence"]:
                    record["gc_percent"] = gc_percent(record["sequence"])
                if record["organism"] and (record["family"] is None
                                           or record["genus"] is None):
                    family, genus = _lineage_fields(" ".join(lineage))
                    record["family"] = record["family"] or family
                    record["genus"] = record["genus"] or genus
                if not record["accession"]:
                    raise GenBankError(
                        "a record in %s has no VERSION line, so it cannot be "
                        "keyed by accession" % path
                    )
                yield record
                record = None
                section = None
                continue

            if line.startswith("ORIGIN"):
                section = "sequence"
                continue

            if section == "sequence":
                # "        1 agcttttcat tctgactgca ..." -- drop the coordinate.
                parts = line.split()
                if parts and parts[0].isdigit():
                    sequence.append("".join(parts[1:]))
                else:
                    sequence.append("".join(parts))
                continue

            if line.startswith("FEATURES"):
                section = "features"
                continue

            if section == "features":
                key = _FEATURE_KEY.match(line)
                if key:
                    feature = key.group(1)
                    continue
                # Only the `source` feature describes the specimen. The
                # original read these qualifiers from every feature, which is
                # how a second /host desynchronised the whole table.
                if feature != "source":
                    continue
                qualifier = _QUALIFIER.match(line)
                if qualifier:
                    name, value = qualifier.group(1), qualifier.group(2).strip()
                    field = _SOURCE_QUALIFIERS.get(name)
                    # First value wins. A repeat is this record's own problem
                    # and cannot shift any other record.
                    if field and value and record[field] is None:
                        record[field] = value
                continue

            # Header section.
            if line.startswith("VERSION"):
                parts = line.split()
                if len(parts) > 1:
                    record["accession"] = parts[1]
            elif line.startswith("DEFINITION"):
                record["definition"] = line[len("DEFINITION"):].strip().rstrip(".")
                section = "definition"
            elif section == "definition" and line.startswith("  "):
                record["definition"] = (
                    (record["definition"] or "") + " " + line.strip().rstrip(".")
                ).strip()
            elif line.startswith("KEYWORDS"):
                keywords = line[len("KEYWORDS"):].strip()
                record["is_refseq"] = "RefSeq" in keywords
                record["is_unverified"] = "UNVERIFIED" in keywords.upper()
                section = "header"
            elif line.startswith("  ORGANISM"):
                record["organism"] = line[len("  ORGANISM"):].strip()
                section = "organism"
            elif section == "organism" and line.startswith("    "):
                # The lineage continues for as many lines as it needs. The
                # original read exactly two.
                lineage.append(line.strip())
            elif line.lstrip().startswith("PUBMED"):
                if record["pubmed"] is None:
                    pubmed = line.split("PUBMED", 1)[1].strip()
                    record["pubmed"] = pubmed or None
                section = "header"
            elif line[:1].strip():
                section = "header"

        if record is not None:
            raise GenBankError(
                "%s ends inside a record (no '//' terminator); it is truncated"
                % path
            )
