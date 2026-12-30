"""Build a reference catalogue from files the user supplies.

This is the bring-your-own-database path, and it is meant to be the normal way
to use the tool rather than an advanced one. It takes GenBank flat files (what
NCBI's "Send to: File, GenBank" button gives you), plain FASTA files, or both
at once -- told apart by content, not by extension -- and writes a catalogue
directory that ``virusmapper run --db`` accepts:

    <out>/catalogue.json    the records, per DATA_CONTRACT.md section 1
    <out>/sequences.fasta   the sequences, one accession per header
    <out>/sequences.n*      the BLAST index, written by `db index`

No network access and no NCBI API key are needed for this step: the GenBank
file is already on disk. That is deliberate. The tool has to work on a lab
machine with no internet, and a database build that requires a live API is a
database build that fails on the day it is needed.

Sequences can be masked with DustMasker and WindowMasker, which is what PVDP
does to its virus database (Gutierrez et al. 2021, section 2.2: DUST at window
64, level 20, linker 1, plus WindowMasker at defaults). Masking is off by
default here because it changes what the search can find, and turning it on
should be a decision the user makes and the manifest records.
"""

import datetime
import hashlib
import json
import os
import subprocess

from virusmapper.core import genbank, tools

#: Accessions whose record says UNVERIFIED are kept out of a screening
#: database by default. NCBI applies that keyword when it could not confirm
#: the sequence, and a reference you cannot trust produces a detection you
#: cannot trust.
DEFAULT_EXCLUDE_UNVERIFIED = True


class BuildError(RuntimeError):
    pass


#: What kind of catalogue this is. Recorded in the catalogue, copied into every
#: run manifest, and printed on every report, so a result can never be read
#: without knowing what sort of database stood behind it.
CLASS_CUSTOM = "custom"
CLASS_DEMO = "demo"
CLASS_THESIS_TEST = "thesis_test"

CLASS_LEGACY_TABLE = "legacy_table"

CLASS_DESCRIPTIONS = {
    CLASS_LEGACY_TABLE: (
        "A table in the thesis version's 13-column format, read directly: no "
        "version, no build date, no topology, no record of how it was curated. "
        "Convert it with `virusmapper db import` to give it a manifest."
    ),
    CLASS_CUSTOM: (
        "A catalogue built by its user with `virusmapper db build`. Its scope "
        "and curation are whatever its builder chose and recorded."
    ),
    CLASS_DEMO: (
        "The five-genome demo catalogue shipped for the walkthrough. Not a "
        "screening database."
    ),
    CLASS_THESIS_TEST: (
        "The 27 April 2020 snapshot built for the university thesis. A test "
        "database, not an audited reference catalogue: its curation criteria "
        "were not recorded and no build script survives."
    ),
}

METADATA_COLUMNS = (
    "accession", "name", "family", "genus", "topology", "host", "country",
    "segment",
)


def sniff(path):
    """"genbank" or "fasta", from the first meaningful line, not the extension."""

    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            stripped = line.strip()
            if not stripped:
                continue
            if stripped.startswith(">"):
                return "fasta"
            if stripped.startswith("LOCUS"):
                return "genbank"
            break
    raise BuildError(
        "%s is neither GenBank (starts with LOCUS) nor FASTA (starts with >)" % path
    )


def _fasta_records(path):
    """FASTA records in the same shape genbank.parse yields.

    A FASTA header states an identifier and a free-text description and nothing
    else, so family, genus, host and the rest are None, and topology is not
    known. It is recorded as linear and flagged as an assumption; supply a
    metadata table to state it.
    """

    from virusmapper.core import seqio

    for header, sequence in seqio.read_fasta(path):
        if not header.split():
            raise BuildError("%s has a record with an empty header" % path)
        accession, description = split_fasta_header(header)
        yield {
            "accession": accession,
            "definition": description,
            "organism": description,
            "family": None, "genus": None,
            "length": len(sequence),
            "topology": None,
            "molecule_type": None,
            "host": None, "isolate": None, "country": None, "segment": None,
            "pubmed": None,
            "is_refseq": False, "is_unverified": False,
            "sequence": sequence,
            "gc_percent": genbank.gc_percent(sequence),
            "_source": "FASTA",
        }


def split_fasta_header(header):
    """The accession and the description of a FASTA header.

    Three spellings reach this from NCBI's own pages: ``NC_001616.1 Potato
    virus Y, complete genome`` (Nucleotide), ``ref|NC_001616.1| Potato virus
    Y`` (older downloads and BLAST databases), and ``NC_001616.1 |Potato virus
    Y, complete genome`` (the NCBI Virus download, whose default title is the
    accession, a bar, and the GenBank title). The bar is punctuation in all of
    them and never part of the name.
    """

    parts = header.split(None, 1)
    first = parts[0]
    accession = genbank_safe_accession(first)
    position = first.find(accession)
    inside = first[position + len(accession):] if position >= 0 else ""
    rest = parts[1] if len(parts) > 1 else ""
    description = (inside.strip("|") + " " + rest).strip().lstrip("|").strip()
    return accession, description or None


def genbank_safe_accession(token):
    """`ref|NC_001616.1|` -> `NC_001616.1`, so it reconciles with BLAST output."""

    from virusmapper.core.blast import normalize_accession

    return normalize_accession(token)


def read_metadata(path):
    """A tab-separated table that states what the sequence files do not.

    The first line is a header naming columns from METADATA_COLUMNS;
    `accession` is required. An unknown column is an error rather than being
    ignored, because a misspelt `topolgy` that silently did nothing would leave
    a circular genome recorded as linear.
    """

    table = {}
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        header = None
        for number, line in enumerate(handle, start=1):
            line = line.rstrip("\r\n")
            if not line.strip() or line.startswith("#"):
                continue
            fields = [field.strip() for field in line.split("\t")]
            if header is None:
                header = [field.lower() for field in fields]
                unknown = sorted(set(header) - set(METADATA_COLUMNS))
                if unknown:
                    raise BuildError(
                        "%s: unknown column(s) %s. Allowed: %s"
                        % (path, ", ".join(unknown), ", ".join(METADATA_COLUMNS))
                    )
                if "accession" not in header:
                    raise BuildError("%s: no `accession` column" % path)
                continue
            if len(fields) != len(header):
                raise BuildError(
                    "%s line %d: %d fields, the header has %d"
                    % (path, number, len(fields), len(header))
                )
            row = dict(zip(header, fields))
            accession = row.pop("accession")
            topology = row.get("topology")
            if topology and topology.lower() not in ("linear", "circular"):
                raise BuildError(
                    "%s line %d: topology must be linear or circular, not %r"
                    % (path, number, topology)
                )
            if accession in table:
                raise BuildError("%s line %d: %s appears twice" % (path, number, accession))
            table[accession] = {key: (value or None) for key, value in row.items()}
    return table


def _sanitize(value, limit=200):
    """GenBank free text goes into a FASTA header and a JSON field.

    Strip anything that would break a FASTA header or let a crafted record
    inject a second record. Required by the brief: sanitize FASTA headers.
    """

    if value is None:
        return None
    cleaned = "".join(
        character if character.isprintable() and character not in ">\r\n\t|"
        else " "
        for character in str(value)
    )
    cleaned = " ".join(cleaned.split())
    return cleaned[:limit] or None


def _write_fasta(records, path):
    with open(path, "w", encoding="utf-8", newline="\n") as handle:
        for record in records:
            handle.write(">%s\n" % record["accession"])
            sequence = record["sequence"]
            for start in range(0, len(sequence), 70):
                handle.write(sequence[start:start + 70] + "\n")


def _mask(fasta_path, out_path, progress=None):
    """DustMasker then WindowMasker, with PVDP's parameters.

    Two passes, because they find different things: DUST finds low-complexity
    runs, WindowMasker finds repeats that are over-represented in this
    particular set. Both write soft-masked (lowercase) output, which BLAST
    honours with -soft_masking true.
    """

    tools.require("dustmasker", "windowmasker")
    dust = tools.find("dustmasker")
    window = tools.find("windowmasker")

    dusted = out_path + ".dust.tmp"
    counts = out_path + ".counts.tmp"
    try:
        if progress:
            progress("masking low-complexity regions (DustMasker)")
        _run([
            dust.path, "-in", fasta_path, "-out", dusted,
            "-outfmt", "fasta", "-window", "64", "-level", "20", "-linker", "1",
        ])
        if progress:
            progress("counting repeats (WindowMasker, pass 1 of 2)")
        _run([
            window.path, "-in", dusted, "-infmt", "fasta",
            "-mk_counts", "-out", counts,
        ])
        if progress:
            progress("masking repeats (WindowMasker, pass 2 of 2)")
        _run([
            window.path, "-in", dusted, "-infmt", "fasta",
            "-ustat", counts, "-outfmt", "fasta", "-dust", "false",
            "-out", out_path,
        ])
    finally:
        for temporary in (dusted, counts):
            if os.path.isfile(temporary):
                os.remove(temporary)
    return {
        "dustmasker": dust.as_record(),
        "windowmasker": window.as_record(),
        "dust_parameters": {"window": 64, "level": 20, "linker": 1},
        "windowmasker_parameters": "defaults",
        "basis": "Gutierrez et al. 2021 section 2.2",
    }


def _run(argv):
    completed = subprocess.run(argv, capture_output=True, text=True, check=False)
    if completed.returncode != 0:
        raise BuildError(
            "%s failed (exit %d): %s"
            % (os.path.basename(argv[0]), completed.returncode,
               (completed.stderr or "").strip()[:500])
        )
    return completed


def _sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def build(genbank_paths, out_dir, catalogue_id=None, exclude_unverified=None,
          mask=False, ictv_msl=None, progress=None, metadata_path=None,
          catalogue_class=CLASS_CUSTOM, description=None, query=None):
    """Write a catalogue directory. Returns its metadata.

    ``genbank_paths`` may mix GenBank and FASTA files; each is sniffed.
    ``metadata_path`` is an optional table stating what the sequence files do
    not. ``description`` and ``query`` are free text the builder supplies about
    what the catalogue is for and how its sequences were chosen -- the two
    things the thesis database never recorded.
    """

    if exclude_unverified is None:
        exclude_unverified = DEFAULT_EXCLUDE_UNVERIFIED
    if catalogue_class not in CLASS_DESCRIPTIONS:
        raise BuildError("unknown catalogue class: %r" % catalogue_class)
    os.makedirs(out_dir, exist_ok=True)
    overlay = read_metadata(metadata_path) if metadata_path else {}

    seen = {}
    duplicates = []
    skipped_unverified = []
    skipped_empty = []

    for path in genbank_paths:
        if progress:
            progress("reading %s" % os.path.basename(path))
        kind = sniff(path)
        reader = genbank.parse(path) if kind == "genbank" else _fasta_records(path)
        for record in reader:
            record.setdefault("_source", "GenBank flat file")
            accession = record["accession"]
            if not record["sequence"]:
                # A CONTIG or WGS record has no ORIGIN block. It cannot be
                # searched, so it is left out and named, not dropped silently.
                skipped_empty.append(accession)
                continue
            if exclude_unverified and record["is_unverified"]:
                skipped_unverified.append(accession)
                continue
            if accession in seen:
                # The original keyed everything through dict(zip(...)), which
                # kept the last duplicate and said nothing.
                duplicates.append(accession)
                continue
            seen[accession] = record

    if not seen:
        raise BuildError(
            "no usable records: %d had no sequence, %d were UNVERIFIED, "
            "%d were duplicates"
            % (len(skipped_empty), len(skipped_unverified), len(duplicates))
        )

    # The metadata table has to name records that exist. A row for an
    # accession that is not in the sequences is almost always a typo, and
    # applying nothing in silence would leave the user believing it took.
    unmatched = sorted(set(overlay) - set(seen))
    if unmatched:
        raise BuildError(
            "the metadata table names %d accession(s) that are not in the "
            "sequence files: %s%s"
            % (len(unmatched), ", ".join(unmatched[:5]),
               "" if len(unmatched) <= 5 else " ...")
        )
    topology_assumed = []
    for accession, record in seen.items():
        for key, value in overlay.get(accession, {}).items():
            if value is None:
                continue
            if key == "name":
                record["organism"] = value
            elif key == "topology":
                record["topology"] = value.lower()
            else:
                record[key] = value
        if record["topology"] is None:
            record["topology"] = "linear"
            record["_topology_assumed"] = True
            topology_assumed.append(accession)

    records = [seen[key] for key in sorted(seen)]
    fasta_path = os.path.join(out_dir, "sequences.fasta")
    _write_fasta(records, fasta_path)

    masking = None
    if mask:
        masked = os.path.join(out_dir, "sequences.masked.fasta")
        masking = _mask(fasta_path, masked, progress=progress)
        os.replace(masked, fasta_path)

    document = {
        "catalogue_id": catalogue_id or os.path.basename(os.path.abspath(out_dir)),
        "version": datetime.datetime.now(datetime.timezone.utc).strftime("%Y%m%d"),
        "catalogue_class": catalogue_class,
        "catalogue_class_description": CLASS_DESCRIPTIONS[catalogue_class],
        # The two things the thesis database never wrote down. Free text, the
        # builder's own words, and null rather than invented when not given.
        "description": _sanitize(description, limit=4000),
        "selection_query": _sanitize(query, limit=4000),
        "built_by": "virusmapper db build",
        "built_at": datetime.datetime.now(datetime.timezone.utc).isoformat(
            timespec="seconds"),
        "sources": [os.path.basename(path) for path in genbank_paths],
        "sequence_file": "sequences.fasta",
        "blast_db_name": "sequences",
        "ictv_msl": ictv_msl,
        "masking": masking,
        "record_count": len(records),
        "excluded": {
            "unverified": sorted(set(skipped_unverified)),
            "no_sequence": sorted(set(skipped_empty)),
            "duplicate_accessions": sorted(set(duplicates)),
        },
        # Named, not hidden: a circular genome recorded as linear loses
        # coverage at both ends, so the builder is told which records had no
        # stated topology and were assumed linear.
        "topology_assumed_linear": sorted(topology_assumed),
        "metadata_table": os.path.basename(metadata_path) if metadata_path else None,
        "notes": (
            "Built from files on disk. Taxonomy is whatever the source records "
            "or the metadata table state; no ICTV release was consulted unless "
            "ictv_msl is set above."
        ),
        "records": [
            {
                "accession": record["accession"],
                "molecule": {
                    "length": record["length"] or len(record["sequence"]),
                    "topology": record["topology"] or "linear",
                    "molecule_type": _sanitize(record["molecule_type"]),
                    "segment": _sanitize(record["segment"]),
                    "gc_percent": record["gc_percent"],
                },
                "taxonomy": {
                    "name": _sanitize(record["organism"] or record["definition"]
                                      or record["accession"]),
                    "definition": _sanitize(record["definition"]),
                    "family": _sanitize(record["family"]),
                    "genus": _sanitize(record["genus"]),
                    "ictv_species": None,
                    "ictv_msl": ictv_msl,
                },
                "specimen": {
                    "host": _sanitize(record["host"]),
                    "isolate": _sanitize(record["isolate"]),
                    "country": _sanitize(record["country"]),
                },
                "curation": {
                    "is_refseq": record["is_refseq"],
                    "is_unverified": record["is_unverified"],
                    "is_demo_slice": False,
                    "pubmed": _sanitize(record["pubmed"]),
                    "source": record.get("_source", "GenBank flat file"),
                    "topology_assumed": bool(record.get("_topology_assumed")),
                },
            }
            for record in records
        ],
    }

    catalogue_path = os.path.join(out_dir, "catalogue.json")
    with open(catalogue_path, "w", encoding="utf-8", newline="\n") as handle:
        json.dump(document, handle, indent=2)
        handle.write("\n")

    metadata = {key: value for key, value in document.items() if key != "records"}
    metadata["sequence_sha256"] = _sha256(fasta_path)
    metadata["catalogue_sha256"] = _sha256(catalogue_path)
    metadata["total_bases"] = sum(len(record["sequence"]) for record in records)
    metadata["path"] = out_dir
    return metadata


# --------------------------------------------------------------------------
# Importing a database that already exists
# --------------------------------------------------------------------------

#: The legacy snapshot, as documented from the group's own copies. Used only to
#: say whether an import matches it; never to label something that does not.
THESIS_SNAPSHOT = {
    "built": "2020-04-27",
    "sequences": 37019,
    "bases": 112542625,
    "masking": "DUST window 64, level 20, linker 1; WindowMasker defaults",
    "species": 2856,
    "genera": 137,
    "refseq_accessions": 2893,
}

#: The provenance statement stamped on a catalogue imported as the thesis test
#: database. The line about real sequencing outputs is the thesis author's own
#: account of what was done during the thesis. It is recorded as that, with its
#: source named, and it is not a validation claim: nothing here states how the
#: database performed, only that it was the one in use.
THESIS_PROVENANCE = (
    "Thesis test database. Built on 27 April 2020 specifically for the "
    "university thesis work. According to the thesis author, it was exercised "
    "during that work against real laboratory NGS sequencing outputs; that is "
    "a record of how it was used, not a validation, and no performance figure "
    "follows from it. Its curation criteria -- which hosts and taxa were "
    "included, how UNVERIFIED records, duplicates and segments were handled -- "
    "were not recorded, and no build script survives. It is not an audited "
    "reference catalogue. For screening, build a catalogue of your own with "
    "`virusmapper db build` and record what went into it."
)


def _legacy_records(path):
    """Records from a table in the thesis version's 13-column format."""

    from virusmapper.core.catalogue import Catalogue

    catalogue = Catalogue.load_legacy_tsv(path)
    for reference in catalogue:
        yield {
            "accession": reference.accession,
            "definition": reference.name,
            "organism": reference.name,
            # The predecessor wrote the family unstripped and "nd" for unknown.
            "family": _clean_legacy(reference.family),
            "genus": _clean_legacy(reference.genus),
            "length": reference.length,
            "topology": None,   # the table has no such column
            "molecule_type": None,
            "host": _clean_legacy(reference.host),
            "isolate": None,
            "country": _clean_legacy(reference.country),
            "segment": _clean_legacy(reference.segment),
            "pubmed": _clean_legacy(reference.pubmed),
            "is_refseq": False,
            "is_unverified": False,
            "sequence": reference.sequence,
            "gc_percent": genbank.gc_percent(reference.sequence),
            "_source": "legacy 13-column table",
        }


def _clean_legacy(value):
    if value is None:
        return None
    cleaned = str(value).strip().rstrip(".")
    return None if cleaned in ("", "nd", "None") else cleaned


def _blast_database_records(stem, progress=None):
    """Dump an existing BLAST nucleotide database with blastdbcmd.

    This is how a database that only exists as BLAST index files -- which is
    how the 2020 snapshot is distributed -- becomes a catalogue with a manifest.
    A BLAST database stores an identifier and a title per sequence and nothing
    else, so everything beyond those two is None.
    """

    tools.require("blastdbcmd")
    blastdbcmd = tools.find("blastdbcmd")
    if progress:
        progress("dumping the BLAST database with blastdbcmd")
    completed = _run([
        blastdbcmd.path, "-db", stem, "-entry", "all",
        "-outfmt", "%a\t%t\t%s",
    ])
    for line in completed.stdout.splitlines():
        if not line.strip():
            continue
        fields = line.split("\t")
        if len(fields) != 3:
            raise BuildError("unexpected blastdbcmd output line: %r" % line[:80])
        accession, title, sequence = fields
        yield {
            "accession": genbank_safe_accession(accession),
            "definition": title.strip() or None,
            "organism": title.strip() or None,
            "family": None, "genus": None,
            "length": len(sequence),
            "topology": None,
            "molecule_type": None,
            "host": None, "isolate": None, "country": None, "segment": None,
            "pubmed": None,
            "is_refseq": False, "is_unverified": False,
            # blastdbcmd returns soft-masked regions in lower case, which is
            # how an already-masked database keeps its masking through import.
            "sequence": sequence,
            "gc_percent": genbank.gc_percent(sequence),
            "_source": "BLAST database, via blastdbcmd",
        }


def import_database(source, out_dir, catalogue_id=None, thesis_test=False,
                    metadata_path=None, description=None, progress=None):
    """Turn a database that already exists into a catalogue with a manifest.

    ``source`` is a table in the thesis version's 13-column format, or the stem
    of a BLAST nucleotide database. With ``thesis_test`` the result is stamped
    as the thesis test database, and whether its size matches the documented
    27 April 2020 snapshot is recorded rather than assumed.
    """

    if os.path.isfile(source):
        reader = _legacy_records(source)
        source_kind = "legacy 13-column table"
    elif any(os.path.isfile(source + suffix) for suffix in (".nin", ".nal", ".nsq")):
        reader = _blast_database_records(source, progress=progress)
        source_kind = "BLAST database"
    else:
        raise BuildError(
            "%s is neither a table file nor the stem of a BLAST nucleotide "
            "database (no .nin, .nal or .nsq beside it)" % source
        )

    # Stage the records as FASTA plus a metadata table and reuse build(), so an
    # imported catalogue goes through exactly the checks a built one does.
    import tempfile

    with tempfile.TemporaryDirectory(prefix="virusmapper-import-") as work:
        staged_fasta = os.path.join(work, "import.fasta")
        staged_meta = os.path.join(work, "import.tsv")
        count = 0
        with open(staged_fasta, "w", encoding="utf-8", newline="\n") as fasta, \
                open(staged_meta, "w", encoding="utf-8", newline="\n") as meta:
            meta.write("\t".join(("accession", "name", "family", "genus", "host",
                                  "country", "segment")) + "\n")
            for record in reader:
                count += 1
                fasta.write(">%s\n%s\n" % (record["accession"], record["sequence"]))
                meta.write("\t".join(
                    (_sanitize(record[key]) or "") if key != "accession" else record[key]
                    for key in ("accession", "organism", "family", "genus", "host",
                                "country", "segment")
                ) + "\n")
        if not count:
            raise BuildError("%s holds no sequences" % source)

        if metadata_path:
            # The user's table overrides what the source stated.
            merged = read_metadata(staged_meta)
            for accession, row in read_metadata(metadata_path).items():
                if accession not in merged:
                    raise BuildError(
                        "the metadata table names %s, which is not in %s"
                        % (accession, source)
                    )
                merged[accession].update(
                    {key: value for key, value in row.items() if value is not None})
            columns = [c for c in METADATA_COLUMNS if c != "accession"]
            with open(staged_meta, "w", encoding="utf-8", newline="\n") as meta:
                meta.write("\t".join(["accession"] + columns) + "\n")
                for accession in sorted(merged):
                    meta.write("\t".join(
                        [accession] + [merged[accession].get(c) or "" for c in columns]
                    ) + "\n")

        metadata = build(
            [staged_fasta], out_dir,
            catalogue_id=catalogue_id,
            exclude_unverified=False,   # the source already made that choice
            mask=False,                 # never re-mask on import
            metadata_path=staged_meta,
            catalogue_class=CLASS_THESIS_TEST if thesis_test else CLASS_CUSTOM,
            description=THESIS_PROVENANCE if thesis_test else description,
            progress=progress,
        )

    # Record what the import was, and for a thesis import whether its size
    # matches the documented snapshot. Reported, never forced.
    catalogue_path = os.path.join(out_dir, "catalogue.json")
    with open(catalogue_path, "r", encoding="utf-8") as handle:
        document = json.load(handle)
    document["built_by"] = "virusmapper db import"
    document["imported_from"] = {
        "kind": source_kind,
        "name": os.path.basename(source),
    }
    document["sources"] = [os.path.basename(source)]
    # The staging table is an implementation detail; name the user's, or none.
    document["metadata_table"] = (
        os.path.basename(metadata_path) if metadata_path else None)
    if thesis_test:
        matches = (
            metadata["record_count"] == THESIS_SNAPSHOT["sequences"]
            and metadata["total_bases"] == THESIS_SNAPSHOT["bases"]
        )
        document["thesis_snapshot"] = dict(
            THESIS_SNAPSHOT,
            imported_sequences=metadata["record_count"],
            imported_bases=metadata["total_bases"],
            matches_documented_snapshot=matches,
        )
        document["curation_provenance"] = "unknown: not recorded, no build script survives"
    with open(catalogue_path, "w", encoding="utf-8", newline="\n") as handle:
        json.dump(document, handle, indent=2)
        handle.write("\n")

    metadata = {key: value for key, value in document.items() if key != "records"}
    metadata["catalogue_sha256"] = _sha256(catalogue_path)
    metadata["sequence_sha256"] = _sha256(os.path.join(out_dir, "sequences.fasta"))
    metadata["total_bases"] = sum(
        record["molecule"]["length"] for record in document["records"])
    metadata["path"] = out_dir
    return metadata
