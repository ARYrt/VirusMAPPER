"""Build a reference catalogue from a GenBank flat file the user supplies.

This is the bring-your-own-database path. It takes a `.gb`/`.gbk` file -- what
you get from NCBI's "Send to: File, GenBank" button, or from
``virusmapper db fetch`` -- and writes a catalogue directory that
``virusmapper run --db`` accepts:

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


def _sanitize(value):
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
    return cleaned[:200] or None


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
          mask=False, ictv_msl=None, progress=None):
    """Write a catalogue directory. Returns its metadata."""

    if exclude_unverified is None:
        exclude_unverified = DEFAULT_EXCLUDE_UNVERIFIED
    os.makedirs(out_dir, exist_ok=True)

    seen = {}
    duplicates = []
    skipped_unverified = []
    skipped_empty = []

    for path in genbank_paths:
        if progress:
            progress("reading %s" % os.path.basename(path))
        for record in genbank.parse(path):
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
        "notes": (
            "Built from GenBank flat files on disk. Taxonomy is whatever the "
            "GenBank records state; no ICTV release was consulted unless "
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
                    "source": "GenBank flat file",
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
