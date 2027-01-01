"""The reference catalogue.

Replaces ``references.py``, which read an unnamed 13-column TSV with full
genomes inline, no version, no checksum and no topology, and returned ``None``
for any accession the BLAST index knew about but the table did not -- which
crashed the assembly step with a ``TypeError``.

Two formats are read: the JSON catalogue of docs/project/DATA_CONTRACT.md section 1, and the
legacy TSV, so existing installations keep working. A legacy table is loaded as
linear topology with no ICTV pin, and says so.
"""

import hashlib
import json
import os

from virusmapper.core import seqio

LEGACY_COLUMNS = [
    "code", "description", "family", "genus", "pubmed", "long",
    "host", "isolate", "country", "segment", "status", "gc", "seq",
]


class Reference:
    """One reference sequence of the catalogue, with its accession, name and other details."""

    __slots__ = (
        "accession", "name", "length", "topology", "family", "genus",
        "ictv_species", "ictv_msl", "host", "country", "segment", "pubmed",
        "sequence", "is_demo_slice",
    )

    def __init__(self, accession, name, length, sequence, topology="linear", **extra):
        """Store the accession, name, length, sequence and other details of a reference."""

        self.accession = accession
        self.name = name
        self.length = length
        self.sequence = sequence
        self.topology = topology
        self.family = extra.get("family")
        self.genus = extra.get("genus")
        self.ictv_species = extra.get("ictv_species")
        self.ictv_msl = extra.get("ictv_msl")
        self.host = extra.get("host")
        self.country = extra.get("country")
        self.segment = extra.get("segment")
        self.pubmed = extra.get("pubmed")
        self.is_demo_slice = extra.get("is_demo_slice", False)

    @property
    def is_circular(self):
        """Return true if the topology of the reference is circular."""

        return self.topology == "circular"

    def title(self):
        """Return the name of the reference followed by its accession in brackets."""

        return "%s [%s]" % (self.name, self.accession)


class Catalogue:
    """Accession -> Reference, plus the metadata a run manifest records."""

    def __init__(self, references, metadata=None):
        """Store the references by accession, together with the metadata."""

        self.references = {reference.accession: reference for reference in references}
        self.metadata = metadata or {}

    def __contains__(self, accession):
        """Return true if the catalogue has a reference with this accession."""

        return accession in self.references

    def __len__(self):
        """Return the number of references in the catalogue."""

        return len(self.references)

    def __iter__(self):
        """Return the references one by one, for use in a loop."""

        return iter(self.references.values())

    def get(self, accession):
        """Return the reference with this accession, or raise an error if it is missing.

        Never returns ``None`` silently -- a missing accession is an error.

        The caller cannot do anything sensible with a reference of unknown
        length, and the legacy code's ``None`` became ``range(None + 10)``.
        """

        try:
            return self.references[accession]
        except KeyError:
            raise KeyError(
                "accession %r is in the alignment output but not in the catalogue; "
                "the BLAST index and the catalogue are out of step" % accession
            ) from None

    def reconcile(self, accessions):
        """Return the accessions present in an alignment but absent here."""

        return sorted(set(accessions) - set(self.references))

    @classmethod
    def load(cls, path):
        """Load a catalogue from a folder, a JSON file or a legacy table."""

        if os.path.isdir(path):
            json_path = os.path.join(path, "catalogue.json")
            if os.path.isfile(json_path):
                return cls.load_json(json_path)
            raise FileNotFoundError("no catalogue.json in " + path)
        if path.endswith(".json"):
            return cls.load_json(path)
        return cls.load_legacy_tsv(path)

    @classmethod
    def load_json(cls, path):
        """Load a catalogue from its JSON file and the sequence file beside it."""

        with open(path, "r", encoding="utf-8") as handle:
            document = json.load(handle)
        base = os.path.dirname(os.path.abspath(path))
        fasta = os.path.join(base, document.get("sequence_file", "sequences.fasta"))
        sequences = dict(seqio.read_fasta(fasta)) if os.path.isfile(fasta) else {}
        sequences = {name.split()[0]: value for name, value in sequences.items()}

        references = []
        for record in document.get("records", []):
            accession = record["accession"]
            molecule = record.get("molecule", {})
            taxonomy = record.get("taxonomy", {})
            # Where `db build` and `db import` keep what the source record
            # says about the specimen. Absent from a catalogue that states
            # neither, such as the demo one.
            specimen = record.get("specimen") or {}
            references.append(
                Reference(
                    accession=accession,
                    name=taxonomy.get("name", accession),
                    length=molecule.get("length") or len(sequences.get(accession, "")),
                    sequence=sequences.get(accession, ""),
                    topology=molecule.get("topology", "linear"),
                    family=taxonomy.get("family"),
                    genus=taxonomy.get("genus"),
                    ictv_species=taxonomy.get("ictv_species"),
                    ictv_msl=taxonomy.get("ictv_msl"),
                    host=specimen.get("host"),
                    country=specimen.get("country"),
                    segment=molecule.get("segment"),
                    is_demo_slice=record.get("curation", {}).get("is_demo_slice", False),
                )
            )
        metadata = {key: value for key, value in document.items() if key != "records"}
        metadata["format"] = "json"
        # Computed from the files as they are now, not read from a field in
        # them, so the run manifest records the catalogue that was actually
        # searched. A stored checksum would still say the old thing after an
        # edit. The documents promised this from the start and only the legacy
        # table path did it.
        metadata["catalogue_sha256"] = file_sha256(path)
        metadata["sequence_sha256"] = file_sha256(fasta) if os.path.isfile(fasta) else None
        return cls(references, metadata)

    @classmethod
    def load_legacy_tsv(cls, path):
        """Load a catalogue from a table in the old 13-column format."""

        references = []
        with open(path, "r", encoding="utf-8", errors="replace") as handle:
            for line_number, line in enumerate(handle, start=1):
                line = line.rstrip("\n")
                if not line.strip():
                    continue
                fields = line.split("\t")
                if len(fields) < len(LEGACY_COLUMNS):
                    raise ValueError(
                        "%s line %d has %d columns, expected %d"
                        % (path, line_number, len(fields), len(LEGACY_COLUMNS))
                    )
                row = dict(zip(LEGACY_COLUMNS, fields))
                try:
                    length = int(row["long"])
                except ValueError:
                    raise ValueError(
                        "%s line %d: reference length %r is not a number"
                        % (path, line_number, row["long"])
                    ) from None
                references.append(
                    Reference(
                        accession=row["code"],
                        name=row["description"],
                        length=length,
                        sequence=row["seq"],
                        topology="linear",
                        family=row["family"],
                        genus=row["genus"],
                        host=row["host"],
                        country=row["country"],
                        segment=row["segment"],
                        pubmed=row["pubmed"],
                        is_demo_slice=row["status"].strip().lower() == "partial",
                    )
                )
        metadata = {
            "format": "legacy-tsv",
            "catalogue_class": "legacy_table",
            "catalogue_class_description": (
                "A table in the thesis version's 13-column format, read directly: "
                "no version, no build date, no topology, no record of how it was "
                "curated. Convert it with `virusmapper db import` to give it a "
                "manifest."
            ),
            "catalogue_id": os.path.basename(path),
            "version": None,
            "ictv_msl": None,
            "record_count": len(references),
            "catalogue_sha256": file_sha256(path),
            "notes": "legacy table: no version, no ICTV pin, topology assumed linear",
        }
        return cls(references, metadata)

    def verify_lengths(self):
        """Return the references whose stated length disagrees with their sequence."""

        mismatched = []
        for reference in self:
            if reference.sequence and len(reference.sequence) != reference.length:
                mismatched.append(
                    (reference.accession, reference.length, len(reference.sequence))
                )
        return mismatched


def file_sha256(path):
    """Return the SHA-256 checksum of a file, with ``sha256:`` in front."""

    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return "sha256:" + digest.hexdigest()
