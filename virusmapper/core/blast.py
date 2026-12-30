"""The dc-megablast backend, and the tabular hits it returns.

This is the search PVDP calibrated and the paper recommends: dc-megablast with
``template_type coding/optimal`` and a template length of 18-21 nt, which still
recovers ten percent of simulated reads at 68.9 percent identity against 84.1
percent for plain megablast (Gutierrez et al. 2021, section 3.2). It is
reimplemented here from the paper; the code is not PVDP's.

The paper gives the length as a range. PVDP's own search uses 21,
so 21 is the default here, to keep a run comparable with the published
results. It is settable: a shorter template lets an alignment start from a
shorter exact match, which matters for a divergent target.

The tabular output carries ``qseq`` and ``sseq``, the aligned sequences with
their gap characters, which give the same reference-to-query mapping a CIGAR
does without a second alignment pass.
"""

import os

from virusmapper.core import index as index_module
from virusmapper.core import seqio, tools

#: Column order requested from ``-outfmt 6``; ``qseq``/``sseq`` must stay last
#: because they are the long fields.
OUTFMT_COLUMNS = (
    "qseqid", "sseqid", "pident", "length", "mismatch", "gapopen",
    "qstart", "qend", "sstart", "send", "evalue", "bitscore", "qseq", "sseq",
)
OUTFMT = "6 " + " ".join(OUTFMT_COLUMNS)


def normalize_accession(seqid):
    """Strip the NCBI pipe-delimited prefixes a parsed BLAST index returns.

    A database built with ``-parse_seqids`` reports ``ref|NC_001616.1|`` rather
    than ``NC_001616.1``, which does not match the catalogue key. Known
    database tags are stripped; anything else is returned unchanged so a user's
    own identifiers are never mangled.
    """

    if "|" not in seqid:
        return seqid
    parts = [part for part in seqid.split("|") if part]
    tags = {"ref", "gb", "emb", "dbj", "pir", "prf", "sp", "pdb", "pat",
            "bbs", "gnl", "gi", "lcl", "tpg", "tpe", "tpd"}
    for index, part in enumerate(parts):
        if part in tags:
            continue
        if index and parts[index - 1] == "gi" and part.isdigit():
            continue
        return part
    return parts[-1] if parts else seqid


class BlastHit:
    """One tabular hit, exposing the interface :class:`~pileup.Pileup` needs."""

    __slots__ = (
        "query_id", "multiplicity", "mean_phred", "reference", "identity_percent",
        "aligned_length", "mismatches", "gap_opens", "query_start", "query_end",
        "subject_start", "subject_end", "evalue", "bitscore", "query_aligned",
        "subject_aligned",
    )

    def __init__(self, **fields):
        """Store the fields given by name; a field that is not given is None."""

        for name in self.__slots__:
            setattr(self, name, fields.get(name))

    @property
    def strand(self):
        """Return "+" if the hit runs forward along the reference, otherwise "-"."""

        return "+" if self.subject_start <= self.subject_end else "-"

    @property
    def ref_start(self):
        """Return the lowest reference position of the hit."""

        return min(self.subject_start, self.subject_end)

    @property
    def ref_end(self):
        """Return the highest reference position of the hit."""

        return max(self.subject_start, self.subject_end)

    def aligned_pairs(self):
        """Yield ``(reference_position, query_base)`` for aligned bases only.

        Walks the two aligned strings together. A gap in the subject means an
        insertion in the read: the query advances and the reference does not,
        which is precisely what the legacy painter got wrong by incrementing
        both counters on every character.

        For a minus-strand hit BLAST reports ``sstart > send`` and writes both
        aligned strings in the *query's* orientation, so ``sseq`` is the reverse
        complement of the reference region. The query base must therefore be
        complemented to be expressed on the reference strand; without that, every
        base from a reverse-strand read is painted as its own complement, and
        with half of a paired library on each strand the consensus disagrees
        with the reference at roughly half of its covered positions.
        """

        subject = self.subject_aligned or ""
        query = self.query_aligned or ""
        reverse = self.subject_start > self.subject_end
        step = -1 if reverse else 1
        position = self.subject_start
        for index in range(min(len(subject), len(query))):
            if subject[index] == "-":
                # Insertion relative to the reference: no reference position.
                continue
            query_base = query[index]
            if reverse and query_base != "-":
                query_base = seqio.IUPAC_COMPLEMENT.get(
                    query_base.upper(), query_base.upper()
                )
            yield position, query_base
            position += step


def parse_tabular(path, multiplicities=None, phreds=None, max_evalue=None,
                  min_identity=None):
    """Yield :class:`BlastHit` records from ``blastn -outfmt 6`` output."""

    multiplicities = multiplicities or {}
    phreds = phreds or {}
    with open(path, "r", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) < len(OUTFMT_COLUMNS):
                continue
            try:
                evalue = float(fields[10])
                identity = float(fields[2])
            except ValueError:
                continue
            if max_evalue is not None and evalue > max_evalue:
                continue
            if min_identity is not None and identity < min_identity:
                continue
            query_id = fields[0]
            yield BlastHit(
                query_id=query_id,
                multiplicity=multiplicities.get(query_id, 1),
                mean_phred=phreds.get(query_id, 0.0),
                reference=normalize_accession(fields[1]),
                identity_percent=identity,
                aligned_length=int(fields[3]),
                mismatches=int(fields[4]),
                gap_opens=int(fields[5]),
                query_start=int(fields[6]),
                query_end=int(fields[7]),
                subject_start=int(fields[8]),
                subject_end=int(fields[9]),
                evalue=evalue,
                bitscore=float(fields[11]),
                query_aligned=fields[12],
                subject_aligned=fields[13],
            )


#: Said during a run on a catalogue that was masked before the mask was
#: carried into the index. The run is not stopped: it finds what it found
#: before. It is told, because the catalogue says "masked" and the search is not.
MASK_OWED = (
    "the mask of this catalogue is not in its search index, so this search does "
    "not use it. To add it, run: virusmapper db index \"%s\""
)

#: References kept for one read. A read counts for each of them, which is why a
#: catalogue with many records of one virus reports many of them (core/groups.py).
MAX_TARGET_SEQS = 50


class DiscontiguousMegablast:
    """The dc-megablast search, which builds and runs the blastn command.

    ``blastn -task dc-megablast`` against a local database.
    """

    name = "dc-megablast"

    def __init__(self, database, threads=None, template_length=21,
                 template_type="coding_and_optimal", max_target_seqs=MAX_TARGET_SEQS):
        """Store the database and the settings of the search."""

        self.database = database
        self.threads = threads
        self.template_length = template_length
        self.template_type = template_type
        self.max_target_seqs = max_target_seqs

    def argv(self, query_fasta, out_table):
        """Build the blastn command for one search, as a list of arguments."""

        argv = [
            "blastn",
            "-task", "dc-megablast",
            "-db", self.database,
            "-query", query_fasta,
            "-outfmt", OUTFMT,
            "-template_length", str(self.template_length),
            "-template_type", self.template_type,
            "-max_target_seqs", str(self.max_target_seqs),
            "-max_hsps", "1",
            # About the reads, not the catalogue: what the low-complexity
            # filter finds in a read cannot start a match and can still be
            # part of one. Explicit, so that a change of the task's default
            # cannot change what the search finds.
            "-soft_masking", "true",
            "-out", out_table,
        ]
        # The catalogue's own mask is in the index, under a name, and blastn
        # uses it only when it is asked for by that name. It is asked for only
        # where it is: blastn warns about a mask it cannot find and searches
        # without it, which would look like a masked search and not be one.
        mask = index_module.soft_mask_id(self.database)
        if mask:
            argv += ["-db_soft_mask", mask]
        return argv + tools.thread_arguments(self.threads, by_query=self.shares_queries())

    def shares_queries(self):
        """Return True if the database is small enough for threads to share the reads.

        Whether several threads share the reads out or the database: by its size.
        """

        return tools.search_shares_queries(tools.database_megabases(self.database))

    def run(self, query_fasta, out_table, progress=None, stop=None):
        """Run the search and return the path of the table of hits."""

        tools.require("blastn")
        os.makedirs(os.path.dirname(os.path.abspath(out_table)), exist_ok=True)
        if progress is not None:
            progress("searching with dc-megablast")
            if index_module.mask_owed(self.database):
                progress(MASK_OWED % os.path.dirname(os.path.abspath(self.database)))
        try:
            completed = tools.execute(self.argv(query_fasta, out_table), stop=stop)
        except OSError as error:
            raise RuntimeError("blastn could not be run: %s" % error) from error
        if completed.returncode != 0:
            stderr = (completed.stderr or "").strip()
            # A raw NTSTATUS or an LMDB message tells a user nothing. Say what
            # it means and what to do, and keep the original text after it.
            reason = tools.explain_failure(completed.returncode, stderr)
            raise RuntimeError(
                "blastn exited with status %d: %s"
                % (completed.returncode,
                   ("%s [%s]" % (reason, stderr[:500]) if reason and stderr else
                    reason or stderr[:2000] or "no message"))
            )
        if not os.path.isfile(out_table):
            # blastn writes nothing at all when there are no hits.
            open(out_table, "w").close()
        return out_table
