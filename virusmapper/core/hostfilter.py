"""Host subtraction: remove reads that are plainly host before the virus search.

Most of a plant sample is the plant. Searching every one of those reads against
the virus catalogue is slow, and it gives background a chance to produce a weak
hit there. PVDP removes host reads first, against a host database the user
supplies (Gutierrez et al. 2021, section 2.3), and so does this.

What this module is careful about is the direction of its mistakes. A host read
that is left in costs time. A virus read that is taken out costs a detection,
and plant genomes carry endogenous viral elements that a real virus can
resemble. So a read is removed only when its best host alignment is both long
and close: most of the read, at high identity. A short or distant resemblance
to the host leaves the read in. The thresholds are this tool's own, chosen to
be conservative; they are not taken from PVDP's ``hostFilter.py``.

Nothing is removed silently. The numbers go into the run manifest and the
report, and a flag is raised.
"""

import os
import subprocess

from virusmapper.core import seqio, tools

#: A read is removed only if its best host alignment is at least this identical...
MIN_IDENTITY = 90.0
#: ...over at least this much of the read...
MIN_QUERY_COVERAGE = 80.0
#: ...and at least this significant.
MAX_EVALUE = 1e-10

INDEX_SUFFIXES = (".nin", ".nal")


class HostDatabaseError(ValueError):
    """The path given as a host database is not something blastn can search."""


def parameters():
    """The thresholds as recorded in the run manifest."""

    return {
        "task": "megablast",
        "min_identity_percent": MIN_IDENTITY,
        "min_query_coverage_percent": MIN_QUERY_COVERAGE,
        "max_evalue": MAX_EVALUE,
    }


def resolve(path):
    """The stem of the BLAST nucleotide database at ``path``.

    Accepts the stem itself (``potato-host`` for ``potato-host.nin``), one of
    the database's own files, or a directory holding exactly one database. A
    catalogue directory works too, since its index is a BLAST database.
    """

    if not path:
        raise HostDatabaseError("no host database given")
    candidate = os.path.abspath(os.path.expanduser(path))
    if any(os.path.isfile(candidate + suffix) for suffix in INDEX_SUFFIXES):
        return candidate
    stem, extension = os.path.splitext(candidate)
    if extension and any(os.path.isfile(stem + suffix) for suffix in INDEX_SUFFIXES):
        return stem
    if os.path.isdir(candidate):
        stems = sorted({
            os.path.join(candidate, os.path.splitext(name)[0])
            for name in os.listdir(candidate)
            if name.endswith(INDEX_SUFFIXES)
            # A large database is split into volumes (host.00.nin, host.01.nin)
            # behind one alias file; the alias is the database.
            and not (name.endswith(".nin") and os.path.isfile(
                os.path.join(candidate, name.split(".")[0] + ".nal")))
        })
        if len(stems) == 1:
            return stems[0]
        if len(stems) > 1:
            raise HostDatabaseError(
                "%s holds more than one BLAST database (%s). Give the one to "
                "subtract by name, e.g. --host-db %s"
                % (path, ", ".join(os.path.basename(stem) for stem in stems), stems[0])
            )
    raise HostDatabaseError(
        "%s is not a BLAST nucleotide database (no %s file). Build one from the "
        "host's FASTA with: makeblastdb -in host.fasta -dbtype nucl -out host"
        % (path, " or ".join(INDEX_SUFFIXES))
    )


def argv(stem, query_fasta, out_table, threads=None):
    command = [
        "blastn",
        "-task", "megablast",
        "-db", stem,
        "-query", query_fasta,
        "-outfmt", "6 qseqid pident qcovhsp evalue",
        "-perc_identity", str(MIN_IDENTITY),
        "-qcov_hsp_perc", str(MIN_QUERY_COVERAGE),
        "-evalue", str(MAX_EVALUE),
        "-max_target_seqs", "1",
        "-max_hsps", "1",
        "-soft_masking", "true",
        "-out", out_table,
    ]
    if threads:
        command += ["-num_threads", str(threads)]
    return command


def host_ids(table):
    """Query ids with a host alignment that meets every threshold.

    blastn was already asked to apply the thresholds. They are applied again
    here, so that what is removed depends on this file and not on a
    command-line default.
    """

    ids = set()
    if not os.path.isfile(table):
        return ids
    with open(table, "r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 4:
                continue
            try:
                identity, coverage, evalue = (float(fields[1]), float(fields[2]),
                                              float(fields[3]))
            except ValueError:
                continue
            if (identity >= MIN_IDENTITY and coverage >= MIN_QUERY_COVERAGE
                    and evalue <= MAX_EVALUE):
                ids.add(fields[0])
    return ids


def subtract(nr_fasta, host_db, out_fasta, multiplicities=None, threads=None,
             progress=None):
    """Write ``out_fasta`` without the host reads of ``nr_fasta``.

    Returns a record for the run manifest: the database, the thresholds, and
    how many non-redundant sequences and how many reads were removed and kept.
    ``multiplicities`` maps a query id to the number of reads it stands for.
    """

    stem = resolve(host_db)
    tools.require("blastn")
    multiplicities = multiplicities or {}
    table = out_fasta + ".host.tsv"
    if progress is not None:
        progress("subtracting host reads")
    try:
        completed = subprocess.run(
            argv(stem, nr_fasta, table, threads=threads),
            capture_output=True, text=True, check=False,
        )
    except OSError as error:
        raise RuntimeError("blastn could not be run: %s" % error) from error
    if completed.returncode != 0:
        stderr = (completed.stderr or "").strip()
        reason = tools.explain_failure(completed.returncode, stderr)
        raise RuntimeError(
            "host subtraction failed, blastn exited with status %d: %s"
            % (completed.returncode,
               ("%s [%s]" % (reason, stderr[:500]) if reason and stderr else
                reason or stderr[:2000] or "no message"))
        )

    remove = host_ids(table)
    kept_sequences = removed_sequences = kept_reads = removed_reads = 0
    with open(out_fasta, "w", encoding="utf-8", newline="\n") as handle:
        for header, sequence in seqio.read_fasta(nr_fasta):
            query_id = header.split()[0] if header else header
            reads = multiplicities.get(query_id, 1)
            if query_id in remove:
                removed_sequences += 1
                removed_reads += reads
                continue
            kept_sequences += 1
            kept_reads += reads
            handle.write(">%s\n%s\n" % (header, sequence))
    try:
        os.remove(table)
    except OSError:
        pass

    return {
        "path": stem,
        "name": os.path.basename(stem),
        "parameters": parameters(),
        "sequences_removed": removed_sequences,
        "sequences_kept": kept_sequences,
        "reads_removed": removed_reads,
        "reads_kept": kept_reads,
    }
