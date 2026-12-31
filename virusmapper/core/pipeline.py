"""Stage order, with no UI import anywhere.

The legacy ``AnalysisWorkflow`` was driven from the Process button, imported UI
callbacks, and built its worker threads as
``threading.Thread(target=self._collapse_and_align())`` -- the parentheses call
the target immediately on the calling thread and hand ``Thread`` the return
value ``None``, so the whole pipeline ran inside the Tk callback. This module
is synchronous and knows nothing about widgets; the CLI calls it directly and
the window runs it on a real worker thread.
"""

import os
import time

from virusmapper.core import (
    assign,
    blast,
    constraints,
    dedup,
    hostfilter,
    paths,
    report,
    seqio,
    tools,
)
from virusmapper.core import index as index_module
from virusmapper.core import sam as sam_module
from virusmapper.core.aligner import MagicBlast
from virusmapper.core.catalogue import Catalogue
from virusmapper.core.evidence import Thresholds, build_record
from virusmapper.core.flags import FlagSet
from virusmapper.core.manifest import RunManifest
from virusmapper.core.pileup import Pileup
from virusmapper.core.tools import RunStopped


class RunResult:
    """The outcome of one finished run: its id, folder, results, manifest and flags."""

    def __init__(self, run_id, directory, payload, manifest, flags, depth=None):
        """Store the id, folder, results, manifest, flags and depths of one run."""

        self.run_id = run_id
        self.directory = directory
        self.payload = payload
        self.manifest = manifest
        self.flags = flags
        #: accession -> per-position depth. Kept out of the JSON payload, which
        #: would otherwise carry one integer per genome base.
        self.depth = depth or {}

    @property
    def detected(self):
        """Return the virus records whose call is ``detected``."""

        return [r for r in self.payload["viruses"] if r["call"] == "detected"]


def _noop(_message):
    """Do nothing with the message, for a run with no progress function."""

    return None


def run(r1, r2=None, database=None, output_root=None, thresholds=None,
        aligner="dc-megablast", threads=None, host_db=None, progress=None,
        interface="cli", keep_intermediates=False, on_stage=None, stop=None):
    """Collapse, search, pile up, score, report. Returns a :class:`RunResult`.

    ``on_stage(name, fraction, counts)`` reports what has actually been done:
    ``name`` is ``collapse``, ``search``, ``score`` or ``write``; ``fraction``
    is 0 when a stage starts and 1 when it ends, and moves in between only
    where the engine can measure it (BLAST reports nothing until it finishes).
    Host subtraction is the first part of ``search``. ``counts`` carries what a
    front end needs to say what the stage is doing and what it did: the
    sequences a search starts with and the name of what it searches, the
    alignments kept, the files written. ``stop()`` is polled, and ends the run
    as ``cancelled`` once it is true.
    """

    progress = progress or _noop

    def stage(name, fraction, **counts):
        """Stop the run if the user asked for it, and if not report one stage event."""

        if stop is not None and stop():
            raise RunStopped("stopped by the user")
        if on_stage is not None:
            on_stage(name, fraction, counts)

    thresholds = thresholds if thresholds is not None else Thresholds()
    flags = FlagSet()

    for item in thresholds.overridden:
        flags.raise_flag("threshold_overridden", detail=item)

    inputs = [r1] + ([r2] if r2 else [])
    for path in inputs:
        if not os.path.isfile(path):
            raise FileNotFoundError("input file not found: " + path)
    if database is None:
        raise ValueError("a reference database is required (--db)")
    if host_db is not None:
        # A host database that cannot be searched is a mistake in the command,
        # and is refused before anything is read rather than after the collapse.
        host_name = os.path.basename(hostfilter.resolve(host_db))

    run_id = paths.new_run_id()
    output_root = paths.ensure_writable(output_root or paths.default_output_root())
    sample = report.sanitize_filename(seqio.sample_name(r1))
    manifest = RunManifest(run_id, interface=interface)

    # The folder is named for the catalogue, so the catalogue is read before
    # the folder exists. A catalogue that cannot be read still has to leave a
    # manifest behind, so its error is held here, the folder is named from
    # the --db path, and the error is raised inside the block that records it.
    catalogue = blast_db = load_error = None
    index_if_missing = False
    try:
        catalogue, blast_db, index_if_missing = _locate_catalogue(database)
    except Exception as error:
        load_error = error
    database_name = os.path.basename(os.path.normpath(str(database)))
    if catalogue is None:
        kind = paths.kind_for(None)
    else:
        kind = paths.kind_for(catalogue.metadata.get("catalogue_class"))
        database_name = catalogue.metadata.get("catalogue_id") or database_name
    folder = paths.results_folder_name(kind, sample, database_name, manifest.started, run_id)
    workspace = paths.run_workspace(output_root, folder)

    manifest["results_folder"] = {
        "name": folder,
        "pattern": paths.FOLDER_PATTERN,
        "kind": kind,
        "fields": paths.parse_results_folder(folder),
    }
    manifest["resources"]["threads_requested"] = threads or None
    manifest["parameters"]["resolved"] = dict(thresholds.values)
    manifest["parameters"]["overridden"] = list(thresholds.overridden)

    try:
        for index, path in enumerate(inputs):
            manifest.add_input(path, "R%d" % (index + 1))
        if load_error is not None:
            raise load_error
        manifest["catalogue"] = dict(catalogue.metadata)
        if index_if_missing:
            index_module.ensure(database, progress=progress)
        manifest["catalogue_mask"] = _mask_in_search(blast_db, aligner)
        if aligner == "dc-megablast":
            # How BLAST+ shares the search between the threads: "one
            # processor", "by query" or "by database". Chosen by the size of
            # the reference, so it is read once the index is known to exist.
            manifest["resources"]["threads_shared"] = tools.threading_used(
                threads, by_query=blast.DiscontiguousMegablast(blast_db).shares_queries())

        needed = "blastn" if aligner == "dc-megablast" else "magicblast"
        manifest["external_tools"] = [
            tool.as_record() for tool in tools.inspect((needed, "makeblastdb")).values()
        ]

        # 1. collapse
        started = time.time()
        progress("collapsing reads")
        stage("collapse", 0.0)
        nr_fasta = os.path.join(workspace, sample + "_nr.fasta")
        collapsed, written = dedup.collapse(
            inputs, nr_fasta, min_base_phred=thresholds["min_base_phred"],
            progress=progress, flags=flags,
            on_fraction=lambda done, reads: stage("collapse", done, reads=reads),
        )
        stage("collapse", 1.0, reads=collapsed.total_reads, unique=written)
        manifest.add_stage("dedup", time.time() - started,
                           inputs=collapsed.total_reads, outputs=written)
        manifest["inputs"][0]["reads"] = collapsed.total_reads
        if written == 0:
            raise ValueError("no reads were read from the input files")

        multiplicities, phreds = _query_metadata(collapsed)

        # 2. host subtraction: done and counted, or declared as not done
        search_fasta = nr_fasta
        searched = written
        host_record = None
        if host_db is None:
            flags.raise_flag("host_filter_skipped")
            manifest["host_database"] = None
        else:
            started = time.time()
            stage("search", 0.0, doing="host", sequences=written, host=host_name)
            search_fasta = os.path.join(workspace, sample + "_nr_nohost.fasta")
            host_record = hostfilter.subtract(
                nr_fasta, host_db, search_fasta, multiplicities=multiplicities,
                threads=threads, progress=progress, stop=stop,
            )
            host_record["files"] = _host_files(host_record["path"])
            manifest["resources"]["threads_shared_host"] = tools.threading_used(threads)
            manifest["host_database"] = host_record
            searched = host_record["sequences_kept"]
            if host_record["reads_removed"]:
                flags.raise_flag("host_reads_subtracted",
                                 count=host_record["reads_removed"])
            manifest.add_stage(
                "host", time.time() - started, inputs=written, outputs=searched,
                dropped=host_record["sequences_removed"],
                flags=["host_reads_subtracted"] if host_record["reads_removed"] else [],
            )

        # 3. search
        started = time.time()
        stage("search", 0.0, doing="viruses",
              host_reads_removed=host_record["reads_removed"] if host_record else None,
              # What the search starts with once the host is out, and the
              # name of what it searches: a front end says both.
              sequences=searched,
              catalogue=catalogue.metadata.get("catalogue_id") or database_name)
        if searched:
            hits, hit_records = _search(
                aligner, blast_db, search_fasta, workspace, sample, threads,
                multiplicities, phreds, thresholds, flags, progress, stop,
            )
        else:
            # Every read was host. There is nothing to search, and an empty
            # query file is an error to blastn rather than an empty result.
            hits, hit_records = [], []
        stage("search", 1.0, hits=len(hits))
        manifest.add_stage("search", time.time() - started,
                           inputs=searched, outputs=len(hits))

        # 4. pile up and score
        started = time.time()
        progress("building consensus")
        stage("score", 0.0)
        # Each sequence is counted for one reference, the one it fits best.
        # Every alignment stays in the hits file, marked counted or not.
        assignment = assign.one_reference_each(hits)
        for hit, record in zip(hits, hit_records):
            record["counted"] = assignment.is_counted(hit)
        records, consensus_by_reference, depth_by_reference = _score(
            assignment, catalogue, collapsed.total_reads, thresholds, flags, progress,
            on_scored=lambda done, total: stage(
                "score", done / total, scored=done, references=total),
        )
        stage("score", 1.0, scored=len(records), references=len(records))
        manifest.add_stage("consensus", time.time() - started,
                           inputs=len(hits), outputs=len(records),
                           dropped=assignment.not_counted)

        # 5. write
        stage("write", 0.0)
        reads_aligned = _reads_aligned(hits, multiplicities)
        reads_host = host_record["reads_removed"] if host_record else 0
        payload = {
            "run": {
                "run_id": run_id,
                # The folder this file was written into, and whether it holds
                # a run against the bundled demo catalogue (TEST) or any
                # other (RUN). The name is what a person sees; the manifest
                # carries the same name with its fields taken apart.
                "results_folder": folder,
                "kind": kind,
                "started_at": manifest["started_at"],
                "sample": sample,
                "total_reads": collapsed.total_reads,
                "collapsed_reads": written,
                # Reads with at least one retained alignment to a reference,
                # each read counted once however many references it aligned
                # to, and the reads left over once those and the reads
                # removed as host are taken from the total.
                "reads_aligned": reads_aligned,
                "reads_unaligned": _reads_unaligned(
                    collapsed.total_reads, reads_host, reads_aligned),
                "aligner": aligner,
                # None when no host database was given; otherwise what was
                # removed, against what, and by which thresholds.
                "host_subtraction": host_record,
            },
            "catalogue": dict(catalogue.metadata),
            "thresholds": dict(thresholds.values),
            "viruses": records,
            "flags": flags.as_records(),
            "confirmation_required": True,
            # Machine-readable, so a consumer that never reads prose still
            # receives the limits of what this result may be taken to mean.
            "constraints": constraints.as_record(),
        }
        progress("writing the report")
        started = time.time()
        outputs = _write_outputs(
            workspace, sample, payload, records, consensus_by_reference,
            hit_records, catalogue, manifest,
        )
        payload["outputs"] = outputs
        manifest.add_stage("report", time.time() - started,
                           inputs=len(records), outputs=len(outputs))

        if not keep_intermediates:
            _remove(os.path.join(workspace, sample + "_nr.fasta"))
            _remove(os.path.join(workspace, sample + "_nr_nohost.fasta"))

        manifest.finish("completed", flags=flags)
        manifest.write(workspace)
        _write_pdf_report(workspace, outputs, manifest, progress)
        if on_stage is not None:
            # Every file now in the folder, the manifest and the PDF included.
            on_stage("write", 1.0, {"files": sum(
                1 for name in os.listdir(workspace)
                if os.path.isfile(os.path.join(workspace, name)))})
        return RunResult(run_id, workspace, payload, manifest.document, flags,
                         depth=depth_by_reference)

    except RunStopped as error:
        manifest.finish("cancelled", error=error, flags=flags)
        manifest.write(workspace)
        raise
    except Exception as error:
        manifest.finish("failed", error=error, flags=flags)
        manifest.write(workspace)
        raise


def _write_pdf_report(workspace, outputs, manifest, progress):
    """Write one PDF report per run, in the run's own folder.

    Written last, and from the folder's own files exactly as ``virusmapper
    report RUN --pdf`` writes it later, so the two cannot differ. The results
    are already on disk by now, so a report that cannot be written never fails
    the run: the manifest says what happened instead, and the command above
    writes the report once whatever stopped it is out of the way.
    """

    from virusmapper.core import pdfreport

    started = time.time()
    try:
        path = pdfreport.write_run_pdf(workspace)
    except Exception as error:  # the run itself has succeeded
        manifest["report_pdf"] = {
            "written": False,
            "error": "%s: %s" % (type(error).__name__, error),
        }
        progress("the PDF report could not be written (%s); the results are complete, and "
                 "`virusmapper report %s --pdf` writes it later" % (error, workspace))
    else:
        manifest.add_output(path, "report_pdf")
        manifest["report_pdf"] = {
            "written": True,
            "name": os.path.basename(path),
            "seconds": round(time.time() - started, 3),
            # True when the run reports so many references that the pages show
            # one row per name group; every reference is still in the tables.
            "summarised": pdfreport.is_summarised(pdfreport.load_run(workspace)),
        }
        outputs["report_pdf"] = path
    manifest.write(workspace)


def _host_files(stem):
    """Return the name, size and checksum of the host database's sequence volumes.

    The host database decides which reads never reach the virus search, so a
    result has to be traceable to it in the same way as to the catalogue.
    """

    from virusmapper.core.catalogue import file_sha256

    directory, base = os.path.split(stem)
    files = []
    for name in sorted(os.listdir(directory or ".")):
        if name.startswith(base + ".") and name.endswith((".nsq", ".nal")):
            path = os.path.join(directory, name)
            files.append({"name": name, "bytes": os.path.getsize(path),
                          "sha256": file_sha256(path)})
    return files


def load_catalogue(database, progress=None):
    """Return the catalogue and its BLAST stem, with a missing index built."""

    catalogue, stem, index_if_missing = _locate_catalogue(database)
    if index_if_missing:
        index_module.ensure(database, progress=progress)
    return catalogue, stem


def _locate_catalogue(database):
    """Accept a catalogue directory, a catalogue file, or a BLAST database stem.

    Returns ``(catalogue, stem, index_if_missing)`` and writes nothing. For a
    catalogue (a directory, or its ``catalogue.json``) the last value is true:
    the run builds a missing BLAST index itself, so a first run needs no
    separate step. That is done by the caller, once the run has a folder to
    record a failure in. An index that exists is used as it is.
    """

    if os.path.isdir(database) or database.endswith(".json"):
        catalogue, _directory, _sequences, stem = index_module.locate(database)
        return catalogue, stem, True

    directory = os.path.dirname(os.path.abspath(database))
    if database.endswith(".tsv"):
        # A legacy table read directly. Its index, if it has one, sits beside
        # it under whatever name the thesis installation gave it.
        stems = sorted(
            os.path.join(directory, name[:-4])
            for name in os.listdir(directory) if name.endswith(".nin")
        )
        if len(stems) != 1:
            raise FileNotFoundError(
                "%s is a legacy table with %s BLAST index beside it. Convert it "
                "to a catalogue first: virusmapper db import %s --out <directory>"
                % (database, "no" if not stems else "more than one", database)
            )
        return Catalogue.load(database), stems[0], False

    # A BLAST database stem: look for the catalogue beside it.
    for candidate in ("catalogue.json", "database_viral.tsv"):
        path = os.path.join(directory, candidate)
        if os.path.isfile(path):
            return Catalogue.load(path), database, False
    raise FileNotFoundError(
        "no catalogue found next to %s (expected catalogue.json or "
        "database_viral.tsv)" % database
    )


def _reads_aligned(hits, multiplicities):
    """Count the reads with at least one retained alignment, each read counted once.

    A non-redundant sequence that aligned to five references is one entry
    here, and stands for as many reads as were collapsed into it. Summing the
    per-reference read counts instead would count it five times.
    """

    reads = {}
    for hit in hits:
        if hit.query_id not in reads:
            reads[hit.query_id] = max(
                1, int(multiplicities.get(hit.query_id, hit.multiplicity)))
    return sum(reads.values())


def _reads_unaligned(total_reads, reads_host, reads_aligned):
    """Return what is left of the total once host reads and aligned reads are taken.

    Never below zero: a count that cannot be negative is not written as one.
    """

    return max(0, total_reads - reads_host - reads_aligned)


def _query_metadata(collapsed):
    """Return the read count and the mean quality of each collapsed sequence, by name."""

    multiplicities = {}
    phreds = {}
    for rank, key in enumerate(collapsed.ranked(), start=1):
        name = "SEQ_%d" % rank
        multiplicities[name] = collapsed.multiplicity[key]
        phreds[name] = collapsed.mean_phred(key)
    return multiplicities, phreds


def _mask_in_search(blast_db, aligner):
    """Say in one word pair whether the catalogue's own mask takes part in this search.

    ``used``: the index holds the mask and the search asks for it.
    ``not in the index``: the catalogue is masked and its index was built
    without the mask, so the masked regions are searched too.
    ``not used by magicblast``: the catalogue is masked and this search
    program takes no notice of it. ``none``: the catalogue has no mask.
    """

    held = bool(index_module.soft_mask_id(blast_db))
    owed = index_module.mask_owed(blast_db)
    if not held and not owed:
        return "none"
    if aligner != "dc-megablast":
        return "not used by %s" % aligner
    return "used" if held else "not in the index"


def _search(aligner, blast_db, nr_fasta, workspace, sample, threads,
            multiplicities, phreds, thresholds, flags, progress, stop=None):
    """Run the chosen search program and return its hits and their records."""

    if aligner == "dc-megablast":
        table = os.path.join(workspace, sample + "_hits.tsv")
        blast.DiscontiguousMegablast(blast_db, threads=threads).run(
            nr_fasta, table, progress=progress, stop=stop
        )
        hits = list(blast.parse_tabular(
            table, multiplicities=multiplicities, phreds=phreds,
            max_evalue=thresholds["max_evalue"],
            min_identity=None,
        ))
        records = [_hit_record(hit, aligner) for hit in hits]
        return hits, records

    if aligner == "magicblast":
        out_sam = os.path.join(workspace, sample + ".sam")
        MagicBlast(blast_db, threads=threads).run(
            nr_fasta, out_sam, progress=progress, stop=stop)
        hits = list(sam_module.read_sam(out_sam, flags=flags))
        for hit in hits:
            hit.multiplicity = multiplicities.get(hit.query_id, hit.multiplicity)
        records = [_hit_record(hit, aligner) for hit in hits]
        return hits, records

    raise ValueError("unknown aligner: " + aligner)


def _hit_record(hit, aligner):
    """Return one hit as a dictionary, ready to be written to the hits file."""

    return {
        "query_id": hit.query_id,
        "query_multiplicity": hit.multiplicity,
        "reference": hit.reference,
        "ref_start": hit.ref_start,
        "ref_end": hit.ref_end,
        "strand": hit.strand,
        "identity_percent": hit.identity_percent,
        "evalue": hit.evalue,
        "aligner": aligner,
    }


def _score(assignment, catalogue, total_reads, thresholds, flags, progress, on_scored=None):
    """Group the counted hits by reference and build the record, consensus and depth of each."""

    hits = assignment.counted
    missing = catalogue.reconcile(hit.reference for hit in hits)
    if missing:
        raise KeyError(
            "%d accession(s) in the search output are absent from the catalogue "
            "(for example %s); the index and the catalogue are out of step"
            % (len(missing), ", ".join(missing[:3]))
        )

    by_reference = {}
    for hit in hits:
        by_reference.setdefault(hit.reference, []).append(hit)

    records = []
    consensus_by_reference = {}
    depth_by_reference = {}
    for accession in sorted(by_reference):
        reference = catalogue.get(accession)
        pileup = Pileup(reference)
        identities = []
        evalues = []
        for hit in by_reference[accession]:
            pileup.add(hit)
            if hit.identity_percent is not None:
                identities.append(hit.identity_percent)
            evalues.append(hit.evalue)
        consensus, ties = pileup.consensus()

        reference_flags = FlagSet()
        record = build_record(
            reference, pileup, consensus, ties, identities, evalues,
            total_reads, thresholds, flags=reference_flags,
            tied_reads=assignment.tied_reads.get(accession, 0),
            tied_with=assignment.tied_with.get(accession, ()),
        )
        record["flags"] = reference_flags.names()
        for name in reference_flags.names():
            for entry in reference_flags.as_records():
                if entry["flag"] == name:
                    flags.raise_flag(name, count=entry["count"], detail=accession)
                    break
        records.append(record)
        consensus_by_reference[accession] = consensus
        depth_by_reference[accession] = list(pileup.depth)
        # One line for each reference is a flood on a large catalogue, where a
        # run scores thousands. About twenty lines say as much, and the last
        # one is always written.
        done, total = len(records), len(by_reference)
        if done == total or done % max(1, total // 20) == 0:
            progress("scored %d of %d references" % (done, total))
        if on_scored is not None:
            on_scored(done, total)

    records.sort(key=lambda item: (-item["reads"]["total"], item["reference"]))
    return records, consensus_by_reference, depth_by_reference


def _write_outputs(workspace, sample, payload, records, consensus_by_reference,
                   hit_records, catalogue, manifest):
    """Write the result files of a run and return their paths by kind."""

    outputs = {}

    summary = os.path.join(workspace, sample + "_summary.tsv")
    report.write_summary_tsv(summary, records)
    manifest.add_output(summary, "summary_tsv")
    outputs["summary_tsv"] = summary

    results = os.path.join(workspace, sample + "_results.json")
    report.write_results_json(results, payload)
    manifest.add_output(results, "results_json")
    outputs["results_json"] = results

    hits_path = os.path.join(workspace, sample + "_hits.jsonl")
    report.write_hits_jsonl(hits_path, hit_records)
    manifest.add_output(hits_path, "hits_jsonl")
    outputs["hits_jsonl"] = hits_path

    reported = [r for r in records if r["call"] in ("detected", "weak")]
    if reported:
        fasta = os.path.join(workspace, sample + "_consensus.fasta")
        for record in reported:
            record["_consensus"] = consensus_by_reference[record["reference"]]
        report.write_consensus_fasta(fasta, reported, catalogue)
        manifest.add_output(fasta, "consensus_fasta")
        outputs["consensus_fasta"] = fasta

    return outputs


def _remove(path):
    """Delete a file if it exists, and do not fail if it cannot be deleted."""

    if os.path.isfile(path):
        try:
            os.remove(path)
        except OSError:
            pass
