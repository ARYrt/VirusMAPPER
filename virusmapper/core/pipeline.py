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

from virusmapper.core import blast, dedup, paths, report, seqio
from virusmapper.core import sam as sam_module
from virusmapper.core.aligner import MagicBlast
from virusmapper.core.catalogue import Catalogue
from virusmapper.core.evidence import Thresholds, build_record
from virusmapper.core.flags import FlagSet
from virusmapper.core.manifest import RunManifest
from virusmapper.core.pileup import Pileup


class RunResult:
    def __init__(self, run_id, directory, payload, manifest, flags, depth=None):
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
        return [r for r in self.payload["viruses"] if r["call"] == "detected"]


def _noop(_message):
    return None


def run(r1, r2=None, database=None, output_root=None, thresholds=None,
        aligner="dc-megablast", threads=None, host_db=None, progress=None,
        interface="cli", keep_intermediates=False):
    """Collapse, search, pile up, score, report. Returns a :class:`RunResult`."""

    progress = progress or _noop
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

    run_id = paths.new_run_id()
    output_root = paths.ensure_writable(output_root or paths.default_output_root())
    workspace = paths.run_workspace(output_root, run_id)
    sample = report.sanitize_filename(seqio.sample_name(r1))

    manifest = RunManifest(run_id, interface=interface)
    manifest["parameters"]["resolved"] = dict(thresholds.values)
    manifest["parameters"]["overridden"] = list(thresholds.overridden)
    for index, path in enumerate(inputs):
        manifest.add_input(path, "R%d" % (index + 1))

    try:
        catalogue, blast_db = _load_catalogue(database)
        manifest["catalogue"] = dict(catalogue.metadata)

        from virusmapper.core import tools
        needed = "blastn" if aligner == "dc-megablast" else "magicblast"
        manifest["external_tools"] = [
            tool.as_record() for tool in tools.inspect((needed, "makeblastdb")).values()
        ]

        # 1. collapse
        started = time.time()
        progress("collapsing reads")
        nr_fasta = os.path.join(workspace, sample + "_nr.fasta")
        collapsed, written = dedup.collapse(
            inputs, nr_fasta, min_base_phred=thresholds["min_base_phred"],
            progress=progress, flags=flags,
        )
        manifest.add_stage("dedup", time.time() - started,
                           inputs=collapsed.total_reads, outputs=written)
        manifest["inputs"][0]["reads"] = collapsed.total_reads
        if written == 0:
            raise ValueError("no reads were read from the input files")

        multiplicities, phreds = _query_metadata(collapsed)

        # 2. host subtraction is declared, not silently skipped
        if host_db is None:
            flags.raise_flag("host_filter_skipped")
            manifest["host_database"] = None
        else:
            manifest["host_database"] = {"path": os.path.abspath(host_db)}

        # 3. search
        started = time.time()
        hits, hit_records = _search(
            aligner, blast_db, nr_fasta, workspace, sample, threads,
            multiplicities, phreds, thresholds, flags, progress,
        )
        manifest.add_stage("search", time.time() - started,
                           inputs=written, outputs=len(hits))

        # 4. pile up and score
        started = time.time()
        progress("building consensus")
        records, consensus_by_reference, depth_by_reference = _score(
            hits, catalogue, collapsed.total_reads, thresholds, flags, progress
        )
        manifest.add_stage("consensus", time.time() - started,
                           inputs=len(hits), outputs=len(records))

        # 5. write
        payload = {
            "run": {
                "run_id": run_id,
                "sample": sample,
                "total_reads": collapsed.total_reads,
                "collapsed_reads": written,
                "aligner": aligner,
            },
            "catalogue": dict(catalogue.metadata),
            "thresholds": dict(thresholds.values),
            "viruses": records,
            "flags": flags.as_records(),
            "confirmation_required": True,
        }
        outputs = _write_outputs(
            workspace, sample, payload, records, consensus_by_reference,
            hit_records, catalogue, manifest,
        )
        payload["outputs"] = outputs

        if not keep_intermediates:
            _remove(os.path.join(workspace, sample + "_nr.fasta"))

        manifest.finish("completed", flags=flags)
        manifest.write(workspace)
        return RunResult(run_id, workspace, payload, manifest.document, flags,
                         depth=depth_by_reference)

    except Exception as error:
        manifest.finish("failed", error=error, flags=flags)
        manifest.write(workspace)
        raise


def _load_catalogue(database):
    """Accept a catalogue directory, a catalogue file, or a BLAST database stem."""

    if os.path.isdir(database):
        catalogue = Catalogue.load(database)
        stem = os.path.join(database, catalogue.metadata.get("blast_db_name", "sequences"))
        return catalogue, stem
    if database.endswith(".json") or database.endswith(".tsv"):
        return Catalogue.load(database), os.path.splitext(database)[0]

    # A BLAST database stem: look for the catalogue beside it.
    directory = os.path.dirname(os.path.abspath(database))
    for candidate in ("catalogue.json", "database_viral.tsv"):
        path = os.path.join(directory, candidate)
        if os.path.isfile(path):
            return Catalogue.load(path), database
    raise FileNotFoundError(
        "no catalogue found next to %s (expected catalogue.json or "
        "database_viral.tsv)" % database
    )


def _query_metadata(collapsed):
    multiplicities = {}
    phreds = {}
    for rank, key in enumerate(collapsed.ranked(), start=1):
        name = "SEQ_%d" % rank
        multiplicities[name] = collapsed.multiplicity[key]
        phreds[name] = collapsed.mean_phred(key)
    return multiplicities, phreds


def _search(aligner, blast_db, nr_fasta, workspace, sample, threads,
            multiplicities, phreds, thresholds, flags, progress):
    if aligner == "dc-megablast":
        table = os.path.join(workspace, sample + "_hits.tsv")
        blast.DiscontiguousMegablast(blast_db, threads=threads).run(
            nr_fasta, table, progress=progress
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
        MagicBlast(blast_db, threads=threads).run(nr_fasta, out_sam, progress=progress)
        hits = list(sam_module.read_sam(out_sam, flags=flags))
        for hit in hits:
            hit.multiplicity = multiplicities.get(hit.query_id, hit.multiplicity)
        records = [_hit_record(hit, aligner) for hit in hits]
        return hits, records

    raise ValueError("unknown aligner: " + aligner)


def _hit_record(hit, aligner):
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


def _score(hits, catalogue, total_reads, thresholds, flags, progress):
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
        progress("scored " + accession)

    records.sort(key=lambda item: (-item["reads"]["total"], item["reference"]))
    return records, consensus_by_reference, depth_by_reference


def _write_outputs(workspace, sample, payload, records, consensus_by_reference,
                   hit_records, catalogue, manifest):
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
    if os.path.isfile(path):
        try:
            os.remove(path)
        except OSError:
            pass
