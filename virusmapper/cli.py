"""The native interface.

``virusmapper run`` is the reference way to use this tool. The desktop window
in ``virusmapper.gui`` is an optional front end over the same engine, and both
go through ``virusmapper.core.pipeline.run``.
"""

import argparse
import json
import os
import pathlib
import sys

from virusmapper import __version__


# Taken from core.constraints, so the help text, every report and the run
# manifest say the same thing in the same words.
def _epilog():
    from virusmapper.core import constraints

    return "\n\n".join(
        "\n".join(constraints._wrap(paragraph, 79))
        for paragraph in (
            constraints.SCOPE,
            constraints.CONFIDENCE_IS,
            constraints.CONFIRMATION,
            constraints.NO_PERFORMANCE_CLAIM,
        )
    )


EPILOG = _epilog()


def build_parser():
    parser = argparse.ArgumentParser(
        prog="virusmapper",
        description="Reference-guided detection of plant viruses in sequencing reads.",
        epilog=EPILOG,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--version", action="version", version="virusmapper " + __version__)
    subparsers = parser.add_subparsers(dest="command", metavar="COMMAND")

    run = subparsers.add_parser(
        "run", help="detect viruses in a FASTQ sample",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter, epilog=EPILOG,
    )
    run.add_argument("--r1", required=True, metavar="FASTQ", help="reads, or mate 1")
    run.add_argument("--r2", metavar="FASTQ", help="mate 2, for paired-end data")
    run.add_argument("--db", required=True, metavar="PATH",
                     help="reference catalogue directory, catalogue file, or BLAST database stem")
    run.add_argument("--host-db", metavar="PATH",
                     help="a BLAST nucleotide database of host sequences; reads that "
                          "are plainly host are removed before the virus search, "
                          "and counted on the report")
    run.add_argument("--out", metavar="DIR", help="output directory (default: OS data directory)")
    run.add_argument("--aligner", choices=("dc-megablast", "magicblast"),
                     default="dc-megablast",
                     help="dc-megablast is the search calibrated by PVDP (2021)")
    run.add_argument("--threads", type=int, help="processors for the search")
    run.add_argument("--keep-intermediates", action="store_true",
                     help="keep the non-redundant FASTA and the raw search output")
    run.add_argument("--json", action="store_true", help="print the result as JSON")
    run.add_argument("--yes", action="store_true",
                     help="do not pause for confirmation when thresholds are overridden")

    group = run.add_argument_group(
        "thresholds",
        "Overriding any of these prints a warning and is recorded on the report.",
    )
    group.add_argument("--min-breadth", type=float, metavar="FRACTION",
                       help="minimum breadth of coverage to call detected (default 0.5)")
    group.add_argument("--weak-breadth", type=float, metavar="FRACTION",
                       help="breadth at or above which a sub-threshold hit is 'weak' (default 0.1)")
    group.add_argument("--min-depth-median", type=int, metavar="N",
                       help="minimum median depth over covered positions (default 10)")
    group.add_argument("--min-reads", type=int, metavar="N",
                       help="minimum reads mapped to a reference (default 10)")
    group.add_argument("--min-identity", type=float, metavar="PERCENT",
                       help="minimum mean alignment identity (default 90.0)")
    group.add_argument("--max-evalue", type=float, metavar="E",
                       help="maximum E-value for a retained hit (default 1e-10)")
    group.add_argument("--min-base-phred", type=int, metavar="Q",
                       help="per-base quality floor (default 20)")
    group.add_argument("--min-confidence", type=float, metavar="PERCENT",
                       help="minimum confidence to call detected (default 50.0)")
    group.add_argument("--min-rpm", type=float, metavar="RPM",
                       help="minimum reads per million mapped to a reference (default 0.1)")
    group.add_argument("--min-evenness", type=float, metavar="E",
                       help="minimum Shannon evenness of the hit distribution (default 0.5)")
    group.add_argument("--species-demarcation", type=float, metavar="PERCENT",
                       help="identity below which a hit is a divergent virus in the genus "
                            "(default 90.0)")

    doctor = subparsers.add_parser("doctor", help="check the installation")
    doctor.add_argument("--db", metavar="PATH", help="also verify this catalogue")
    doctor.add_argument("--json", action="store_true")

    db = subparsers.add_parser("db", help="manage reference catalogues")
    db_sub = db.add_subparsers(dest="db_command", metavar="SUBCOMMAND")
    db_info = db_sub.add_parser("info", help="print a catalogue's metadata")
    db_info.add_argument("path")
    db_verify = db_sub.add_parser("verify", help="check a catalogue's integrity")
    db_verify.add_argument("path")
    db_build = db_sub.add_parser(
        "build", help="build a catalogue from GenBank files you supply",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description="Turn GenBank and/or FASTA files into a reference "
                    "catalogue. No network access and no API key are needed: "
                    "the files are already on disk. See docs/own-database.md.",
    )
    db_build.add_argument("genbank", nargs="+", metavar="FILE",
                          help="GenBank flat files and/or FASTA files, told apart "
                               "by content")
    db_build.add_argument("--metadata", metavar="TSV",
                          help="a tab-separated table stating what the sequence "
                               "files do not: accession, name, family, genus, "
                               "topology, host, country, segment")
    db_build.add_argument("--description", metavar="TEXT",
                          help="what this catalogue is for, in your own words; "
                               "recorded in the catalogue and on every run")
    db_build.add_argument("--query", metavar="TEXT",
                          help="how the sequences were chosen, e.g. the NCBI query "
                               "you used; recorded so the catalogue can be rebuilt")
    db_build.add_argument("--out", required=True, metavar="DIR",
                          help="directory to write the catalogue into")
    db_build.add_argument("--name", metavar="ID",
                          help="catalogue id recorded on every run (default: the "
                               "output directory's name)")
    db_build.add_argument("--ictv-msl", metavar="MSL",
                          help="the ICTV release the taxonomy was checked against, "
                               "if you checked it; left unset otherwise")
    db_build.add_argument("--include-unverified", action="store_true",
                          help="keep records NCBI marked UNVERIFIED (excluded by "
                               "default; a reference you cannot trust gives a "
                               "detection you cannot trust)")
    db_build.add_argument("--mask", action="store_true",
                          help="soft-mask with DustMasker and WindowMasker, as PVDP "
                               "does; changes what the search can find, so it is off "
                               "by default and recorded in the catalogue")
    db_build.add_argument("--no-index", action="store_true",
                          help="do not run makeblastdb afterwards")

    db_import = db_sub.add_parser(
        "import", help="turn an existing database into a catalogue with a manifest",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description="Adopt a database that already exists: a table in the thesis "
                    "version's 13-column format, or a BLAST nucleotide database "
                    "(give its stem). The result is a catalogue like any other, "
                    "with a version, a checksum and a record of where it came from.",
    )
    db_import.add_argument("source", metavar="SOURCE",
                           help="a legacy .tsv table, or the stem of a BLAST database")
    db_import.add_argument("--out", required=True, metavar="DIR")
    db_import.add_argument("--name", metavar="ID")
    db_import.add_argument("--metadata", metavar="TSV",
                           help="a table overriding what the source states, e.g. to "
                                "mark circular genomes")
    db_import.add_argument("--description", metavar="TEXT")
    db_import.add_argument("--thesis-test-db", action="store_true",
                           help="stamp the result as the 27 April 2020 thesis test "
                                "database, with its provenance statement, and record "
                                "whether its size matches the documented snapshot")
    db_import.add_argument("--no-index", action="store_true")

    db_index = db_sub.add_parser(
        "index", help="build the BLAST index a catalogue needs before its first run")
    db_index.add_argument("path", help="catalogue directory, or its catalogue.json")
    db_index.add_argument("--force", action="store_true",
                          help="rebuild even if the index is already present and current")

    show = subparsers.add_parser("report", help="re-print a finished run")
    show.add_argument("run_directory")
    show.add_argument("--json", action="store_true")

    sim = subparsers.add_parser(
        "simulate", help="generate test reads from reference genomes",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description="Write Illumina-like paired FASTQ from a FASTA at a known identity. "
                    "Use it to regenerate the bundled test files or to make your own.",
    )
    sim.add_argument("--fasta", required=True, metavar="FASTA",
                     help="reference genomes to sample from")
    sim.add_argument("--out-dir", default=".", metavar="DIR", help="where to write the FASTQ")
    sim.add_argument("--reads", type=int, default=3000, metavar="N",
                     help="paired reads per genome")
    sim.add_argument("--identity", type=int, default=95, metavar="PERCENT",
                     help="Hamming identity of the mutated genome the reads come from")
    sim.add_argument("--read-length", type=int, default=101, metavar="BASES")
    sim.add_argument("--seed", type=int, default=None,
                     help="RNG seed; the same seed gives byte-identical output")
    sim.add_argument("--pool", action="store_true",
                     help="write one R1/R2 pair for all genomes instead of one per accession")

    gui = subparsers.add_parser(
        "gui", help="open the optional desktop window",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description="A window over the same engine. It is served to this computer only, "
                    "on 127.0.0.1, and needs no internet connection.",
    )
    gui.add_argument("--mode", choices=("auto", "window", "browser", "serve"), default="auto",
                     help="auto: the best window this computer has; window: the same, but "
                          "never a browser tab; browser: a tab in your browser; serve: "
                          "print the address and open nothing")
    gui.add_argument("--port", type=int, default=0, metavar="N",
                     help="port on 127.0.0.1; 0 takes any free one")

    return parser


def _thresholds_from(args):
    from virusmapper.core.evidence import Thresholds

    return Thresholds(
        min_breadth=args.min_breadth,
        weak_breadth=args.weak_breadth,
        min_depth_median=args.min_depth_median,
        min_reads=args.min_reads,
        min_identity=args.min_identity,
        max_evalue=args.max_evalue,
        min_base_phred=args.min_base_phred,
        min_confidence=args.min_confidence,
        species_demarcation=args.species_demarcation,
        min_rpm=args.min_rpm,
        min_evenness=args.min_evenness,
    )


def command_run(args):
    from virusmapper.core import pipeline, report

    thresholds = _thresholds_from(args)
    if thresholds.overridden:
        sys.stderr.write(
            "WARNING: non-default thresholds are in effect. Results produced with "
            "these settings are not comparable to default runs, and the override is "
            "recorded on the report.\n"
        )
        for line in thresholds.warning():
            sys.stderr.write("  " + line + "\n")
        if not args.yes and sys.stdin.isatty():
            answer = input("Continue? [y/N] ").strip().lower()
            if answer not in ("y", "yes"):
                sys.stderr.write("aborted\n")
                return 2

    def progress(message):
        if not args.json:
            sys.stderr.write("  " + message + "\n")
            sys.stderr.flush()

    result = pipeline.run(
        r1=args.r1, r2=args.r2, database=args.db, host_db=args.host_db,
        output_root=args.out, thresholds=thresholds, aligner=args.aligner,
        threads=args.threads, progress=progress, interface="cli",
        keep_intermediates=args.keep_intermediates,
    )

    if args.json:
        json.dump(result.payload, sys.stdout, indent=2)
        sys.stdout.write("\n")
    else:
        sys.stdout.write(report.render_text_report(result.payload) + "\n")
        sys.stdout.write("\nResults written to %s\n" % result.directory)
    return 0


def command_doctor(args):
    from virusmapper.core import paths, tools
    from virusmapper.core.catalogue import Catalogue

    found = tools.inspect()
    payload = {
        "tools": {name: tool.as_record() for name, tool in found.items()},
        "data_home": paths.data_home(),
        "cache_home": paths.cache_home(),
        "install_root": paths.install_root(),
        "output_writable": None,
        "catalogue": None,
    }
    try:
        paths.ensure_writable(paths.default_output_root())
        payload["output_writable"] = paths.default_output_root()
    except OSError as error:
        payload["output_writable"] = "ERROR: " + str(error)

    if args.db:
        try:
            catalogue = Catalogue.load(args.db)
            payload["catalogue"] = {
                "records": len(catalogue),
                "metadata": catalogue.metadata,
                "length_mismatches": catalogue.verify_lengths(),
            }
        except Exception as error:
            payload["catalogue"] = {"error": str(error)}

    missing = [name for name in tools.REQUIRED if not found[name].found]
    broken = [name for name, tool in found.items() if tool.found and not tool.available]
    # Finding a file is not the same as being able to run it, so the two tools
    # a run needs are actually used once: index a small sequence, search it.
    self_test_ok, self_test_detail = tools.self_test()
    blocking = [name for name in tools.REQUIRED if not found[name].available]
    healthy = not blocking and self_test_ok
    payload["missing_required"] = missing
    payload["broken"] = broken
    payload["self_test"] = {"ok": self_test_ok, "detail": self_test_detail}
    payload["healthy"] = healthy

    if args.json:
        json.dump(payload, sys.stdout, indent=2)
        sys.stdout.write("\n")
    else:
        sys.stdout.write("VirusMAPPER %s\n\n" % __version__)
        for name, tool in found.items():
            if tool.available:
                mark, note = "ok  ", "%s  (%s)" % (tool.version or "version not reported",
                                                    tool.path)
            elif tool.found:
                # On PATH but it does not start. Reporting this as present is
                # how a Windows install without BLAST's DLLs looked healthy.
                mark, note = "FAIL", tool.error
            elif name in tools.REQUIRED:
                mark, note = "MISS", "not found on PATH"
            else:
                # An optional tool that is absent is not a problem, and showing
                # it as MISS made a working installation look broken.
                mark, note = "none", "not installed (optional)"
            sys.stdout.write("[%s] %-12s %s\n" % (mark, name, note))
        sys.stdout.write("[%s] %-12s %s\n" % (
            "ok  " if self_test_ok else "FAIL", "self-test", self_test_detail))
        sys.stdout.write("\ninstall root : %s\n" % payload["install_root"])
        sys.stdout.write("data home    : %s\n" % payload["data_home"])
        sys.stdout.write("output       : %s\n" % payload["output_writable"])
        if payload["catalogue"] is not None:
            sys.stdout.write("catalogue    : %s\n" % json.dumps(payload["catalogue"])[:400])
        if healthy:
            sys.stdout.write("\nEverything a run needs is present.\n")
        else:
            sys.stdout.write("\nNOT READY. A run will fail until this is fixed:\n")
            if missing:
                sys.stdout.write(
                    "  - missing: %s. Install BLAST+, which provides blastn and\n"
                    "    makeblastdb. The portable download already carries them.\n"
                    % ", ".join(missing))
            for name in broken:
                if name in tools.REQUIRED:
                    sys.stdout.write("  - %s\n" % found[name].error)
            if not blocking and not self_test_ok:
                sys.stdout.write("  - the search self-test failed: %s\n" % self_test_detail)
    return 0 if healthy else 1


def command_db(args):
    from virusmapper.core.catalogue import Catalogue

    if args.db_command is None:
        sys.stderr.write(
            "virusmapper db: choose a subcommand (build, import, index, info, verify)\n")
        return 2
    if args.db_command == "build":
        return _build_catalogue(args)
    if args.db_command == "import":
        return _import_catalogue(args)
    if args.db_command == "index":
        return _index_catalogue(args.path, force=args.force)
    catalogue = Catalogue.load(args.path)
    if args.db_command == "info":
        json.dump(
            {"records": len(catalogue), "metadata": catalogue.metadata},
            sys.stdout, indent=2,
        )
        sys.stdout.write("\n")
        return 0
    mismatches = catalogue.verify_lengths()
    if mismatches:
        sys.stderr.write("length mismatch in %d record(s):\n" % len(mismatches))
        for accession, stated, actual in mismatches[:20]:
            sys.stderr.write("  %s: stated %s, sequence %s\n" % (accession, stated, actual))
        return 1
    sys.stdout.write("%d records, lengths consistent\n" % len(catalogue))
    return 0



def _build_catalogue(args):
    from virusmapper.core import build

    for path in args.genbank:
        if not os.path.isfile(path):
            raise FileNotFoundError("no such GenBank file: " + path)

    metadata = build.build(
        args.genbank,
        args.out,
        catalogue_id=args.name,
        exclude_unverified=not args.include_unverified,
        mask=args.mask,
        ictv_msl=args.ictv_msl,
        metadata_path=args.metadata,
        description=args.description,
        query=args.query,
        progress=lambda message: sys.stderr.write("  %s\n" % message),
    )
    sys.stdout.write(
        "built %s: %d records, %d bases\n"
        % (metadata["catalogue_id"], metadata["record_count"],
           metadata["total_bases"])
    )
    _report_build_notes(metadata, args.description, args.query)
    for reason, accessions in sorted(metadata["excluded"].items()):
        if accessions:
            shown = ", ".join(accessions[:5])
            more = "" if len(accessions) <= 5 else " and %d more" % (len(accessions) - 5)
            sys.stdout.write("  excluded (%s): %s%s\n" % (reason, shown, more))
    if args.no_index:
        sys.stdout.write("  index not built; run `virusmapper db index %s`\n" % args.out)
        return 0
    return _index_catalogue(args.out, force=True)



def _report_build_notes(metadata, description, query):
    """Tell the builder what was assumed and what was left unrecorded."""

    assumed = metadata.get("topology_assumed_linear") or []
    if assumed:
        sys.stdout.write(
            "  topology not stated for %d record(s); assumed linear. A circular "
            "genome recorded as linear loses coverage at both ends: state it "
            "with --metadata.\n" % len(assumed)
        )
    if not description or not query:
        missing = [name for name, value in (("--description", description),
                                            ("--query", query)) if not value]
        sys.stdout.write(
            "  not recorded: %s. Say what this catalogue is for and how its "
            "sequences were chosen, or in a year nobody will know.\n"
            % " and ".join(missing)
        )


def _import_catalogue(args):
    from virusmapper.core import build

    metadata = build.import_database(
        args.source,
        args.out,
        catalogue_id=args.name,
        thesis_test=args.thesis_test_db,
        metadata_path=args.metadata,
        description=args.description,
        progress=lambda message: sys.stderr.write("  %s\n" % message),
    )
    sys.stdout.write(
        "imported %s: %d records, %d bases, class %s\n"
        % (metadata["catalogue_id"], metadata["record_count"],
           metadata["total_bases"], metadata["catalogue_class"])
    )
    snapshot = metadata.get("thesis_snapshot")
    if snapshot:
        if snapshot["matches_documented_snapshot"]:
            sys.stdout.write(
                "  size matches the documented 27 April 2020 snapshot "
                "(37,019 sequences, 112,542,625 bases)\n")
        else:
            sys.stdout.write(
                "  NOTE: size does not match the documented 27 April 2020 snapshot "
                "(37,019 sequences, 112,542,625 bases); this import has %d and %d. "
                "Recorded in the catalogue.\n"
                % (snapshot["imported_sequences"], snapshot["imported_bases"]))
        sys.stdout.write(
            "  This is a thesis test database, not an audited reference "
            "catalogue. Its curation criteria were not recorded.\n")
    assumed = metadata.get("topology_assumed_linear") or []
    if assumed:
        sys.stdout.write(
            "  topology not stated for %d record(s); assumed linear. State "
            "circular genomes with --metadata.\n" % len(assumed))
    if args.no_index:
        return 0
    return _index_catalogue(args.out, force=True)


def _index_catalogue(path, force=False):
    """Run makeblastdb over a catalogue's sequences.

    The work is in ``core.index`` so that the optional window can do the same
    thing. A run builds a missing index by itself; this command is also how a
    stale or unreadable one is rebuilt.
    """

    from virusmapper.core import index

    stem, records, built = index.build(path, force=force)
    if built:
        sys.stdout.write("indexed %d records at %s\n" % (records, stem))
    else:
        sys.stdout.write("index already current: %s\n" % stem)
    return 0


def command_report(args):
    from virusmapper.core import report

    path = os.path.join(args.run_directory, "run_manifest.json")
    results = None
    for name in sorted(os.listdir(args.run_directory)):
        if name.endswith("_results.json"):
            results = os.path.join(args.run_directory, name)
            break
    if results is None:
        sys.stderr.write("no *_results.json in " + args.run_directory + "\n")
        return 1
    with open(results, "r", encoding="utf-8") as handle:
        payload = json.load(handle)
    if args.json:
        json.dump(payload, sys.stdout, indent=2)
        sys.stdout.write("\n")
    else:
        sys.stdout.write(report.render_text_report(payload) + "\n")
        if os.path.isfile(path):
            sys.stdout.write("\nManifest: %s\n" % path)
    return 0


def command_gui(args):
    from virusmapper.app import main as gui_main

    return gui_main(mode=args.mode, port=args.port)


def command_simulate(args):
    from virusmapper.simulate import ReadSimulator, SimulationConfig

    out_dir = pathlib.Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    config = SimulationConfig(
        fasta_path=pathlib.Path(args.fasta),
        out_dir=out_dir,
        reads_per_sequence=args.reads,
        start_identity=args.identity,
        end_identity=args.identity + 1,
        read_length=args.read_length,
        seed=args.seed,
        pool=args.pool,
    )
    for path in ReadSimulator(config).run():
        sys.stdout.write("%s\n" % path)
    return 0



HANDLERS = {
    "run": command_run,
    "doctor": command_doctor,
    "db": command_db,
    "report": command_report,
    "gui": command_gui,
    "simulate": command_simulate,
}


def main(argv=None):
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.command is None:
        parser.print_help()
        return 0
    try:
        return HANDLERS[args.command](args)
    except KeyboardInterrupt:
        sys.stderr.write("\ninterrupted\n")
        return 130
    except Exception as error:
        sys.stderr.write("error: %s\n" % error)
        return 1


if __name__ == "__main__":
    sys.exit(main())
