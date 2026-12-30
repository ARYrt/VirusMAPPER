"""The native interface.

``virusmapper run`` is the reference way to use this tool. The desktop window
in ``virusmapper.ui`` is an optional front end over the same engine, and both
go through ``virusmapper.core.pipeline.run``.
"""

import argparse
import json
import os
import sys

from virusmapper import __version__

EPILOG = """\
Confidence is the empirical logistic of Gutierrez et al. 2021
(Physiol. Mol. Plant Pathol. 113:101604) over coverage evenness and dispersion.
It is a confidence that the hit distribution looks like a true positive, not a
probability of infection. High-throughput sequencing does not establish
causality: confirm every detection with an independent targeted assay.
"""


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
                     help="BLAST database of host sequences to subtract first")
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

    show = subparsers.add_parser("report", help="re-print a finished run")
    show.add_argument("run_directory")
    show.add_argument("--json", action="store_true")

    subparsers.add_parser("gui", help="open the optional desktop window")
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

    missing = [name for name in tools.REQUIRED if not found[name].available]
    # dc-megablast is the default search and needs only blastn.
    blocking = [name for name in ("blastn",) if not found[name].available]

    if args.json:
        payload["missing_required"] = missing
        json.dump(payload, sys.stdout, indent=2)
        sys.stdout.write("\n")
    else:
        sys.stdout.write("VirusMAPPER %s\n\n" % __version__)
        for name, tool in found.items():
            mark = "ok  " if tool.available else "MISS"
            sys.stdout.write("[%s] %-12s %s\n" % (
                mark, name, tool.version or tool.error or ""))
        sys.stdout.write("\ninstall root : %s\n" % payload["install_root"])
        sys.stdout.write("data home    : %s\n" % payload["data_home"])
        sys.stdout.write("output       : %s\n" % payload["output_writable"])
        if payload["catalogue"] is not None:
            sys.stdout.write("catalogue    : %s\n" % json.dumps(payload["catalogue"])[:400])
        if missing:
            sys.stdout.write(
                "\nMissing: %s. Install BLAST+ (blastn, makeblastdb) and, for the\n"
                "magicblast backend, Magic-BLAST. The default dc-megablast backend\n"
                "needs only blastn.\n" % ", ".join(missing)
            )
    return 1 if blocking else 0


def command_db(args):
    from virusmapper.core.catalogue import Catalogue

    if args.db_command is None:
        sys.stderr.write("virusmapper db: choose a subcommand (info, verify)\n")
        return 2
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


def command_gui(_args):
    try:
        from virusmapper.app import main as gui_main
    except ImportError as error:
        sys.stderr.write(
            "the desktop window needs tkinter and pillow: %s\n"
            "The command line works without them.\n" % error
        )
        return 1
    gui_main()
    return 0


HANDLERS = {
    "run": command_run,
    "doctor": command_doctor,
    "db": command_db,
    "report": command_report,
    "gui": command_gui,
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
