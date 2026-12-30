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

from virusmapper import DISPLAY_NAME, __version__
from virusmapper.core import stages


# Taken from core.constraints, so the help text, every report and the run
# manifest say the same thing in the same words.
def _epilog():
    """Return the text at the end of the help, which says what the tool is and is not."""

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
    """Build the command line parser, with every command and its options."""

    from virusmapper.core import console

    parser = argparse.ArgumentParser(
        prog="virusmapper",
        description="Reference-guided detection of plant viruses in sequencing reads.",
        epilog=EPILOG,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    # The same line that opens every command and every report.
    parser.add_argument("--version", action="version", version=console.title())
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

    space = subparsers.add_parser(
        "storage", help="how much disk space VirusMAPPER takes",
        description="Print the size of VirusMAPPER's own folders: the program, its "
                    "results and its databases. Folders of your own are not counted.")
    space.add_argument("--json", action="store_true", help="the same as JSON")

    subparsers.add_parser(
        "bug", help="write a bug report to hand over",
        description="Print a bug report with the version and the system filled in, and "
                    "where to send it. Nothing is sent.")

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
        epilog="No files yet? `virusmapper db links` prints links that open a ready-made "
               "search on NCBI's own pages, with numbered steps from the page to this "
               "command.",
    )
    db_build.add_argument("genbank", nargs="+", metavar="FILE",
                          help="GenBank flat files and/or FASTA files, told apart "
                               "by content")
    db_build.add_argument("--metadata", metavar="TABLE",
                          help="a table (tabs, commas or semicolons) stating what the "
                               "sequence files do not; `db template` writes one to fill "
                               "in. Columns: accession, name, family, genus, "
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

    db_links = db_sub.add_parser(
        "links", help="ready-made searches on NCBI's own pages, with numbered steps",
        description="Print links that open a ready-made search on NCBI's own pages, and "
                    "the steps from that page to a catalogue. Nothing is downloaded and "
                    "NCBI is not contacted: you open the link in your browser.",
    )
    db_links.add_argument("name", nargs="?", metavar="NAME",
                          help="one of the names the bare command lists; prints its steps")

    db_template = db_sub.add_parser(
        "template", help="write a metadata table to fill in for `db build --metadata`",
        description="Write a CSV table that opens in Excel or LibreOffice. With sequence "
                    "files it has a row for each record, with the accession filled in.",
    )
    db_template.add_argument("sequences", nargs="*", metavar="FILE",
                             help="the GenBank or FASTA files the table is for")
    db_template.add_argument("--out", required=True, metavar="CSV",
                             help="the file to write; an existing file is never replaced")

    db_index = db_sub.add_parser(
        "index", help="build the BLAST index a catalogue needs before its first run")
    db_index.add_argument("path", help="catalogue directory, or its catalogue.json")
    db_index.add_argument("--force", action="store_true",
                          help="rebuild even if the index is already present and current")

    show = subparsers.add_parser(
        "report", help="re-print a finished run, or write its PDF report again",
        epilog=EPILOG,
        description="Print the report of a finished run from its results folder. With "
                    "--pdf, write the PDF report of that run again: the same file every "
                    "run already leaves in its own folder.",
    )
    show.add_argument("run_directory", metavar="RUN", help="a results folder")
    show.add_argument("--json", action="store_true",
                      help="print the results file instead of the text report")
    show.add_argument("--pdf", action="store_true",
                      help="write SAMPLE_report.pdf into the results folder")
    show.add_argument("--paper", choices=("dark", "light"), default="dark",
                      help="dark, as on screen (default), or light for printing; the "
                           "light one is written beside the dark one as "
                           "SAMPLE_report_light.pdf")
    show.add_argument("--full", action="store_true",
                      help="for a run that reports more than 20 references: give every "
                           "reference its own row instead of one row per name group. With "
                           "--pdf it is written beside the run's report as "
                           "SAMPLE_report_full.pdf")

    cons = subparsers.add_parser(
        "consolidate", help="one PDF report and one table over several finished runs",
        epilog=EPILOG,
        description="Read several results folders and write one consolidated report: a "
                    "PDF, the companion table as TSV, and a JSON file naming every run "
                    "that went in. Nothing is searched again; every figure is read from "
                    "the runs' own results files.",
    )
    cons.add_argument("runs", nargs="+", metavar="RUN",
                      help="results folders, or a folder that holds several of them")
    cons.add_argument("--out", metavar="DIR",
                      help="where the consolidated-... folder is made (default: beside "
                           "the first run)")
    cons.add_argument("--title", metavar="TEXT", help="a title for the first page")
    cons.add_argument("--paper", choices=("dark", "light"), default="dark",
                      help="dark, as on screen (default), or light for printing")

    stress = subparsers.add_parser(
        "stress", help="write a large synthetic read set, to time this computer",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description="Write a large paired FASTQ set on this computer: random background "
                    "with reads from the catalogue's genomes mixed in, and a second set "
                    "of virus reads only. A program writes every read, so a run on these "
                    "files measures speed and memory and nothing else. See "
                    "docs/stress-test.md.",
    )
    stress.add_argument("--out", required=True, metavar="DIR", help="where to write the files")
    stress.add_argument("--size-gb", type=float, default=10.0, metavar="GB",
                        help="size of the two mixed files together")
    stress.add_argument("--virus-only-gb", type=float, default=1.0, metavar="GB",
                        help="size of the two virus-only files together; 0 writes none")
    stress.add_argument("--seed", type=int, default=2026,
                        help="the same seed gives byte-identical files")
    stress.add_argument("--db", metavar="PATH",
                        help="catalogue whose genomes the virus reads are cut from "
                             "(default: the five-genome catalogue shipped with VirusMAPPER)")
    stress.add_argument("--virus-share", type=float, default=0.02, metavar="FRACTION",
                        help="share of the mixed read pairs that comes from the genomes")
    stress.add_argument("--identity", type=int, default=97, metavar="PERCENT",
                        help="identity of the genomes the virus reads are cut from")
    stress.add_argument("--background-mb", type=float, default=50.0, metavar="MB",
                        help="length of the random background, in millions of bases; it "
                             "is held in memory at about two bytes a base")

    bench = subparsers.add_parser(
        "benchmark", help="measure how fast this computer runs a fixed workload",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        description="Write a fixed, seeded read set, run VirusMAPPER on it three ways "
                    "(one processor; all processors; all processors with host reads "
                    "removed) and record the time of every stage, the peak memory and "
                    "what this computer is. Speed only: nothing here measures how well "
                    "viruses are found. See docs/benchmark.md.",
    )
    bench.add_argument("--workload", choices=("quick", "standard", "large"),
                       default="standard",
                       help="quick: 0.1 GB of reads; standard: 1 GB; large: 10 GB")
    bench.add_argument("--label", metavar="TEXT",
                       help="what to call this computer in the table, e.g. \"Lab desktop 2\"")
    bench.add_argument("--out", default="benchmark_results", metavar="DIR",
                       help="where the measurement file is written")
    bench.add_argument("--threads", type=int, metavar="N",
                       help="processors for the all-processor passes (default: all of them)")
    bench.add_argument("--db", metavar="PATH",
                       help="catalogue to cut the virus reads from and to search "
                            "(default: the one shipped with VirusMAPPER)")
    bench.add_argument("--keep", action="store_true",
                       help="keep the reads and the three results folders afterwards")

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
    """Build the thresholds of a run from the command line options."""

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


#: The line a run prints when it reached its end. A run that stopped prints
#: "Not done." in its place, so the two cannot be taken for each other.
RUN_DONE = "Done. The run finished without errors."

#: Messages of the engine that a step line already says. Anything else the
#: engine reports is kept and printed under the step it belongs to: an index
#: built on first use, a PDF that could not be written.
_SAID_BY_A_STEP = (
    "collapsing reads", "collapsed ", "subtracting host reads", "searching with ",
    "aligning with ", "building consensus", "scored ", "writing the report",
)


class _RunStory(object):
    """Turns the engine's stage events into the five step lines of a run.

    The engine reports four stages, with host subtraction as the first part of
    the search. A reader follows five steps, and removing host reads is always
    one of them: a run without a host database says that the step was skipped,
    so that it is seen to have been left out and not forgotten.
    """

    STEPS = len(stages.STAGES)

    def __init__(self, story):
        """Store the story that prints the step lines, with no host step open yet."""

        self.story = story
        self._host_open = False

    def progress(self, message):
        """Pass on a message from the engine as a note, unless a step line already says it."""

        if not message.startswith(_SAID_BY_A_STEP):
            self.story.note(message[:1].upper() + message[1:])

    def on_stage(self, name, fraction, counts):
        """Turn one stage event of the engine into the start or the end of a step line."""

        from virusmapper.core.console import count, counted

        story = self.story
        if name == "collapse":
            if fraction <= 0.0 and not story.open:
                story.begin("Grouping identical reads")
            elif fraction >= 1.0 and "unique" in counts:
                story.end("%s, %s different" % (
                    counted(counts.get("reads", 0), "read"), count(counts["unique"])))
        elif name == "search" and fraction <= 0.0 and counts.get("doing") == "host":
            self._host_open = True
            story.begin("Removing host reads")
        elif name == "search" and fraction <= 0.0:
            if self._host_open:
                story.end("%s removed" % counted(counts.get("host_reads_removed") or 0, "read"))
            else:
                story.skip("Removing host reads", "no host database")
            story.begin("Searching the catalogue")
        elif name == "search" and fraction >= 1.0:
            story.end("%s kept" % counted(counts.get("hits", 0), "alignment"))
        elif name == "score" and fraction <= 0.0 and story.number < 4:
            story.begin("Scoring each reference")
        elif name == "score" and fraction >= 1.0:
            story.end(counted(counts.get("references", 0), "reference"))
        elif name == "write" and fraction <= 0.0:
            story.begin("Writing the files")
        elif name == "write" and fraction >= 1.0:
            story.end(counted(counts["files"], "file") if "files" in counts else "done")


def _run_settings(args, thresholds):
    """Return what the run will work on, and every setting the person changed."""

    from virusmapper.core import paths

    changed = len(thresholds.overridden)
    return [
        ("reads", [args.r1] + ([args.r2] if args.r2 else [])),
        ("catalogue", args.db),
        ("host", args.host_db or "none given, so no reads are removed"),
        ("search", args.aligner if args.aligner != "dc-megablast" else None),
        ("processors", args.threads or None),
        ("thresholds", "%d changed, listed below" % changed if changed else None),
        ("keeping", "the intermediate files" if args.keep_intermediates else None),
        ("results", args.out or paths.default_output_root()),
    ]


def command_run(args):
    """Run the `run` command: search one sample against a catalogue and print the report."""

    from virusmapper.core import console, constraints, pipeline, report, tools

    thresholds = _thresholds_from(args)
    # The steps go to stderr and the report to stdout, so that
    # `virusmapper run ... > report.txt` holds the report and nothing else.
    # With --json nothing is printed but the JSON.
    story = console.Story(steps=_RunStory.STEPS, stream=sys.stderr, quiet=args.json)
    story.start(_run_settings(args, thresholds), subtitle=constraints.IN_SHORT)
    if thresholds.overridden:
        sys.stderr.write("\n".join(constraints._wrap(
            "WARNING: non-default thresholds are in effect. Results produced with "
            "these settings are not comparable to default runs, and the override is "
            "recorded on the report.", 79)) + "\n")
        for line in thresholds.warning():
            sys.stderr.write("  " + line + "\n")
        # Asked only where a person can read the question and answer it.
        if not args.yes and _at_a_terminal():
            if _ask("Continue? [y/N] ") not in ("y", "yes"):
                # A person who says no did not meet an error. It is said the
                # way every stop is said, and nothing was searched or written.
                raise tools.RunStopped("the changed thresholds were not accepted")
        sys.stderr.write("\n")

    teller = _RunStory(story)
    try:
        result = pipeline.run(
            r1=args.r1, r2=args.r2, database=args.db, host_db=args.host_db,
            output_root=args.out, thresholds=thresholds, aligner=args.aligner,
            threads=args.threads, progress=teller.progress, on_stage=teller.on_stage,
            interface="cli", keep_intermediates=args.keep_intermediates,
        )
    except BaseException:
        # A step that fails ends the steps there. A report after an error,
        # over nothing, would read as a sample in which nothing was found.
        story.stopped()
        raise
    story.finish()

    if args.json:
        json.dump(result.payload, sys.stdout, indent=2)
        sys.stdout.write("\n")
    else:
        sys.stdout.write(report.render_text_report(result.payload) + "\n")
        # Said by a run that reached its end, and by no other: a person must be
        # able to tell a finished run from one that stopped. It is about the
        # program, not about the sample.
        sys.stdout.write("\n%s\n" % RUN_DONE)
        sys.stdout.write("Your files are in\n  %s\n" % result.directory)
        pdf = (result.payload.get("outputs") or {}).get("report_pdf")
        if pdf:
            sys.stdout.write("Open first: %s\n" % os.path.basename(pdf))
    return 0


def command_bug(_args):
    """Print a bug report to fill in, and where to send it."""

    from virusmapper.core import bugreport

    print(bugreport.render(doing="...", happened="..."))
    print("Fill in the first two parts and send it to %s, or post it at\n%s\n"
          "Leave out sequences and sample names. Nothing has been sent."
          % (bugreport.EMAIL, bugreport.ISSUES))
    return 0


def command_storage(args):
    """Print how much disk space the folders of VirusMAPPER take."""

    from virusmapper.core import storage

    measured = storage.measure()
    sys.stdout.write(
        (json.dumps(measured, indent=2) if args.json else storage.render(measured)) + "\n")
    return 0


def command_doctor(args):
    """Check that everything a run needs is installed and works, and print what was found."""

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
        sys.stdout.write("%s, v%s\n\n" % (DISPLAY_NAME, __version__))
        for name, tool in found.items():
            if tool.available:
                mark, note = "ok  ", "%s  (%s)" % (tool.version or "version not reported",
                                                    tool.path)
            elif tool.found:
                # On PATH but it does not start. Reporting this as present is
                # how a Windows install without BLAST's DLLs looked healthy.
                mark, note = "FAIL", tool.error
            elif name in tools.REQUIRED:
                mark, note = "MISS", "not found on this computer"
            else:
                # An optional tool that is absent is not a problem, and showing
                # it as MISS made a working installation look broken.
                mark, note = "none", "not installed. It is optional: nothing to do."
            sys.stdout.write("[%s] %-17s %s\n" % (mark, name, note))
        sys.stdout.write("[%s] %-17s %s\n" % (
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
                import textwrap

                first, _, command = tools.how_to_get_blast().partition("\n")
                for text in ("%s (Looked for: %s.)" % (tools.WHAT_BLAST_IS, ", ".join(missing)),
                             "What to do: " + first):
                    sys.stdout.write("\n".join(textwrap.wrap(
                        text, 79, initial_indent="  - " if text[0] == "B" else "    ",
                        subsequent_indent="    ")) + "\n")
                if command:
                    sys.stdout.write("    " + command + "\n")
            for name in broken:
                if name in tools.REQUIRED:
                    sys.stdout.write("  - %s\n" % found[name].error)
            if not blocking and not self_test_ok:
                sys.stdout.write("  - the search self-test failed: %s\n" % self_test_detail)
    return 0 if healthy else 1


def command_db(args):
    """Run the `db` subcommand that was chosen, such as build, info or verify."""

    from virusmapper.core.catalogue import Catalogue

    if args.db_command is None:
        raise ValueError(
            "`virusmapper db` needs a subcommand: build, links, template, import, index, "
            "info or verify.")
    if args.db_command == "links":
        from virusmapper.core import ncbi_links

        sys.stdout.write(ncbi_links.render(args.name) + "\n")
        return 0
    if args.db_command == "template":
        from virusmapper.core import build

        rows = build.write_metadata_template(args.out, args.sequences)
        sys.stdout.write("wrote %s with %d row(s) to fill in\n" % (args.out, rows))
        return 0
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
        from virusmapper.core import console

        shown = "; ".join("%s states %s bases and its sequence has %s" % mismatch
                          for mismatch in mismatches[:20])
        more = "" if len(mismatches) <= 20 else "; and %d more" % (len(mismatches) - 20)
        raise ValueError(
            "the catalogue states a length that the sequence does not have, for %s: %s%s."
            % (console.counted(len(mismatches), "record"), shown, more))
    sys.stdout.write("%d records, lengths consistent\n" % len(catalogue))
    return 0



class _BuildStory(object):
    """The step lines of `db build` and `db import`, from the builder's own events."""

    def __init__(self, story, importing=False):
        """Store the story that prints the step lines, and whether this is an import."""

        self.story = story
        self.importing = importing

    def progress(self, message):
        """Pass on a message from the builder as a note, unless it says a file is being read."""

        # The names of the files are in the settings, and an import is read into
        # a staging file whose name means nothing to the person importing.
        if not message.startswith("reading "):
            self.story.note(message[:1].upper() + message[1:])

    def on_step(self, name, counts):
        """Turn one step event of the builder into the start or the end of a step line."""

        from virusmapper.core.console import count, counted

        story = self.story
        if name == "read" and not story.open:
            story.begin("Reading the sequence files")
        elif name == "mask":
            story.end("%s kept, %s left out" % (
                counted(counts["records"], "record"), count(counts["left_out"])))
            if self.importing:
                pass
            elif counts["chosen"]:
                story.begin("Masking")
            else:
                story.skip("Masking", "not chosen")
        elif name == "write":
            story.begin("Writing the catalogue")

    def written(self, metadata):
        """Close the writing step with the number of records and bases written."""

        from virusmapper.core.console import count, counted

        self.story.end("%s, %s bases" % (
            counted(metadata["record_count"], "record"), count(metadata["total_bases"])))


def _index_step(story, out, skip):
    """Build the search index as the last step of a build, or print that it was left out."""

    from virusmapper.core import console, index

    if skip:
        story.skip("Building the search index", "--no-index")
        return None, 0
    story.begin("Building the search index")
    stem, records, _built = index.build(out, force=True)
    story.end("%s indexed" % console.counted(records, "record"))
    return stem, records


def _build_catalogue(args):
    """Run `db build`: build a catalogue from sequence files and print what was done."""

    from virusmapper.core import build, console, tools

    for path in args.genbank:
        if not os.path.isfile(path):
            raise FileNotFoundError("no such GenBank file: " + path)

    story = console.Story(steps=4, stream=sys.stderr)
    story.start([
        ("sequences", list(args.genbank)),
        ("metadata", args.metadata),
        ("unverified", "records marked UNVERIFIED are included"
         if args.include_unverified else None),
        ("catalogue", args.out),
    ])
    teller = _BuildStory(story)
    try:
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
            progress=teller.progress,
            on_step=teller.on_step,
        )
        teller.written(metadata)
        stem, records = _index_step(story, args.out, args.no_index)
    except BaseException:
        story.stopped()
        raise
    story.finish()
    sys.stdout.write(
        "built %s: %s records, %s bases\n"
        % (metadata["catalogue_id"], console.count(metadata["record_count"]),
           console.count(metadata["total_bases"]))
    )
    _report_build_notes(metadata, args.description, args.query)
    for reason, accessions in sorted(metadata["excluded"].items()):
        if accessions:
            shown = ", ".join(accessions[:5])
            more = "" if len(accessions) <= 5 else " and %d more" % (len(accessions) - 5)
            sys.stdout.write("  excluded (%s): %s%s\n" % (reason, shown, more))
    if stem is None:
        sys.stdout.write(tools.as_typed_here(
            "  index not built; run `virusmapper db index %s`\n" % args.out))
    else:
        sys.stdout.write("indexed %s records at %s\n" % (console.count(records), stem))
    return 0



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
    """Run `db import`: turn an existing database into a catalogue and print what was done."""

    from virusmapper.core import build, console

    story = console.Story(steps=3, stream=sys.stderr)
    story.start([
        ("source", args.source),
        ("metadata", args.metadata),
        ("stamped as", "the thesis test database" if args.thesis_test_db else None),
        ("catalogue", args.out),
    ])
    teller = _BuildStory(story, importing=True)
    try:
        story.begin("Reading the source")
        metadata = build.import_database(
            args.source,
            args.out,
            catalogue_id=args.name,
            thesis_test=args.thesis_test_db,
            metadata_path=args.metadata,
            description=args.description,
            progress=teller.progress,
            on_step=teller.on_step,
        )
        teller.written(metadata)
        stem, records = _index_step(story, args.out, args.no_index)
    except BaseException:
        story.stopped()
        raise
    story.finish()
    sys.stdout.write(
        "imported %s: %s records, %s bases, class %s\n"
        % (metadata["catalogue_id"], console.count(metadata["record_count"]),
           console.count(metadata["total_bases"]), metadata["catalogue_class"])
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
    if stem is not None:
        sys.stdout.write("indexed %s records at %s\n" % (console.count(records), stem))
    return 0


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
    """Print the report of a finished run again, or write its PDF report again."""

    from virusmapper.core import pdfreport, report

    if args.pdf:
        run = pdfreport.load_run(args.run_directory)
        target = pdfreport.run_pdf_path(run, paper=args.paper, full=args.full)
        written = pdfreport.write_run_pdf(args.run_directory, path=target, paper=args.paper,
                                          full=args.full)
        if args.paper == "dark" and not args.full:
            # The run's own report was replaced: its checksum in the manifest follows.
            pdfreport.record_run_pdf(args.run_directory, written)
        sys.stdout.write("PDF report written to %s\n" % written)
        if pdfreport.is_summarised(run) and not args.full:
            sys.stdout.write(
                "This run reports %d references, so the pages show one row per name group. "
                "Every reference is in the summary table beside it; add --full for a PDF "
                "with a row for each.\n" % len(run["payload"].get("viruses", [])))
        return 0

    path = os.path.join(args.run_directory, "run_manifest.json")
    results = None
    for name in sorted(os.listdir(args.run_directory)):
        if name.endswith("_results.json"):
            results = os.path.join(args.run_directory, name)
            break
    if results is None:
        # The same sentence as for --pdf: both read the same folder.
        raise pdfreport.ReportError(
            "%s holds no *_results.json, so it is not a finished run and there is nothing "
            "to report on." % args.run_directory)
    with open(results, "r", encoding="utf-8") as handle:
        payload = json.load(handle)
    if args.json:
        json.dump(payload, sys.stdout, indent=2)
        sys.stdout.write("\n")
    else:
        sys.stdout.write(report.render_text_report(payload, full=args.full) + "\n")
        if os.path.isfile(path):
            sys.stdout.write("\nManifest: %s\n" % path)
    return 0


def command_consolidate(args):
    """Write one report over several finished runs and print the names of its files."""

    from virusmapper.core import pdfreport

    written = pdfreport.write_consolidated(
        args.runs, out_directory=args.out, title=args.title, paper=args.paper,
        progress=lambda message: sys.stderr.write("  %s\n" % message),
    )
    sys.stdout.write("Consolidated report over %d run(s) written to %s\n"
                     % (written["runs"], written["directory"]))
    for key in ("pdf", "table_tsv", "json"):
        sys.stdout.write("  %s\n" % os.path.basename(written[key]))
    for warning in written["warnings"]:
        sys.stdout.write("  note: %s\n" % warning)
    return 0


#: The parts of a stress set, in the order they are written.
_STRESS_STEPS = {
    "background": "Making the background",
    "mixed": "Writing the mixed reads",
    "virus_only": "Writing the virus-only reads",
}


def command_stress(args):
    """Write a large set of synthetic reads and print how to time a run on them."""

    from virusmapper.core import benchmark, console
    from virusmapper.simulate import stress

    catalogue = args.db or benchmark.demo_catalogue()
    story = console.Story(steps=3 if args.virus_only_gb else 2, stream=sys.stderr)
    story.start([
        ("catalogue", catalogue),
        ("mixed reads", "%s GB" % args.size_gb),
        ("virus-only", "%s GB" % args.virus_only_gb if args.virus_only_gb else "none"),
        ("seed", args.seed),
        ("folder", args.out),
    ])
    try:
        truth = stress.generate(
            args.out, catalogue, size_gb=args.size_gb, virus_only_gb=args.virus_only_gb,
            seed=args.seed, virus_share=args.virus_share, identity=args.identity,
            background_mb=args.background_mb,
            on_step=lambda name: story.begin(_STRESS_STEPS[name]),
        )
        story.end()
    except BaseException:
        story.stopped()
        raise
    story.finish()
    files = truth["files"]
    out = os.path.abspath(args.out)
    host = os.path.join(out, "host", "background")
    sys.stdout.write("Stress set written to %s\n" % out)
    for key in sorted(files):
        sys.stdout.write("  %s\n" % os.path.basename(files[key]))
    sys.stdout.write(
        "\nThese reads were written by a program. A run on them measures speed and "
        "memory, nothing else.\n\nNext, a host database from the background (once):\n"
        "  makeblastdb -in \"%s\" -dbtype nucl -out \"%s\"\n"
        "Then time a run, with every processor and host reads removed:\n"
        "  virusmapper run --r1 \"%s\" --r2 \"%s\" --db \"%s\" --host-db \"%s\" "
        "--threads %d --out \"%s\"\n"
        "The time of each stage and the peak memory are on the last page of the PDF "
        "report in the results folder, and in run_manifest.json.\n"
        % (files["background_fasta"], host, files["mixed_r1"], files["mixed_r2"],
           catalogue, host, os.cpu_count() or 1, os.path.join(out, "results"))
    )
    return 0


def command_benchmark(args):
    """Measure how fast this computer runs a fixed workload and print the summary."""

    from virusmapper.core import benchmark, console

    # The reads, the host database, then the three passes: five steps.
    story = console.Story(steps=5, stream=sys.stderr, name_width=54)
    story.start([
        ("workload", args.workload),
        ("catalogue", args.db or "the bundled demo catalogue"),
        ("processors", args.threads or "all of them (%d)" % (os.cpu_count() or 1)),
        ("label", args.label),
        ("folder", args.out),
    ])

    def progress(message):
        """Turn one message of the benchmark into a step line or a note."""

        if message.startswith("writing the "):
            story.begin("Writing the reads")
        elif message.startswith("building a host database"):
            story.end()
            story.begin("Building the host database")
        elif message.startswith("pass: "):
            story.end()
            story.begin("Run: " + message[len("pass: "):].strip())
        elif " for " in message and message.strip().endswith("reads"):
            # "32.4 s for 392,156 reads": the time is at the end of the line already.
            story.end(message.split(" for ", 1)[1].strip())
        else:
            story.note(message.strip())

    try:
        record = benchmark.run(
            workload=args.workload, out_dir=args.out, label=args.label, threads=args.threads,
            catalogue=args.db, keep=args.keep, progress=progress,
        )
        story.end()
    except BaseException:
        story.stopped()
        raise
    story.finish()
    sys.stdout.write(benchmark.summary(record) + "\n")
    sys.stdout.write("\nMeasurement written to %s\n" % record["path"])
    return 0


def command_gui(args):
    """Open the optional desktop window."""

    from virusmapper.app import main as gui_main

    return gui_main(mode=args.mode, port=args.port)


def command_simulate(args):
    """Write test reads made from reference genomes and print the path of each file."""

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
    "storage": command_storage,
    "bug": command_bug,
    "db": command_db,
    "report": command_report,
    "consolidate": command_consolidate,
    "stress": command_stress,
    "benchmark": command_benchmark,
    "gui": command_gui,
    "simulate": command_simulate,
}


def _at_a_terminal():
    """Return whether a person is there to answer a question."""

    return sys.stdin is not None and sys.stdin.isatty() and sys.stderr.isatty()


def _ask(question):
    """Ask the person a question on stderr and return the answer in lower case, or None."""

    # The question is not given to input(): input() can write it to stdout, and
    # stdout is for the result, which may be going into a file. None means that
    # there was nobody to answer.
    sys.stderr.write(question)
    sys.stderr.flush()
    try:
        return input().strip().lower()
    except EOFError:
        return None


def _offer_blast(args):
    """Offer to download BLAST+ when it is missing, and return whether it is there now.

    Only where a person can answer: in a terminal, in a downloaded copy that
    has the script for it, and not under ``--json``, where another program is
    reading the output. Nothing is downloaded without a yes. The answer of a
    download that was tried also says whether its failure is already on the
    screen (``tools.Fetched``).
    """

    from virusmapper.core import constraints, tools

    if tools.copy_root() is None or not _at_a_terminal() or getattr(args, "json", False):
        return False
    sys.stderr.write("\n".join(constraints._wrap(tools.WHAT_BLAST_IS, 79)) + "\n")
    sys.stderr.write(
        "It can be downloaded now from NCBI into VirusMAPPER's own folder. This is done\n"
        "once and takes a few minutes.\n")
    if _ask("Download it now? [Y/n] ") not in ("", "y", "yes"):
        return False
    return tools.fetch_blast()


def _not_done(error, offered=False):
    """Say why a command could not be done, once, and return its exit code.

    A download of BLAST+ that was tried and failed has said why itself, in the
    same plain form. Saying that BLAST+ is missing after it would be a second
    message that sends the person back to the same download.
    """

    from virusmapper.core import problems

    if not getattr(offered, "said", False):
        sys.stderr.write("\n".join(problems.lines(error)) + "\n")
    return 1


def _searches_at_once(args):
    """Say whether the command needs BLAST+ from its first step, as a default run does."""

    if args.command == "benchmark":
        return True
    return args.command == "run" and getattr(args, "aligner", "dc-megablast") == "dc-megablast"


def main(argv=None):
    """Read the command line, run the chosen command and return its exit code."""

    parser = build_parser()
    args = parser.parse_args(argv)
    if args.command is None:
        parser.print_help()
        return 0
    from virusmapper.core import console, tools

    try:
        if _searches_at_once(args):
            # A search needs BLAST+ from its first step. Asking before the
            # first line is printed keeps the question and the run apart.
            try:
                tools.require(*tools.REQUIRED)
            except Exception as error:
                offered = isinstance(error, tools.MissingProgram) and _offer_blast(args)
                if not offered:
                    return _not_done(error, offered)
                sys.stderr.write("\n")
        for attempt in (1, 2):
            try:
                return HANDLERS[args.command](args)
            except KeyboardInterrupt:
                sys.stderr.write("\ninterrupted\n")
                return 130
            except Exception as error:
                offered = (attempt == 1 and isinstance(error, tools.MissingProgram)
                           and _offer_blast(args))
                if offered:
                    # BLAST+ is there now: the command is started again, once,
                    # and does not print its name and settings a second time.
                    sys.stderr.write("\n")
                    console.Story.said_before = True
                    continue
                return _not_done(error, offered)
        return 1
    finally:
        console.Story.said_before = False


if __name__ == "__main__":
    sys.exit(main())
