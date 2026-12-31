"""Say an error in plain words, with one thing to do next.

A command that cannot finish prints three things, and no more:

    Not done. BLAST+ is not on this computer yet. It is the free search
    program from NCBI that VirusMAPPER works with.
    What to do: run this once in VirusMAPPER's folder. ...
    Detail: blastn exited with status 3: ...

The first line says what happened in words that need no knowledge of the
program. The second gives one action, not a list to choose from. The third is
the exact message, kept for the person who is asked for help: it is the only
place where the name of a program or an exit status appears.

Nothing here decides what counts as an error. It only words the errors the
rest of the package raises, so that every one of them is said the same way.
"""

import errno

from virusmapper.core import constraints

WIDTH = 79

#: Said for anything that was not foreseen. It is a fault of the program, and
#: the person is told so, because the first thought is always "what did I do".
UNEXPECTED = (
    "Something went wrong inside VirusMAPPER. This is a fault in the program, "
    "not in what you did."
)
REPORT_IT = (
    "run `virusmapper bug`. It prints a short report to send, with the detail "
    "below in it."
)
LOOK_AT_DOCTOR = "run `virusmapper doctor`. It tests BLAST+ and says what it finds."
CHECK_THE_NAME = "check the name and the folder, then run the command again."


def explain(error):
    """Return what happened, what to do and the exact detail, for one error.

    The detail is ``None`` when the first line already says everything.
    """

    from virusmapper.core import (
        aligner,
        benchmark,
        build,
        genbank,
        hostfilter,
        index,
        pdfreport,
        tools,
    )
    from virusmapper.simulate import stress

    detail = " ".join(str(error).split()) or type(error).__name__

    if isinstance(error, tools.MissingProgram):
        looked_for = "looked for " + ", ".join(error.missing) if error.missing else None
        return tools.WHAT_BLAST_IS, tools.how_to_get_blast(), looked_for
    if isinstance(error, (tools.RunStopped, pdfreport.Stopped, stress.StressStopped)):
        return "Stopped, as you asked.", "run the command again when you want it.", None
    if isinstance(error, tools.NameWithSpace):
        if error.own_name:
            return ("BLAST+ cannot work with a file whose own name has a space.",
                    "rename the file without spaces, then run the command again.",
                    error.path)
        return ("BLAST+ cannot work in a folder whose path has a space, and this disk "
                "gives the folder no short name to use in its place.",
                "move the folder to a place with no space in its path, then run the "
                "command again. Nothing in the folder was changed.", error.path)
    if isinstance(error, tools.ToolError):
        return ("BLAST+ is on this computer and could not do its work.",
                LOOK_AT_DOCTOR, detail)
    if isinstance(error, index.IndexBuildError):
        return ("The search index of the catalogue could not be built.",
                "run `virusmapper db verify` on the catalogue. It says whether the "
                "catalogue itself is whole.", detail)
    if isinstance(error, build.BuildError):
        return ("The catalogue could not be built from these files.",
                "read the detail below: it names the file or the record that stopped "
                "it. `docs/own-database.md` shows what a sequence file must look like.",
                detail)
    if isinstance(error, genbank.GenBankError):
        return ("A sequence file could not be read as GenBank or FASTA.",
                "download the file again, as GenBank (full) or FASTA, and run the "
                "command again.", detail)
    if isinstance(error, hostfilter.HostDatabaseError):
        return ("The host database could not be used.",
                "check the path given to --host-db, or run without it: no host reads "
                "are removed then.", detail)
    if isinstance(error, aligner.AlignerError):
        return ("The search stopped before it finished.", LOOK_AT_DOCTOR, detail)
    if isinstance(error, pdfreport.ReportError):
        return ("The report could not be written from these results.",
                "check that every folder you named is a results folder of VirusMAPPER.",
                detail)
    if isinstance(error, benchmark.BenchmarkError):
        return ("The speed measurement could not run.", LOOK_AT_DOCTOR, detail)
    if isinstance(error, FileNotFoundError):
        return ("A file or folder that the command needs was not found.",
                CHECK_THE_NAME, detail)
    if isinstance(error, PermissionError):
        return ("VirusMAPPER is not allowed to read or write there.",
                "choose a folder of your own, for example with --out, and close any "
                "program that has the file open.", detail)
    if isinstance(error, OSError) and error.errno == errno.ENOSPC:
        return ("The disk is full.",
                "run `virusmapper storage`. It shows what takes the space and what "
                "can be removed.", detail)
    if isinstance(error, OSError):
        return ("The computer refused to read or write a file.", CHECK_THE_NAME, detail)
    if isinstance(error, RuntimeError) and "blastn" in detail:
        return ("The search stopped before it finished.", LOOK_AT_DOCTOR, detail)
    if isinstance(error, ValueError):
        return ("VirusMAPPER cannot go on with what it was given.",
                "read the detail below: it names what does not fit. Every command "
                "lists its options with --help.", detail)
    return UNEXPECTED, REPORT_IT, "%s: %s" % (type(error).__name__, detail)


def lines(error):
    """Return the lines to print for an error: what happened, what to do, the detail."""

    from virusmapper.core import tools

    # A command in the message is written the way it starts in this copy.
    what, action, detail = (tools.as_typed_here(part) for part in explain(error))
    printed = constraints._wrap("Not done. " + what, WIDTH)
    first, _, command = action.partition("\n")
    printed.extend(constraints._wrap("What to do: " + first, WIDTH))
    if command:
        # A command to copy is never wrapped or re-indented.
        printed.extend(command.split("\n"))
    if detail and detail not in what:
        printed.append("Detail: " + detail)
    return printed
