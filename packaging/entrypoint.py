"""The bundled program's entry point.

A frozen bundle has no console script, so this is what PyInstaller runs. It
does two things before handing over to the CLI: it puts the bundled BLAST+
binaries where ``core.tools`` will find them, and it makes a bare launch show
the walkthrough rather than a usage error, because on Windows the usual way to
start this is a double-click with no arguments. The bundle carries this program
twice: `virusmapper`, and `virusmapper-window`, which has no console and opens
the window.
"""

import os
import sys


def bundled_blast_directory():
    """The `blast` folder inside a PyInstaller bundle, or None if not frozen."""

    base = getattr(sys, "_MEIPASS", None)
    if base is None:
        return None
    candidate = os.path.join(base, "blast")
    return candidate if os.path.isdir(candidate) else None


def main():
    blast = bundled_blast_directory()
    if blast:
        # Appended, not prepended: a BLAST+ the user installed themselves wins,
        # because they may have chosen a version deliberately and a silent
        # override would be invisible in the run manifest.
        os.environ["PATH"] = os.environ.get("PATH", "") + os.pathsep + blast

    from virusmapper.cli import main as cli_main

    argv = sys.argv[1:]
    name = os.path.splitext(os.path.basename(sys.executable))[0].lower()
    if getattr(sys, "frozen", False) and name == "virusmapper-window":
        return cli_main(["gui"] + argv)
    if not argv:
        # The documents sit beside the executable, where the user unpacked them.
        if getattr(sys, "frozen", False):
            base = os.path.dirname(os.path.abspath(sys.executable))
        else:
            base = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        guide = os.path.join(base, "docs")
        sys.stderr.write(
            "VirusMAPPER\n\n"
            "This is a command line tool. Nothing happens without a command.\n"
            "To open the window by double-click, use virusmapper-window.\n\n"
            "  virusmapper doctor        check that the installation works\n"
            "  virusmapper run --help    the options for a detection run\n"
            "  virusmapper gui           open the optional window\n\n"
            "The walkthrough for this operating system is in:\n  %s\n\n"
            % guide
        )
        return 2
    return cli_main(argv)


if __name__ == "__main__":
    sys.exit(main())
