"""Open the optional desktop window.

The window is a front end over :func:`virusmapper.core.pipeline.run`; the
command line in :mod:`virusmapper.cli` is the native interface.
"""

from virusmapper.gui import window


def main(mode="auto", port=0):
    """Open the optional desktop window and return its exit code."""

    return window.open_window(mode=mode, port=port)
