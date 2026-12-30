"""Open the optional desktop window.

The window is a front end over :func:`virusmapper.core.pipeline.run`; the
command line in :mod:`virusmapper.cli` is the native interface.
"""

from virusmapper.gui import window


def main(mode="auto", port=0):
    return window.open_window(mode=mode, port=port)
