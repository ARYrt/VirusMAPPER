"""Open the optional desktop window.

The window is a front end over :func:`virusmapper.core.pipeline.run`; the
command line in :mod:`virusmapper.cli` is the native interface.
"""

from tkinter import Tk

from virusmapper.guiconfig import GuiSettings
from virusmapper.ui import VirusMapperUI


def main():
    settings = GuiSettings()
    root = Tk()
    VirusMapperUI(root, settings)
    root.mainloop()
