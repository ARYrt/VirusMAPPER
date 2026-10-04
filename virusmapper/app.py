"""Start the VirusMAPPER desktop workflow."""

import time

from tkinter import Tk

from virusmapper.config import AppConfig
from virusmapper.state import PipelineState
from virusmapper.ui import VirusMapperUI

PROCESS_START = time.time()


def main():
    config = AppConfig.from_install()
    config.ensure_results_dir()
    state = PipelineState(started_at=PROCESS_START)
    root = Tk()
    VirusMapperUI(root, config, state)
    root.mainloop()
