"""Sequence the desktop steps: collapse reads, align, assemble, report."""

import os
import threading
import time

from virusmapper.alignment import AlignmentMonitor, MagicBlastAligner
from virusmapper.sam import SamProcessor
from virusmapper.sequences import NonRedundantSequenceBuilder


class AnalysisWorkflow:
    """Glue between the Process button and the single-responsibility steps.

    Thread objects are constructed the same way as before: the target is
    called while the ``Thread`` is created, so the work runs on this thread
    and the worker itself is a no-op. That keeps the progress bar and the
    five-second poll on their original schedule.
    """

    def __init__(self, ui, config, state, progress):
        self.ui = ui
        self.config = config
        self.state = state
        self.progress = progress
        self.sequences = NonRedundantSequenceBuilder(config, state)
        self.aligner = MagicBlastAligner(config, state)
        self.monitor = AlignmentMonitor(config, state)
        self.sam = SamProcessor(config, state, progress, ui.warn_no_similarity)

    def start(self):
        worker = threading.Thread(target=self._collapse_and_align())
        worker.start()
        self.ui.root.update_idletasks()

    def _collapse_and_align(self):
        fasta_path = self.sequences.build(
            self.ui.route_file1,
            self.ui.route_file2,
            self.progress,
        )
        self.aligner.run(fasta_path)

    def tick(self):
        """Called from the interface every five seconds."""

        if self.state.ver == 1:
            self.monitor.poll()
        if self.state.ver == 3 and self.state.flag_sam_proc == 0:
            self._finish_alignment()

    def _finish_alignment(self):
        if self.state.ver != 3:
            return

        if self.state.flag_sam_proc == 0:
            worker = threading.Thread(target=self.sam.process())
            worker.start()

        if self.state.pros != 3:
            return

        self.state.ver = 4
        self.state.pros = 1
        self._remove_intermediates()

        minutes = round((time.time() - self.state.start_time) / 60, 2)
        self.ui.progress.stop()
        message = "Time of execution: " + str(minutes) + " minutes"
        print(message)
        self.progress.status(message)
        self.ui.enable_results(self.state.list_of_images)
        self.ui.root.update()
        self.ui.tell_saved()

    def _remove_intermediates(self):
        for path in (self.config.short_sam, self.config.magicblast_sam):
            if os.path.isfile(path):
                os.remove(path)
