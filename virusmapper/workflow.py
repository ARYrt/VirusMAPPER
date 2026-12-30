"""Run the engine from the desktop window, on a real worker thread.

The legacy version built its workers as
``threading.Thread(target=self._collapse_and_align())`` -- the parentheses call
the target immediately on the Tk thread and hand ``Thread`` the return value
``None``. Combined with a ``root.update()`` per input line, that is why the
window froze for the whole run and the OS reported it as not responding.

Here the pipeline runs on a worker thread that touches no widget, and
communicates through a queue the window drains on a timer.
"""

import queue
import threading
import traceback

from virusmapper.core import pipeline
from virusmapper.core.evidence import Thresholds


class AnalysisWorkflow:
    """Starts a run and reports progress and completion through a queue."""

    POLL_MS = 200

    def __init__(self, ui, settings, thresholds=None):
        self.ui = ui
        self.settings = settings
        self.thresholds = thresholds or Thresholds()
        self.events = queue.Queue()
        self.thread = None
        self.result = None
        self.error = None

    @property
    def running(self):
        return self.thread is not None and self.thread.is_alive()

    def start(self, r1, r2=None):
        if self.running:
            return False
        if not self.settings.database:
            self.events.put(("error", "Choose a reference database first, with the "
                                      "'Choose...' button beside 'Database'."))
            return False
        self.result = None
        self.error = None
        self.thread = threading.Thread(
            target=self._work, args=(r1, r2), daemon=True, name="virusmapper-run"
        )
        self.thread.start()
        return True

    def _work(self, r1, r2):
        try:
            result = pipeline.run(
                r1=r1, r2=r2,
                database=self.settings.database,
                output_root=self.settings.ensure_output(),
                thresholds=self.thresholds,
                progress=lambda message: self.events.put(("progress", message)),
                interface="gui",
            )
            self.events.put(("done", result))
        except Exception as error:  # reported, never swallowed
            # The message is written for the person at the window. The traceback
            # is for whoever is asked to help, so it goes to the console and
            # not into a dialog box.
            traceback.print_exc()
            self.events.put(("error", "%s: %s" % (type(error).__name__, error)))

    def drain(self):
        """Called from the window on a timer. Returns the events to act on."""

        drained = []
        while True:
            try:
                drained.append(self.events.get_nowait())
            except queue.Empty:
                break
        for kind, payload in drained:
            if kind == "done":
                self.result = payload
            elif kind == "error":
                self.error = payload
        return drained
