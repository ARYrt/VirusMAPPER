"""One background job at a time, and a snapshot of it the page can poll.

The thesis version called its thread target instead of passing it, so the whole
pipeline ran inside a window callback and the window froze. Here the engine
runs on a worker thread and reports through :class:`Job`; the page never waits
on it.
"""

import threading
import time
import traceback

from virusmapper.core import pdfreport, pipeline
from virusmapper.core.evidence import Thresholds
from virusmapper.core.tools import RunStopped

STAGES = ("collapse", "search", "score", "write")


class Busy(RuntimeError):
    pass


class Job:
    def __init__(self, kind, title):
        self.kind = kind
        self.title = title
        self.state = "running"
        self.message = ""
        self.stage = None
        self.stages = {
            name: {"fraction": 0.0, "counts": {}, "started": None, "finished": None}
            for name in STAGES
        }
        self.error = None
        self.detail = None
        self.result = None
        self.started = time.time()
        self.finished = None
        self.stop_requested = threading.Event()

    def on_stage(self, name, fraction, counts):
        entry = self.stages[name]
        now = time.time()
        if entry["started"] is None:
            entry["started"] = now
        entry["fraction"] = fraction
        entry["counts"].update(counts)
        if fraction >= 1.0:
            entry["finished"] = now
        self.stage = name

    def snapshot(self):
        now = self.finished or time.time()
        return {
            "kind": self.kind,
            "title": self.title,
            "state": self.state,
            "message": self.message,
            "stage": self.stage,
            "stages": [
                {
                    "name": name,
                    "fraction": entry["fraction"],
                    "counts": dict(entry["counts"]),
                    "seconds": None if entry["started"] is None
                    else round((entry["finished"] or now) - entry["started"], 1),
                    "done": entry["finished"] is not None,
                }
                for name, entry in self.stages.items()
            ],
            "stopping": self.stop_requested.is_set() and self.state == "running",
            "error": self.error,
            "detail": self.detail,
            "result": self.result,
            "seconds": round(now - self.started, 1),
        }


class Runner:
    def __init__(self, library):
        self.library = library
        self.lock = threading.Lock()
        self.job = None

    @property
    def busy(self):
        return self.job is not None and self.job.state == "running"

    def snapshot(self):
        return self.job.snapshot() if self.job else None

    def stop(self):
        if self.busy:
            self.job.stop_requested.set()

    def _start(self, job, work):
        with self.lock:
            if self.busy:
                raise Busy("another job is still running")
            self.job = job
        threading.Thread(
            target=self._work, args=(job, work), daemon=True, name="virusmapper-" + job.kind
        ).start()
        return job

    @staticmethod
    def _work(job, work):
        try:
            job.result = work(job)
            state = "done"
        except (RunStopped, pdfreport.Stopped):
            state = "stopped"
        except Exception as error:  # reported to the page, never swallowed
            job.error = str(error) or error.__class__.__name__
            job.detail = traceback.format_exc()
            state = "failed"
        job.finished = time.time()
        # Last, because the page reads everything else once this changes.
        job.state = state

    def start_run(self, r1, r2, database, output_root, overrides=None, threads=None,
                  host_db=None):
        thresholds = Thresholds(**(overrides or {}))
        title = pipeline.report.sanitize_filename(pipeline.seqio.sample_name(r1))

        def work(job):
            self.library.prepare(
                database, progress=lambda message: setattr(job, "message", message))
            result = pipeline.run(
                r1=r1, r2=r2 or None, database=database, output_root=output_root,
                thresholds=thresholds, threads=threads, host_db=host_db, interface="gui",
                progress=lambda message: setattr(job, "message", message),
                on_stage=job.on_stage, stop=job.stop_requested.is_set,
            )
            return {"directory": result.directory}

        return self._start(Job("run", title), work)

    def start_build(self, name, make):
        """``make(progress)`` creates a database and returns its description."""

        def work(job):
            return {"database": make(lambda message: setattr(job, "message", message))}

        return self._start(Job("build", name), work)

    def start_report(self, directories):
        """One report over several finished runs."""

        def work(job):
            return pdfreport.write_consolidated(
                directories, progress=lambda message, *_: setattr(job, "message", str(message)),
                stop=job.stop_requested.is_set)

        return self._start(Job("report", "Report on %d samples" % len(directories)), work)
