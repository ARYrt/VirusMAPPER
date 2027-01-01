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

# How many databases one analysis can take. Each is a run of its own.
SLOTS = 4


class Busy(RuntimeError):
    """Raised when a job is asked for while another one is running."""

    pass


class Job:
    """One piece of work and how far it has come."""

    def __init__(self, kind, title):
        """A new job, with nothing done yet."""

        self.kind = kind
        self.title = title
        self.state = "running"
        self.message = ""
        self.stage = None
        self.stages = self._stages()
        self.part = self.parts = 1
        self.database = None
        self.joining = False
        self.error = None
        self.detail = None
        self.result = None
        self.started = time.time()
        self.finished = None
        self.stop_requested = threading.Event()

    @staticmethod
    def _stages():
        """The four stages of a run, all at zero."""

        return {
            name: {"fraction": 0.0, "counts": {}, "started": None, "finished": None}
            for name in STAGES
        }

    def begin_part(self, part, database):
        """The next database: its stages start from nothing."""

        self.stage = None
        self.stages = self._stages()
        self.database = database
        self.part = part

    def on_stage(self, name, fraction, counts):
        """Note how far a stage has come."""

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
        """The state of the job, in a form the page can read."""

        now = self.finished or time.time()
        return {
            "kind": self.kind,
            "title": self.title,
            "state": self.state,
            "message": self.message,
            "stage": self.stage,
            "part": self.part,
            "parts": self.parts,
            "database": self.database,
            "joining": self.joining,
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
    """Starts jobs one at a time, away from the window, so it never freezes."""

    def __init__(self, library):
        """Keep the list of databases at hand. No job yet."""

        self.library = library
        self.lock = threading.Lock()
        self.job = None

    @property
    def busy(self):
        """True while a job is running."""

        return self.job is not None and self.job.state == "running"

    def snapshot(self):
        """The state of the last job, or nothing if there was none."""

        return self.job.snapshot() if self.job else None

    def stop(self):
        """Ask the running job to stop."""

        if self.busy:
            self.job.stop_requested.set()

    def _start(self, job, work):
        """Start a job in the background, or refuse if one is running."""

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
        """Do the job, and note how it ended."""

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

    def start_run(self, r1, r2, databases, output_root, overrides=None, threads=None,
                  host_db=None):
        """One run for each database, one after the other, then a report over them.

        The databases are never searched together: every run has its own
        folder, manifest and results, as if it had been started alone.
        """

        if isinstance(databases, str):
            databases = [databases]
        thresholds = Thresholds(**(overrides or {}))
        title = pipeline.report.sanitize_filename(pipeline.seqio.sample_name(r1))

        def one_run(job, database):
            """Search one database and return the folder of its results."""

            self.library.prepare(
                database, progress=lambda message: setattr(job, "message", message))
            return pipeline.run(
                r1=r1, r2=r2 or None, database=database, output_root=output_root,
                thresholds=thresholds, threads=threads, host_db=host_db, interface="gui",
                progress=lambda message: setattr(job, "message", message),
                on_stage=job.on_stage, stop=job.stop_requested.is_set,
            ).directory

        def work(job):
            """Run the databases in turn, then write the report over them."""

            finished = []
            for part, database in enumerate(databases, start=1):
                if finished and job.stop_requested.is_set():
                    raise RunStopped("stopped between two databases")
                job.begin_part(part, database)
                try:
                    directory = one_run(job, database)
                except RunStopped:
                    raise
                except Exception as error:
                    if len(databases) == 1:
                        raise
                    raise RuntimeError("Database %d of %d: %s%s" % (
                        part, len(databases), error,
                        ". What was finished before it is in History" if finished else "",
                    )) from error
                finished.append({"directory": directory, "database": database})
            result = {"directory": finished[0]["directory"], "runs": finished}
            if len(finished) > 1:
                job.joining = True
                try:
                    result["report"] = pdfreport.write_consolidated(
                        [run["directory"] for run in finished],
                        stop=job.stop_requested.is_set)
                except pdfreport.Stopped:
                    raise
                except Exception as error:
                    raise RuntimeError(
                        "The %d results are finished and in History, but the report over "
                        "them was not written: %s" % (len(finished), error)) from error
            return result

        job = Job("run", title)
        job.parts = len(databases)
        return self._start(job, work)

    def start_build(self, name, make):
        """``make(progress)`` creates a database and returns its description."""

        def work(job):
            """Make the database and return what it is."""

            return {"database": make(lambda message: setattr(job, "message", message))}

        return self._start(Job("build", name), work)

    def start_report(self, directories):
        """One report over several finished runs."""

        def work(job):
            """Write the report over the chosen results."""

            return pdfreport.write_consolidated(
                directories, progress=lambda message, *_: setattr(job, "message", str(message)),
                stop=job.stop_requested.is_set)

        return self._start(Job("report", "Report on %d samples" % len(directories)), work)
