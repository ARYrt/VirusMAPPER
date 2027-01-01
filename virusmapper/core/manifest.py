"""``run_manifest.json`` -- written on success and on failure alike."""

import datetime
import json
import os
import platform
import sys

from virusmapper.core import constraints

# 1.1 adds the `constraints` block. 1.2 adds `results_folder` and `resources`.
# Both are additive, so a 1.0 reader still works.
MANIFEST_VERSION = "1.3"

_MEBIBYTE = 1024.0 * 1024.0


def _local_now():
    """Return the local time now, with its time zone."""

    return datetime.datetime.now().astimezone()


def _stamp(moment):
    """Return a moment as text in ISO format, to the second."""

    return moment.isoformat(timespec="seconds")


def _megabytes(byte_count):
    """Return bytes as megabytes of 1024 x 1024 bytes to one decimal, or ``None`` for nothing."""

    if not byte_count or byte_count < 0:
        return None
    return round(byte_count / _MEBIBYTE, 1)


def _unix_peak_bytes(who):
    """Return the peak memory of ``who`` in bytes, on Linux and macOS.

    ``ru_maxrss`` for ``who`` in bytes. Linux counts kilobytes, macOS bytes.
    """

    import resource

    peak = resource.getrusage(who).ru_maxrss
    return peak if sys.platform == "darwin" else peak * 1024


def _windows_counters_type():
    """Return the class that holds the memory figures Windows gives for a process.

    ``PROCESS_MEMORY_COUNTERS``, as ``GetProcessMemoryInfo`` fills it.
    """

    import ctypes
    from ctypes import wintypes

    class ProcessMemoryCounters(ctypes.Structure):
        """The memory figures Windows gives for one process."""

        _fields_ = [
            ("cb", wintypes.DWORD),
            ("PageFaultCount", wintypes.DWORD),
            ("PeakWorkingSetSize", ctypes.c_size_t),
            ("WorkingSetSize", ctypes.c_size_t),
            ("QuotaPeakPagedPoolUsage", ctypes.c_size_t),
            ("QuotaPagedPoolUsage", ctypes.c_size_t),
            ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t),
            ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
            ("PagefileUsage", ctypes.c_size_t),
            ("PeakPagefileUsage", ctypes.c_size_t),
        ]

    return ProcessMemoryCounters


def _windows_peak_bytes():
    """Return the peak memory of this process on Windows in bytes, or ``None``.

    ``PeakWorkingSetSize`` of this process.
    """

    import ctypes
    from ctypes import wintypes

    counters_type = _windows_counters_type()
    counters = counters_type()
    counters.cb = ctypes.sizeof(counters)
    kernel32 = ctypes.WinDLL("kernel32", use_last_error=True)
    # A handle is pointer-sized. Left at the default C int, the pseudo-handle
    # for the current process is cut to 32 bits on 64-bit Windows.
    kernel32.GetCurrentProcess.restype = wintypes.HANDLE
    query = ctypes.WinDLL("psapi", use_last_error=True).GetProcessMemoryInfo
    query.argtypes = [wintypes.HANDLE, ctypes.POINTER(counters_type), wintypes.DWORD]
    query.restype = wintypes.BOOL
    if not query(kernel32.GetCurrentProcess(), ctypes.byref(counters), counters.cb):
        return None
    return counters.PeakWorkingSetSize


def _measured(function, *arguments):
    """Return a measurement in megabytes, or ``None``.

    A run never fails over this.
    """

    try:
        return _megabytes(function(*arguments))
    except Exception:
        return None


def peak_memory_mb():
    """Return the peak resident memory so far, in megabytes of 1024 x 1024 bytes.

    ``virusmapper`` is this process. ``search_programs`` is the largest single
    program this process started and waited for, which in a run is blastn,
    makeblastdb or magicblast; it is a maximum over them, not a sum. Both are
    the highest the operating system has seen since this process started, so
    in a window that has done several runs they are the highest of those runs
    so far and not the last run's alone.

    ``search_programs`` is exact only when it is above ``virusmapper``. A
    program starts life as a copy of the process that started it, and Linux
    counts that copy in the program's peak (measured: a child that does
    nothing, started by a parent holding 300 MB, is reported at the parent's
    size). So the figure is never lower than this process was when it started
    the search, and when it is not above ``virusmapper`` it is an upper bound
    on the search programs and nothing more.

    Windows keeps no such figure for finished child processes, so there
    ``search_programs`` is ``None``. Any figure that cannot be read is
    ``None``, which means not determined; this function never raises.
    """

    figures = {"virusmapper": None, "search_programs": None}
    try:
        if platform.system() == "Windows":
            figures["virusmapper"] = _measured(_windows_peak_bytes)
        else:
            import resource

            figures["virusmapper"] = _measured(_unix_peak_bytes, resource.RUSAGE_SELF)
            figures["search_programs"] = _measured(
                _unix_peak_bytes, resource.RUSAGE_CHILDREN)
    except Exception:
        # No `resource` module, or a platform that will not say what it is.
        # Whatever was read before the failure is kept; the rest stays None.
        pass
    return figures


class RunManifest:
    """The record of one run that is written to ``run_manifest.json``."""

    def __init__(self, run_id, interface="cli", version=None):
        """Start the record of a run with its id, its start time and this computer."""

        from virusmapper import __version__

        #: When the run started, local time with its offset. The results
        #: folder is named from this same moment, so the two cannot disagree.
        self.started = _local_now()
        self.document = {
            "manifest_version": MANIFEST_VERSION,
            "run_id": run_id,
            # Name, pattern, kind and the six fields of the folder this file
            # sits in. Set by the pipeline once the folder has a name.
            "results_folder": None,
            "started_at": _stamp(self.started),
            "finished_at": None,
            "status": "running",
            "virusmapper": {
                "version": version or __version__,
                "interface": interface,
            },
            "platform": {
                "os": platform.platform(),
                "arch": platform.machine(),
                "python": sys.version.split()[0],
                "cpu_count": os.cpu_count(),
                "gpu_used": False,
            },
            "external_tools": [],
            "catalogue": {},
            "host_database": None,
            "inputs": [],
            "parameters": {"resolved": {}, "overridden": [], "defaults_version": "1.0"},
            "stages": [],
            "ncbi": {
                "requests": 0, "cache_hits": 0, "throttle_waits_s": 0.0,
                "retries": [], "api_key_used": False,
            },
            "outputs": [],
            # Whether the PDF report was written, and its name. Filled in at
            # the very end of a completed run; None on a run that failed.
            "report_pdf": None,
            "flags": [],
            # What the run asked for and what it took. The peaks are filled
            # in by `finish`, on a failed run as on a completed one.
            "resources": {
                "threads_requested": None,
                "threads_shared": None,
                "threads_shared_host": None,
                "peak_memory_mb": {"virusmapper": None, "search_programs": None},
            },
            "error": None,
            # The manifest is the file that gets kept, so it carries the limits
            # of what any output listed above may be taken to mean. Written on
            # a failed run too.
            "constraints": constraints.as_record(),
        }

    def __getitem__(self, key):
        """Return one entry of the manifest by its key."""

        return self.document[key]

    def __setitem__(self, key, value):
        """Set one entry of the manifest by its key."""

        self.document[key] = value

    def add_stage(self, name, duration_s, inputs=None, outputs=None, dropped=0, flags=None):
        """Add one stage to the manifest, with its duration and its counts."""

        self.document["stages"].append({
            "name": name,
            "duration_s": round(duration_s, 3),
            "in": inputs,
            "out": outputs,
            "dropped": dropped,
            "flags": list(flags or []),
        })

    def add_output(self, path, kind):
        """Add one output file to the manifest, with its kind, size and checksum."""

        from virusmapper.core.catalogue import file_sha256

        record = {"path": path, "kind": kind}
        if os.path.isfile(path):
            record["bytes"] = os.path.getsize(path)
            record["sha256"] = file_sha256(path)
        self.document["outputs"].append(record)

    def add_input(self, path, role, reads=None):
        """Add one input file to the manifest, with its role, size and checksum."""

        from virusmapper.core.catalogue import file_sha256

        record = {"role": role, "path": os.path.abspath(path), "reads": reads}
        if os.path.isfile(path):
            record["bytes"] = os.path.getsize(path)
            record["sha256"] = file_sha256(path)
        self.document["inputs"].append(record)

    def finish(self, status="completed", error=None, flags=None):
        """Record the end time, status, peak memory, error and flags, and return the document."""

        self.document["finished_at"] = _stamp(_local_now())
        self.document["status"] = status
        self.document["resources"]["peak_memory_mb"] = peak_memory_mb()
        if error is not None:
            self.document["error"] = str(error)
        if flags is not None:
            self.document["flags"] = flags.as_records()
        return self.document

    def write(self, directory):
        """Write the manifest as ``run_manifest.json`` in a folder and return its path."""

        path = os.path.join(directory, "run_manifest.json")
        with open(path, "w", encoding="utf-8") as handle:
            json.dump(self.document, handle, indent=2, sort_keys=False)
            handle.write("\n")
        return path
