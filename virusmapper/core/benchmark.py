"""A repeatable speed measurement of the computer in front of you.

``virusmapper benchmark`` writes a fixed, seeded read set, runs VirusMAPPER on
it three ways, and records how long each stage took, how much memory the run
needed, and what the computer is. The same workload gives the same reads on
every computer, so two measurements differ only by the computer, the operating
system and the versions written down beside them.

What a measurement is, and what it is not
-----------------------------------------
It is a speed and memory measurement of one computer on synthetic reads. A
program wrote every read. Nothing here says anything about how well viruses
are found in real samples, and no figure in a benchmark file or in the table
built from them may be read that way.

The three passes
----------------
``one processor``
    No host database, the search on a single processor. This is what a plain
    ``virusmapper run`` does today when ``--threads`` is not given.
``all processors``
    The same run with ``--threads`` set to every processor the system reports.
    The difference between this pass and the first is what ``--threads`` buys.
``all processors, host reads removed``
    The same reads with a host database built from the set's own background,
    so that nearly every read is removed before the virus search. This is the
    shape of a real plant sample: the host stage does most of the work.

No graphics card is used by any pass, because BLAST+ does not use one.
"""

import datetime
import glob
import json
import os
import platform
import shutil
import subprocess
import sys
import time

from virusmapper.core import paths

BENCHMARK_VERSION = 1

SPEED_ONLY = (
    "A speed and memory measurement of one computer on synthetic reads written by a "
    "program. It says nothing about how well viruses are found in real samples."
)

#: name -> what is generated. Sizes are gigabytes of FASTQ, both mates together.
WORKLOADS = {
    "quick": {"size_gb": 0.1, "about": "about 0.4 million reads; a first look, under a "
                                       "minute or two on most computers"},
    "standard": {"size_gb": 1.0, "about": "about 4 million reads; the one the table in "
                                          "the README is built from"},
    "large": {"size_gb": 10.0, "about": "about 40 million reads, the size of a deep "
                                        "sequencing run; needs 12 GB of free disk"},
}
DEFAULT_WORKLOAD = "standard"

#: The same for every workload, so that only the size differs between them.
SEED = 2026
VIRUS_SHARE = 0.02
IDENTITY = 97
BACKGROUND_MB = 5.0

PASSES = (
    ("one_processor", "one processor"),
    ("all_processors", "all processors"),
    ("all_processors_host", "all processors, host reads removed"),
)


class BenchmarkError(RuntimeError):
    """The error raised when a benchmark cannot start or cannot finish."""

    pass


# ----------------------------------------------------------- the computer

def _first_line(path, key):
    """Find the first line of a file that begins with ``key`` and return its value, or ``None``."""

    try:
        with open(path, "r", encoding="utf-8", errors="replace") as handle:
            for line in handle:
                if line.lower().startswith(key):
                    return line.split(":" if ":" in line else "=", 1)[1].strip().strip('"')
    except OSError:
        pass
    return None


def _command(argv):
    """Run a command and return its output as text, or ``None`` if there is none."""

    try:
        done = subprocess.run(argv, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                              timeout=10, check=False)
    except (OSError, subprocess.SubprocessError):
        return None
    text = done.stdout.decode("utf-8", "replace").strip()
    return text or None


def _processor():
    """Return the name of the processor of this computer."""

    system = platform.system()
    name = None
    if system == "Linux":
        name = _first_line("/proc/cpuinfo", "model name")
    elif system == "Darwin":
        name = _command(["sysctl", "-n", "machdep.cpu.brand_string"])
    elif system == "Windows":
        try:
            import winreg

            with winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE,
                                r"HARDWARE\DESCRIPTION\System\CentralProcessor\0") as key:
                name = winreg.QueryValueEx(key, "ProcessorNameString")[0]
        except (ImportError, OSError):
            name = None
    name = name or platform.processor() or platform.machine() or "not reported"
    return " ".join(str(name).split())


def _memory_gb():
    """Return the memory of this computer in gigabytes, or ``None`` if it cannot be read."""

    system = platform.system()
    total = None
    try:
        if system == "Linux":
            line = _first_line("/proc/meminfo", "memtotal")
            total = int(line.split()[0]) * 1024 if line else None
        elif system == "Darwin":
            text = _command(["sysctl", "-n", "hw.memsize"])
            total = int(text) if text else None
        elif system == "Windows":
            import ctypes

            class Status(ctypes.Structure):
                """The memory figures Windows gives for the whole computer."""

                _fields_ = [("dwLength", ctypes.c_ulong), ("dwMemoryLoad", ctypes.c_ulong),
                            ("ullTotalPhys", ctypes.c_ulonglong),
                            ("ullAvailPhys", ctypes.c_ulonglong),
                            ("ullTotalPageFile", ctypes.c_ulonglong),
                            ("ullAvailPageFile", ctypes.c_ulonglong),
                            ("ullTotalVirtual", ctypes.c_ulonglong),
                            ("ullAvailVirtual", ctypes.c_ulonglong),
                            ("ullAvailExtendedVirtual", ctypes.c_ulonglong)]

            status = Status()
            status.dwLength = ctypes.sizeof(Status)
            if ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(status)):
                total = int(status.ullTotalPhys)
    except (OSError, ValueError, AttributeError, IndexError):
        total = None
    return round(total / 1024.0 ** 3, 1) if total else None


def _system_name():
    """Return the name of the operating system, such as ``Windows 11``."""

    system = platform.system()
    if system == "Linux":
        name = _first_line("/etc/os-release", "pretty_name")
        return name or "Linux " + platform.release()
    if system == "Darwin":
        return "macOS " + (platform.mac_ver()[0] or platform.release())
    if system == "Windows":
        release = platform.release()
        try:
            # Windows 11 reports itself as 10 to older Pythons; the build says which.
            if release == "10" and int(platform.version().split(".")[-1]) >= 22000:
                release = "11"
        except ValueError:
            pass
        return "Windows " + release
    return system or "not reported"


def machine():
    """Return what this computer is, as far as it will say without extra packages."""

    return {
        "system": platform.system(),
        "system_name": _system_name(),
        "platform": platform.platform(),
        "architecture": platform.machine(),
        "processor": _processor(),
        "logical_processors": os.cpu_count(),
        "memory_gb": _memory_gb(),
        "python": platform.python_version(),
        "graphics_card_used": False,
    }


def where_measured():
    """Say if this is a person's own computer or a machine GitHub lends for automated checks."""

    if os.environ.get("GITHUB_ACTIONS") == "true":
        image = os.environ.get("ImageOS") or os.environ.get("RUNNER_OS") or "unknown image"
        return "GitHub-hosted runner (%s)" % image
    return "own computer"


# ------------------------------------------------------------ the workload

def demo_catalogue():
    """Return the path of the five-genome catalogue shipped with the program, wherever it sits."""

    roots = []
    if getattr(sys, "frozen", False):
        roots.append(os.path.dirname(os.path.abspath(sys.executable)))
    here = os.path.dirname(os.path.abspath(__file__))
    roots.append(os.path.dirname(os.path.dirname(here)))
    roots.append(os.getcwd())
    for root in roots:
        candidate = os.path.join(root, "testdata", "catalogue")
        if os.path.isdir(candidate):
            return candidate
    raise BenchmarkError(
        "the catalogue shipped with VirusMAPPER (testdata/catalogue) was not found. Run "
        "the benchmark from the VirusMAPPER folder, or name a catalogue with --db.")


def _self_argv():
    """Return how this same VirusMAPPER is started as a command."""

    if getattr(sys, "frozen", False):
        return [sys.executable]
    return [sys.executable, "-m", "virusmapper"]


def _pass(key, label, files, catalogue, out_root, threads, host_db, progress):
    """Start one ``virusmapper run`` as its own process and time it from outside.

    A separate process, so that what is measured is the command a person
    types, and so that the peak memory in its manifest is that run's own and
    not the largest of everything this benchmark did before it.
    """

    progress("pass: %s" % label)
    out = os.path.join(out_root, key)
    argv = _self_argv() + ["run", "--r1", files["mixed_r1"], "--r2", files["mixed_r2"],
                           "--db", catalogue, "--out", out, "--yes"]
    if threads:
        argv += ["--threads", str(threads)]
    if host_db:
        argv += ["--host-db", host_db]
    environment = dict(os.environ)
    package_root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    environment["PYTHONPATH"] = os.pathsep.join(
        [package_root] + [item for item in (environment.get("PYTHONPATH") or "").split(os.pathsep)
                          if item])
    started = time.time()
    done = subprocess.run(argv, stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=environment,
                          check=False)
    seconds = time.time() - started
    if done.returncode != 0:
        raise BenchmarkError("the run of the pass \"%s\" failed: %s"
                             % (label, done.stderr.decode("utf-8", "replace").strip()[-400:]))
    folders = sorted(glob.glob(os.path.join(out, "results-*")))
    if len(folders) != 1:
        raise BenchmarkError("expected one results folder in %s, found %d" % (out, len(folders)))
    with open(os.path.join(folders[0], "run_manifest.json"), "r", encoding="utf-8") as handle:
        manifest = json.load(handle)
    results = glob.glob(os.path.join(folders[0], "*_results.json"))[0]
    with open(results, "r", encoding="utf-8") as handle:
        run_details = json.load(handle)["run"]
    reads = run_details["total_reads"]
    record = {
        "key": key,
        "name": label,
        "threads": threads or 1,
        "host_database": bool(host_db),
        "seconds": round(seconds, 2),
        "stages": {stage["name"]: stage["duration_s"] for stage in manifest["stages"]},
        "pdf_report_seconds": (manifest.get("report_pdf") or {}).get("seconds"),
        "reads": reads,
        "distinct_sequences": run_details["collapsed_reads"],
        "reads_removed_as_host": (run_details.get("host_subtraction") or {}).get(
            "reads_removed", 0),
        "reads_aligned": run_details.get("reads_aligned"),
        "reads_per_second": int(round(reads / seconds)) if seconds > 0 else None,
        "peak_memory_mb": manifest["resources"]["peak_memory_mb"],
        "results_folder": os.path.basename(folders[0]),
    }
    progress("  %s for %s reads" % (clock(seconds), "{:,}".format(reads)))
    return record


def run(workload=DEFAULT_WORKLOAD, out_dir=".", label=None, threads=None, catalogue=None,
        keep=False, progress=None):
    """Measure this computer. Returns the record, with ``path`` of the file written.

    ``out_dir`` receives one small JSON file. The reads and the three result
    folders go into a work folder inside it and are removed afterwards unless
    ``keep`` is true. ``threads`` is what the two all-processor passes use; by
    default every processor the system reports.
    """

    from virusmapper import __version__
    from virusmapper.core import tools
    from virusmapper.simulate import stress

    if workload not in WORKLOADS:
        raise BenchmarkError("no workload named %r; choose from %s"
                             % (workload, ", ".join(WORKLOADS)))
    say = progress or (lambda _message: None)
    size_gb = WORKLOADS[workload]["size_gb"]
    catalogue = catalogue or demo_catalogue()
    threads = int(threads) if threads else (os.cpu_count() or 1)
    out_dir = os.path.abspath(os.path.expanduser(out_dir))
    os.makedirs(out_dir, exist_ok=True)
    moment = datetime.datetime.now().astimezone()
    work = os.path.join(out_dir, "benchmark-work-%s" % moment.strftime("%Y%m%d-%H%M%S"))

    found = tools.inspect(("blastn", "makeblastdb"))
    for name, tool in found.items():
        if not tool.available:
            raise BenchmarkError("%s is needed and %s. Run `virusmapper doctor`."
                                 % (name, tool.error or "did not start"))

    try:
        say("writing the %s workload: %s GB of reads, seed %d" % (workload, size_gb, SEED))
        started = time.time()
        truth = stress.generate(
            os.path.join(work, "reads"), catalogue, size_gb=size_gb, virus_only_gb=0,
            seed=SEED, virus_share=VIRUS_SHARE, identity=IDENTITY,
            background_mb=BACKGROUND_MB)
        generate_seconds = time.time() - started
        files = truth["files"]

        say("building a host database from the set's own background")
        started = time.time()
        host_stem = os.path.join(work, "host", "background")
        os.makedirs(os.path.dirname(host_stem), exist_ok=True)
        command, folder = tools.in_a_safe_folder(
            [found["makeblastdb"].path, "-in", files["background_fasta"], "-dbtype", "nucl",
             "-out", host_stem])
        done = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                              cwd=folder, check=False)
        if done.returncode != 0:
            raise BenchmarkError("makeblastdb failed: %s"
                                 % done.stderr.decode("utf-8", "replace").strip()[-300:])
        host_seconds = time.time() - started

        runs = os.path.join(work, "runs")
        passes = [
            _pass("one_processor", PASSES[0][1], files, catalogue, runs, None, None, say),
            _pass("all_processors", PASSES[1][1], files, catalogue, runs, threads, None, say),
            _pass("all_processors_host", PASSES[2][1], files, catalogue, runs, threads,
                  host_stem, say),
        ]
    finally:
        if not keep:
            shutil.rmtree(work, ignore_errors=True)

    facts = machine()
    record = {
        "benchmark_version": BENCHMARK_VERSION,
        "what_this_is": SPEED_ONLY,
        "label": label or "%s, %s" % (facts["system_name"], facts["processor"]),
        "where": where_measured(),
        "measured_at": moment.isoformat(timespec="seconds"),
        "virusmapper": __version__,
        "tools": {name: tool.version for name, tool in sorted(found.items())},
        "machine": facts,
        "workload": {
            "name": workload,
            "size_gb": size_gb,
            "seed": SEED,
            "virus_share": VIRUS_SHARE,
            "identity": IDENTITY,
            "background_mb": BACKGROUND_MB,
            "read_length": truth["parameters"].get("read_length"),
            "catalogue": "%s %s" % (truth["catalogue"].get("catalogue_id"),
                                    truth["catalogue"].get("version")),
            "generator": truth.get("generator"),
        },
        "threads_for_all_processor_passes": threads,
        "generate_seconds": round(generate_seconds, 2),
        "host_database_seconds": round(host_seconds, 2),
        "passes": passes,
    }
    name = "benchmark-%s-%s-%s.json" % (
        workload, paths.folder_field(facts["system_name"], 32), moment.strftime("%Y%m%d-%H%M%S"))
    path = os.path.join(out_dir, name)
    with open(path, "w", encoding="utf-8", newline="\n") as handle:
        json.dump(record, handle, indent=2, sort_keys=True)
        handle.write("\n")
    record["path"] = path
    if keep:
        record["work_folder"] = work
    return record


# --------------------------------------------------------------- the table

def clock(seconds):
    """Return a number of seconds as short text for a person to read.

    ``75.4`` -> ``1 min 15 s``; under a minute keeps one decimal.
    """

    if seconds is None:
        return "not measured"
    if seconds < 60:
        return "%.1f s" % seconds
    minutes, rest = divmod(int(round(seconds)), 60)
    if minutes < 60:
        return "%d min %02d s" % (minutes, rest)
    hours, minutes = divmod(minutes, 60)
    return "%d h %02d min" % (hours, minutes)


def load(directory):
    """Return every measurement in ``directory``, smaller workloads first, then oldest first.

    Files that are not one are skipped.
    """

    records = []
    for path in sorted(glob.glob(os.path.join(directory, "*.json"))):
        try:
            with open(path, "r", encoding="utf-8") as handle:
                record = json.load(handle)
        except (OSError, ValueError):
            continue
        if isinstance(record, dict) and record.get("benchmark_version") == BENCHMARK_VERSION:
            record["file"] = os.path.basename(path)
            records.append(record)
    records.sort(key=lambda item: (item["workload"]["size_gb"], item["measured_at"],
                                   item["file"]))
    return records


TABLE_HEAD = ("Computer", "Processors", "Memory", "Reads", "One processor",
              "All processors", "All processors, host reads removed", "Peak memory",
              "Measured")


def _by_key(record):
    """Return the passes of a measurement by their key."""

    return {entry["key"]: entry for entry in record["passes"]}


def _peak(record):
    """Return the highest peak memory of a measurement as text, such as ``1.2 GB``."""

    peaks = []
    for entry in record["passes"]:
        memory = entry.get("peak_memory_mb") or {}
        peaks.append(max([value for value in memory.values() if value] or [0]))
    top = max(peaks or [0])
    if not top:
        return "?"
    text = "%.1f GB" % (top / 1024.0) if top >= 1000 else "%d MB" % round(top)
    # Where the search programs' memory could not be read (Windows), the figure
    # is VirusMAPPER's alone, and the row says so instead of looking smaller.
    whole = all((entry.get("peak_memory_mb") or {}).get("search_programs")
                for entry in record["passes"])
    return text if whole else text + "<br>VirusMAPPER only"


def table_rows(records):
    """Return one row of plain strings per measurement, in the order of :data:`TABLE_HEAD`."""

    rows = []
    for record in records:
        facts = record["machine"]
        passes = _by_key(record)
        first = record["passes"][0]
        memory = facts.get("memory_gb")
        where = record.get("where", "?")
        # A label that already says it is a hosted machine is not told twice.
        place = "" if str(record["label"]).startswith("GitHub-hosted runner") else "; " + where
        version = ((record.get("tools") or {}).get("blastn") or "?").replace("blastn: ", "")
        rows.append((
            "%s<br>%s<br>%s%s" % (record["label"], facts.get("processor", "?"),
                                  facts.get("system_name", "?"), place),
            str(facts.get("logical_processors") or "?"),
            "%s GB" % ("%g" % memory) if memory else "?",
            "%.1f million (%s GB)" % (first["reads"] / 1e6, "%g" % record["workload"]["size_gb"]),
            clock(passes.get("one_processor", {}).get("seconds")),
            clock(passes.get("all_processors", {}).get("seconds")),
            clock(passes.get("all_processors_host", {}).get("seconds")),
            _peak(record),
            "%s<br>VirusMAPPER %s<br>BLAST+ %s" % (
                record["measured_at"][:10], record.get("virusmapper", "?"), version),
        ))
    return rows


def table_markdown(records):
    """Return the README's table as Markdown lines.

    No measurement gives a line saying so.
    """

    if not records:
        return ["*No measurement has been recorded yet.*"]
    lines = ["| " + " | ".join(TABLE_HEAD) + " |",
             "| " + " | ".join("---" if index == 0 else "---:" for index in
                               range(len(TABLE_HEAD))) + " |"]
    for row in table_rows(records):
        lines.append("| " + " | ".join(cell.replace("|", "/") for cell in row) + " |")
    return lines


def summary(record):
    """Return what ``virusmapper benchmark`` prints when it is done."""

    facts = record["machine"]
    lines = [
        "Computer:   %s" % record["label"],
        "System:     %s (%s)" % (facts["system_name"], record["where"]),
        "Processors: %s, memory %s GB" % (facts["logical_processors"], facts["memory_gb"]),
        "BLAST+:     %s" % record["tools"].get("blastn"),
        "Workload:   %s (%s GB, seed %d)" % (record["workload"]["name"],
                                             record["workload"]["size_gb"],
                                             record["workload"]["seed"]),
        "",
    ]
    for entry in record["passes"]:
        stages_text = ", ".join("%s %s" % (name, clock(value))
                                for name, value in entry["stages"].items())
        memory = entry.get("peak_memory_mb") or {}
        lines.append("%-36s %s" % (entry["name"] + ":", clock(entry["seconds"])))
        lines.append("    %s" % stages_text)
        lines.append("    peak memory: VirusMAPPER %s MB, search programs %s MB"
                     % (memory.get("virusmapper"), memory.get("search_programs")))
    lines += ["", "Graphics card: not used. BLAST+ runs on the processor.", "", SPEED_ONLY]
    return "\n".join(lines)
