"""Finished runs, read back from the files a run writes.

The window shows what is on disk, so a run started from the command line looks
the same here as one started from the window.
"""

import json
import os
import tempfile
from datetime import datetime

from virusmapper.core import paths, pdfreport, report

MAX_BINS = 1200
# What makes a folder a run, whatever it is called: the names have changed once.
MANIFEST = "run_manifest.json"


def _results_file(directory):
    """The results file of a run folder, or nothing if there is none."""

    for name in sorted(os.listdir(directory)):
        if name.endswith("_results.json"):
            return os.path.join(directory, name)
    return None


def _read_json(path):
    """Read one JSON file."""

    with open(path, encoding="utf-8") as handle:
        return json.load(handle)


def inside(directory, roots):
    """True when ``directory`` is a run folder that History shows for ``roots``."""

    target = os.path.realpath(directory)
    if not os.path.isfile(os.path.join(target, MANIFEST)):
        return False
    return any(os.path.dirname(target) == os.path.realpath(root)
               or (_own(root) and target.startswith(os.path.realpath(root) + os.sep))
               for root in roots)


def _own(root):
    """VirusMAPPER's results folder, where people may sort runs into folders."""

    return os.path.realpath(root) == os.path.realpath(paths.default_output_root())


def _run_folders(root):
    """Runs directly under ``root``; in VirusMAPPER's own folder, at any depth."""

    if not _own(root):
        for name in os.listdir(root):
            yield os.path.join(root, name)
        return
    for folder, inner, names in os.walk(root):
        if MANIFEST in names:
            inner[:] = []
            yield folder


def history(roots):
    """Every run, newest first, with enough to recognise each.

    A summary is read from the run's files once and then kept, so that a list of
    thousands opens at once. It is read again when the run's manifest changes.
    """

    found = []
    for root in roots:
        if not os.path.isdir(root):
            continue
        for directory in _run_folders(root):
            manifest = os.path.join(directory, MANIFEST)
            if os.path.isfile(manifest):
                found.append((os.stat(manifest).st_mtime_ns, directory))
    found.sort(reverse=True)
    store = os.path.join(paths.cache_home(), "history-1.json")
    try:
        kept = _read_json(store)
        kept = kept if isinstance(kept, dict) else {}
    except (OSError, ValueError):
        kept = {}
    fresh = {}
    for stamp, directory in found:
        entry = kept.get(directory)
        if not isinstance(entry, list) or len(entry) != 2 or entry[0] != stamp:
            entry = [stamp, _summary(directory)]
        fresh[directory] = entry
    if fresh != kept:
        _keep(store, fresh)
    return [entry[1] for entry in fresh.values() if entry[1]]


def _keep(store, value):
    """Written beside and moved into place. Without it History is only slower."""

    beside = "%s.%d" % (store, os.getpid())
    try:
        os.makedirs(os.path.dirname(store), exist_ok=True)
        with open(beside, "w", encoding="utf-8") as handle:
            json.dump(value, handle)
        os.replace(beside, store)
    except OSError:
        pass


def _summary(directory):
    """One line of History: the run, its database and its calls."""

    try:
        manifest = _read_json(os.path.join(directory, MANIFEST))
        results = _results_file(directory)
        payload = _read_json(results) if results else {}
    except (OSError, ValueError):
        return None
    viruses = payload.get("viruses", [])
    # A call is never shown without its identity and flags, here included.
    calls = {}
    for record in viruses:
        entry = calls.setdefault(record["call"], {"count": 0, "identity": None, "flags": []})
        entry["count"] += 1
        mean = record["identity"]["mean_percent"]
        if mean is not None:
            low, high = entry["identity"] or (mean, mean)
            entry["identity"] = [min(low, mean), max(high, mean)]
        entry["flags"] = sorted(set(entry["flags"]) | set(record.get("flags", [])))
    inputs = manifest.get("inputs") or [{}]
    named = paths.parse_results_folder(os.path.basename(directory))
    return {
        "directory": directory,
        # A renamed folder still says in its manifest what it was run against.
        "kind": named["kind"] if named else paths.kind_for(
            (manifest.get("catalogue") or {}).get("catalogue_class")),
        "sample": payload.get("run", {}).get("sample")
        or os.path.basename(inputs[0].get("path") or "").split(".")[0],
        "status": manifest.get("status"),
        "error": manifest.get("error"),
        "started_at": manifest.get("started_at"),
        "interface": (manifest.get("virusmapper") or {}).get("interface"),
        "database": (manifest.get("catalogue") or {}).get("catalogue_id"),
        "calls": calls,
        "overridden": len((manifest.get("parameters") or {}).get("overridden") or []),
    }


def pdf(directory, paper="dark"):
    """The run's PDF report on dark or on white, written now if it is not there yet."""

    ending = "_report.pdf" if paper == "dark" else "_report_%s.pdf" % paper
    for name in sorted(os.listdir(directory)):
        if name.endswith(ending):
            return os.path.join(directory, name)
    return pdfreport.write_run_pdf(directory, paper=paper)


def consolidated_pdf(made):
    """A joint report on white, written beside the dark one if it is not there yet.

    The engine writes a whole folder each time, so it is given one to throw
    away and only the PDF is kept.
    """

    target = os.path.join(made["directory"], "consolidated_report_light.pdf")
    if os.path.exists(target):
        return target
    record = _read_json(made["json"])
    with tempfile.TemporaryDirectory(dir=made["directory"]) as spare:
        light = pdfreport.write_consolidated(
            [run["directory"] for run in record["runs"]], out_directory=spare, paper="light",
            title=record["title"], created=datetime.fromisoformat(record["written_at"]))
        if _read_json(light["json"])["runs"] != record["runs"]:
            raise ValueError("a result has changed since this report was written. "
                             "Make the report again to print it")
        os.replace(light["pdf"], target)
    return target


def load(directory):
    """The result payload plus the parts of the manifest the window shows."""

    results = _results_file(directory)
    if results is None:
        raise FileNotFoundError("this run wrote no results: " + directory)
    payload = _read_json(results)
    manifest = _read_json(os.path.join(directory, MANIFEST))
    for record in payload["viruses"]:
        # The sentences every other interface prints, in the same words.
        record["note"] = report.below_demarcation_note(record)
        record["tied_note"] = report.tied_note(record)
    files = [
        {"name": name, "bytes": os.path.getsize(os.path.join(directory, name))}
        for name in sorted(os.listdir(directory))
        if os.path.isfile(os.path.join(directory, name))
    ]
    return {
        "directory": directory,
        "payload": payload,
        "host_line": report.host_line(payload.get("run", {})),
        "started_at": manifest.get("started_at"),
        "finished_at": manifest.get("finished_at"),
        "overridden": (manifest.get("parameters") or {}).get("overridden") or [],
        "inputs": [
            {"role": item.get("role"), "path": item.get("path")}
            for item in manifest.get("inputs", [])
        ],
        "tools": [
            {"name": item.get("name"), "version": item.get("version")}
            for item in manifest.get("external_tools", [])
        ],
        "files": files,
    }


def depth_profile(directory, reference, length, bins=600):
    """Mean read depth along a reference, from the run's ``*_hits.jsonl``.

    Spans are taken from each retained alignment's reference start to end, so a
    deletion inside a read counts as covered here. The figures in the table
    come from the engine's own pileup, not from this drawing.
    """

    length = int(length)
    if length <= 0:
        raise ValueError("reference length must be positive")
    bins = max(1, min(int(bins), MAX_BINS, length))
    hits = [name for name in os.listdir(directory) if name.endswith("_hits.jsonl")]
    change = [0] * (length + 2)
    needle = json.dumps(reference)
    if hits:
        with open(os.path.join(directory, sorted(hits)[0]), encoding="utf-8") as handle:
            for line in handle:
                if needle not in line:
                    continue
                hit = json.loads(line)
                if hit["reference"] != reference:
                    continue
                start = max(1, min(length, hit["ref_start"]))
                end = max(1, min(length, hit["ref_end"]))
                change[start] += hit["query_multiplicity"]
                change[end + 1] -= hit["query_multiplicity"]
    means = []
    depth = 0
    position = 1
    peak = 0
    for index in range(bins):
        last = (index + 1) * length // bins
        total = 0
        count = 0
        while position <= last:
            depth += change[position]
            peak = max(peak, depth)
            total += depth
            count += 1
            position += 1
        means.append(round(total / count, 2) if count else 0)
    return {"reference": reference, "length": length, "depth": means, "peak": peak}


def default_roots(output_root):
    """The folders where History looks for results."""

    roots = [output_root]
    if os.path.realpath(paths.default_output_root()) != os.path.realpath(output_root):
        roots.append(paths.default_output_root())
    return roots
