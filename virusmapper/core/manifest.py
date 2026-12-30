"""``run_manifest.json`` -- written on success and on failure alike."""

import datetime
import json
import os
import platform
import sys

from virusmapper.core import constraints

# 1.1 adds the `constraints` block. Additive, so a 1.0 reader still works.
MANIFEST_VERSION = "1.1"


def _now():
    return datetime.datetime.now().astimezone().isoformat(timespec="seconds")


class RunManifest:
    def __init__(self, run_id, interface="cli", version=None):
        from virusmapper import __version__

        self.document = {
            "manifest_version": MANIFEST_VERSION,
            "run_id": run_id,
            "started_at": _now(),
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
            "flags": [],
            "error": None,
            # The manifest is the file that gets kept, so it carries the limits
            # of what any output listed above may be taken to mean. Written on
            # a failed run too.
            "constraints": constraints.as_record(),
        }

    def __getitem__(self, key):
        return self.document[key]

    def __setitem__(self, key, value):
        self.document[key] = value

    def add_stage(self, name, duration_s, inputs=None, outputs=None, dropped=0, flags=None):
        self.document["stages"].append({
            "name": name,
            "duration_s": round(duration_s, 3),
            "in": inputs,
            "out": outputs,
            "dropped": dropped,
            "flags": list(flags or []),
        })

    def add_output(self, path, kind):
        from virusmapper.core.catalogue import file_sha256

        record = {"path": path, "kind": kind}
        if os.path.isfile(path):
            record["bytes"] = os.path.getsize(path)
            record["sha256"] = file_sha256(path)
        self.document["outputs"].append(record)

    def add_input(self, path, role, reads=None):
        from virusmapper.core.catalogue import file_sha256

        record = {"role": role, "path": os.path.abspath(path), "reads": reads}
        if os.path.isfile(path):
            record["bytes"] = os.path.getsize(path)
            record["sha256"] = file_sha256(path)
        self.document["inputs"].append(record)

    def finish(self, status="completed", error=None, flags=None):
        self.document["finished_at"] = _now()
        self.document["status"] = status
        if error is not None:
            self.document["error"] = str(error)
        if flags is not None:
            self.document["flags"] = flags.as_records()
        return self.document

    def write(self, directory):
        path = os.path.join(directory, "run_manifest.json")
        with open(path, "w", encoding="utf-8") as handle:
            json.dump(self.document, handle, indent=2, sort_keys=False)
            handle.write("\n")
        return path
