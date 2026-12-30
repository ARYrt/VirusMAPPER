"""One run of VirusMAPPER as a short-lived job.

It downloads what one person uploaded, runs the ordinary command line tool on
it, writes the results and deletes the upload. The engine is not changed and
not reimplemented here: the search is ``python -m virusmapper run`` and a
reference file becomes a catalogue through ``python -m virusmapper db build``.

What this file is careful about:

* The upload is deleted however the run ends, including when the time limit
  stops it (the container gets SIGTERM and about 30 seconds). Only a kill
  without warning can skip that, and the bucket's lifecycle rule covers it.
* ``outcome.json`` is written last, so its presence means the rest is there.
* Nothing from the files reaches the log: no read, no header, no file name and
  not the tool's own error text, which can quote a header. The log carries the
  stage, the counts of bytes and seconds, and a short code for what went wrong.
"""

import gzip
import json
import os
import re
import shutil
import signal
import subprocess
import sys
import tempfile
import time
import zipfile

ROLES = ("r1", "r2", "reference")
MAX_VIRUSES = 200
MAX_LIST = 200
MAX_REPORT_CHARS = 200000
GZIP_MAGIC = b"\x1f\x8b"

FINISHED = (
    "The run finished. Read each reported reference together with its call, "
    "flags and identity, and confirm it with an independent targeted assay."
)
STOPPED = (
    "The run was stopped before it finished, most likely because it reached "
    "the time limit. Try a subset of the reads, or a smaller reference file."
)
UNEXPECTED = (
    "The run stopped because of a problem on our side, not something you did. "
    "Your upload has been deleted. Please tell Ary, and include the run's name."
)

#: What the tool prints -> (code for the log, sentence for the person). The
#: tool's own text is never passed on, because it can contain paths and headers.
KNOWN_ERRORS = (
    ("truncated FASTQ", "fastq_truncated",
     "A read file ends in the middle of a read. It may not have been copied "
     "completely; check it and upload it again."),
    ("malformed FASTQ", "fastq_malformed",
     "A read file is not valid FASTQ: a record does not have the expected four lines."),
    ("no reads were read", "fastq_empty", "The read files contain no reads."),
    ("is neither GenBank", "reference_format",
     "The reference file is neither FASTA (starts with >) nor GenBank (starts with LOCUS)."),
    ("no usable records", "reference_empty",
     "The reference file has no usable sequence. GenBank records need their "
     "sequence included, and records marked UNVERIFIED are left out."),
    ("empty header", "reference_header",
     "The reference file has a sequence without a name after the > sign."),
    ("makeblastdb", "reference_index",
     "The reference file could not be indexed. Check that it holds nucleotide "
     "sequences with short, unique names."),
)


class RunError(Exception):
    """A problem the person can be told about, in words written for them."""

    def __init__(self, code, message):
        super().__init__(code)
        self.code = code
        self.message = message


class Stopped(BaseException):
    """SIGTERM. Not an ``Exception``, so no handler can mistake it for one."""


class S3Store:
    """The three things the job does with S3. Tests pass their own."""

    def __init__(self, bucket):
        import boto3

        self.bucket = bucket
        self.client = boto3.client("s3")

    def download(self, key, path):
        self.client.download_file(self.bucket, key, path)

    def upload(self, path, key, content_type):
        self.client.upload_file(
            path, self.bucket, key,
            ExtraArgs={"ContentType": content_type, "ServerSideEncryption": "AES256"})

    def delete(self, key):
        self.client.delete_object(Bucket=self.bucket, Key=key)


def log(event, **fields):
    print(json.dumps(dict(event=event, **fields)), flush=True)


def parse_spec(text):
    """Validate the job specification. Everything in it came from a request."""

    spec = json.loads(text)
    if not re.match(r"^[A-Za-z0-9_-]{8,64}$", str(spec.get("id", ""))):
        raise ValueError("bad run id")
    files = {}
    for item in spec.get("files") or []:
        if item.get("role") not in ROLES or item["role"] in files:
            raise ValueError("bad file role")
        files[item["role"]] = safe_name(item.get("name"), item["role"])
    if "r1" not in files:
        raise ValueError("no r1")
    if spec.get("catalogue") not in ("demo", "own"):
        raise ValueError("bad catalogue")
    if (spec["catalogue"] == "own") != ("reference" in files):
        raise ValueError("a reference goes with catalogue=own, and only with it")
    return {"id": spec["id"], "catalogue": spec["catalogue"], "files": files}


def safe_name(name, fallback):
    """A file name that is only ever a file name."""

    base = str(name or "").replace("\\", "/").rsplit("/", 1)[-1]
    base = re.sub(r"[^A-Za-z0-9._-]+", "_", base).strip("._-")
    return base[-100:].lstrip("._-") or fallback


def is_gzip(path):
    with open(path, "rb") as handle:
        return handle.read(2) == GZIP_MAGIC


def unpacked_size(path, limit):
    """Bytes after decompression, giving up as soon as ``limit`` is passed.

    A gzip file of a few megabytes can expand to terabytes. This reads it in
    blocks and stores nothing.
    """

    if not is_gzip(path):
        return os.path.getsize(path)
    total = 0
    with gzip.open(path, "rb") as handle:
        while total <= limit:
            block = handle.read(1 << 20)
            if not block:
                break
            total += len(block)
    return total


def check_files(paths, limit):
    remaining = limit
    for role in ROLES:
        path = paths.get(role)
        if path is None:
            continue
        what = "The reference file" if role == "reference" else "A read file"
        try:
            size = unpacked_size(path, remaining)
        except (OSError, EOFError, gzip.zlib.error):
            raise RunError("gzip_damaged",
                           what + " is damaged or incomplete: it could not be "
                           "decompressed. Upload it again.") from None
        remaining -= size
        if remaining < 0:
            raise RunError("too_large_unpacked",
                           "The files are too large once decompressed (the limit is "
                           "%.1f GB in total). Try a subset of the reads." % (limit / 1e9))
        if size == 0:
            raise RunError("file_empty", what + " is empty.")
        if role != "reference" and first_byte(path) != b"@":
            raise RunError("not_fastq",
                           "A read file is not FASTQ: its first line does not start with @.")


def first_byte(path):
    opener = gzip.open if is_gzip(path) else open
    with opener(path, "rb") as handle:
        return handle.read(1)


def plain_copy(path):
    """``db build`` reads plain text, so a gzipped reference is unpacked first."""

    if not is_gzip(path):
        return path
    target = os.path.join(os.path.dirname(path), "unpacked")
    os.makedirs(target)
    name = os.path.basename(path)
    target = os.path.join(target, name[:-3] if name.lower().endswith(".gz") else name)
    with gzip.open(path, "rb") as source, open(target, "wb") as out:
        shutil.copyfileobj(source, out, 1 << 20)
    os.remove(path)
    return target


def child_environment():
    """The tool's environment: no credentials, no run specification."""

    env = {key: value for key, value in os.environ.items()
           if not key.startswith(("AWS_", "ECS_")) and key not in ("JOB_SPEC", "BUCKET")}
    # BLAST+ otherwise reports each use to NCBI over the network.
    env["BLAST_USAGE_REPORT"] = "false"
    env["PYTHONUNBUFFERED"] = "1"
    return env


def run_tool(arguments, stage, scratch):
    """Run the command line tool, and take blastn down with it if stopped."""

    started = time.time()
    errors = os.path.join(scratch, "tool-stderr.txt")
    extra = {"start_new_session": True} if os.name == "posix" else {}
    with open(errors, "wb") as handle:
        process = subprocess.Popen(
            [sys.executable, "-m", "virusmapper"] + arguments,
            stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, stderr=handle,
            env=child_environment(), **extra)
        try:
            code = process.wait()
        except BaseException:
            if os.name == "posix":
                try:
                    os.killpg(process.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
            else:
                process.kill()
            process.wait()
            raise
    log("stage", stage=stage, seconds=round(time.time() - started, 1), exit_code=code)
    if code == 0:
        return
    with open(errors, "rb") as handle:
        handle.seek(max(0, os.path.getsize(errors) - 20000))
        text = handle.read().decode("utf-8", "replace")
    raise explain(code, text)


def explain(code, text):
    for needle, name, message in KNOWN_ERRORS:
        if needle in text:
            return RunError(name, message)
    # The kernel kills the largest process when memory runs out: either the
    # tool itself or the blastn it started.
    if code in (-9, 137) or "status -9" in text or "MemoryError" in text:
        return RunError("out_of_memory",
                        "The run needed more memory than this demonstration has. Try a "
                        "subset of the reads, or a smaller reference file.")
    return RunError("tool_failed_%s" % code, UNEXPECTED)


def shorten(value):
    """Catalogue metadata can list every accession. The page needs a sample."""

    if isinstance(value, dict):
        return {key: shorten(item) for key, item in value.items()}
    if isinstance(value, list):
        return [shorten(item) for item in value[:MAX_LIST]]
    return value


def summarise(payload, report_text):
    return {
        "run": payload["run"],
        "catalogue": shorten(payload["catalogue"]),
        "flags": payload["flags"],
        "viruses": payload["viruses"][:MAX_VIRUSES],
        "viruses_total": len(payload["viruses"]),
        "report_text": report_text[:MAX_REPORT_CHARS],
    }


def collect(output_root, scratch):
    """The three result files, from the one run directory the tool wrote."""

    from virusmapper.core import report

    # The folder is new for this job, so whatever the tool calls it, it is alone.
    directory, = (entry.path for entry in os.scandir(output_root) if entry.is_dir())
    names = sorted(os.listdir(directory))
    results = next(name for name in names if name.endswith("_results.json"))
    with open(os.path.join(directory, results), encoding="utf-8") as handle:
        payload = json.load(handle)
    text = report.render_text_report(payload) + "\n"

    report_path = os.path.join(scratch, "report.txt")
    with open(report_path, "w", encoding="utf-8", newline="\n") as handle:
        handle.write(text)
    summary_path = os.path.join(scratch, "summary.json")
    with open(summary_path, "w", encoding="utf-8") as handle:
        json.dump(summarise(payload, text), handle)
    zip_path = os.path.join(scratch, "results.zip")
    with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED, compresslevel=5) as archive:
        archive.write(report_path, "report.txt")
        for name in names:
            archive.write(os.path.join(directory, name), name)
    return ((summary_path, "summary.json", "application/json"),
            (report_path, "report.txt", "text/plain; charset=utf-8"),
            (zip_path, "results.zip", "application/zip"))


def perform(spec, store, scratch, demo_catalogue, max_unpacked):
    paths = {}
    started = time.time()
    for role, name in spec["files"].items():
        folder = os.path.join(scratch, "in", role)
        os.makedirs(folder)
        paths[role] = os.path.join(folder, name)
        store.download("uploads/%s/%s" % (spec["id"], role), paths[role])
    log("downloaded", bytes=sum(os.path.getsize(path) for path in paths.values()),
        seconds=round(time.time() - started, 1))
    check_files(paths, max_unpacked)

    catalogue = demo_catalogue
    if spec["catalogue"] == "own":
        catalogue = os.path.join(scratch, "catalogue")
        run_tool(["db", "build", plain_copy(paths["reference"]), "--out", catalogue,
                  "--name", "own-reference",
                  "--description", "Reference file supplied with this run by the person "
                                   "who submitted it."],
                 "reference", scratch)

    output_root = os.path.join(scratch, "out")
    arguments = ["run", "--r1", paths["r1"], "--db", catalogue, "--out", output_root,
                 "--threads", os.environ.get("THREADS") or str(os.cpu_count() or 1), "--yes"]
    if "r2" in paths:
        arguments += ["--r2", paths["r2"]]
    run_tool(arguments, "run", scratch)

    for path, name, content_type in collect(output_root, scratch):
        store.upload(path, "results/%s/%s" % (spec["id"], name), content_type)


def _stop(_signal, _frame):
    signal.signal(signal.SIGTERM, signal.SIG_IGN)
    raise Stopped()


def execute(spec, store, demo_catalogue, max_unpacked=4 * 10 ** 9, workdir=None):
    """Run one job from start to outcome. Returns the outcome written."""

    started = time.time()
    status, message = "failed", UNEXPECTED
    scratch = None
    signal.signal(signal.SIGTERM, _stop)
    try:
        try:
            scratch = tempfile.mkdtemp(prefix="run-", dir=workdir)
            perform(spec, store, scratch, demo_catalogue, max_unpacked)
            status, message = "finished", FINISHED
        except RunError as error:
            message = error.message
            log("failed", code=error.code)
        except Exception as error:
            # The type only. The text of an exception can hold a path or a header.
            log("failed", code="unexpected", type=type(error).__name__)
        # From here on a stop must not interrupt the clean-up.
        signal.signal(signal.SIGTERM, signal.SIG_IGN)
    except Stopped:
        status, message = "failed", STOPPED
        log("failed", code="stopped")

    # The upload first: if time is short, that is the part that matters.
    for role in spec["files"]:
        try:
            store.delete("uploads/%s/%s" % (spec["id"], role))
        except Exception as error:
            log("upload_not_deleted", role=role, type=type(error).__name__)
    outcome = {"status": status, "message": message, "seconds": round(time.time() - started, 1)}
    with tempfile.TemporaryDirectory(dir=workdir) as folder:
        path = os.path.join(folder, "outcome.json")
        with open(path, "w", encoding="utf-8") as handle:
            json.dump(outcome, handle)
        store.upload(path, "results/%s/outcome.json" % spec["id"], "application/json")
    if scratch:
        shutil.rmtree(scratch, ignore_errors=True)
    log("ended", status=status, seconds=outcome["seconds"])
    return outcome


def main():
    spec = parse_spec(os.environ["JOB_SPEC"])
    outcome = execute(
        spec, S3Store(os.environ["BUCKET"]),
        demo_catalogue=os.environ.get("DEMO_CATALOGUE", "/app/testdata/catalogue"),
        max_unpacked=int(os.environ.get("MAX_UNPACKED_BYTES") or 4 * 10 ** 9),
    )
    return 0 if outcome["status"] == "finished" else 1


if __name__ == "__main__":
    sys.exit(main())
