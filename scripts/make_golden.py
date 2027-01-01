"""Write the numbers of the three bundled samples to ``tests/golden/demo_numbers.json``.

``testdata/testdata.json`` records the call of each reference. This file
records the numbers behind the calls: the read totals of each run, and every
numeric field of every evidence record. ``tests/test_contract.py`` runs the
samples again and compares. A change to the engine that moves a number turns
that test red, also when the three calls stay the same.

When a change moves the numbers on purpose, run this script and say why in
``docs/project/CHANGELOG.md``::

    python3 scripts/make_golden.py            write the file again, and say what moved
    python3 scripts/make_golden.py --check    say what moved, and write nothing

The file holds no date, no folder name and no version, so two people who run
the script on the same code write the same bytes. The numbers were the same
with BLAST+ 2.12, 2.16 and 2.17 on Linux when the file was first written, so
the test compares them exactly.

The samples are simulated reads. The numbers show that the program still
computes what it computed before. They say nothing about a real sample.

It needs BLAST+ and the Python standard library.
"""

import argparse
import contextlib
import io
import json
import os
import re
import shutil
import sys
import tempfile

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)

CATALOGUE = os.path.join(REPO, "testdata", "catalogue")
READS = os.path.join(REPO, "testdata", "reads")
GOLDEN = os.path.join(REPO, "tests", "golden", "demo_numbers.json")

#: The bundled samples, in the order of ``testdata/testdata.json``.
SAMPLES = ("demo_positive", "demo_divergent", "demo_negative")

#: The read totals of a run: the numeric keys of the ``run`` block.
RUN_TOTALS = ("total_reads", "collapsed_reads", "reads_aligned", "reads_unaligned")

ABOUT = (
    "The numbers of the three bundled samples: the read totals of each run and every "
    "numeric field of every evidence record. Written by scripts/make_golden.py and "
    "compared by tests/test_contract.py. Do not edit by hand. If a change to the engine "
    "moves a number on purpose, run the script and say why in docs/project/CHANGELOG.md. "
    "The reads are simulated: these numbers say nothing about a real sample."
)


def is_number(value):
    """Return True for an int or a float, and False for True, False and the rest."""

    return isinstance(value, (int, float)) and not isinstance(value, bool)


def numeric_fields(record, prefix=""):
    """Return every numeric field of a record, by its dotted path.

    A list of numbers, such as ``position_bins``, is one field.
    """

    found = {}
    for key, value in record.items():
        path = prefix + key
        if isinstance(value, dict):
            found.update(numeric_fields(value, path + "."))
        elif is_number(value):
            found[path] = value
        elif isinstance(value, list) and value and all(is_number(item) for item in value):
            found[path] = list(value)
    return found


def numbers_of(payload):
    """Return the read totals and the numbers of each record of one results file."""

    return {
        "run": {key: payload["run"][key] for key in RUN_TOTALS},
        "references": {
            record["reference"]: numeric_fields(record) for record in payload["viruses"]
        },
    }


def results_of(directory):
    """Return the content of the one ``*_results.json`` in a results folder."""

    (name,) = [entry for entry in os.listdir(directory) if entry.endswith("_results.json")]
    with open(os.path.join(directory, name), encoding="utf-8") as handle:
        return json.load(handle)


def run_samples(output_root):
    """Run the three bundled samples and return the numbers of each, by sample name."""

    from virusmapper.cli import main
    from virusmapper.core import pipeline

    with contextlib.redirect_stdout(io.StringIO()):
        indexed = main(["db", "index", CATALOGUE])
    if indexed != 0:
        raise RuntimeError("the search index of the demo catalogue could not be built")
    numbers = {}
    for name in SAMPLES:
        result = pipeline.run(
            r1=os.path.join(READS, name + "_R1.fastq.gz"),
            r2=os.path.join(READS, name + "_R2.fastq.gz"),
            database=CATALOGUE,
            output_root=os.path.join(output_root, name),
        )
        numbers[name] = numbers_of(results_of(result.directory))
    return numbers


def differences(recorded, fresh):
    """Return one line for each number that is not the same in the two sets.

    Both sets map a sample name to what ``numbers_of`` returns. Numbers are
    compared exactly: no tolerance was needed when they were measured.
    """

    lines = []
    for sample in sorted(set(recorded) | set(fresh)):
        if sample not in recorded or sample not in fresh:
            lines.append("%s: %s" % (
                sample, "not recorded" if sample not in recorded else "not run"))
            continue
        old, new = recorded[sample], fresh[sample]
        for key in RUN_TOTALS:
            if old["run"].get(key) != new["run"].get(key):
                lines.append("%s run.%s: recorded %s, this run %s" % (
                    sample, key, old["run"].get(key), new["run"].get(key)))
        for reference in sorted(set(old["references"]) | set(new["references"])):
            before = old["references"].get(reference)
            after = new["references"].get(reference)
            if before is None or after is None:
                lines.append("%s %s: %s" % (
                    sample, reference,
                    "reported now and not recorded" if before is None
                    else "recorded and not reported now"))
                continue
            for field in sorted(set(before) | set(after)):
                was = before.get(field, "no such field")
                now = after.get(field, "no such field")
                if was != now:
                    lines.append("%s %s %s: %s" % (sample, reference, field, _moved(was, now)))
    return lines


def _moved(was, now):
    """Return the words for one number that moved; for a list, only the first place."""

    if isinstance(was, list) and isinstance(now, list) and len(was) == len(now):
        places = [index for index in range(len(was)) if was[index] != now[index]]
        return "%d of %d places differ, the first at place %d: recorded %s, this run %s" % (
            len(places), len(was), places[0] + 1, was[places[0]], now[places[0]])
    return "recorded %s, this run %s" % (was, now)


def read_golden(path=GOLDEN):
    """Return the recorded numbers by sample name, or an empty dictionary for no file."""

    if not os.path.isfile(path):
        return {}
    with open(path, encoding="utf-8") as handle:
        return json.load(handle)["samples"]


def as_text(numbers):
    """Return the file's text: sorted keys, and each list of numbers on one line."""

    text = json.dumps({"about": ABOUT, "samples": numbers}, indent=2, sort_keys=True)
    text = re.sub(r"\[\s+([-0-9.e,\s]+?)\s+\]",
                  lambda found: "[" + " ".join(found.group(1).split()) + "]", text)
    return text + "\n"


def main(argv=None):
    """Run the samples, say which numbers moved, and write the file unless asked not to."""

    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--check", action="store_true",
                        help="say which numbers moved and write nothing")
    args = parser.parse_args(argv)

    from virusmapper.core import tools

    if not (tools.find("blastn").available and tools.find("makeblastdb").available):
        sys.stderr.write("Not done. BLAST+ was not found, and the samples cannot be run "
                         "without it.\nWhat to do: run `virusmapper doctor`.\n")
        return 1

    work = tempfile.mkdtemp(prefix="virusmapper-golden-")
    try:
        fresh = run_samples(work)
    finally:
        shutil.rmtree(work, ignore_errors=True)

    moved = differences(read_golden(), fresh)
    for line in moved:
        sys.stdout.write("  " + line + "\n")
    where = os.path.relpath(GOLDEN, REPO)
    if not moved:
        sys.stdout.write("No number moved. %s is as it was.\n" % where)
        return 0
    if args.check:
        sys.stdout.write("%d numbers are not as recorded. Nothing was written.\n" % len(moved))
        return 1
    os.makedirs(os.path.dirname(GOLDEN), exist_ok=True)
    # Written with LF on every system, so that the file is the same bytes everywhere.
    with open(GOLDEN, "w", encoding="utf-8", newline="\n") as handle:
        handle.write(as_text(fresh))
    sys.stdout.write(
        "%d numbers moved. %s is written again.\n"
        "Say why the numbers moved in docs/project/CHANGELOG.md, in the same commit.\n"
        % (len(moved), where))
    return 0


if __name__ == "__main__":
    sys.exit(main())
