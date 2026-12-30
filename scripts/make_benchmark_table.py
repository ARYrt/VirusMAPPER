#!/usr/bin/env python3
"""Rewrite the speed table in the README from the files in ``benchmarks/``.

The table holds measured runs and nothing else. Each row is one file written by
``virusmapper benchmark``; this script puts the rows between two markers in
``README.md`` and touches nothing outside them. ``tests/test_benchmark.py``
fails when the README's table and the files disagree, so a number cannot be
typed into the table by hand and stay there.

    python scripts/make_benchmark_table.py          # rewrite the README
    python scripts/make_benchmark_table.py --check  # exit 1 if it is out of date
"""

import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from virusmapper.core import benchmark  # noqa: E402

README = os.path.join(ROOT, "README.md")
BENCHMARKS = os.path.join(ROOT, "benchmarks")
START = "<!-- benchmark-table:start -->"
END = "<!-- benchmark-table:end -->"


def rewritten(text):
    if text.count(START) != 1 or text.count(END) != 1:
        raise SystemExit("README.md must hold %s and %s exactly once each" % (START, END))
    head, rest = text.split(START, 1)
    _old, tail = rest.split(END, 1)
    table = "\n".join(benchmark.table_markdown(benchmark.load(BENCHMARKS)))
    return head + START + "\n" + table + "\n" + END + tail


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    with open(README, "r", encoding="utf-8") as handle:
        current = handle.read()
    wanted = rewritten(current)
    if "--check" in argv:
        if wanted != current:
            sys.stderr.write("README.md's speed table is out of date; run "
                             "`python scripts/make_benchmark_table.py`\n")
            return 1
        return 0
    if wanted != current:
        with open(README, "w", encoding="utf-8", newline="\n") as handle:
            handle.write(wanted)
    print("%d measurement(s) in the table" % len(benchmark.load(BENCHMARKS)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
