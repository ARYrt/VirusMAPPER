#!/usr/bin/env python3
"""Regenerate the terminal captures shown in the README, from real runs.

    python3 scripts/make_readme_images.py

Each image is the output of the command printed at its top, run by this script
against the bundled test files, and drawn as an SVG. Nothing is typed in by
hand and nothing is a mock-up: change what the tool prints and the next run of
this script changes the pictures.

Three things are done to the captured text, all of them cosmetic:

- the temporary directory the commands ran in is shown as ``.``, because a
  path under ``/tmp`` means nothing to a reader;
- lines longer than the picture are wrapped, as a terminal of that width would
  wrap them;
- a capture given ``since`` starts at the first line that begins with it, and
  one given ``until`` stops before the line that begins with it. A row
  ``[...]`` is drawn where lines were left out, so the picture itself says
  that it is a part, and the README says so beside the picture.

SVG rather than PNG so that the pictures are text: they diff, they need no
browser to regenerate, and tests/test_docs_sync.py reads them to check that
the table they show is the table the tool prints today.

Needs BLAST+ on PATH, like any run.
"""

import html
import os
import shutil
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
IMAGES = os.path.join(ROOT, "docs", "images")

COLUMNS = 116
FONT_SIZE = 14
CHAR_WIDTH = 8.4       # advance of one character at FONT_SIZE; forced by textLength
LINE_HEIGHT = 19
PADDING = 18
TITLE_BAR = 34

# One dark palette, the same family as the program's window and the project
# page, so a capture looks like part of the same product wherever it is shown.
BACKGROUND = "#0f131c"
TITLE_BACKGROUND = "#1e2533"
BORDER = "#313b50"
TEXT = "#edf2fc"
DIM = "#909db5"
PROMPT = "#5ac8fa"
WARN = "#ffcd76"
HEAD = "#9dbeff"

FONT = ("ui-monospace, SFMono-Regular, 'SF Mono', Menlo, Consolas, "
        "'Liberation Mono', 'DejaVu Sans Mono', monospace")

READS = "testdata/reads/demo_%s_R%d.fastq.gz"


def run_command(arguments, cwd):
    """Run ``virusmapper <arguments>`` and return what a terminal would show."""

    environment = dict(os.environ)
    environment["PYTHONPATH"] = ROOT + os.pathsep + environment.get("PYTHONPATH", "")
    # Results go under the working directory, not the user's real data folder.
    environment["VIRUSMAPPER_HOME"] = os.path.join(cwd, "virusmapper-home")
    completed = subprocess.run(
        [sys.executable, "-m", "virusmapper"] + arguments,
        cwd=cwd, env=environment, text=True,
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, check=False,
    )
    if completed.returncode != 0:
        raise SystemExit("`virusmapper %s` failed:\n%s" % (" ".join(arguments), completed.stdout))
    text = completed.stdout.replace(os.path.realpath(cwd), ".").replace(cwd, ".")
    return text.rstrip("\n").split("\n")


def wrap(line):
    if not line:
        return [""]
    return [line[start:start + COLUMNS] for start in range(0, len(line), COLUMNS)]


def colour_of(line, is_command):
    """The command that was typed is coloured, to tell it from the output.

    The output is drawn in one colour, because the tool prints none: a picture
    with amber warnings and a blue table header would show a terminal that
    nobody will see.
    """

    return PROMPT if is_command else TEXT


#: Drawn where lines of the output were left out of a picture.
LEFT_OUT = "[...]"


def part_of(output, since=None, until=None):
    """The lines from ``since`` up to ``until``, and whether either end was cut.

    A line that is asked for and is not in the output stops the script. A
    picture that quietly showed something else would be worse than none.
    """

    first, last = 0, len(output)
    if since is not None:
        found = [index for index, line in enumerate(output) if line.startswith(since)]
        if not found:
            raise SystemExit("no line beginning with %r in the output" % since)
        first = found[0]
    if until is not None:
        found = [index for index, line in enumerate(output)
                 if index >= first and line.startswith(until)]
        if not found:
            raise SystemExit("no line beginning with %r in the output" % until)
        last = found[0]
        # The blank line before the cut is not worth a row.
        while last > first and not output[last - 1].strip():
            last -= 1
    return output[first:last], first > 0, last < len(output)


def render(title, sessions, until=None, since=None):
    """``sessions`` is a list of (command shown, output lines)."""

    rows = []     # (text, colour, bold)
    for shown, output in sessions:
        if rows:
            rows.append(("", TEXT, False))
        for piece in wrap("$ " + shown):
            rows.append((piece, PROMPT, True))
        output, cut_before, cut_after = part_of(output, since, until)
        if cut_before:
            rows.append((LEFT_OUT, DIM, False))
        for line in output:
            for piece in wrap(line):
                rows.append((piece, colour_of(line, False), False))
        if cut_after:
            rows.append((LEFT_OUT, DIM, False))

    width = int(COLUMNS * CHAR_WIDTH + 2 * PADDING)
    height = TITLE_BAR + 2 * PADDING + LINE_HEIGHT * len(rows)
    out = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 %d %d" width="%d" '
        'height="%d" role="img" aria-label="%s">' % (
            width, height, width, height, html.escape(title, quote=True)),
        "<title>%s</title>" % html.escape(title),
        '<rect x="0.5" y="0.5" width="%d" height="%d" rx="8" fill="%s" stroke="%s"/>' % (
            width - 1, height - 1, BACKGROUND, BORDER),
        '<path d="M0.5 %d V8.5 a8 8 0 0 1 8 -8 H%d a8 8 0 0 1 8 8 V%d Z" fill="%s" '
        'stroke="%s"/>' % (TITLE_BAR, width - 8.5, TITLE_BAR, TITLE_BACKGROUND, BORDER),
        '<circle cx="20" cy="17" r="5.5" fill="#ff5f57"/>',
        '<circle cx="38" cy="17" r="5.5" fill="#febc2e"/>',
        '<circle cx="56" cy="17" r="5.5" fill="#28c840"/>',
        '<text x="%d" y="22" text-anchor="middle" font-family="%s" font-size="12" '
        'fill="%s">%s</text>' % (width // 2, FONT, DIM, html.escape(title)),
        '<g font-family="%s" font-size="%d">' % (FONT, FONT_SIZE),
    ]
    baseline = TITLE_BAR + PADDING + FONT_SIZE
    for number, (text, colour, bold) in enumerate(rows):
        if not text:
            continue
        # Non-breaking spaces keep the columns; textLength pins the advance so
        # the table lines up whichever monospace font the reader has.
        body = html.escape(text).replace(" ", "\u00a0")
        out.append(
            '<text x="%d" y="%d" fill="%s"%s textLength="%.1f" lengthAdjust="spacing">%s</text>'
            % (PADDING, baseline + number * LINE_HEIGHT, colour,
               ' font-weight="600"' if bold else "", len(text) * CHAR_WIDTH, body))
    out.append("</g>")
    out.append("</svg>")
    return "\n".join(out) + "\n"


#: The typeface of the drawn pictures: whatever sans-serif the reader's system has.
SANS = ("-apple-system, BlinkMacSystemFont, 'Segoe UI', 'Noto Sans', Helvetica, "
        "Arial, sans-serif")


STAGES_NAME = "pipeline-stages.svg"


def stage_diagram():
    """The stages of a run, in order, as an SVG.

    Drawn from ``virusmapper.core.stages``, which is also where the progress
    lines, the PDF report and the window take the names from, so the picture
    cannot name a stage differently from the program. It needs no run.
    """

    import textwrap

    sys.path.insert(0, ROOT)
    from virusmapper.core import stages

    width, left, box_w = 860, 40, 780
    parts = []
    y = 62
    for number, (_key, title, optional, what, reads, writes) in enumerate(stages.STAGES, 1):
        lines = textwrap.wrap(what, 98)
        height = 72 + 19 * len(lines)
        dash = ' stroke-dasharray="7 5"' if optional else ""
        parts.append('<rect x="%d" y="%d" width="%d" height="%d" rx="10" fill="%s" stroke="%s" '
                     'stroke-width="1.5"%s/>' % (left, y, box_w, height, TITLE_BACKGROUND,
                                                 BORDER, dash))
        parts.append('<circle cx="%d" cy="%d" r="13" fill="none" stroke="%s" stroke-width="2"/>'
                     % (left + 30, y + 27, PROMPT))
        parts.append('<text x="%d" y="%d" font-family="%s" font-size="14" font-weight="700" '
                     'fill="%s" text-anchor="middle">%d</text>'
                     % (left + 30, y + 32, SANS, PROMPT, number))
        parts.append('<text x="%d" y="%d" font-family="%s" font-size="17" font-weight="700" '
                     'fill="%s">%s</text>' % (left + 54, y + 33, SANS, TEXT,
                                              html.escape(title)))
        if optional:
            parts.append('<text x="%d" y="%d" font-family="%s" font-size="12.5" fill="%s" '
                         'text-anchor="end">optional: only with a host database</text>'
                         % (left + box_w - 20, y + 32, SANS, WARN))
        ty = y + 38
        for line in lines:
            ty += 19
            parts.append('<text x="%d" y="%d" font-family="%s" font-size="13.5" fill="%s">%s'
                         '</text>' % (left + 54, ty, SANS, TEXT, html.escape(line)))
        parts.append('<text x="%d" y="%d" font-family="%s" font-size="12" fill="%s">%s</text>'
                     % (left + 54, ty + 20, SANS, DIM,
                        html.escape("in: %s.  out: %s." % (reads, writes))))
        y += height + 22
        if number < len(stages.STAGES):
            # An arrow to the next stage.
            x = width // 2
            parts.append('<path d="M%d %d L%d %d M%d %d L%d %d L%d %d" fill="none" stroke="%s" '
                         'stroke-width="2" stroke-linecap="round" stroke-linejoin="round"/>'
                         % (x, y - 19, x, y - 4, x - 6, y - 10, x, y - 4, x + 6, y - 10, DIM))
    height = y + 34
    label = "The stages of a VirusMAPPER run, in order: " + ", ".join(
        "%d. %s%s" % (number, title, " (optional)" if optional else "")
        for number, (_key, title, optional, *_rest) in enumerate(stages.STAGES, 1)) + "."
    return (
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 %d %d" width="%d" height="%d" '
        'role="img" aria-label="%s">\n<title>%s</title>\n'
        '<rect x="0" y="0" width="%d" height="%d" rx="12" fill="%s"/>\n'
        '<text x="%d" y="38" font-family="%s" font-size="19" font-weight="700" fill="%s">'
        'What a run does, in order</text>\n%s\n'
        '<text x="%d" y="%d" font-family="%s" font-size="12" fill="%s">%s</text>\n</svg>\n'
        % (width, height, width, height, html.escape(label, quote=True), html.escape(label),
           width, height, BACKGROUND, left, SANS, TEXT, "\n".join(parts), left,
           height - 16, SANS, DIM,
           html.escape("No graphics card is used at any stage. BLAST+ runs on the processor."))
    )


def write_stage_diagram():
    os.makedirs(IMAGES, exist_ok=True)
    path = os.path.join(IMAGES, STAGES_NAME)
    with open(path, "w", encoding="utf-8", newline="\n") as handle:
        handle.write(stage_diagram())
    return path


def text_of(svg):
    """The captured lines back out of a picture. Used by the tests."""

    import re

    lines = []
    for match in re.finditer(r"<text x=\"%d\"[^>]*>(.*?)</text>" % PADDING, svg):
        lines.append(html.unescape(match.group(1)).replace("\u00a0", " "))
    return lines


def main():
    os.makedirs(IMAGES, exist_ok=True)
    print("%s" % os.path.relpath(write_stage_diagram(), ROOT))
    if "--diagram-only" in sys.argv[1:]:
        # The stage diagram needs no run and no BLAST+, so it can be redrawn
        # alone.
        return 0
    work = tempfile.mkdtemp(prefix="virusmapper-readme-")
    try:
        # The commands are shown exactly as typed, so they are run from a
        # directory where those relative paths are true. The index is built
        # there, not in the repository.
        shutil.copytree(
            os.path.join(ROOT, "testdata"), os.path.join(work, "testdata"),
            ignore=shutil.ignore_patterns("sequences.n??"))

        doctor = run_command(["doctor"], work)
        index = run_command(["db", "index", "testdata/catalogue"], work)

        def run_arguments(sample):
            return ["run", "--r1", READS % (sample, 1), "--r2", READS % (sample, 2),
                    "--db", "testdata/catalogue", "--out", "results"]

        positive = run_command(run_arguments("positive"), work)
        divergent = run_command(run_arguments("divergent"), work)
        negative = run_command(run_arguments("negative"), work)

        pictures = {
            "terminal-doctor.svg": render(
                "virusmapper doctor, then indexing the demo catalogue",
                [("virusmapper doctor", doctor),
                 ("virusmapper db index testdata/catalogue", index)]),
            "terminal-run-positive.svg": render(
                "virusmapper run on the bundled positive sample",
                [("virusmapper " + " ".join(run_arguments("positive")), positive)],
                # The steps, then the report as far as the rows of its table.
                until="QC flags:"),
            "report-divergent.svg": render(
                "The report for the bundled divergent sample: call, identity and flags together",
                [("virusmapper " + " ".join(run_arguments("divergent")), divergent)],
                # The report alone: it starts with the notice, whose lines begin with "!".
                since="! ", until="A reported record means"),
            "report-negative.svg": render(
                "The report for the bundled negative control",
                [("virusmapper " + " ".join(run_arguments("negative")), negative)],
                since="! ", until="QC flags:"),
        }
        for name, svg in sorted(pictures.items()):
            path = os.path.join(IMAGES, name)
            with open(path, "w", encoding="utf-8", newline="\n") as handle:
                handle.write(svg)
            print("%s  (%d lines)" % (os.path.relpath(path, ROOT), len(text_of(svg))))
    finally:
        shutil.rmtree(work, ignore_errors=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
