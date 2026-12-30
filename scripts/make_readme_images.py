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
- a capture given ``until`` stops at that line. Where that is used the README
  says so beside the picture.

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
IMAGES = os.path.join(ROOT, "images")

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
    stripped = line.strip()
    if is_command:
        return PROMPT
    if stripped.startswith("!") or stripped.startswith("->") or "[warn]" in line \
            or "[FAIL]" in line or "NOT READY" in line:
        return WARN
    if stripped.startswith("ACCESSION"):
        return HEAD
    if stripped.startswith("[info]") or stripped.startswith("[none]"):
        return DIM
    return TEXT


def render(title, sessions, until=None):
    """``sessions`` is a list of (command shown, output lines)."""

    rows = []     # (text, colour, bold)
    for shown, output in sessions:
        if rows:
            rows.append(("", TEXT, False))
        for piece in wrap("$ " + shown):
            rows.append((piece, PROMPT, True))
        for line in output:
            if until is not None and line.startswith(until):
                break
            for piece in wrap(line):
                rows.append((piece, colour_of(line, False),
                             line.strip().startswith("ACCESSION")))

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


CAUTION_NAME = "licence-caution.svg"
CAUTION_NARROW_NAME = "licence-caution-narrow.svg"
CAUTION_NAMES = (CAUTION_NAME, CAUTION_NARROW_NAME)
CAUTION_SURFACE = "#1e2533"
CAUTION_BORDER = "#c98f2b"
CAUTION_SANS = ("-apple-system, BlinkMacSystemFont, 'Segoe UI', 'Noto Sans', Helvetica, "
                "Arial, sans-serif")
CAUTION_DETAIL = ("No LICENSE file exists yet: the name on the copyright line is being "
                  "confirmed by the laboratory.")


def _caution_lines(sentence, limit):
    """Greedy wrap by character count, for the narrow picture."""

    lines, current = [], ""
    for word in sentence.split():
        if current and len(current) + 1 + len(word) > limit:
            lines.append(current)
            current = word
        else:
            current = (current + " " + word).strip()
    return lines + [current]


def licence_caution(narrow=False):
    """The licence caution shown at the top of the README, as an SVG.

    It carries its own dark background, so it reads the same on a light page
    and on a dark one, and it loads nothing from outside: no font, no image.
    The words are ``virusmapper.LICENCE_STATUS`` and
    ``virusmapper.LICENCE_NOTICE``; tests/test_docs_sync.py checks that the
    picture, the README's alt text and those two constants say the same thing.

    ``narrow`` gives the same words stacked in a 360-point column, for a phone
    or a sidebar, where the wide picture would be scaled down past reading.
    """

    sys.path.insert(0, ROOT)
    import virusmapper

    label = "Caution. %s %s" % (virusmapper.LICENCE_STATUS, virusmapper.LICENCE_NOTICE)
    if narrow:
        width, left = 360, 26
        blocks = (
            (_caution_lines(virusmapper.LICENCE_STATUS, 24), 17, 22, "700", WARN, 74),
            (_caution_lines(virusmapper.LICENCE_NOTICE, 37), 16, 22, "400", TEXT, left),
            (_caution_lines(CAUTION_DETAIL, 48), 12.5, 17, "400", DIM, left),
        )
        triangle = ('<path d="M44 20 L64 56 L24 56 Z" fill="none" stroke="%s" stroke-width="4" '
                    'stroke-linejoin="round"/>'
                    '<rect x="42.2" y="31" width="3.6" height="14" rx="1.8" fill="%s"/>'
                    '<circle cx="44" cy="50" r="2.3" fill="%s"/>' % (WARN, WARN, WARN))
        texts, y = [], 12
        for index, (lines, size, leading, weight, colour, x) in enumerate(blocks):
            y += 14 if index else 0
            for line in lines:
                y += leading
                texts.append(
                    '<text x="%s" y="%s" font-family="%s" font-size="%s" font-weight="%s" '
                    'fill="%s">%s</text>'
                    % (x, y, CAUTION_SANS, size, weight, colour, html.escape(line)))
            if index == 0:
                y = max(y, 62)
        height = y + 20
    else:
        width, height = 860, 132
        triangle = ('<path d="M66 34 L98 92 L34 92 Z" fill="none" stroke="%s" stroke-width="5" '
                    'stroke-linejoin="round"/>'
                    '<rect x="63.5" y="52" width="5" height="22" rx="2.5" fill="%s"/>'
                    '<circle cx="66" cy="82.5" r="3.2" fill="%s"/>' % (WARN, WARN, WARN))
        texts = [
            '<text x="126" y="46" font-family="%s" font-size="19" font-weight="700" fill="%s">'
            "%s</text>" % (CAUTION_SANS, WARN, html.escape(virusmapper.LICENCE_STATUS)),
            '<text x="126" y="78" font-family="%s" font-size="19" fill="%s">%s</text>'
            % (CAUTION_SANS, TEXT, html.escape(virusmapper.LICENCE_NOTICE)),
            '<text x="126" y="106" font-family="%s" font-size="14" fill="%s">%s</text>'
            % (CAUTION_SANS, DIM, html.escape(CAUTION_DETAIL)),
        ]
    parts = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="%d" height="%d" '
        'viewBox="0 0 %d %d" role="img" aria-label="%s">'
        % (width, height, width, height, html.escape(label, quote=True)),
        "<title>%s</title>" % html.escape(label),
        '<rect x="1" y="1" width="%d" height="%d" rx="10" fill="%s" stroke="%s" '
        'stroke-width="2"/>' % (width - 2, height - 2, CAUTION_SURFACE, CAUTION_BORDER),
        '<rect x="1" y="1" width="12" height="%d" rx="6" fill="%s"/>'
        % (height - 2, CAUTION_BORDER),
        # The warning triangle, drawn rather than typed so no font has to hold it.
        triangle,
    ] + texts + ["</svg>"]
    return "\n".join(parts) + "\n"


def caution_text_of(svg):
    """The sentences back out of the caution picture. Used by the tests."""

    import re

    return [html.unescape(item) for item in re.findall(r"<text [^>]*>(.*?)</text>", svg)]


def write_caution():
    os.makedirs(IMAGES, exist_ok=True)
    written = []
    for name, narrow in ((CAUTION_NAME, False), (CAUTION_NARROW_NAME, True)):
        path = os.path.join(IMAGES, name)
        with open(path, "w", encoding="utf-8", newline="\n") as handle:
            handle.write(licence_caution(narrow=narrow))
        written.append(path)
    return written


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
                     % (left + 30, y + 32, CAUTION_SANS, PROMPT, number))
        parts.append('<text x="%d" y="%d" font-family="%s" font-size="17" font-weight="700" '
                     'fill="%s">%s</text>' % (left + 54, y + 33, CAUTION_SANS, TEXT,
                                              html.escape(title)))
        if optional:
            parts.append('<text x="%d" y="%d" font-family="%s" font-size="12.5" fill="%s" '
                         'text-anchor="end">optional: only with a host database</text>'
                         % (left + box_w - 20, y + 32, CAUTION_SANS, WARN))
        ty = y + 38
        for line in lines:
            ty += 19
            parts.append('<text x="%d" y="%d" font-family="%s" font-size="13.5" fill="%s">%s'
                         '</text>' % (left + 54, ty, CAUTION_SANS, TEXT, html.escape(line)))
        parts.append('<text x="%d" y="%d" font-family="%s" font-size="12" fill="%s">%s</text>'
                     % (left + 54, ty + 20, CAUTION_SANS, DIM,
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
           width, height, BACKGROUND, left, CAUTION_SANS, TEXT, "\n".join(parts), left,
           height - 16, CAUTION_SANS, DIM,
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
    for path in write_caution() + [write_stage_diagram()]:
        print("%s" % os.path.relpath(path, ROOT))
    if "--caution-only" in sys.argv[1:]:
        # The caution and the stage diagram need no run and no BLAST+, so they
        # can be redrawn alone.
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
                [("virusmapper " + " ".join(run_arguments("positive")), positive)]),
            "report-divergent.svg": render(
                "The report for the bundled divergent sample: call, identity and flags together",
                [("virusmapper " + " ".join(run_arguments("divergent")), divergent)],
                until="A reported record means"),
            "report-negative.svg": render(
                "The report for the bundled negative control",
                [("virusmapper " + " ".join(run_arguments("negative")), negative)],
                until="QC flags:"),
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
