"""PDF reports: one written into every run's folder, and one over several runs.

Python only, and standard library only: the pages are drawn with
``core.pdfcanvas``, so a report is written by a bare install and by the
portable bundle alike, and a run never ends without one because a plotting
package was missing.

The figures follow the report of the PVDP pipeline (Gutierrez et al. 2021,
Fig. 6) and its results table: where the reads went, identity against
abundance for each reference, where the alignments fall along each reference,
and what the matched references state about host and country. They are drawn
from this tool's own outputs and reimplemented from the published figure; no
PVDP code is used.

Every statement about what a result means comes from ``core.constraints``,
as in every other output. Three rules hold on every page:

* the wording is neutral: reads aligned to a reference, never an infection;
* wherever a call is shown, the mean identity, the read-distribution score and
  the flags are shown with it;
* the confirmation notice (EPPO PM 7/151) is in the footer of every page.

No performance figure is printed, because none has been measured.
"""

import datetime
import hashlib
import json
import math
import os

from virusmapper import DISPLAY_NAME
from virusmapper.core import blast, constraints, groups, pdfcanvas, stages
from virusmapper.core import report as text_report

#: ``dark`` is the project's one theme. ``light`` exists for paper: a dark page
#: empties a toner cartridge and reads badly once printed.
PAPERS = ("dark", "light")
MARGIN = 36.0
#: References drawn in the per-reference figures before the rest are left to
#: the tables, which always list every record.
STRIP_LIMIT = 30
LABEL_LIMIT = 6
GROUP_LIMIT = groups.GROUP_LIMIT
MAX_TARGETS = blast.MAX_TARGET_SEQS
MATRIX_COLUMNS = 4

CALL_WORDS = {"detected": "detected", "weak": "weak", "below_threshold": "below threshold"}

#: The university green. It marks the structure of a page and nothing else:
#: the bar before a section heading, the rule under a table's header row and
#: the line under the page header. It is never the colour of a mark, a call,
#: an identity, a score, a flag or any text, because on a result green reads
#: as healthy. The window follows the same rule. On white paper the same hue
#: is darkened to four fifths, so that a thin line still stands out (3.6 to 1).
STRUCTURE_GREEN = "#94b43b"

_PALETTES = {
    "dark": {
        "page": "#151a25", "surface": "#1e2533", "text": "#edf2fc", "muted": "#acb8ce",
        "faint": "#283143", "border": "#3a4459", "accent": "#6295ff",
        "structure": STRUCTURE_GREEN,
        "warn_bg": "#40331a", "warn_border": "#c98f2b", "warn_text": "#ffcd76",
        "badge_bg": "#24345c", "badge_text": "#9dbeff",
        "series": "#338ced", "host": "#4b566c", "unaligned": "#8591a8",
        "categorical": ("#e76624", "#00a888", "#d28e05", "#e24d8b", "#0aac23", "#9887ef",
                        "#eb6263"),
        "other": "#66728a", "not_stated": "#39435a",
        "empty": "#232b3b",
    },
    "light": {
        "page": "#ffffff", "surface": "#f4f6fa", "text": "#191919", "muted": "#5a6272",
        "faint": "#e4e8ee", "border": "#c3c9d4", "accent": "#2459ea",
        "structure": "#76902f",
        "warn_bg": "#fff4d6", "warn_border": "#c98f2b", "warn_text": "#6b4a00",
        "badge_bg": "#e3ebff", "badge_text": "#1f47b8",
        "series": "#257de0", "host": "#c3c9d4", "unaligned": "#8d96a6",
        "categorical": ("#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2",
                        "#ec4647"),
        "other": "#9aa3b2", "not_stated": "#dde1e8",
        "empty": "#f0f2f6",
    },
}

#: Printed in the footer of every page, so that no page shows the score column
#: without saying what the number is.
SCORE_NOTE = (
    "* Score: the read-distribution score, 0 to 100. Not a probability of infection. "
    "Read it with the call, the identity and the flags."
)
SOURCE_NOTE = (
    "Host and country are what the matched reference records state about the specimens "
    "they were sequenced from. They describe the references, not this sample. A read that "
    "aligned to several references counts once for each."
)
MANY_REFERENCES = groups.WHY_MANY
NO_RECORDS = (
    "No reference in this catalogue had a retained alignment. A virus absent from the "
    "catalogue cannot be reported, so this is not evidence that the sample is free of viruses."
)


class ReportError(ValueError):
    """A folder that cannot be reported on, said in one plain sentence."""


class Stopped(Exception):
    """Raised when the caller's ``stop`` asked for the work to be abandoned."""


# --------------------------------------------------------------------- data

def find_results(run_directory):
    """The ``*_results.json`` of a run folder, or ``None``."""

    try:
        names = sorted(os.listdir(run_directory))
    except OSError:
        return None
    for name in names:
        if name.endswith("_results.json"):
            return os.path.join(run_directory, name)
    return None


def is_run_directory(path):
    """Tell whether a path is a folder that holds the results of a run."""

    return os.path.isdir(path) and find_results(path) is not None


def expand_runs(paths_given):
    """Run folders named directly, or found one level inside a folder of runs."""

    runs = []
    for path in paths_given:
        path = os.path.abspath(os.path.expanduser(path))
        if is_run_directory(path):
            found = [path]
        elif os.path.isdir(path):
            found = [os.path.join(path, name) for name in sorted(os.listdir(path))
                     if is_run_directory(os.path.join(path, name))]
            if not found:
                raise ReportError(
                    "%s holds no finished run: neither it nor any folder directly inside "
                    "it has a *_results.json file." % path)
        else:
            raise ReportError("%s is not a folder." % path)
        for item in found:
            if item not in runs:
                runs.append(item)
    return runs


def load_run(run_directory):
    """Everything a report needs from one run folder, read from its own files."""

    run_directory = os.path.abspath(os.path.expanduser(run_directory))
    results = find_results(run_directory)
    if results is None:
        raise ReportError(
            "%s holds no *_results.json, so it is not a finished run and there is nothing "
            "to report on." % run_directory)
    with open(results, "r", encoding="utf-8") as handle:
        payload = json.load(handle)
    manifest = None
    manifest_path = os.path.join(run_directory, "run_manifest.json")
    if os.path.isfile(manifest_path):
        with open(manifest_path, "r", encoding="utf-8") as handle:
            manifest = json.load(handle)
    return {
        "directory": run_directory,
        "folder": os.path.basename(run_directory),
        "results_path": results,
        "payload": payload,
        "manifest": manifest,
    }


def _from_hits(run):
    """What older runs did not record, recovered from their own alignments.

    Runs written before the results JSON carried ``reads_aligned`` and
    ``position_bins`` still have ``*_hits.jsonl``; the same two things are
    computed from it. Returns ``(reads_aligned, {accession: bins})``, or
    ``(None, {})`` when the file is not there.
    """

    if "_hits" in run:
        return run["_hits"]
    from virusmapper.core import evidence

    path = run["results_path"][:-len("_results.json")] + "_hits.jsonl"
    lengths = {record["reference"]: record.get("consensus", {}).get("reference_length")
               for record in run["payload"].get("viruses", [])}
    result = (None, {})
    if os.path.isfile(path):
        queries, midpoints = {}, {}
        with open(path, "r", encoding="utf-8") as handle:
            for line in handle:
                if not line.strip():
                    continue
                hit = json.loads(line)
                queries.setdefault(hit["query_id"], max(1, int(hit.get("query_multiplicity", 1))))
                midpoints.setdefault(hit["reference"], []).append(
                    (hit["ref_start"] + hit["ref_end"]) / 2.0)
        bins = {accession: evidence.position_bins(values, lengths.get(accession))
                for accession, values in midpoints.items() if lengths.get(accession)}
        result = (sum(queries.values()), bins)
    run["_hits"] = result
    return result


def read_shares(run):
    """Where the reads went: aligned, not aligned, removed as host.

    ``None`` for a figure the run's files cannot give.
    """

    details = run["payload"].get("run", {})
    total = details.get("total_reads")
    host = details.get("host_subtraction")
    host_reads = host.get("reads_removed", 0) if host else None
    aligned = details.get("reads_aligned")
    if aligned is None:
        aligned = _from_hits(run)[0]
    unaligned = details.get("reads_unaligned")
    if unaligned is None and None not in (total, aligned):
        unaligned = max(0, total - (host_reads or 0) - aligned)
    return {"total": total, "host": host_reads, "aligned": aligned, "unaligned": unaligned}


def bins_of(run, record):
    """The hundred-bin histogram of a record, or ``None`` if it cannot be had."""

    bins = record.get("position_bins")
    if bins:
        return bins
    return _from_hits(run)[1].get(record["reference"])


def companion_rows(runs):
    """One row per sample and reference: the table beside the figures.

    The columns are this tool's own. Call, identity, score and flags are in
    the same row, because any one of them read alone misleads.
    """

    rows = []
    for index, run in enumerate(runs, start=1):
        payload = run["payload"]
        details = payload.get("run", {})
        catalogue = payload.get("catalogue", {})
        for record in payload.get("viruses", []):
            rows.append({
                "run_number": index,
                "sample": details.get("sample"),
                "run_id": details.get("run_id"),
                "results_folder": run["folder"],
                "catalogue": catalogue.get("catalogue_id"),
                "catalogue_version": catalogue.get("version"),
                "reference": record["reference"],
                "name": record["taxonomy"]["name"],
                "call": record["call"],
                "confidence_percent": record["confidence_percent"],
                "reads": record["reads"]["total"],
                "rpm": record["reads"]["rpm"],
                "breadth_fraction": record["coverage"]["breadth_fraction"],
                "identity_percent": record["identity"]["mean_percent"],
                "below_species_demarcation": bool(
                    record["identity"].get("below_species_demarcation")),
                "flags": list(record.get("flags", [])),
                "confirmation_required": True,
            })
    return rows


COMPANION_COLUMNS = (
    "run_number", "sample", "run_id", "results_folder", "catalogue", "catalogue_version",
    "reference", "name", "call", "confidence_percent", "reads", "rpm", "breadth_fraction",
    "identity_percent", "below_species_demarcation", "flags", "confirmation_required",
)


def write_companion_tsv(path, rows):
    """Write the companion table as a tab-separated file and return its path."""

    with open(path, "w", encoding="utf-8", newline="\n") as handle:
        handle.write("# %s\n" % constraints.SCOPE)
        handle.write("# %s\n" % constraints.CONFIRMATION)
        handle.write("# confidence_percent is a read-distribution score, "
                     "not a probability of infection.\n")
        handle.write("\t".join(COMPANION_COLUMNS) + "\n")
        for row in rows:
            cells = []
            for column in COMPANION_COLUMNS:
                value = row[column]
                if isinstance(value, list):
                    value = ";".join(value)
                elif isinstance(value, bool):
                    value = str(value).lower()
                elif value is None:
                    value = ""
                cells.append(str(value).replace("\t", " "))
            handle.write("\t".join(cells) + "\n")
    return path


def _catalogue_of(run):
    """Return the catalogue a run searched, as the pair (name, version)."""

    catalogue = run["payload"].get("catalogue", {})
    return catalogue.get("catalogue_id"), catalogue.get("version")


def catalogue_labels(runs):
    """Return the catalogue of each run for its labels, or None for each when all share one.

    Several runs of one sample, each on its own catalogue, look the same
    wherever a run is named by its number and its sample alone. Where the runs
    of a report did not all search the same catalogue, those places name the
    catalogue too. Where they did, nothing is added, and a report over one
    catalogue reads exactly as it did.

    A label is (name, version, keep the version). The version may be left out
    of a narrow place only when the names alone tell the catalogues apart.
    """

    pairs = [_catalogue_of(run) for run in runs]
    distinct = {json.dumps(pair, sort_keys=True) for pair in pairs}
    if len(distinct) <= 1:
        return [None] * len(runs)
    names = {json.dumps(name) for name, _version in pairs}
    keep_version = len(names) < len(distinct)
    return [("?" if name is None else str(name), "" if version is None else str(version),
             keep_version) for name, version in pairs]


def _catalogue_text(label, width, size, font="regular", lead="", tail=""):
    """Return a catalogue label no wider than a width, with its version where there is room.

    ``lead`` and ``tail`` are written before and after it and are never cut.
    The name and the version are written whole when they fit. If they do not,
    the version goes first, unless it is what tells the runs apart: then the
    name is cut short and the version stays.
    """

    name, version, keep_version = label
    room = width - pdfcanvas.text_width(lead + tail, size, font)
    whole = ("%s %s" % (name, version)).strip()
    if pdfcanvas.text_width(whole, size, font) <= room:
        return lead + whole + tail
    if not version or not keep_version:
        return lead + pdfcanvas.fit(name, max(room, 0.0), size, font) + tail
    end = " " + version
    left = room - pdfcanvas.text_width(end, size, font)
    return lead + pdfcanvas.fit(pdfcanvas.fit(name, max(left, 0.0), size, font) + end,
                                max(room, 0.0), size, font) + tail


def comparability_warnings(runs):
    """Reasons the runs in one report are not like for like, in plain words."""

    def distinct(values):
        """Return the different values among those given, in a fixed order."""

        return sorted({json.dumps(value, sort_keys=True) for value in values})

    warnings = []
    catalogues = distinct(_catalogue_of(run) for run in runs)
    if len(catalogues) > 1:
        warnings.append(
            "These runs searched %d different catalogues or catalogue versions. A reference "
            "missing from one run's row may simply be missing from its catalogue."
            % len(catalogues))
    if len(distinct(run["payload"].get("thresholds", {}) for run in runs)) > 1:
        warnings.append(
            "These runs did not use the same thresholds, so the same evidence can carry a "
            "different call in different rows.")
    if len(distinct(bool(run["payload"].get("run", {}).get("host_subtraction"))
                    for run in runs)) > 1:
        warnings.append(
            "Some of these runs removed host reads and some did not, so their read shares "
            "are not like for like.")
    kinds = distinct(_kind(run) for run in runs)
    if len(kinds) > 1:
        warnings.append("Test runs on the demo catalogue and other runs are mixed here.")
    counting = {_counting(run) for run in runs} - {None}
    if len(counting) > 1:
        warnings.append(
            "Some of these runs counted a read for every reference it aligned to, and some "
            "counted it for one reference only, so their read counts are not like for like. "
            "Run the older ones again to compare them.")
    return warnings


def _counting(run):
    """Return how a run counted a read: "once", "every" for an older run, or None.

    Since manifest version 1.3 a read is counted for one reference. A run
    with no manifest is read by its records, which carry ``reads.tied`` since
    then; a run with no record tells nothing.
    """

    version = (run.get("manifest") or {}).get("manifest_version")
    if version:
        try:
            parts = tuple(int(part) for part in str(version).split(".")[:2])
        except ValueError:
            parts = None
        if parts:
            return "once" if parts >= (1, 3) else "every"
    records = run["payload"].get("viruses") or []
    if not records:
        return None
    return "once" if "tied" in records[0].get("reads", {}) else "every"


def _kind(run):
    """Return the kind of a run: TEST on the demo catalogue, RUN otherwise."""

    details = run["payload"].get("run", {})
    if details.get("kind"):
        return details["kind"]
    return "TEST" if run["payload"].get("catalogue", {}).get("catalogue_class") == "demo" \
        else "RUN"


def _sha256(path):
    """Return the SHA-256 checksum of a file, as hexadecimal text."""

    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


# --------------------------------------------------------------- formatting

def _count(value):
    """Format a whole number with thousands separators, or n/a when there is none."""

    return "n/a" if value is None else "{:,}".format(int(value))


def _percent(value, digits=1):
    """Format a number as a percentage, or n/a when there is none."""

    return "n/a" if value is None else "%.*f%%" % (digits, value)


def _rpm(value):
    """Format reads per million for a table cell, or n/a when there is none."""

    if value is None:
        return "n/a"
    return "{:,.0f}".format(value) if value >= 1000 else "{:,.1f}".format(value)


def _share(part, total):
    """Format a part of a total as a percentage, or n/a when it cannot be worked out."""

    if not total or part is None:
        return "n/a"
    share = 100.0 * part / total
    return "%.2f%%" % share if share < 10 else "%.1f%%" % share


def _when(stamp):
    """An ISO stamp as written by the manifest, shortened for a person."""

    if not stamp:
        return "not recorded"
    return str(stamp).replace("T", " ")[:19] + (" " + str(stamp)[19:] if len(str(stamp)) > 19
                                                 else "")


def _call(record):
    """Return the call of a record in the words the report uses."""

    return CALL_WORDS.get(record["call"], str(record["call"]).replace("_", " "))


def _flags_note(record):
    """Return the line that lists the flags of a record, or says it has none."""

    flags = record.get("flags") or []
    return "flags: " + ", ".join(flags) if flags else "flags: none"


# ------------------------------------------------------------------- layout

class _Flow:
    """A page being filled from the top, with a new page when it is full."""

    def __init__(self, document, colours, label, subject):
        """Remember the document, the colours and the header text, and start a page."""

        self.document = document
        self.c = colours
        self.label = label
        self.subject = subject
        self.left = MARGIN
        self.right = document.page_size[0] - MARGIN
        self.width = self.right - self.left
        self.top = 52.0
        self.bottom = document.page_size[1] - 64.0
        self.page = None
        self.y = self.top
        self.new_page()

    def new_page(self):
        """Start a new page and draw the header line at its top."""

        self.page = self.document.new_page(background=self.c["page"])
        self.page.text(self.left, 30, DISPLAY_NAME, size=9, font="bold", color=self.c["accent"])
        offset = pdfcanvas.text_width(DISPLAY_NAME, 9, "bold") + 7
        self.page.text(self.left + offset, 30, self.label, size=9, color=self.c["muted"])
        self.page.text(self.right, 30, pdfcanvas.fit(self.subject, 300, 9), size=9,
                       color=self.c["muted"], align="right")
        self.page.line(self.left, 38, self.right, 38, stroke=self.c["structure"],
                       line_width=0.9)
        self.y = self.top

    def need(self, height):
        """Start a new page unless ``height`` more points fit. True if it did."""

        if self.y + height > self.bottom:
            self.new_page()
            return True
        return False

    def heading(self, text, note=None, keep=70.0):
        """Write a section heading with its bar, and a note under it when one is given."""

        self.need(keep)
        self.y += 8
        self.page.rect(self.left, self.y + 1.2, 2.6, 10.6, fill=self.c["structure"], radius=1.2)
        self.page.text(self.left + 8.5, self.y + 10, text, size=11.5, font="bold",
                       color=self.c["text"])
        self.y += 18
        if note:
            self.paragraph(note, size=7.8, color=self.c["muted"])
            self.y += 3

    def paragraph(self, text, size=8.5, color=None, font="regular", width=None, x=None,
                  leading=1.4):
        """Write a paragraph wrapped to its width, going on to a new page when needed."""

        x = self.left if x is None else x
        width = (self.right - x) if width is None else width
        lines = pdfcanvas.wrap(text, width, size, font)
        if len(lines) <= 8:
            # A short paragraph is not split across two pages.
            self.need(len(lines) * size * leading)
        for line in lines:
            self.need(size * leading)
            self.page.text(x, self.y + size, line, size=size, font=font,
                           color=color or self.c["text"])
            self.y += size * leading

    def finish(self, trace):
        """The footer of every page: the confirmation notice, and what this is."""

        total = len(self.document.pages)
        for number, page in enumerate(self.document.pages, start=1):
            y = page.height - 52
            page.line(self.left, y, self.right, y, stroke=self.c["structure"], line_width=0.9)
            page.text(self.left, y + 12, constraints.CONFIRMATION, size=7, color=self.c["muted"])
            page.text(self.left, y + 22, SCORE_NOTE, size=7, color=self.c["muted"])
            page.text(self.left, y + 32, pdfcanvas.fit(trace, self.width, 6.5), size=6.5,
                      color=self.c["muted"])
            page.text(self.right, y + 12, "Page %d of %d" % (number, total), size=7,
                      color=self.c["muted"], align="right")


def _notice(flow):
    """The scope and the confirmation requirement, boxed, on the first page."""

    c = flow.c
    lines = pdfcanvas.wrap(constraints.SCOPE + " " + constraints.CONFIRMATION,
                           flow.width - 24, 8.3)
    height = 24 + len(lines) * 11.4 + 6
    flow.need(height + 8)
    flow.page.rect(flow.left, flow.y, flow.width, height, fill=c["warn_bg"],
                   stroke=c["warn_border"], line_width=0.8, radius=5)
    flow.page.text(flow.left + 12, flow.y + 16, "Screening and triage. Not a diagnosis.",
                   size=9.2, font="bold", color=c["warn_text"])
    y = flow.y + 18
    for line in lines:
        y += 11.4
        flow.page.text(flow.left + 12, y, line, size=8.3, color=c["text"])
    flow.y += height + 8


def _facts(flow, pairs):
    """Label and value pairs in two columns; a wide pair takes a line to itself."""

    c = flow.c
    half = flow.width / 2.0
    column = 0
    for label, value, wide in pairs:
        if wide and column:
            flow.y += 12.5
            column = 0
        if column == 0:
            flow.need(12.5)
        x = flow.left + column * half
        room = (flow.width if wide else half) - 96
        flow.page.text(x, flow.y + 8.5, label, size=7.6, color=c["muted"])
        flow.page.text(x + 90, flow.y + 8.5, pdfcanvas.fit(str(value), room, 8.2), size=8.2,
                       color=c["text"])
        if wide or column == 1:
            flow.y += 12.5
            column = 0
        else:
            column = 1
    if column:
        flow.y += 12.5


def _table(flow, columns, rows, size=7.6, row_height=13.0):
    """Draw a plain table: a header, one line for each row, and notes under a row.

    ``columns`` is (title, width, align); a row is a dict with ``cells`` and
    optionally ``notes``, each note a (text, colour key) pair printed under
    the row across its full width.
    """

    c = flow.c
    total = sum(width for _title, width, _align in columns)

    def header():
        """Draw the row of column titles and the rule under it."""

        x = flow.left
        for title, width, align in columns:
            anchor = x + 3 if align == "left" else x + width - 3
            flow.page.text(anchor, flow.y + 9, title, size=6.8, font="bold", color=c["muted"],
                           align=align)
            x += width
        flow.y += 13
        flow.page.line(flow.left, flow.y, flow.left + total, flow.y, stroke=c["structure"],
                       line_width=0.8)

    flow.need(13 + row_height * 2)
    header()
    for row in rows:
        notes = []
        for text, key in row.get("notes", ()):
            notes.extend((line, key) for line in pdfcanvas.wrap(text, total - 18, 6.8))
        height = row_height + len(notes) * 9.2 + (3 if notes else 0)
        if flow.need(height + 2):
            header()
        x = flow.left
        for (_title, width, align), cell in zip(columns, row["cells"]):
            text, font = cell if isinstance(cell, tuple) else (cell, "regular")
            anchor = x + 3 if align == "left" else x + width - 3
            flow.page.text(anchor, flow.y + 9.3, pdfcanvas.fit(str(text), width - 6, size, font),
                           size=size, font=font, color=c["text"], align=align)
            x += width
        y = flow.y + row_height
        for line, key in notes:
            flow.page.text(flow.left + 12, y + 6.5, line, size=6.8, color=c[key])
            y += 9.2
        flow.y += height
        flow.page.line(flow.left, flow.y, flow.left + total, flow.y, stroke=c["faint"],
                       line_width=0.5)
    flow.y += 4


# ------------------------------------------------------------------ figures

def _swatch(page, x, y, colour):
    """Draw the small coloured square of a legend entry."""

    page.rect(x, y - 6.2, 7, 7, fill=colour, radius=1.5)


def _donut(page, c, x, y, width, shares):
    """Where the reads went, as PVDP's panel A: the aligned share at the top."""

    page.text(x, y + 9, "Where the reads went", size=8.8, font="bold", color=c["text"])
    total = shares["total"]
    parts = [("Aligned to a reference", shares["aligned"], c["series"]),
             ("Not aligned", shares["unaligned"], c["unaligned"])]
    if shares["host"] is not None:
        parts.append(("Removed as host", shares["host"], c["host"]))
    if not total or any(value is None for _label, value, _colour in parts):
        for index, line in enumerate(pdfcanvas.wrap(
                "This run's files do not record how many reads aligned, so the shares "
                "cannot be drawn.", width - 10, 7.8)):
            page.text(x, y + 30 + index * 11, line, size=7.8, color=c["muted"])
        return
    cx, cy, outer, inner = x + 58, y + 82, 52.0, 35.0
    # A share too small to see still gets a sliver, so that it is not mistaken
    # for nothing; the figures beside the ring are the exact ones.
    angles = [0.0 if not value else max(1.6, 360.0 * value / total)
              for _label, value, _colour in parts]
    largest = angles.index(max(angles))
    angles[largest] -= sum(angles) - 360.0
    start = 0.0
    for (_label, _value, colour), angle in zip(parts, angles):
        if angle <= 0:
            continue
        gap = 0.7 if angle > 4 and len([a for a in angles if a > 0]) > 1 else 0.0
        page.wedge(cx, cy, outer, inner, start + gap, start + angle - gap, fill=colour)
        start += angle
    page.text(cx, cy + 3, _share(shares["aligned"], total), size=14, font="bold",
              color=c["text"], align="center")
    page.text(cx, cy + 14, "aligned to a", size=6.6, color=c["muted"], align="center")
    page.text(cx, cy + 22, "reference", size=6.6, color=c["muted"], align="center")
    lx, ly = x + 126, y + 50
    for label, value, colour in parts:
        _swatch(page, lx, ly, colour)
        page.text(lx + 11, ly, label, size=7.6, color=c["text"])
        page.text(lx + 11, ly + 9.5, "%s reads, %s" % (_count(value), _share(value, total)),
                  size=7.2, color=c["muted"])
        ly += 25
    if shares["host"] is None:
        page.text(lx, ly + 2, "Host subtraction: none", size=7.2, color=c["muted"])
    page.text(x, y + 152, "%s reads in all" % _count(total), size=7.2, color=c["muted"])


def _axis_label(power):
    """Return the label of a power of ten on the abundance axis: 10, 1K or 1M."""

    if power < 0:
        return "%g" % (10.0 ** power)
    if power < 3:
        return "%d" % (10 ** power)
    if power < 6:
        return "%dK" % (10 ** (power - 3))
    return "%dM" % (10 ** (power - 6))


def _scatter(page, c, x, y, width, height, records, demarcation, labels=None):
    """Mean identity against abundance for each reference, as PVDP's panel B.

    The call is carried by the shape of the mark, not by its colour, and the
    table under the figure gives the same three things in words. ``labels``
    maps an accession to the name to write beside its mark; it is given when
    the marks are the leading references of name groups and not every
    reference, and the figure then says so.
    """

    grouped = labels is not None
    page.text(x, y + 9, "Identity and abundance of each name group" if grouped
              else "Identity and abundance of each reference", size=8.8, font="bold",
              color=c["text"])
    plotted = [record for record in records
               if record["identity"]["mean_percent"] is not None and record["reads"]["rpm"] > 0]
    left, top = x + 34, y + 22
    plot_w, plot_h = width - 42, height - 22 - 50
    if not plotted:
        page.text(x, y + 30, "No reference had a retained alignment.", size=7.8,
                  color=c["muted"])
        return
    identities = [record["identity"]["mean_percent"] for record in plotted]
    low = 5.0 * math.floor((min(identities + [demarcation]) - 2.0) / 5.0)
    low = max(0.0, min(low, 85.0))
    logs = [math.log10(record["reads"]["rpm"]) for record in plotted]
    bottom_power = int(math.floor(min(logs)))
    top_power = int(math.ceil(max(logs)))
    if top_power == bottom_power:
        top_power += 1

    def px(identity):
        """Return the horizontal place of an identity value in the plot."""

        return left + plot_w * (identity - low) / (100.0 - low)

    def py(log_rpm):
        """Return the vertical place of a log abundance value in the plot."""

        # Ten points of room at the top and four at the bottom, so that a mark
        # on the highest or lowest gridline is drawn whole.
        share = (log_rpm - bottom_power) / float(top_power - bottom_power)
        return top + 10 + (plot_h - 14) * (1.0 - share)

    for power in range(bottom_power, top_power + 1):
        page.line(left, py(power), left + plot_w, py(power), stroke=c["faint"], line_width=0.6)
        page.text(left - 5, py(power) + 2.4, _axis_label(power), size=6.6, color=c["muted"],
                  align="right")
    tick = low
    while tick <= 100.0001:
        page.line(px(tick), top + plot_h, px(tick), top + plot_h + 3, stroke=c["border"],
                  line_width=0.6)
        page.text(px(tick), top + plot_h + 11, "%g" % tick, size=6.6, color=c["muted"],
                  align="center")
        tick += 5.0
    page.line(left, top + plot_h, left + plot_w, top + plot_h, stroke=c["border"],
              line_width=0.6)
    page.text(left + plot_w / 2.0, top + plot_h + 22, "Mean identity to the reference (%)",
              size=7, color=c["muted"], align="center")
    page.text(x + 8, top + plot_h / 2.0, "RPM (log scale)", size=7, color=c["muted"],
              align="center", rotate=90)
    if low < demarcation < 100:
        page.line(px(demarcation), top, px(demarcation), top + plot_h, stroke=c["muted"],
                  line_width=1.2, dash=(5, 3.5))
        # Written on the side of the line that has room, inside the plot's width.
        text = "species demarcation %g%%" % demarcation
        text_w = pdfcanvas.text_width(text, 6.4)
        if px(demarcation) + 3 + text_w <= left + plot_w:
            page.text(px(demarcation) + 3, top - 3.5, text, size=6.4, color=c["muted"])
        else:
            page.text(px(demarcation) - 3, top - 3.5, text, size=6.4, color=c["muted"],
                      align="right")

    # Every mark first, then the names, so that no mark is drawn over a name.
    marks = []
    for record in sorted(plotted, key=lambda item: -item["reads"]["total"]):
        cx = px(record["identity"]["mean_percent"])
        cy = py(math.log10(record["reads"]["rpm"]))
        radius = 2.6 + 3.6 * math.sqrt(max(0.0, min(1.0, record["coverage"]["breadth_fraction"])))
        page.circle(cx, cy, radius + 1.2, fill=c["page"])
        if record["call"] == "detected":
            page.circle(cx, cy, radius, fill=c["series"])
        elif record["call"] == "weak":
            page.circle(cx, cy, radius - 0.8, fill=c["page"], stroke=c["series"], line_width=1.6)
        else:
            page.circle(cx, cy, radius - 0.6, fill=c["page"], stroke=c["unaligned"],
                        line_width=1.2)
        marks.append((cx, cy, radius, str(labels[record["reference"]] if grouped
                                          else record["taxonomy"]["name"])))

    def clear(box, own):
        """Tell whether a label box touches no other mark and no other label."""

        for index, (mx, my, radius, _name) in enumerate(marks):
            if index != own and (box[0] < mx + radius and mx - radius < box[2]
                                 and box[1] < my + radius and my - radius < box[3]):
                return False
        return not any(box[0] < other[2] and other[0] < box[2] and box[1] < other[3]
                       and other[1] < box[3] for other in boxes)

    # A name is written only where it touches neither a mark nor another name:
    # beside its mark, or above or below it. One name per virus, and a virus
    # whose marks leave no room is named by the table under the figure.
    boxes = []
    if low < demarcation < 100:
        # The dashed line is in the way of a name as much as a mark is.
        boxes.append((px(demarcation) - 2, top, px(demarcation) + 2, top + plot_h))
    labelled = set()
    for index, (cx, cy, radius, name) in enumerate(marks):
        if name in labelled or len(labelled) >= LABEL_LIMIT:
            continue
        text = pdfcanvas.fit(name, 118 if grouped else 92, 6.6)
        text_w = pdfcanvas.text_width(text, 6.6)
        # Above and below are tried a second time moved sideways to stay inside
        # the plot, so that a mark near an edge can still be named.
        inside = min(max(cx - text_w / 2.0, left + 1), left + plot_w - text_w - 1)
        for tx, baseline in ((cx + radius + 3, cy + 2.2),
                             (cx - radius - 3 - text_w, cy + 2.2),
                             (cx - text_w / 2.0, cy - radius - 3),
                             (cx - text_w / 2.0, cy + radius + 8),
                             (inside, cy - radius - 3),
                             (inside, cy + radius + 8)):
            box = (tx - 1, baseline - 6.5, tx + text_w + 1, baseline + 2)
            if (box[0] < left or box[2] > left + plot_w or box[1] < top
                    or box[3] > top + plot_h or not clear(box, index)):
                continue
            boxes.append(box)
            labelled.add(name)
            page.text(tx, baseline, text, size=6.6, color=c["text"])
            break
    unnamed = len(labelled) < len({mark[3] for mark in marks})

    ly = top + plot_h + 35
    lx = left
    page.circle(lx + 3.5, ly - 2.4, 3.4, fill=c["series"])
    page.text(lx + 10, ly, "detected", size=6.8, color=c["text"])
    lx += 52
    page.circle(lx + 3.5, ly - 2.4, 2.8, fill=c["page"], stroke=c["series"], line_width=1.6)
    page.text(lx + 10, ly, "weak", size=6.8, color=c["text"])
    lx += 38
    page.circle(lx + 3.5, ly - 2.4, 2.8, fill=c["page"], stroke=c["unaligned"], line_width=1.2)
    page.text(lx + 10, ly, "below threshold", size=6.8, color=c["text"])
    lx += 70
    page.text(lx, ly, "Mark size: breadth of coverage", size=6.8, color=c["muted"])
    # Under the legend, where nothing else is written.
    caption = []
    if grouped:
        caption.append("One mark per name group; in brackets, its number of references.")
    if unnamed:
        caption.append("Not every mark is named: see the table.")
    for row, sentence in enumerate(caption):
        page.text(left, ly + 10 + 8.6 * row, pdfcanvas.fit(sentence, plot_w + 8, 6.4),
                  size=6.4, color=c["muted"])


def _strip(page, c, x, y, width, height, bins):
    """One reference's histogram along its genome, scaled to its own tallest bar.

    A column per hundredth of the reference. Columns, not shades: even
    coverage then reads as a level top, which is what the score rewards, and
    the small differences between neighbouring bins stay small to the eye.
    """

    page.rect(x, y, width, height, fill=c["empty"])
    if not bins or not max(bins):
        return
    peak = float(max(bins))
    step = width / float(len(bins))
    base = y + height
    points = [(x, base)]
    for index, count in enumerate(bins):
        top = base - (height - 1.0) * count / peak
        points.append((x + index * step, top))
        points.append((x + (index + 1) * step, top))
    points.append((x + width, base))
    page.polyline(points, fill=c["series"], close=True)


def _strips(flow, entries, total, left_out=None):
    """Where the alignments fall along each reference, as PVDP's panel C.

    PVDP drew every hit as a dot with a box plot over it. This draws the
    histogram itself: the hundred bins of alignment midpoints that evenness,
    dispersion and the score are computed from, so the picture and the number
    beside it are the same thing.
    """

    c = flow.c
    label_w, strip_w = 122.0, 220.0
    strip_x = flow.left + label_w + 4
    after = strip_x + strip_w

    def header():
        """Draw the column titles of the figure and its scale from 0 to 100."""

        flow.page.text(flow.left, flow.y + 16, "Reference", size=6.8, font="bold",
                       color=c["muted"])
        flow.page.text(strip_x, flow.y + 7, "Relative position along the reference (%)",
                       size=6.8, font="bold", color=c["muted"])
        for mark in (0, 25, 50, 75, 100):
            mx = strip_x + strip_w * mark / 100.0
            align = "left" if mark == 0 else ("right" if mark == 100 else "center")
            flow.page.text(mx, flow.y + 16, str(mark), size=6.2, color=c["muted"], align=align)
        for title, edge in (("Reads", 44), ("Identity", 84), ("Score*", 118)):
            flow.page.text(after + edge, flow.y + 16, title, size=6.8, font="bold",
                           color=c["muted"], align="right")
        flow.page.text(after + 124, flow.y + 16, "Call", size=6.8, font="bold", color=c["muted"])
        flow.y += 20
        flow.page.line(flow.left, flow.y, flow.right, flow.y, stroke=c["structure"],
                       line_width=0.8)
        flow.y += 3

    flow.need(20 + 19 * min(3, len(entries)))
    header()
    for run, record in entries:
        if flow.need(19):
            header()
        y = flow.y
        flow.page.text(flow.left, y + 7.4, pdfcanvas.fit(record["reference"], label_w, 7.2, "bold"),
                       size=7.2, font="bold", color=c["text"])
        flow.page.text(flow.left, y + 15.4,
                       pdfcanvas.fit(str(record["taxonomy"]["name"]), label_w, 6.6), size=6.6,
                       color=c["muted"])
        bins = bins_of(run, record)
        if bins is None:
            flow.page.text(strip_x, y + 11, "not recorded by the build that wrote this run",
                           size=6.6, color=c["muted"])
        else:
            _strip(flow.page, c, strip_x, y + 2.5, strip_w, 13, bins)
        flow.page.text(after + 44, y + 11, _count(record["reads"]["total"]), size=7.2,
                       color=c["text"], align="right")
        flow.page.text(after + 84, y + 11, _percent(record["identity"]["mean_percent"]),
                       size=7.2, color=c["text"], align="right")
        flow.page.text(after + 118, y + 11, "%.1f" % record["confidence_percent"], size=7.2,
                       color=c["text"], align="right")
        flags = record.get("flags") or []
        flow.page.text(after + 124, y + (7.4 if flags else 11), _call(record), size=7.2,
                       color=c["text"])
        if flags:
            flow.page.text(after + 124, y + 15.4,
                           "%d flag%s" % (len(flags), "" if len(flags) == 1 else "s"),
                           size=6.4, color=c["warn_text"])
        flow.y += 19
    flow.y += 3
    note = ("Each column is one hundredth of the reference; its height is the number of "
            "alignments whose midpoint falls there, scaled to the tallest column of the "
            "same row. So a row shows where alignments fall and not how many there are; "
            "the Reads column says how many. This is the histogram the evenness, the "
            "dispersion and the score are computed from.")
    if left_out:
        note += " " + left_out
    elif total > len(entries):
        note += (" The %d references with the most reads are drawn; all %d are in the table."
                 % (len(entries), total))
    flow.paragraph(note, size=7.2, color=c["muted"])


def _source_groups(records, key):
    """Reads per stated host or country, for each reference name."""

    groups, order = {}, []
    for record in records:
        name = str(record["taxonomy"]["name"])
        if name not in groups:
            groups[name] = {}
            order.append(name)
        value = (record.get("source") or {}).get(key)
        value = str(value).strip() if value else None
        groups[name][value] = groups[name].get(value, 0) + record["reads"]["total"]
    return [(name, groups[name]) for name in order]


def has_sources(records):
    """Tell whether any record states the host or the country of its reference."""

    return any((record.get("source") or {}).get(key)
               for record in records for key in ("host", "country"))


def _stacks(flow, title, groups):
    """Stated host or country of the matched references, as PVDP's panels D and E."""

    c = flow.c
    totals = {}
    for _name, weights in groups:
        for value, weight in weights.items():
            totals[value] = totals.get(value, 0) + weight
    named = sorted((value for value in totals if value is not None),
                   key=lambda value: (-totals[value], value))
    kept = named[:len(c["categorical"])]
    colours = {value: c["categorical"][index] for index, value in enumerate(kept)}
    legend = [(value, colours[value]) for value in kept]
    if len(named) > len(kept):
        legend.append(("others", c["other"]))
    if None in totals:
        legend.append(("not stated", c["not_stated"]))

    flow.need(24 + 13 * min(3, len(groups)))
    flow.page.text(flow.left, flow.y + 9, title, size=8.8, font="bold", color=c["text"])
    flow.y += 15
    label_w = 150.0
    bar_x, bar_w = flow.left + label_w + 4, flow.width - label_w - 4
    for name, weights in groups:
        flow.need(13)
        flow.page.text(flow.left, flow.y + 8, pdfcanvas.fit(name, label_w, 7.2), size=7.2,
                       color=c["text"])
        whole = float(sum(weights.values())) or 1.0
        segments = [(value, weights[value]) for value in kept if value in weights]
        rest = sum(weight for value, weight in weights.items()
                   if value is not None and value not in colours)
        if rest:
            segments.append(("others", rest))
        if weights.get(None):
            segments.append((None, weights[None]))
        x = bar_x
        for value, weight in segments:
            width = bar_w * weight / whole
            colour = (c["not_stated"] if value is None
                      else c["other"] if value == "others" else colours[value])
            # A gap of page colour separates neighbours; no outline is drawn.
            if width > 1.6:
                flow.page.rect(x, flow.y + 1.5, width - 1.2, 8.5, fill=colour)
            x += width
        flow.y += 13
    flow.y += 3
    x = flow.left
    flow.need(11)
    for value, colour in legend:
        text = pdfcanvas.fit(str(value), 120, 6.8)
        needed = 11 + pdfcanvas.text_width(text, 6.8) + 12
        if x + needed > flow.right:
            x = flow.left
            flow.y += 10.5
            flow.need(11)
        _swatch(flow.page, x, flow.y + 7.6, colour)
        flow.page.text(x + 10, flow.y + 7.6, text, size=6.8, color=c["text"])
        x += needed
    flow.y += 14


# ----------------------------------------------------------------- sections

def _group_labels(grouped):
    """What to write beside the mark of each group's leading reference."""

    return {group["leader"]["reference"]:
            ("%s (%d)" % (group["name"], group["count"]) if group["count"] > 1
             else group["name"]) for group in grouped}


def _long_list(flow, records, grouped, sample, shown, full):
    """Say plainly why the list is long and what the rows under it are."""

    calls = {}
    for record in records:
        calls[record.get("call")] = calls.get(record.get("call"), 0) + 1
    text = "This run reports %s references (%s) in %s name group%s. " % (
        _count(len(records)), groups.calls_text(calls), _count(len(grouped)),
        "" if len(grouped) == 1 else "s")
    text += MANY_REFERENCES % MAX_TARGETS
    flow.paragraph(text, size=8.2)
    flow.y += 3
    if full:
        rows = "Every reference has a row below, the strongest call first."
    else:
        rows = ("Each row below is the leading reference of one name group: the one with the "
                "strongest call, then the most reads. The line under it says how many "
                "references the group has.")
        if shown < len(grouped):
            rows += " The %d strongest groups of %d are shown." % (shown, len(grouped))
        rows += (" Every reference has its own row in %s_summary.tsv, and `virusmapper "
                 "report RUN --pdf --full` writes this report with all of them."
                 % sample)
    flow.paragraph(rows + " " + groups.RULE, size=7.8, color=flow.c["muted"])
    flow.y += 3


def _reference_rows(records, lines=None):
    """Return one table row for each record.

    ``lines`` maps an accession to a sentence printed first under its row:
    the name group it leads.
    """

    rows = []
    for record in records:
        notes = []
        if lines and record["reference"] in lines:
            notes.append((lines[record["reference"]], "text"))
        notes.append((_flags_note(record), "muted"))
        note = text_report.below_demarcation_note(record)
        if note:
            notes.append(("! " + note, "warn_text"))
        note = text_report.tied_note(record)
        if note:
            notes.append((note, "muted"))
        rows.append({
            "cells": [
                (record["reference"], "bold"),
                str(record["taxonomy"]["name"]),
                _call(record),
                _count(record["reads"]["total"]),
                _rpm(record["reads"]["rpm"]),
                _percent(100.0 * record["coverage"]["breadth_fraction"]),
                _percent(record["identity"]["mean_percent"]),
                "%.1f" % record["confidence_percent"],
            ],
            "notes": notes,
        })
    return rows


REFERENCE_COLUMNS = (
    ("Accession", 84, "left"), ("Closest reference", 134, "left"), ("Call", 68, "left"),
    ("Reads", 50, "right"), ("RPM", 60, "right"), ("Breadth", 45, "right"),
    ("Identity", 45, "right"), ("Score*", 37, "right"),
)


def _threads_line(resources):
    """Return the sentence that says how many processors the search used."""

    asked = resources.get("threads_requested")
    if not asked:
        return "the search used one processor (--threads was not given)"
    if int(asked) <= 1:
        return "the search used one processor (--threads %s)" % asked
    shared = resources.get("threads_shared")
    host = resources.get("threads_shared_host")
    line = "--threads %s%s" % (asked, ", the search shared %s" % shared if shared else "")
    return line + (", the host step shared %s" % host if host else "")


def _how_to_read(flow):
    """Write the section that says what a record, the score and the notice mean."""

    flow.heading("How to read this report")
    for paragraph in (constraints.DETECTION_MEANING, constraints.CONFIDENCE_IS,
                      constraints.CONFIRMATION, constraints.NO_PERFORMANCE_CLAIM):
        flow.paragraph(paragraph, size=8.2)
        flow.y += 4


def _qc_flags(flow, payload):
    """Write the table of the QC flags of a run, when it has any."""

    flags = payload.get("flags", [])
    if not flags:
        return
    flow.heading("QC flags", note="Every place the run set data aside, clipped it or "
                                  "weighed it down is counted here.")
    rows = [{"cells": [flag["severity"], (flag["flag"], "bold"), _count(flag["count"])],
             "notes": [(flag["description"], "muted")]} for flag in flags]
    _table(flow, (("Severity", 60, "left"), ("Flag, and what it means", 383, "left"),
                  ("Count", 80, "right")), rows)


def _run_record(flow, run):
    """What was run, with what, and where each file is: the audit trail."""

    payload, manifest = run["payload"], run["manifest"] or {}
    flow.heading("Run record", note="Enough to find this run again and to check that its "
                                    "files are the ones this report was written from.")
    thresholds = payload.get("thresholds", {})
    overridden = {item.get("name") for item in manifest.get("parameters", {}).get(
        "overridden", []) if isinstance(item, dict)}
    pairs = [(name.replace("_", " "),
              "%s%s" % (thresholds[name], "  (changed from the default)"
                        if name in overridden else ""), False)
             for name in sorted(thresholds)]
    if pairs:
        flow.page.text(flow.left, flow.y + 8, "Thresholds", size=8.2, font="bold",
                       color=flow.c["text"])
        flow.y += 13
        _facts(flow, pairs)
        flow.y += 5
    timed = manifest.get("stages", [])
    if timed:
        rows = [{"cells": [stages.title(stage["name"]), "%.2f" % stage["duration_s"],
                           _count(stage.get("in")), _count(stage.get("out"))]}
                for stage in timed]
        rows.append({"cells": [("All timed stages", "bold"),
                               ("%.2f" % sum(stage["duration_s"] for stage in timed), "bold"),
                               "", ""]})
        _table(flow, (("Stage", 180, "left"), ("Seconds", 70, "right"),
                      ("Sequences in", 90, "right"), ("Out", 90, "right")), rows)
        flow.paragraph(
            "Seconds are wall-clock time on the computer that ran this. They say how long "
            "the run took there and nothing about what it can find.", size=7.2,
            color=flow.c["muted"])
        flow.y += 3
    platform_record = manifest.get("platform", {})
    resources = manifest.get("resources", {})
    peaks = resources.get("peak_memory_mb", {}) or {}
    tools = ", ".join(str(tool.get("version") or tool.get("name"))
                      for tool in manifest.get("external_tools", [])) or "not recorded"
    pairs = [
        ("Computer", "%s, %s cores" % (platform_record.get("os", "not recorded"),
                                       platform_record.get("cpu_count", "?")), True),
        ("Processors", _threads_line(resources), True),
        ("Python", platform_record.get("python", "not recorded"), False),
        ("Peak memory", "%s MB this program, %s MB search programs" % (
            peaks.get("virusmapper") or "n/a", peaks.get("search_programs") or "n/a"), True),
        ("Search programs", tools, True),
        ("Graphics card", "not used. BLAST+ runs on the processor.", True),
    ]
    _facts(flow, pairs)
    flow.y += 5
    # The report is not on its own list: a report written at the end of a run
    # and one written again later then show the same files.
    outputs = [item for item in manifest.get("outputs", []) if item.get("kind") != "report_pdf"]
    if outputs:
        rows = [{"cells": [os.path.basename(str(item.get("path", ""))), item.get("kind", ""),
                           _count(item.get("bytes")),
                           str(item.get("sha256", "")).replace("sha256:", "")[:16]]}
                for item in outputs]
        _table(flow, (("File in the results folder", 250, "left"), ("Kind", 100, "left"),
                      ("Bytes", 70, "right"), ("SHA-256, first 16", 103, "right")), rows)


def _title(flow, title, subtitle, badge=None):
    """Draw the title of the report, the line under it and a badge when one is given."""

    c = flow.c
    # The title and the line under it hang off one bar, as each section does.
    flow.page.rect(flow.left, flow.y + 3.5, 3.2, 34.5, fill=c["structure"], radius=1.5)
    flow.page.text(flow.left + 10, flow.y + 18, title, size=19, font="bold", color=c["text"])
    if badge:
        width = pdfcanvas.text_width(badge, 8, "bold") + 16
        flow.page.rect(flow.right - width, flow.y + 4, width, 17, fill=c["badge_bg"], radius=8)
        flow.page.text(flow.right - width / 2.0, flow.y + 15.5, badge, size=8, font="bold",
                       color=c["badge_text"], align="center")
    flow.y += 26
    flow.page.text(flow.left + 10, flow.y + 9, pdfcanvas.fit(subtitle, flow.width - 10, 10.5),
                   size=10.5, color=c["muted"])
    flow.y += 18


def _document(title, subject, created, version):
    """Create the empty PDF document with its title, subject and creation date."""

    return pdfcanvas.Document(title, subject=subject, author=DISPLAY_NAME,
                              creator="%s, v%s" % (DISPLAY_NAME, version),
                              created=created)


def _version():
    """Return the version of VirusMAPPER that writes the report."""

    from virusmapper import __version__

    return __version__


# ------------------------------------------------------------- one run

def is_summarised(run):
    """Whether a run reports so many references that its report shows name groups."""

    return groups.is_long(run["payload"].get("viruses", []))


def render_run(run, path, paper="dark", created=None, full=False):
    """Write the report of one loaded run to ``path``. Returns ``path``.

    A run that reports more than ``groups.SUMMARY_ABOVE`` references is shown
    by name group: one mark and one row for each group's leading reference.
    ``full`` keeps the figures that way and gives every reference its row.
    """

    if paper not in PAPERS:
        raise ReportError("paper must be one of %s, not %r" % (", ".join(PAPERS), paper))
    c = _PALETTES[paper]
    payload = run["payload"]
    details = payload.get("run", {})
    catalogue = payload.get("catalogue", {})
    records = payload.get("viruses", [])
    sample = str(details.get("sample", "sample"))
    manifest = run["manifest"] or {}
    version = manifest.get("virusmapper", {}).get("version") or _version()

    document = _document("%s run report: %s" % (DISPLAY_NAME, sample),
                         "Screening result, not a diagnosis. Run %s." % details.get("run_id"),
                         created, version)
    flow = _Flow(document, c, "Run report", sample)
    kind = _kind(run)
    _title(flow, "Run report", sample, badge="TEST RUN" if kind == "TEST" else None)
    pairs = [
        ("Results folder", run["folder"], True),
        ("Run id", details.get("run_id", "not recorded"), False),
        ("Started", _when(details.get("started_at") or manifest.get("started_at")), False),
        ("Catalogue", "%s, version %s" % (catalogue.get("catalogue_id", "?"),
                                          catalogue.get("version") or "not set"), False),
        ("Catalogue class", catalogue.get("catalogue_class", "not recorded"), False),
        ("References searched", _count(catalogue.get("record_count")), False),
        ("Search", details.get("aligner", "not recorded"), False),
        ("Reads", "%s in all, %s distinct sequences" % (
            _count(details.get("total_reads")), _count(details.get("collapsed_reads"))), True),
        ("Host subtraction", text_report.host_line(details).split(": ", 1)[1], True),
    ]
    _facts(flow, pairs)
    note = catalogue.get("catalogue_class_description")
    if note and catalogue.get("catalogue_class") != "custom":
        flow.y += 2
        flow.paragraph("! " + note, size=7.8, color=c["warn_text"])
    flow.y += 6
    _notice(flow)

    grouped = groups.groups_of(records) if groups.is_long(records) else None
    demarcation = float(payload.get("thresholds", {}).get("species_demarcation", 90.0))
    flow.heading("What was found", keep=230)
    top = flow.y
    _donut(flow.page, c, flow.left, top, 232, read_shares(run))
    if grouped:
        _scatter(flow.page, c, flow.left + 242, top, flow.width - 242, 186,
                 [group["leader"] for group in grouped], demarcation,
                 labels=_group_labels(grouped))
    else:
        _scatter(flow.page, c, flow.left + 242, top, flow.width - 242, 186, records,
                 demarcation)
    flow.y = top + 192

    same_row = ("This is sequence similarity, not a diagnosis. Call, mean identity, score "
                "and flags are one row because any one of them read alone misleads.")
    if not records:
        flow.heading("Reads aligned to these references", note=same_row)
        flow.paragraph(NO_RECORDS, size=8.5)
    elif not grouped:
        flow.heading("Reads aligned to these references", note=same_row)
        _table(flow, REFERENCE_COLUMNS, _reference_rows(records))
    elif full:
        flow.heading("Reads aligned to these references", note=same_row)
        _long_list(flow, records, grouped, sample, len(grouped), full=True)
        _table(flow, REFERENCE_COLUMNS, _reference_rows(sorted(records, key=groups.rank)))
    else:
        shown = grouped[:GROUP_LIMIT]
        flow.heading("Reads aligned to these references, by name group", note=same_row)
        _long_list(flow, records, grouped, sample, len(shown), full=False)
        _table(flow, REFERENCE_COLUMNS, _reference_rows(
            [group["leader"] for group in shown],
            lines={group["leader"]["reference"]: groups.line(group) for group in shown}))

    if records and grouped:
        flow.heading("Where the alignments fall along each leading reference", keep=110)
        drawn = [group["leader"] for group in grouped[:STRIP_LIMIT]]
        _strips(flow, [(run, record) for record in drawn], len(records),
                left_out="The leading reference of each name group is drawn: %d of the %s "
                         "references this run reports." % (len(drawn), _count(len(records))))
    elif records:
        flow.heading("Where the alignments fall along each reference", keep=110)
        drawn = sorted(records, key=lambda item: -item["reads"]["total"])[:STRIP_LIMIT]
        _strips(flow, [(run, record) for record in drawn], len(records))
    if has_sources(records):
        flow.heading("What the matched references state", note=SOURCE_NOTE, keep=110)
        _stacks(flow, "Stated host", _source_groups(records, "host"))
        _stacks(flow, "Stated country", _source_groups(records, "country"))

    _qc_flags(flow, payload)
    _how_to_read(flow)
    _run_record(flow, run)
    flow.finish("%s, v%s. Run %s, sample %s. Written from %s." % (
        DISPLAY_NAME, version, details.get("run_id", "?"), sample,
        os.path.basename(run["results_path"])))
    document.save(path)
    return path


def run_pdf_path(run, paper="dark", full=False):
    """Where a run's report goes: beside its results, named for the sample.

    The run's own report is the dark one. A light one, asked for afterwards
    for printing, and one with every reference of a long list, each get a
    name of their own so that they do not replace the file the manifest lists.
    """

    stem = run["results_path"][:-len("_results.json")]
    name = "_report" + ("_full" if full else "") + ("" if paper == "dark" else "_" + paper)
    return stem + name + ".pdf"


def write_run_pdf(run_directory, path=None, paper="dark", created=None, full=False):
    """Write the PDF report of the run in ``run_directory``. Returns its path.

    Everything is read from the folder's own files, so this also works on a
    run made earlier, or by an earlier build, or copied from another computer.
    """

    run = load_run(run_directory)
    if created is None:
        created = datetime.datetime.now().astimezone()
    return render_run(run, path or run_pdf_path(run, paper=paper, full=full), paper=paper,
                      created=created, full=full)


def record_run_pdf(run_directory, path):
    """Bring the manifest's line for a run's own PDF up to date after it was written again.

    The manifest lists every file of the run with its size and checksum. A
    report written again later is a new file, so its line is corrected, and a
    run whose report could not be written at the time gets its line now. Only
    that line and the ``report_pdf`` block change. Returns whether a manifest
    was there to correct.
    """

    from virusmapper.core.catalogue import file_sha256

    manifest_path = os.path.join(run_directory, "run_manifest.json")
    if not os.path.isfile(manifest_path):
        return False
    with open(manifest_path, "r", encoding="utf-8") as handle:
        document = json.load(handle)
    name = os.path.basename(path)
    outputs = document.setdefault("outputs", [])
    lines = [item for item in outputs if item.get("kind") == "report_pdf"
             and os.path.basename(str(item.get("path", ""))) == name]
    if not lines:
        lines = [{"path": path, "kind": "report_pdf"}]
        outputs.append(lines[0])
    for line in lines:
        line["bytes"] = os.path.getsize(path)
        line["sha256"] = file_sha256(path)
    block = dict(document.get("report_pdf") or {})
    block.pop("error", None)
    block.update({"written": True, "name": name,
                  "summarised": is_summarised(load_run(run_directory))})
    document["report_pdf"] = block
    with open(manifest_path, "w", encoding="utf-8") as handle:
        json.dump(document, handle, indent=2, sort_keys=False)
        handle.write("\n")
    return True


# ------------------------------------------------------- several runs

def _check(stop):
    """Stop the consolidated report here when the caller has asked for it."""

    if stop is not None and stop():
        raise Stopped("the consolidated report was stopped before it was written")


def _run_rows(runs):
    """Return one table row for each run: sample, kind, catalogue and read shares."""

    rows = []
    for index, run in enumerate(runs, start=1):
        details = run["payload"].get("run", {})
        catalogue = run["payload"].get("catalogue", {})
        shares = read_shares(run)
        rows.append({
            "cells": [
                str(index), (str(details.get("sample", "?")), "bold"), _kind(run),
                "%s %s" % (catalogue.get("catalogue_id", "?"), catalogue.get("version") or ""),
                _count(shares["total"]),
                "none" if shares["host"] is None else _share(shares["host"], shares["total"]),
                _share(shares["aligned"], shares["total"]),
                str(len(run["payload"].get("viruses", []))),
            ],
            "notes": [("%s   run %s   started %s" % (
                run["folder"], details.get("run_id", "?"),
                _when(details.get("started_at") or (run["manifest"] or {}).get("started_at"))),
                "muted")],
        })
    return rows


RUN_COLUMNS = (
    ("#", 20, "left"), ("Sample", 140, "left"), ("Kind", 36, "left"), ("Catalogue", 127, "left"),
    ("Reads", 58, "right"), ("Host removed", 54, "right"), ("Aligned", 46, "right"),
    ("References", 42, "right"),
)


def _share_bars(flow, runs, labels=None):
    """Where the reads went in each run: one bar per run on a common scale.

    ``labels`` (see ``catalogue_labels``) adds the catalogue under the sample
    of each run whose label is not ``None``.
    """

    c = flow.c
    label_w = 150.0
    bar_x, bar_w = flow.left + label_w + 4, flow.width - label_w - 4 - 56
    for index, run in enumerate(runs, start=1):
        label = labels[index - 1] if labels else None
        row_h = 14 if label is None else 22
        flow.need(row_h)
        shares = read_shares(run)
        sample = str(run["payload"].get("run", {}).get("sample", "?"))
        flow.page.text(flow.left, flow.y + 8.4,
                       pdfcanvas.fit("%d  %s" % (index, sample), label_w, 7.4), size=7.4,
                       color=c["text"])
        if label is not None:
            indent = pdfcanvas.text_width("%d  " % index, 7.4)
            flow.page.text(flow.left + indent, flow.y + 17,
                           _catalogue_text(label, label_w - indent, 6.4, lead="catalogue "),
                           size=6.4, color=c["muted"])
        total = shares["total"]
        if not total or shares["aligned"] is None:
            flow.page.text(bar_x, flow.y + 8.4, "not recorded by this run", size=6.8,
                           color=c["muted"])
        else:
            x = bar_x
            for value, colour in ((shares["aligned"], c["series"]),
                                  (shares["unaligned"], c["unaligned"]),
                                  (shares["host"] or 0, c["host"])):
                width = bar_w * value / float(total)
                if value and width < 1.8:
                    width = 1.8
                if width > 0:
                    flow.page.rect(x, flow.y + 2, max(0.6, width - 1.2), 8.5, fill=colour)
                x += width
            flow.page.text(flow.right, flow.y + 8.4, _share(shares["aligned"], total), size=7.4,
                           color=c["text"], align="right")
        flow.y += row_h
    flow.y += 2
    x = flow.left
    for label, colour in (("Aligned to a reference", c["series"]), ("Not aligned", c["unaligned"]),
                          ("Removed as host", c["host"])):
        _swatch(flow.page, x, flow.y + 7.6, colour)
        flow.page.text(x + 10, flow.y + 7.6, label, size=6.8, color=c["text"])
        x += 11 + pdfcanvas.text_width(label, 6.8) + 14
    flow.page.text(flow.right, flow.y + 7.6, "figure at right: share aligned", size=6.8,
                   color=c["muted"], align="right")
    flow.y += 16


#: Said under a "by run" table whose columns name a catalogue.
CATALOGUE_UNDER_SAMPLE = ("These runs did not all search the same catalogue, so the catalogue "
                          "of each run is written under its sample. ")


def _run_heads(flow, runs, block, label_w, cell_w, title, labels=None):
    """Draw the header of a "by run" table: the run number and sample of each column.

    Where the runs searched different catalogues (``labels``, see
    ``catalogue_labels``) the header has a third line with the catalogue of
    each run. Returns nothing; ``_heads_height`` says how tall it is.
    """

    c = flow.c
    flow.page.text(flow.left, flow.y + 16, title, size=6.8, font="bold", color=c["muted"])
    for position, index in enumerate(block):
        x = flow.left + label_w + position * cell_w
        sample = str(runs[index]["payload"].get("run", {}).get("sample", "?"))
        flow.page.text(x + 3, flow.y + 7.5, "run %d" % (index + 1), size=6.4,
                       color=c["muted"])
        flow.page.text(x + 3, flow.y + 16, pdfcanvas.fit(sample, cell_w - 6, 6.8, "bold"),
                       size=6.8, font="bold", color=c["text"])
        if labels and labels[index] is not None:
            flow.page.text(x + 3, flow.y + 24.2,
                           _catalogue_text(labels[index], cell_w - 6, 6.2), size=6.2,
                           color=c["muted"])
    flow.y += _heads_height(labels)
    flow.page.line(flow.left, flow.y, flow.right, flow.y, stroke=c["structure"],
                   line_width=0.8)


def _heads_height(labels=None):
    """Return the height of the header that ``_run_heads`` draws."""

    return 28.0 if labels and any(label is not None for label in labels) else 20.0


def _matrix(flow, runs, labels=None):
    """Reference by run: the call with its identity, score and flag count.

    A cell never shows a call alone, and a dash is a reference with no
    retained alignment in that run, which the legend says is not absence.
    ``labels`` (see ``catalogue_labels``) adds each run's catalogue to its
    column head.
    """

    c = flow.c
    by_run = []
    best = {}
    names = {}
    for run in runs:
        records = {record["reference"]: record for record in run["payload"].get("viruses", [])}
        by_run.append(records)
        for accession, record in records.items():
            best[accession] = max(best.get(accession, 0), record["reads"]["total"])
            names[accession] = str(record["taxonomy"]["name"])
    accessions = sorted(best, key=lambda accession: (-best[accession], accession))
    if not accessions:
        flow.paragraph("No run in this report had a retained alignment to any reference. "
                       + NO_RECORDS.split(". ", 1)[1], size=8.5)
        return
    if len(accessions) > groups.SUMMARY_ABOVE:
        _group_matrix(flow, runs, len(accessions), labels)
        return
    label_w = 140.0
    for first in range(0, len(runs), MATRIX_COLUMNS):
        block = list(range(first, min(first + MATRIX_COLUMNS, len(runs))))
        cell_w = (flow.width - label_w) / float(MATRIX_COLUMNS)

        def header(block=block, cell_w=cell_w):
            """Draw the column heads of this block of runs."""

            _run_heads(flow, runs, block, label_w, cell_w, "Reference", labels)

        flow.need(_heads_height(labels) + 22 * min(3, len(accessions)))
        header()
        for accession in accessions:
            if flow.need(22):
                header()
            y = flow.y
            flow.page.text(flow.left, y + 9, pdfcanvas.fit(accession, label_w - 4, 7.2, "bold"),
                           size=7.2, font="bold", color=c["text"])
            flow.page.text(flow.left, y + 17.5,
                           pdfcanvas.fit(names[accession], label_w - 4, 6.6), size=6.6,
                           color=c["muted"])
            for position, index in enumerate(block):
                x = flow.left + label_w + position * cell_w
                record = by_run[index].get(accession)
                if record is None:
                    flow.page.text(x + 3, y + 12, "-", size=7.2, color=c["muted"])
                    continue
                flags = len(record.get("flags") or [])
                flow.page.text(x + 3, y + 9, _call(record), size=7.2, font="bold",
                               color=c["text"])
                detail = "id %s, score %.0f, %d flag%s" % (
                    _percent(record["identity"]["mean_percent"]), record["confidence_percent"],
                    flags, "" if flags == 1 else "s")
                flow.page.text(x + 3, y + 17.5, pdfcanvas.fit(detail, cell_w - 6, 6.2), size=6.2,
                               color=c["warn_text"] if record["identity"].get(
                                   "below_species_demarcation") else c["muted"])
            flow.y += 22
            flow.page.line(flow.left, flow.y, flow.right, flow.y, stroke=c["faint"],
                           line_width=0.5)
        flow.y += 6
    flow.paragraph(
        (CATALOGUE_UNDER_SAMPLE if _heads_height(labels) > 20.0 else "") +
        "Each cell gives the call with the mean identity, the score* and the number of flags "
        "for that reference in that run. A dash means no retained alignment to that "
        "reference in that run; it is not evidence that the virus is absent. A cell whose "
        "second line is highlighted is below the species demarcation: evidence of a virus "
        "in the genus, not of the species named.", size=7.2, color=c["muted"])


def _group_matrix(flow, runs, references, labels=None):
    """Name group by run, for runs that name too many references for a row each.

    A cell is the group's leading reference in that run, so it still gives a
    call with its identity, score and flags, and it says how many references
    the group has there. ``labels`` is as in ``_matrix``.
    """

    c = flow.c
    by_run = [{group["name"].casefold(): group
               for group in groups.groups_of(run["payload"].get("viruses", []))}
              for run in runs]
    best, names = {}, {}
    for found in by_run:
        for key, group in found.items():
            order = groups.rank(group["leader"])
            if key not in best or order < best[key]:
                best[key] = order
            names.setdefault(key, group["name"])
    keys = sorted(best, key=lambda key: (best[key], key))
    shown = keys[:GROUP_LIMIT]
    label_w = 140.0
    for first in range(0, len(runs), MATRIX_COLUMNS):
        block = list(range(first, min(first + MATRIX_COLUMNS, len(runs))))
        cell_w = (flow.width - label_w) / float(MATRIX_COLUMNS)

        def header(block=block, cell_w=cell_w):
            """Draw the column heads of this block of runs."""

            _run_heads(flow, runs, block, label_w, cell_w, "Name group", labels)

        flow.need(_heads_height(labels) + 31 * min(3, len(shown)))
        header()
        for key in shown:
            if flow.need(31):
                header()
            y = flow.y
            flow.page.text(flow.left, y + 9, pdfcanvas.fit(names[key], label_w - 4, 7.2, "bold"),
                           size=7.2, font="bold", color=c["text"])
            for position, index in enumerate(block):
                x = flow.left + label_w + position * cell_w
                group = by_run[index].get(key)
                if group is None:
                    flow.page.text(x + 3, y + 12, "-", size=7.2, color=c["muted"])
                    continue
                record = group["leader"]
                flags = len(record.get("flags") or [])
                flow.page.text(x + 3, y + 9, _call(record), size=7.2, font="bold",
                               color=c["text"])
                flow.page.text(x + 3, y + 17.5, pdfcanvas.fit(
                    "%s, of %d" % (record["reference"], group["count"]), cell_w - 6, 6.2),
                    size=6.2, color=c["muted"])
                detail = "id %s, score %.0f, %d flag%s" % (
                    _percent(record["identity"]["mean_percent"]), record["confidence_percent"],
                    flags, "" if flags == 1 else "s")
                flow.page.text(x + 3, y + 26, pdfcanvas.fit(detail, cell_w - 6, 6.2), size=6.2,
                               color=c["warn_text"] if record["identity"].get(
                                   "below_species_demarcation") else c["muted"])
            flow.y += 31
            flow.page.line(flow.left, flow.y, flow.right, flow.y, stroke=c["faint"],
                           line_width=0.5)
        flow.y += 6
    text = (CATALOGUE_UNDER_SAMPLE if _heads_height(labels) > 20.0 else "") + (
            "The runs in this report name %s references between them, so each row is a name "
            "group. A cell is the group's leading reference in that run: its call, its "
            "accession and how many references the group has there, then its mean identity, "
            "score* and number of flags. " % _count(references))
    if len(shown) < len(keys):
        text += "The %d strongest groups of %d are shown. " % (len(shown), len(keys))
    text += ("A dash means no retained alignment to any reference of that group in that run; "
             "it is not evidence that the virus is absent. A cell whose last line is "
             "highlighted is below the species demarcation: evidence of a virus in the genus, "
             "not of the species named. " + MANY_REFERENCES % MAX_TARGETS + " " + groups.RULE
             + " Every reference of every run has its own row in consolidated_table.tsv.")
    flow.paragraph(text, size=7.2, color=c["muted"])


COMPANION_PDF_COLUMNS = (
    ("Sample", 96, "left"), ("Accession", 78, "left"), ("Closest reference", 104, "left"),
    ("Call", 64, "left"), ("Score*", 36, "right"), ("Reads", 48, "right"),
    ("RPM", 52, "right"), ("Identity", 45, "right"),
)


def _leading_rows(runs):
    """For each long run, the name-group sentence of every leading reference.

    Keyed by run number, then accession. A run that reports few references is
    not in it, and keeps a row for each of them.
    """

    leading = {}
    for number, run in enumerate(runs, start=1):
        records = run["payload"].get("viruses", [])
        if groups.is_long(records):
            leading[number] = {group["leader"]["reference"]: groups.line(group)
                               for group in groups.groups_of(records)[:GROUP_LIMIT]}
    return leading


def _companion(flow, rows, leading=None, labels=None):
    """Draw the companion table: one row per sample and reference.

    ``leading`` (see ``_leading_rows``) cuts a long run down to the leading
    reference of each of its name groups. ``labels`` (see ``catalogue_labels``)
    writes the catalogue of a run under its sample, on the run's first row.
    """

    table = []
    previous = None
    for row in rows:
        lines = (leading or {}).get(row["run_number"])
        if lines is not None and row["reference"] not in lines:
            continue
        label = "%d  %s" % (row["run_number"], row["sample"])
        notes = []
        catalogue = labels[row["run_number"] - 1] if labels else None
        if catalogue is not None and label != previous:
            notes.append(("catalogue: " + ("%s %s" % catalogue[:2]).strip(), "muted"))
        if lines:
            notes.append((lines[row["reference"]], "text"))
        notes.append(("flags: " + (", ".join(row["flags"]) if row["flags"] else "none"),
                      "muted"))
        if row["below_species_demarcation"]:
            notes.append(("! below the species demarcation: evidence of a virus in the genus, "
                          "not of the species named.", "warn_text"))
        table.append({
            "cells": [(label if label != previous else "", "bold"), (row["reference"], "bold"),
                      str(row["name"]), CALL_WORDS.get(row["call"], row["call"]),
                      "%.1f" % row["confidence_percent"], _count(row["reads"]),
                      _rpm(row["rpm"]), _percent(row["identity_percent"])],
            "notes": notes,
        })
        previous = label
    _table(flow, COMPANION_PDF_COLUMNS, table)


#: The least room, in points, in which a catalogue is written inside a heading.
HEADING_ROOM = 60.0


def _run_heading(flow, index, sample, label=None):
    """Return the heading over one run's figure, and a note to put under it or None.

    Where the runs searched different catalogues (``label``, see
    ``catalogue_labels``) the heading names this run's catalogue. A heading is
    one line: when the sample leaves no room for a catalogue in it, the sample
    is cut to fit the line and the catalogue is the note under the heading.
    """

    lead, tail = "Run %d, %s" % (index, sample), ": where the alignments fall"
    if label is None:
        return lead + tail, None
    # The heading is one line of bold 11.5 point text that starts 8.5 points in.
    width, size, font = flow.width - 8.5, 11.5, "bold"
    before, after = lead + " (catalogue ", ")" + tail
    if width - pdfcanvas.text_width(before + after, size, font) < HEADING_ROOM:
        start = "Run %d, " % index
        room = width - pdfcanvas.text_width(start + tail, size, font)
        return (start + pdfcanvas.fit(str(sample), max(room, 0.0), size, font) + tail,
                "Catalogue: %s." % ("%s %s" % label[:2]).strip())
    return _catalogue_text(label, width, size, font, lead=before, tail=after), None


def consolidated_folder_name(count, when):
    """Return the folder name of a consolidated report over a count of runs."""

    return "consolidated-%d_runs-%s" % (count, when.strftime("%Y%m%d-%H%M%S"))


def write_consolidated(run_directories, out_directory=None, title=None, paper="dark",
                       progress=None, stop=None, created=None):
    """One report over several runs. Returns the paths it wrote.

    ``run_directories`` are run folders, or folders holding run folders. The
    result is a new folder, ``consolidated-<n>_runs-<date>-<time>``, inside
    ``out_directory`` (by default beside the first run), holding the PDF, the
    companion table as TSV, and a JSON file listing every run that went in
    with the checksum of the results file it was read from.

    ``stop`` is a callable; when it returns true the work is abandoned,
    nothing is left behind and :class:`Stopped` is raised.
    """

    if paper not in PAPERS:
        raise ReportError("paper must be one of %s, not %r" % (", ".join(PAPERS), paper))
    say = progress or (lambda _message: None)
    directories = expand_runs(run_directories)
    if not directories:
        raise ReportError("no run folder was given.")
    runs = []
    for directory in directories:
        _check(stop)
        say("reading %s" % os.path.basename(directory))
        runs.append(load_run(directory))
    if created is None:
        created = datetime.datetime.now().astimezone()
    c = _PALETTES[paper]
    version = _version()
    rows = companion_rows(runs)
    warnings = comparability_warnings(runs)
    labels = catalogue_labels(runs)

    label = "%d run%s" % (len(runs), "" if len(runs) == 1 else "s")
    document = _document(title or "%s consolidated report" % DISPLAY_NAME,
                         "Screening results, not diagnoses. %s." % label, created, version)
    flow = _Flow(document, c, "Consolidated report", label)
    _title(flow, title or "Consolidated report",
           "%s, written %s" % (label, created.strftime("%Y-%m-%d %H:%M")),
           badge="INCLUDES TEST RUNS" if any(_kind(run) == "TEST" for run in runs) else None)
    _notice(flow)
    for warning in warnings:
        flow.paragraph("! " + warning, size=8, color=c["warn_text"])
        flow.y += 2

    flow.heading("Runs in this report")
    _table(flow, RUN_COLUMNS, _run_rows(runs))
    _check(stop)
    flow.heading("Where the reads went in each run", keep=60)
    _share_bars(flow, runs, labels)
    _check(stop)
    say("drawing the reference by run table")
    flow.heading("References by run", keep=90)
    _matrix(flow, runs, labels)
    _check(stop)
    if rows:
        leading = _leading_rows(runs)
        if leading:
            flow.heading("Companion table", note=(
                "One row per sample and reference. A run that reports more than %d "
                "references has one row per name group instead, its leading reference. "
                "Every reference of every run has its own row in consolidated_table.tsv."
                % groups.SUMMARY_ABOVE))
        else:
            flow.heading("Companion table", note="One row per sample and reference. The "
                                                 "same rows are in consolidated_table.tsv.")
        _companion(flow, rows, leading, labels)
    for index, run in enumerate(runs, start=1):
        _check(stop)
        records = run["payload"].get("viruses", [])
        if not records:
            continue
        sample = str(run["payload"].get("run", {}).get("sample", "?"))
        say("drawing run %d of %d" % (index, len(runs)))
        heading, note = _run_heading(flow, index, sample, labels[index - 1])
        flow.heading(heading, note=note, keep=110)
        if groups.is_long(records):
            drawn = [group["leader"] for group in groups.groups_of(records)[:12]]
            _strips(flow, [(run, record) for record in drawn], len(records),
                    left_out="The leading reference of each name group is drawn: %d of the "
                             "%s references this run reports."
                             % (len(drawn), _count(len(records))))
        else:
            drawn = sorted(records, key=lambda item: -item["reads"]["total"])[:12]
            _strips(flow, [(run, record) for record in drawn], len(records))
    _how_to_read(flow)

    flow.heading("Where each figure comes from",
                 note="Every row above is read from the results file of the run named here. "
                      "The checksum is of that file as it was when this report was written.")
    listed = []
    table = []
    for index, run in enumerate(runs, start=1):
        _check(stop)
        details = run["payload"].get("run", {})
        digest = _sha256(run["results_path"])
        listed.append({
            "run_number": index,
            "run_id": details.get("run_id"),
            "sample": details.get("sample"),
            "kind": _kind(run),
            "results_folder": run["folder"],
            "directory": run["directory"],
            "results_json": os.path.basename(run["results_path"]),
            "results_sha256": "sha256:" + digest,
            "catalogue": {key: run["payload"].get("catalogue", {}).get(key)
                          for key in ("catalogue_id", "version", "catalogue_class")},
            "read_shares": read_shares(run),
        })
        table.append({"cells": [str(index), (os.path.basename(run["results_path"]), "bold"),
                                str(details.get("run_id", "?")), digest[:16]],
                      "notes": [(run["folder"], "muted")]})
    _table(flow, (("#", 20, "left"), ("Results file", 280, "left"), ("Run id", 110, "left"),
                  ("SHA-256, first 16", 113, "right")), table)
    flow.finish("%s, v%s. Consolidated report over %s, written %s." % (
        DISPLAY_NAME, version, label, created.isoformat(timespec="seconds")))
    _check(stop)

    parent = out_directory or os.path.dirname(runs[0]["directory"])
    parent = os.path.abspath(os.path.expanduser(parent))
    directory = os.path.join(parent, consolidated_folder_name(len(runs), created))
    os.makedirs(directory, exist_ok=True)
    pdf = os.path.join(directory, "consolidated_report.pdf")
    table_tsv = os.path.join(directory, "consolidated_table.tsv")
    record = os.path.join(directory, "consolidated.json")
    say("writing %s" % directory)
    document.save(pdf)
    write_companion_tsv(table_tsv, rows)
    with open(record, "w", encoding="utf-8", newline="\n") as handle:
        json.dump({
            "written_at": created.isoformat(timespec="seconds"),
            "virusmapper_version": version,
            "title": title,
            "paper": paper,
            "runs": listed,
            "rows": rows,
            "warnings": warnings,
            "confirmation_required": True,
            "constraints": constraints.as_record(),
        }, handle, indent=2)
        handle.write("\n")
    return {"directory": directory, "pdf": pdf, "table_tsv": table_tsv, "json": record,
            "runs": len(runs), "warnings": list(warnings)}
