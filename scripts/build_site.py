#!/usr/bin/env python3
"""Build the project page that GitHub Pages serves.

    python scripts/build_site.py --out _site

The page is ``site/index.html`` with three things filled in, so that it cannot
drift from the tool it describes:

* the statements about what the tool may and may not claim, taken from
  ``virusmapper/core/constraints.py`` -- the same module every report uses;
* the version, taken from the package;
* the pictures: the terminal captures in ``docs/images/`` (generated from real
  runs by ``scripts/make_readme_images.py``), and whatever has been put in
  ``docs/images/window/``.

``docs/images/window/`` is where the pictures of the window are kept, the same
files the README shows. Nothing there is required. A slot in the page shows
its fallback until its file exists:

    docs/images/window/teaser.gif              replaces the terminal capture in the hero
    docs/images/window/interface-windows.png   \\
    docs/images/window/interface-linux.png      > replace the "being redesigned" note
    docs/images/window/interface-macos.png     /

The published page keeps its own two short addresses, ``images/`` and
``media/``, whatever the folders are called in the repository.

Standard library only.
"""

import argparse
import html
import os
import re
import shutil
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

import virusmapper  # noqa: E402
from virusmapper.core import constraints  # noqa: E402

MEDIA_TYPES = (".gif", ".png", ".jpg", ".jpeg", ".webp", ".svg", ".mp4", ".webm")
SITE = os.path.join(ROOT, "site")
IMAGES = os.path.join(ROOT, "docs", "images")
MEDIA = os.path.join(IMAGES, "window")
REPOSITORY = "https://github.com/ARYrt/VirusMAPPER"

SLOT = re.compile(
    r"<!-- slot:(?P<name>[\w-]+) (?P<file>\S+) \| (?P<alt>.*?) -->"
    r"(?P<fallback>.*?)<!-- /slot:(?P=name) -->",
    re.S,
)
GALLERY = re.compile(
    r"<!-- gallery:(?P<name>[\w-]+) (?P<items>.*?) -->"
    r"(?P<fallback>.*?)<!-- /gallery:(?P=name) -->",
    re.S,
)


def values():
    """What the template's ``{{name}}`` placeholders stand for."""

    return {
        "version": virusmapper.__version__,
        "repo": REPOSITORY,
        "scope": constraints.SCOPE,
        "detection_meaning": constraints.DETECTION_MEANING,
        "confirmation": constraints.CONFIRMATION,
        "no_performance_claim": constraints.NO_PERFORMANCE_CLAIM,
        "confidence_is": constraints.CONFIDENCE_IS,
    }


def fill_placeholders(page):
    known = values()

    def replace(match):
        name = match.group(1)
        if name not in known:
            raise SystemExit("site/index.html uses {{%s}}, which the build does not know" % name)
        return html.escape(known[name], quote=True)

    return re.sub(r"\{\{(\w+)\}\}", replace, page)


def fill_slots(page, media):
    """Show a slot's picture if its file exists, and its fallback if not."""

    def slot(match):
        if os.path.isfile(os.path.join(media, os.path.basename(match.group("file")))):
            return '<img src="%s" alt="%s">' % (
                html.escape(match.group("file"), quote=True),
                html.escape(match.group("alt").strip(), quote=True),
            )
        return match.group("fallback").strip()

    def gallery(match):
        figures = []
        for item in match.group("items").split("|"):
            path, _, caption = item.strip().partition("=")
            if os.path.isfile(os.path.join(media, os.path.basename(path))):
                figures.append(
                    '<figure><img src="%s" alt="The VirusMAPPER window on %s">'
                    "<figcaption>%s</figcaption></figure>"
                    % (html.escape(path, quote=True), html.escape(caption, quote=True),
                       html.escape(caption))
                )
        if not figures:
            return match.group("fallback").strip()
        return '<div class="gallery">%s</div>' % "".join(figures)

    return GALLERY.sub(gallery, SLOT.sub(slot, page))


def build(out, site=SITE, images=IMAGES, media=MEDIA):
    """Write the finished site into ``out``. Returns the list of files written."""

    with open(os.path.join(site, "index.html"), encoding="utf-8") as handle:
        page = handle.read()
    page = fill_slots(fill_placeholders(page), media)

    if os.path.isdir(out):
        shutil.rmtree(out)
    os.makedirs(os.path.join(out, "images"))
    written = []

    def write(relative, source=None, text=None):
        target = os.path.join(out, relative)
        os.makedirs(os.path.dirname(target), exist_ok=True)
        if text is not None:
            with open(target, "w", encoding="utf-8", newline="\n") as handle:
                handle.write(text)
        else:
            shutil.copyfile(source, target)
        written.append(relative)

    write("index.html", text=page)
    write("style.css", source=os.path.join(site, "style.css"))
    # Tell Pages to serve the files as they are, with no Jekyll pass.
    write(".nojekyll", text="")
    for name in sorted(os.listdir(images)):
        if name.endswith(".svg"):
            write("images/" + name, source=os.path.join(images, name))
    if os.path.isdir(media):
        for name in sorted(os.listdir(media)):
            if name.lower().endswith(MEDIA_TYPES):
                write("media/" + name, source=os.path.join(media, name))

    missing = [
        source for source in re.findall(r'(?:src|href)="((?:images|media)/[^"]+|style\.css)"', page)
        if not os.path.isfile(os.path.join(out, source))
    ]
    if missing:
        raise SystemExit("the page refers to files the build did not write: " + ", ".join(missing))
    return written


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--out", default=os.path.join(ROOT, "_site"),
                        help="directory to write the site into (replaced if it exists)")
    args = parser.parse_args(argv)
    for name in build(args.out):
        print(name)
    return 0


if __name__ == "__main__":
    sys.exit(main())
