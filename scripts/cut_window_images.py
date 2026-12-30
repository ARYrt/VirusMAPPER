#!/usr/bin/env python3
"""Cut the captures of the window down to the pictures the documents show.

    python scripts/cut_window_images.py CAPTURES

CAPTURES holds the folders Windows, Linux and macOS written by
``scripts/capture_window.py``, and ``crop.json`` with the window's edges in
each. Writes ``interface-<system>.png`` and ``interface-running.gif`` in
``site/media/``. Pixels are cropped, never redrawn. Needs Pillow.
"""

import json
import os
import sys

from PIL import Image

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MEDIA = os.path.join(ROOT, "site", "media")


def load(captures, system):
    with open(os.path.join(captures, system, "frames.json"), encoding="utf-8") as handle:
        return json.load(handle)


def main(captures):
    with open(os.path.join(captures, "crop.json"), encoding="utf-8") as handle:
        crops = json.load(handle)

    def picture(system, name):
        x, y, width, height = crops[system]
        return Image.open(os.path.join(captures, system, name)).convert("RGB").crop(
            (x, y, x + width, y + height))

    for system in crops:
        if not os.path.isdir(os.path.join(captures, system)):
            continue
        data = load(captures, system)
        name = next(n for n, t in data["frames"] if t > data["marks"]["result"] + 1)
        picture(system, name).save(
            os.path.join(MEDIA, "interface-%s.png" % system.lower()), optimize=True)

    data = load(captures, "Linux")
    marks = data["marks"]
    shown, last = [], 0.0
    for name, at in data["frames"]:
        if marks["running"] < at < marks["result"] + 1.5 and at - last > 0.07:
            shown.append((name, at))
            last = at
    frames = [picture("Linux", name).resize((800, 560), Image.LANCZOS) for name, _ in shown]
    # One palette for all of them, or the colours shimmer between frames. The
    # animation is counted several times over, so that the small warm colours of
    # a face survive in a picture that is mostly blue.
    middle = frames[len(frames) // 4]
    scene = middle.crop((400, 110, 520, 310)).resize((480, 800), Image.NEAREST)
    sample = Image.new("RGB", (1280, 800), middle.getpixel((300, 480)))
    sample.paste(middle, (0, 0))
    sample.paste(scene, (800, 0))
    palette = sample.quantize(255, dither=Image.Dither.NONE)
    frames = [f.quantize(palette=palette, dither=Image.Dither.NONE) for f in frames]
    times = [t for _, t in shown]
    lengths = [max(20, int(1000 * (b - a))) for a, b in zip(times, times[1:])] + [1500]
    frames[0].save(os.path.join(MEDIA, "interface-running.gif"), save_all=True,
                   append_images=frames[1:], duration=lengths, loop=0, optimize=True)


if __name__ == "__main__":
    main(sys.argv[1])
