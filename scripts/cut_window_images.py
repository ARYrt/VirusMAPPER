#!/usr/bin/env python3
"""Cut the captures of the window down to the pictures the documents show.

    python scripts/cut_window_images.py CAPTURES

CAPTURES holds the folders Windows, Linux and macOS written by
``scripts/capture_window.py``, and ``crop.json`` with the window's edges in
each. Writes ``interface-<system>.png`` and ``interface-running.gif`` and
``first-run.gif`` in ``docs/images/window/``. Pixels are cropped, never redrawn. Needs Pillow.
"""

import json
import os
import sys

from PIL import Image

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MEDIA = os.path.join(ROOT, "docs", "images", "window")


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

    for system in ("Windows", "Linux", "macOS"):
        if not os.path.isdir(os.path.join(captures, system)):
            continue
        data = load(captures, system)
        name = next(n for n, t in data["frames"] if t > data["marks"]["result"] + 1)
        picture(system, name).save(
            os.path.join(MEDIA, "interface-%s.png" % system.lower()), optimize=True)

    def animate(output, begin, end, step, still=1500):
        """One stretch of the Linux run, at its real speed."""

        data = load(captures, "Linux")
        begin, end = begin(data["marks"]), end(data["marks"])
        shown, last = [], 0.0
        for name, at in data["frames"]:
            if begin < at < end and at - last > step:
                shown.append((name, at))
                last = at
        frames = [picture("Linux", name).resize((800, 560), Image.LANCZOS) for name, _ in shown]
        # One palette for all of them, or the colours shimmer between frames.
        # The animation is counted several times over, so that the small warm
        # colours of a face survive in a picture that is mostly blue.
        running = next(i for i, (_, t) in enumerate(shown) if t > data["marks"]["running"] + .5)
        middle = frames[running]
        scene = middle.crop((390, 90, 530, 310)).resize((480, 800), Image.NEAREST)
        # So is the little green there is: the icon, and the rocket as it lifts.
        icon = middle.crop((8, 14, 40, 46)).resize((400, 400), Image.NEAREST)
        lift = max((i for i, (_, t) in enumerate(shown) if t < data["marks"]["running"] - .7),
                   default=0)
        rocket = frames[lift].crop((0, 160, 160, 480)).resize((240, 480), Image.NEAREST)
        sample = Image.new("RGB", (1680, 800), middle.getpixel((300, 480)))
        sample.paste(middle, (0, 0))
        sample.paste(scene, (800, 0))
        sample.paste(icon, (1280, 0))
        sample.paste(rocket, (1360, 320))
        palette = sample.quantize(255, dither=Image.Dither.NONE)
        frames = [f.quantize(palette=palette, dither=Image.Dither.NONE) for f in frames]
        times = [t for _, t in shown]
        lengths = [max(20, int(1000 * (b - a))) for a, b in zip(times, times[1:])] + [still]
        frames[0].save(os.path.join(MEDIA, output), save_all=True, append_images=frames[1:],
                       duration=lengths, loop=0, optimize=True)

    animate("interface-running.gif", lambda m: m["running"], lambda m: m["result"] + 1.5, 0.07)
    # The README's first steps: the sample, the rocket, the result.
    animate("first-run.gif", lambda m: m["new"], lambda m: m["result"] + 1.5, 0.07, 3500)


if __name__ == "__main__":
    main(sys.argv[1])
