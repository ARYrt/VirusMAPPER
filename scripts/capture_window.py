#!/usr/bin/env python3
"""Photograph the real window, on this operating system, during a real run.

    python scripts/capture_window.py OUT_FOLDER [READS1 READS2]

Starts ``virusmapper gui``, opens its page in the browser window this system
would use, runs the bundled ``demo_positive`` sample and takes pictures of the
screen from start to end. ``frames.json`` says when each picture was taken and
when each step happened, and what system it was.

It runs on Windows, Linux and macOS in the "Window captures" workflow, which is
where the pictures of all three in the README come from. Needs BLAST+, Pillow,
Node with Playwright, and Edge or Chrome. On Linux run it under a display with a
window manager.
"""

import json
import os
import platform
import re
import subprocess
import sys
import tempfile
import threading
import time

from PIL import ImageGrab

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def serve(home):
    environment = dict(os.environ, VIRUSMAPPER_HOME=home)
    program = subprocess.Popen(
        [sys.executable, "-m", "virusmapper", "gui", "--mode", "serve"],
        cwd=ROOT, env=environment, stderr=subprocess.PIPE, text=True)
    for line in program.stderr:
        found = re.search(r"http://\S+", line)
        if found:
            return program, found.group(0)
    raise SystemExit("the window's server did not start")


def main(folder, *reads):
    os.makedirs(folder, exist_ok=True)
    channel = "msedge" if sys.platform == "win32" else "chrome"
    screen = ImageGrab.grab().size
    width, height = min(1120, screen[0] - 40), min(760, screen[1] - 90)

    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as home:
        program, address = serve(home)
        marks, frames = {}, []
        try:
            driver = subprocess.Popen(
                ["node", os.path.join("scripts", "capture_window.js"), address, channel,
                 str(width), str(height), *reads], cwd=ROOT, stdout=subprocess.PIPE, text=True)

            def listen():
                for line in driver.stdout:
                    marks[line.strip()] = time.monotonic()

            threading.Thread(target=listen, daemon=True).start()
            while driver.poll() is None:
                if marks:
                    now = time.monotonic()
                    name = "%04d.png" % len(frames)
                    ImageGrab.grab().convert("RGB").save(
                        os.path.join(folder, name), compress_level=1)
                    frames.append([name, now])
                time.sleep(0.03)
        finally:
            program.terminate()
            program.wait()

    with open(os.path.join(folder, "frames.json"), "w", encoding="utf-8") as handle:
        json.dump({"system": platform.platform(), "browser": channel, "screen": screen,
                   "window": [30, 40, width, height], "marks": marks, "frames": frames},
                  handle, indent=1)
    print("%d pictures, %s" % (len(frames), marks))
    return driver.returncode


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:]))
