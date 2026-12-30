"""The few things that differ between Windows, macOS and Linux."""

import os
import platform
import shutil
import string
import subprocess


def reveal(folder):
    """Open a folder in Explorer, Finder or the Linux file manager."""

    system = platform.system()
    if system == "Windows":
        os.startfile(folder)  # noqa: S606 - a folder this program created
    elif system == "Darwin":
        subprocess.Popen(["open", folder])
    else:
        opener = shutil.which("xdg-open")
        if opener is None:
            raise RuntimeError("no file manager was found. The folder is " + folder)
        subprocess.Popen([opener, folder], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def places():
    """Shortcuts for the page's own file picker."""

    home = os.path.expanduser("~")
    found = [{"name": "Home", "path": home}]
    for name in ("Desktop", "Documents", "Downloads"):
        path = os.path.join(home, name)
        if os.path.isdir(path):
            found.append({"name": name, "path": path})
    if platform.system() == "Windows":
        for letter in string.ascii_uppercase:
            if os.path.isdir(letter + ":\\"):
                found.append({"name": letter + ":", "path": letter + ":\\"})
    else:
        for path in ("/Volumes", "/media/" + os.path.basename(home), "/mnt"):
            if os.path.isdir(path):
                found.append({"name": os.path.basename(path), "path": path})
    return found


def app_browser():
    """A browser that can show a page as a plain window, with no tabs or address bar."""

    system = platform.system()
    if system == "Windows":
        candidates = [
            os.path.join(os.environ.get(root, ""), *parts)
            for root in ("PROGRAMFILES", "PROGRAMFILES(X86)", "LOCALAPPDATA")
            for parts in (("Microsoft", "Edge", "Application", "msedge.exe"),
                          ("Google", "Chrome", "Application", "chrome.exe"))
        ]
    elif system == "Darwin":
        candidates = [
            "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
            "/Applications/Microsoft Edge.app/Contents/MacOS/Microsoft Edge",
        ]
    else:
        candidates = [
            shutil.which(name) or "" for name in (
                "google-chrome", "google-chrome-stable", "chromium", "chromium-browser",
                "microsoft-edge", "brave-browser")
        ]
    return next((path for path in candidates if path and os.path.isfile(path)), None)
