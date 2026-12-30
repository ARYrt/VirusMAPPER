# PyInstaller spec for the portable bundle.
#
#     pyinstaller --clean --noconfirm packaging/virusmapper.spec
#
# One folder, not one file. A one-file build unpacks itself to a temporary
# directory on every launch, which for a tool that shells out to blastn and
# writes multi-megabyte outputs is slower and harder to explain than a folder
# the user can see. The folder also lets the reference database sit beside the
# program, which is what the walkthroughs tell people to do.
#
# The bundled BLAST+ binaries -- and on Windows the DLLs beside them -- come
# from packaging/vendor/<platform>/, written by packaging/fetch_blast.py. The
# entry point appends their folder to PATH, so a user who already has BLAST+
# installed is not overridden by surprise. See packaging/entrypoint.py.

import importlib.util
import os
import sys

ROOT = os.path.abspath(os.path.join(SPECPATH, os.pardir))  # noqa: F821

if sys.platform.startswith("win"):
    PLATFORM = "windows"
elif sys.platform == "darwin":
    PLATFORM = "macos-arm64" if os.uname().machine == "arm64" else "macos"
else:
    PLATFORM = "linux-arm64" if os.uname().machine == "aarch64" else "linux"

VENDOR = os.path.join(ROOT, "packaging", "vendor", PLATFORM)

binaries = []
if os.path.isdir(VENDOR):
    for name in sorted(os.listdir(VENDOR)):
        path = os.path.join(VENDOR, name)
        if os.path.isfile(path) and not name.endswith(".txt"):
            binaries.append((path, "blast"))

# Only what the program itself reads at run time goes inside the bundle. The
# test files and the documents are copied beside the executable after the
# build, at the bottom of this file, because they are for the user.
datas = []
if os.path.isdir(VENDOR):
    datas.append((os.path.join(VENDOR, "BLAST_VERSION.txt"), "blast"))

# The page the window shows, at the path virusmapper.gui.server looks for it.
datas.append((os.path.join(ROOT, "virusmapper", "gui", "web"), "virusmapper/gui/web"))

# Imported lazily by `virusmapper gui`, so the analysis does not see them.
hidden = ["virusmapper.app", "virusmapper.gui.window", "virusmapper.gui.server"]
# Optional, and only where it is installed when the bundle is built. Without
# it the window opens in Edge, Chrome or the default browser.
if importlib.util.find_spec("webview"):
    hidden.append("webview")

analysis = Analysis(  # noqa: F821
    [os.path.join(ROOT, "packaging", "entrypoint.py")],
    pathex=[ROOT],
    binaries=binaries,
    datas=datas,
    hiddenimports=hidden,
    # The window is a page, so no UI toolkit is collected, and the engine is
    # standard library only.
    excludes=["tkinter", "matplotlib", "seaborn", "numpy", "pandas", "PIL", "pytest"],
    noarchive=False,
)
pyz = PYZ(analysis.pure)  # noqa: F821

executable = EXE(  # noqa: F821
    pyz,
    analysis.scripts,
    [],
    exclude_binaries=True,
    name="virusmapper",
    console=True,
    # The program's own files stay in `_internal/`, PyInstaller's default.
    # Putting them beside the executable (contents_directory=".") was tried
    # and breaks on Linux and macOS: the executable is a file called
    # `virusmapper` and the package is also called `virusmapper`, and the
    # frozen importer then fails with "No module named 'virusmapper.cli'".
    # No code-signing certificate, by decision. See docs/walkthrough-*.md for
    # what each operating system shows the user as a result.
    codesign_identity=None,
    entitlements_file=None,
)

# The same program without a console, for the people who double-click. The entry
# point opens the window when it is started under this name. It is not called
# `VirusMAPPER`, which is the same file as `virusmapper` on Windows and macOS.
window = EXE(  # noqa: F821
    pyz,
    analysis.scripts,
    [],
    exclude_binaries=True,
    name="virusmapper-window",
    console=False,
    icon=os.path.join(ROOT, "packaging", "virusmapper.ico") if PLATFORM == "windows" else None,
    codesign_identity=None,
    entitlements_file=None,
)

collected = COLLECT(  # noqa: F821
    executable,
    window,
    analysis.binaries,
    analysis.datas,
    name="VirusMAPPER",
)

# The walkthroughs tell the user to type, from the unpacked folder,
#     virusmapper db index testdata/catalogue
# so `testdata/` and `docs/` have to sit beside the executable. PyInstaller 6
# puts bundled data under `_internal/`, one level down, where that command
# would not find it. They are copied to the top level here instead. A BLAST
# index built during development is left behind: an index is derived data and
# is rebuilt on the user's machine by the BLAST+ that will read it.
import shutil  # noqa: E402

for folder in ("testdata", "docs"):
    target = os.path.join(collected.name, folder)
    if os.path.isdir(target):
        shutil.rmtree(target)
    shutil.copytree(
        os.path.join(ROOT, folder), target,
        ignore=shutil.ignore_patterns("sequences.n??", "__pycache__"),
    )
# The licence travels with every copy, and the notice with it.
for document in ("README.md", "CHANGELOG.md", "LICENSE", "NOTICE"):
    shutil.copy(os.path.join(ROOT, document), os.path.join(collected.name, document))
# For a menu entry on Linux or macOS. Windows has the icon inside the .exe.
shutil.copy(os.path.join(ROOT, "virusmapper", "gui", "web", "icon.svg"),
            os.path.join(collected.name, "virusmapper.svg"))
