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
# The bundled BLAST+ binaries come from packaging/vendor/<platform>/, written
# by packaging/fetch_blast.py. core.tools looks there before PATH, so a user
# who already has BLAST+ installed is not overridden by surprise -- see
# virusmapper/core/tools.py.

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

datas = [
    (os.path.join(ROOT, "testdata"), "testdata"),
    (os.path.join(ROOT, "docs"), "docs"),
    (os.path.join(ROOT, "README.md"), "."),
    (os.path.join(ROOT, "CHANGELOG.md"), "."),
]
if os.path.isdir(VENDOR):
    datas.append((os.path.join(VENDOR, "BLAST_VERSION.txt"), "blast"))

analysis = Analysis(  # noqa: F821
    [os.path.join(ROOT, "packaging", "entrypoint.py")],
    pathex=[ROOT],
    binaries=binaries,
    datas=datas,
    # tkinter is imported lazily by `virusmapper gui` and must be collected, but
    # matplotlib and seaborn are genuinely optional: the plots are skipped with
    # a flag when they are absent, and including them triples the bundle.
    hiddenimports=["tkinter", "tkinter.filedialog", "tkinter.messagebox"],
    excludes=["matplotlib", "seaborn", "numpy", "pandas", "PIL", "pytest"],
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
    # No code-signing certificate, by decision. See docs/walkthrough-*.md for
    # what each operating system shows the user as a result.
    codesign_identity=None,
    entitlements_file=None,
)

COLLECT(  # noqa: F821
    executable,
    analysis.binaries,
    analysis.datas,
    name="VirusMAPPER",
)
