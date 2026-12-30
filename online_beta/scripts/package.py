#!/usr/bin/env python3
"""Pack the two functions as zip files named after their content.

The API's zip holds the contents of api/ at its root, web/ as a folder, and
constraints.py copied from the engine, so the page cannot say anything about
results that the tool does not. Same input, same bytes, same name: a deployment
that changed nothing changes nothing in AWS.
"""

import hashlib
import io
import os
import sys
import zipfile

BETA = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REPO = os.path.dirname(BETA)


def tree(root, prefix=""):
    for directory, folders, names in os.walk(root):
        folders[:] = sorted(f for f in folders if f != "__pycache__" and not f.startswith("."))
        for name in sorted(names):
            if name.startswith(".") or name.endswith(".pyc"):
                continue
            path = os.path.join(directory, name)
            yield prefix + os.path.relpath(path, root).replace(os.sep, "/"), path


def pack(entries):
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w", zipfile.ZIP_DEFLATED) as archive:
        for name, path in sorted(entries):
            info = zipfile.ZipInfo(name, date_time=(2020, 1, 1, 0, 0, 0))
            info.external_attr = 0o644 << 16
            info.compress_type = zipfile.ZIP_DEFLATED
            with open(path, "rb") as handle:
                archive.writestr(info, handle.read())
    return buffer.getvalue()


def packages():
    constraints = os.path.join(REPO, "virusmapper", "core", "constraints.py")
    api = list(tree(os.path.join(BETA, "api")))
    if not any(name == "app.py" for name, _path in api):
        raise SystemExit("online_beta/api/app.py is missing")
    api += list(tree(os.path.join(BETA, "web"), "web/"))
    api.append(("constraints.py", constraints))
    return {"api": pack(api), "stop": pack(tree(os.path.join(BETA, "infra", "stop")))}


def main(out):
    for part, data in packages().items():
        name = "%s-%s.zip" % (part, hashlib.sha256(data).hexdigest()[:16])
        with open(os.path.join(out, name), "wb") as handle:
            handle.write(data)
        print("%s  %d bytes" % (name, len(data)))


if __name__ == "__main__":
    main(sys.argv[1])
