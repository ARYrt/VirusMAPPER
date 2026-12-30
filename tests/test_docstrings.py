"""Every function and class says in one plain line what it does.

The first line of a docstring is the brief a reader sees first: in an editor's
pop-up, in ``help()``, and when reading the file from the top. The rule is
small on purpose, so that it can be kept: there is a docstring, its first line
stands alone, it is short, and it ends like a sentence. Whether the line is
true and plain is for the person who writes it.
"""

import ast
import os
import unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PACKAGE = os.path.join(REPO, "virusmapper")

#: The first line of a docstring, without its indentation.
LONGEST = 96

#: Folders whose briefs are being written in another piece of work. Remove an
#: entry when its files are done; the test then holds them too.
NOT_YET = ("gui",)


def python_files():
    """Return every Python file of the package that the rule covers."""

    found = []
    for folder, folders, files in os.walk(PACKAGE):
        relative = os.path.relpath(folder, PACKAGE)
        if relative.split(os.sep)[0] in NOT_YET:
            folders[:] = []
            continue
        found.extend(os.path.join(folder, name) for name in sorted(files) if name.endswith(".py"))
    return sorted(found)


def complaints(path):
    """Return what is wrong with the docstrings of one file, as a list of lines."""

    with open(path, "r", encoding="utf-8") as handle:
        tree = ast.parse(handle.read())
    name = path[len(REPO) + 1:] if path.startswith(REPO + os.sep) else path
    found = []
    for node in ast.walk(tree):
        if not isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            continue
        where = "%s:%d %s" % (name, node.lineno, node.name)
        text = ast.get_docstring(node)
        if not text:
            found.append(where + " has no docstring")
            continue
        lines = text.strip().split("\n")
        first = lines[0].strip()
        if len(lines) > 1 and lines[1].strip():
            found.append(where + ": the first line does not stand alone")
        if len(first) > LONGEST:
            found.append(where + ": the first line has %d characters" % len(first))
        if not first.endswith((".", ":", "?")):
            found.append(where + ": the first line does not end like a sentence")
    return found


class EveryFunctionAndClassHasABrief(unittest.TestCase):
    def test_the_package_has_files_to_read(self):
        self.assertGreater(len(python_files()), 30)

    def test_every_function_and_class_starts_with_one_plain_line(self):
        found = []
        for path in python_files():
            found.extend(complaints(path))
        self.assertEqual(found, [], "\n" + "\n".join(found[:40]))

    def test_the_rule_sees_a_missing_and_a_long_brief(self):
        import tempfile

        source = (
            "def bare():\n    return 1\n\n"
            "def long():\n    \"\"\"%s.\"\"\"\n\n"
            "def two():\n    \"\"\"One line\n    runs on.\"\"\"\n\n"
            "class Fine:\n    \"\"\"A thing that is fine.\"\"\"\n"
        ) % ("x" * 120)
        with tempfile.TemporaryDirectory() as folder:
            path = os.path.join(folder, "sample.py")
            with open(path, "w", encoding="utf-8") as handle:
                handle.write(source)
            found = complaints(path)
        self.assertEqual(len(found), 4)
        self.assertTrue(any("bare has no docstring" in line for line in found))
        self.assertTrue(any("120" in line or "121" in line for line in found))
        self.assertFalse(any("Fine" in line for line in found))


if __name__ == "__main__":
    unittest.main()
