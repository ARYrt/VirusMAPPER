"""Disk space: VirusMAPPER's own folders, each file once, and nothing else."""

import contextlib
import io
import json
import os
import shutil
import tempfile
import unittest
from unittest import mock

from virusmapper import cli
from virusmapper.core import storage


class StorageTests(unittest.TestCase):
    def setUp(self):
        self.work = tempfile.mkdtemp(prefix="vm-storage-")
        self.addCleanup(shutil.rmtree, self.work, True)
        self.home = os.path.join(self.work, "home")
        self.program = os.path.join(self.work, "program")
        for patch in (
            mock.patch.dict(os.environ, VIRUSMAPPER_HOME=self.home,
                            VIRUSMAPPER_CACHE=os.path.join(self.home, "cache")),
            mock.patch.object(storage, "program_root", lambda: self.program),
        ):
            patch.start()
            self.addCleanup(patch.stop)

    def write(self, size, *parts):
        path = os.path.join(self.work, *parts)
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "wb") as handle:
            handle.write(b"x" * size)

    def test_each_file_is_counted_once_under_its_own_kind(self):
        self.write(10, "home", "results", "run", "report.pdf")
        self.write(200, "home", "databases", "mine", "sequences.fasta")
        self.write(30, "home", "databases", "mine", "sequences.nsq")
        self.write(4, "home", "cache", "x")
        self.write(4000, "program", "blast", "blastn")
        self.write(500, "program", "testdata", "r1.fastq.gz")
        self.write(99999, "elsewhere", "reads.fastq")
        measured = storage.measure()
        self.assertEqual(
            {entry["kind"]: entry["bytes"] for entry in measured["kinds"]},
            {"results": 10, "databases": 230, "files": 0,
             "bin": 0, "blast": 4000, "program": 500, "other": 4})
        self.assertEqual(measured["total_bytes"], 4744)
        self.assertEqual(measured["sequence_bytes"], 700)
        self.assertGreater(measured["free_bytes"], 0)

    def test_a_first_start_with_no_folders_measures_nothing(self):
        self.assertEqual(storage.measure()["total_bytes"], 0)

    def test_the_command_prints_it(self):
        self.write(1530000, "home", "results", "a")
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            self.assertEqual(cli.main(["storage"]), 0)
        self.assertIn("1.5 MB", out.getvalue())
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            self.assertEqual(cli.main(["storage", "--json"]), 0)
        self.assertEqual(json.loads(out.getvalue())["total_bytes"], 1530000)


if __name__ == "__main__":
    unittest.main()
