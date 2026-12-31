"""The file manager stays in its three folders and loses nothing."""

import json
import os
import shutil
import sys
import tempfile
import time
import unittest
from unittest import mock

from virusmapper.gui import runs
from virusmapper.gui.files import Files, Refused, check_name
from virusmapper.gui.library import Library
from virusmapper.gui.settings import Settings


class FilesTests(unittest.TestCase):
    def setUp(self):
        self.home = os.path.realpath(tempfile.mkdtemp(prefix="vm-files-"))
        self.addCleanup(shutil.rmtree, self.home, True)
        patch = mock.patch.dict(os.environ, VIRUSMAPPER_HOME=self.home,
                                VIRUSMAPPER_CACHE=os.path.join(self.home, "cache"))
        patch.start()
        self.addCleanup(patch.stop)
        self.library = Library()
        self.files = Files(self.library)
        self.write("outside.txt")

    def path(self, *parts):
        return os.path.join(self.home, *parts)

    def write(self, *parts, text="x"):
        os.makedirs(os.path.dirname(self.path(*parts)), exist_ok=True)
        with open(self.path(*parts), "w", encoding="utf-8") as handle:
            handle.write(text)

    def result(self, *parts, status="completed"):
        self.write("results", *parts, "run_manifest.json", text=json.dumps({"status": status}))
        self.write("results", *parts, "report.pdf")

    def names(self, place):
        return sorted(entry["name"] for entry in self.files.listing(place)["entries"])

    def refuses(self, call, *arguments):
        with self.assertRaises(Refused):
            call(*arguments)

    def test_no_path_leaves_the_three_folders(self):
        for place in ("", "bin", "cache", "window", "files/..", "files/../outside.txt",
                      "files/./x", "../outside.txt", "files/C:", "files/..\\outside.txt",
                      self.home, "/etc"):
            with self.subTest(place=place):
                self.assertRaises((Refused, ValueError), self.files.locate, place)

    def age(self, days, *parts):
        """Make every file of a result or a database look written ``days`` ago."""

        for folder, _inner, names in os.walk(self.path(*parts)):
            for name in names:
                os.utime(os.path.join(folder, name), (time.time() - days * 86400,) * 2)

    def test_only_old_results_and_unused_databases_are_offered(self):
        self.result("new")
        self.result("old")
        self.result("sorted", "older")
        for name in ("idle", "busy", "demo-potato"):
            self.write("databases", name, "catalogue.json",
                       text=json.dumps({"catalogue_id": name}))
            self.age(400, "databases", name)
        self.write("files", "reads.fastq")
        self.age(200, "results", "old")
        self.age(400, "results", "sorted", "older")
        self.age(900, "files")
        used = {"busy": time.time() - 86400}

        def offered(days):
            return sorted(one["place"] for one in self.files.old(days, used))

        self.assertEqual(offered(183), ["databases/idle", "results/old", "results/sorted/older"])
        self.assertEqual(offered(365), ["databases/idle", "results/sorted/older"])
        self.assertEqual(offered(730), [])
        self.files.restore(self.files.discard(offered(183)))
        self.assertEqual(offered(365), ["databases/idle", "results/sorted/older"])

    def test_a_result_with_one_new_file_is_not_old(self):
        self.result("read-again")
        self.age(400, "results", "read-again")
        self.write("results", "read-again", "report_light.pdf")
        self.assertEqual(self.files.old(183), [])

    @unittest.skipIf(sys.platform == "win32", "links need a privilege on Windows")
    def test_a_link_is_not_followed(self):
        self.files.root("files")
        os.symlink("/", self.path("files", "way-out"))
        self.assertEqual(self.names("files"), [])
        self.refuses(self.files.listing, "files/way-out")
        self.refuses(self.files.discard, ["files/way-out"])

    def test_names_work_on_every_system(self):
        for name in ("", " ", ".", "..", ".hidden", "a/b", "a\\b", "a:b", "CON", "nul.txt",
                     "ends.", "x" * 121, "a\nb"):
            with self.subTest(name=name):
                self.refuses(check_name, name)
        self.assertEqual(check_name(" Finca 7, 2026 "), "Finca 7, 2026")

    def test_nothing_is_written_over(self):
        self.write("files", "a", "reads.txt", text="first")
        self.write("files", "reads.txt", text="second")
        self.write("files", "other.txt")
        self.refuses(self.files.move, ["files/other.txt", "files/reads.txt"], "files/a")
        self.assertEqual(self.names("files"), ["a", "other.txt", "reads.txt"])
        self.refuses(self.files.rename, "files/other.txt", "reads.txt")
        self.refuses(self.files.create, "files", "a")
        with open(self.path("files", "a", "reads.txt")) as handle:
            self.assertEqual(handle.read(), "first")

    def test_a_result_moves_whole_and_stays_in_history(self):
        self.result("run-1")
        for change in (lambda: self.files.rename("results/run-1/report.pdf", "b.pdf"),
                       lambda: self.files.discard(["results/run-1/report.pdf"]),
                       lambda: self.files.create("results/run-1", "new"),
                       lambda: self.files.move(["results/run-1"], "files")):
            self.refuses(change)
        self.files.create("results", "Finca 7")
        self.files.move(["results/run-1"], "results/Finca 7")
        found = runs.history([self.path("results")])
        self.assertEqual([one["directory"] for one in found],
                         [self.path("results", "Finca 7", "run-1")])
        self.assertTrue(runs.inside(found[0]["directory"], [self.path("results")]))
        self.refuses(self.files.move, ["results/Finca 7"], "files")

    def test_a_running_analysis_is_left_alone(self):
        self.result("run-1", status="running")
        self.refuses(self.files.discard, ["results/run-1"])

    def test_a_folder_does_not_go_inside_itself(self):
        self.write("files", "a", "b", "x.txt")
        self.refuses(self.files.move, ["files/a"], "files/a/b")
        self.refuses(self.files.move, ["files/a"], "files/a")

    def test_the_list_of_databases_follows_a_move_the_bin_and_back(self):
        self.write("databases", "mine", "catalogue.json", text="{}")
        self.library._save([self.path("databases", "mine"), "/elsewhere"])
        self.files.create("databases", "old")
        self.files.move(["databases/mine"], "databases/old")
        moved = self.path("databases", "old", "mine")
        self.assertEqual(self.library._paths(), [moved, "/elsewhere"])
        made = self.files.discard(["databases/old"])
        self.assertEqual(self.library._paths(), ["/elsewhere"])
        with mock.patch.object(self.library, "add") as add:
            self.files.restore(made)
        add.assert_called_once_with(moved)

    def test_the_bin_keeps_everything_until_it_is_emptied_on_purpose(self):
        self.write("files", "a", "x.txt")
        made = self.files.discard(["files/a/x.txt"])
        os.rmdir(self.path("files", "a"))
        self.files.restore(made)
        self.assertEqual(self.names("files/a"), ["x.txt"])
        made = self.files.discard(["files/a/x.txt"])
        self.write("files", "a", "x.txt", text="newer")
        self.refuses(self.files.restore, made)
        for word in ("", "delete", None):
            self.refuses(self.files.empty, word)
        self.assertEqual(len(self.files.binned()["entries"]), 1)
        self.files.empty("DELETE")
        self.assertEqual(self.files.binned()["entries"], [])
        self.assertEqual(self.names("files/a"), ["x.txt"])

    def test_the_folders_of_the_program_stay(self):
        self.write("databases", "demo-potato", "catalogue.json", text="{}")
        for place in ("results", "databases", "databases/demo-potato"):
            self.refuses(self.files.discard, [place])


class SettingsTests(unittest.TestCase):
    def test_choices_are_kept_and_nothing_else_is(self):
        with tempfile.TemporaryDirectory() as home:
            settings = Settings(home)
            self.assertEqual(settings.read()["drag_rocket"], True)
            settings.change({"drag_rocket": False, "other": True})
            self.assertEqual(Settings(home).read(), {
                "welcomed": False, "drag_rocket": False, "drag_database": True})
            with open(settings.file, "w") as handle:
                handle.write("[")
            self.assertEqual(Settings(home).read()["drag_rocket"], True)


if __name__ == "__main__":
    unittest.main()
