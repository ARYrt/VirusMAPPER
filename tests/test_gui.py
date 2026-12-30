"""The optional window: which database it searches, and what it shows.

Two things went wrong in the first version of the window and both are pinned
here. It searched one fixed database -- the thesis version's two-record
demonstration set, 360 bases each -- with no way to choose another. And for a
sample below the species demarcation it said "1 virus(es) reported" and showed
neither the identity nor the flag, which is the one case where the reader most
needs them.

The settings and wording tests need nothing. The window test needs tkinter, a
display and BLAST+, and skips without any of them.
"""

import json
import os
import shutil
import sys
import tempfile
import unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)

from virusmapper import guiconfig  # noqa: E402
from virusmapper.core import plots, report, tools  # noqa: E402

DEMO = os.path.join(REPO, "testdata", "catalogue")
READS = os.path.join(REPO, "testdata", "reads")


def record(call="detected", identity=97.0, below=False, name="Potato virus Y",
           genus="Potyvirus"):
    return {
        "reference": "NC_001616.1",
        "taxonomy": {"name": name, "genus": genus},
        "call": call,
        "reads": {"total": 2400, "rpm": 500000.0},
        "coverage": {"breadth_fraction": 0.99},
        "identity": {"mean_percent": identity, "below_species_demarcation": below},
        "confidence_percent": 100.0,
    }


class DatabaseChoiceTests(unittest.TestCase):
    def setUp(self):
        self.work = tempfile.mkdtemp(prefix="vm-gui-")
        self.settings_path = os.path.join(self.work, "home", "gui.json")

    def settings(self, **extra):
        return guiconfig.GuiSettings(
            install_root=REPO, settings_path=self.settings_path, **extra)

    def test_the_default_is_the_demo_catalogue_and_it_is_labelled_as_one(self):
        settings = self.settings()
        self.assertEqual(os.path.abspath(settings.database), os.path.abspath(DEMO))
        self.assertIn("5 references", settings.choice.label())
        self.assertIn("demo", settings.choice.label())
        self.assertIn("Not a screening database", settings.choice.warning())

    def test_the_thesis_demonstration_set_is_never_the_default(self):
        """The 720-base database the window used to search without saying so."""

        settings = self.settings()
        self.assertNotIn("Databases", settings.database)
        self.assertNotIn("viral_refseqs", settings.database)
        self.assertFalse(hasattr(guiconfig, "LEGACY_DATABASE"))

    def test_with_no_catalogue_anywhere_nothing_is_chosen(self):
        settings = guiconfig.GuiSettings(
            install_root=self.work, settings_path=self.settings_path)
        self.assertIsNone(settings.choice)
        self.assertIsNone(settings.database)

    def test_a_chosen_catalogue_is_used_and_remembered(self):
        mine = os.path.join(self.work, "my-viruses")
        shutil.copytree(DEMO, mine, ignore=shutil.ignore_patterns("sequences.n*"))
        with open(os.path.join(mine, "catalogue.json"), encoding="utf-8") as handle:
            document = json.load(handle)
        document["catalogue_id"] = "potato-colombia-2026"
        document["catalogue_class"] = "custom"
        document.pop("catalogue_class_description", None)
        with open(os.path.join(mine, "catalogue.json"), "w", encoding="utf-8") as handle:
            json.dump(document, handle)

        settings = self.settings()
        choice = settings.choose(mine)
        self.assertEqual(choice.catalogue_id, "potato-colombia-2026")
        self.assertIsNone(choice.warning())
        self.assertEqual(os.path.abspath(settings.database), os.path.abspath(mine))

        again = self.settings()
        self.assertEqual(os.path.abspath(again.database), os.path.abspath(mine))

    def test_a_remembered_catalogue_that_has_gone_falls_back_to_the_demo(self):
        os.makedirs(os.path.dirname(self.settings_path))
        with open(self.settings_path, "w", encoding="utf-8") as handle:
            json.dump({"database": os.path.join(self.work, "deleted")}, handle)
        self.assertEqual(
            os.path.abspath(self.settings().database), os.path.abspath(DEMO))

    def test_a_folder_that_is_not_a_catalogue_is_refused_with_advice(self):
        empty = os.path.join(self.work, "empty")
        os.makedirs(empty)
        settings = self.settings()
        with self.assertRaises(FileNotFoundError) as caught:
            settings.choose(empty)
        message = str(caught.exception)
        self.assertIn("virusmapper db build", message)
        self.assertIn("virusmapper db import", message)
        # A refused choice leaves the previous one in place.
        self.assertEqual(os.path.abspath(settings.database), os.path.abspath(DEMO))

    def test_choosing_the_catalogue_json_itself_works_too(self):
        settings = self.settings()
        choice = settings.choose(os.path.join(DEMO, "catalogue.json"))
        self.assertEqual(os.path.abspath(choice.path), os.path.abspath(DEMO))


class StatusLineTests(unittest.TestCase):
    def test_a_record_below_the_species_demarcation_is_counted_on_the_line(self):
        payload = {"viruses": [record("weak", 86.2, below=True)], "flags": [
            {"flag": "ref_below_species_demarcation", "severity": "warn", "count": 1,
             "description": ""}]}
        line = report.status_line(payload)
        self.assertIn("1 weak", line)
        self.assertIn("1 below the species demarcation", line)
        self.assertIn("genus-level evidence only", line)
        self.assertIn("1 QC warning", line)

    def test_the_line_never_says_virus_or_infected(self):
        for payload in (
            {"viruses": [record()], "flags": []},
            {"viruses": [record("weak", 86.2, below=True)], "flags": []},
            {"viruses": [], "flags": []},
        ):
            line = report.status_line(payload).lower()
            self.assertNotIn("virus(es)", line)
            self.assertNotIn("infect", line)
            self.assertNotIn("positive", line)

    def test_an_empty_result_is_about_the_catalogue_not_the_sample(self):
        self.assertIn("in this catalogue",
                      report.status_line({"viruses": [], "flags": []}))

    def test_the_note_is_the_same_sentence_the_text_report_prints(self):
        divergent = record("weak", 86.2, below=True)
        note = report.below_demarcation_note(divergent)
        self.assertIn("NOT of Potato virus Y", note)
        self.assertIn("genus Potyvirus", note)
        rendered = report.render_text_report(
            {"run": {}, "catalogue": {}, "flags": [], "viruses": [divergent]})
        self.assertIn(note, rendered)
        self.assertIsNone(report.below_demarcation_note(record()))


class FigureTitleTests(unittest.TestCase):
    """A figure is the output most likely to be pasted somewhere on its own."""

    def test_the_title_carries_call_identity_and_score_together(self):
        title = plots.title_for(record("detected", 97.2))
        self.assertIn("Closest reference", title)
        self.assertIn("call detected", title)
        self.assertIn("identity 97.2%", title)
        self.assertIn("read-distribution score", title)
        self.assertNotIn("confidence", title.lower())

    def test_a_divergent_record_says_so_on_the_figure(self):
        title = plots.title_for(record("weak", 86.2, below=True))
        self.assertIn("below the species demarcation", title)
        self.assertIn("genus-level evidence only", title)


def tk_root():
    """A Tk root, or ``None`` when there is no tkinter or no display."""

    try:
        import tkinter
    except ImportError:
        return None
    try:
        return tkinter.Tk()
    except tkinter.TclError:
        return None


@unittest.skipUnless(tools.find("blastn").available and tools.find("makeblastdb").available,
                     "BLAST+ is not installed")
class WindowTests(unittest.TestCase):
    """The window itself, driven without a person. Skips with no display."""

    def setUp(self):
        self.root = tk_root()
        if self.root is None:
            self.skipTest("no tkinter or no display")
        self.work = tempfile.mkdtemp(prefix="vm-window-")
        self.addCleanup(self._close)

        from virusmapper.ui import VirusMapperUI

        self.settings = guiconfig.GuiSettings(
            install_root=REPO, output_root=os.path.join(self.work, "out"),
            settings_path=os.path.join(self.work, "home", "gui.json"))
        self.ui = VirusMapperUI(self.root, self.settings)
        self.root.update()

    def _close(self):
        try:
            if getattr(self, "ui", None) is not None:
                self.ui.stop()
            self.root.destroy()
        except Exception:  # noqa: BLE001 - already gone is fine
            pass

    def run_sample(self, name):
        from virusmapper.core import pipeline

        result = pipeline.run(
            r1=os.path.join(READS, "demo_%s_R1.fastq.gz" % name),
            r2=os.path.join(READS, "demo_%s_R2.fastq.gz" % name),
            database=self.settings.database, output_root=self.settings.output_root,
            interface="gui")
        self.ui._on_done(result)
        self.root.update()
        return self.ui.report_window.widget.get("1.0", "end")

    def test_a_run_started_from_the_window_finishes_and_opens_the_report(self):
        """Through the button and the worker thread, not by calling the engine."""

        import time

        self.ui.read_count.set(2)
        self.ui.select_layout(2)
        self.ui.route_file1 = os.path.join(READS, "demo_divergent_R1.fastq.gz")
        self.ui.route_file2 = os.path.join(READS, "demo_divergent_R2.fastq.gz")
        self.ui.process()
        deadline = time.time() + 120
        while self.ui.report_window is None and time.time() < deadline:
            self.root.update()
            time.sleep(0.05)
        self.assertIsNotNone(self.ui.report_window, self.ui.workflow.error)
        self.assertIn("NOT of Potato virus Y", self.ui.report_window.text)
        self.assertEqual(str(self.ui.btn_3.cget("state")), "normal")

    def test_the_database_is_on_the_window_before_a_run(self):
        self.assertIn("virusmapper-demo", self.ui.lbl_db.cget("text"))
        self.assertIn("5 references", self.ui.lbl_db.cget("text"))
        self.assertIn("Not a screening database", self.ui.lbl_db_note.cget("text"))
        self.assertIn("EPPO PM 7/151", self.ui.lbl_notice.cget("text"))

    def test_the_divergent_sample_shows_its_warning_identity_and_flag(self):
        """The regression: this used to read "1 virus(es) reported"."""

        text = self.run_sample("divergent")
        status = self.ui.statusbar.cget("text")
        self.assertIn("1 weak", status)
        self.assertIn("below the species demarcation", status)
        self.assertNotIn("virus(es)", status)
        self.assertIn("NOT of Potato virus Y", text)
        self.assertIn("IDENT", text)
        self.assertIn("86.", text)
        self.assertIn("ref_below_species_demarcation", text)
        self.assertIn("EPPO PM 7/151", text)

    def test_the_window_shows_the_report_the_command_line_prints(self):
        text = self.run_sample("positive")
        self.assertEqual(
            text.rstrip("\n"),
            report.render_text_report(self.ui.report_window.result.payload).rstrip("\n"))
        self.assertIn("2 detected", self.ui.statusbar.cget("text"))

    def test_an_empty_result_is_not_presented_as_a_clean_sample(self):
        text = self.run_sample("negative")
        self.assertIn("not evidence that the sample is free of viruses", text)
        self.assertIn("in this catalogue", self.ui.statusbar.cget("text"))


if __name__ == "__main__":
    unittest.main()
