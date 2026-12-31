"""A bug report carries the version and the system, and no name of a file."""

import contextlib
import io
import unittest
from urllib.parse import parse_qs, urlsplit

from virusmapper import __version__, cli
from virusmapper.core import bugreport


class BugReportTests(unittest.TestCase):
    def test_folders_and_files_are_left_out(self):
        for text in (
            "cannot read /home/ana maria/finca 7/papa_R1.fastq.gz",
            "cannot read 'C:\\Users\\Ana Maria\\papa finca7.fastq'",
            "cannot read C:/Users/Ana/papa-finca7.fq",
            "papa-finca7_R1.fastq.gz is empty",
            "no index at \\\\server\\finca7\\papa",
            "~/finca7/papa is missing",
        ):
            with self.subTest(text=text):
                clean = bugreport.without_names(text)
                self.assertNotIn("finca", clean)
                self.assertNotIn("papa", clean)
                self.assertRegex(clean, r"\[(path|file)\]")

    def test_a_plain_message_is_kept(self):
        text = "blastn ended with code 2 and/or no output"
        self.assertEqual(bugreport.without_names(text), text)

    def test_the_place_in_the_program_is_kept_without_its_folder(self):
        detail = 'File "/home/ana/virusmapper/core/blast.py", line 12, in search\n  run(x)'
        text = bugreport.facts(error="it stopped", detail=detail)
        self.assertIn("at core/blast.py:12, search", text)
        self.assertNotIn("ana", text)
        self.assertIn(__version__, text)

    def test_the_addresses_go_where_they_say(self):
        mail = urlsplit(bugreport.address("email", "one & two\nthree"))
        self.assertEqual((mail.scheme, mail.path), ("mailto", bugreport.EMAIL))
        self.assertEqual(parse_qs(mail.query)["body"], ["one & two\r\nthree"])
        issue = bugreport.address("github", "x" * 9000)
        self.assertTrue(issue.startswith(bugreport.ISSUES + "?"))
        self.assertLess(len(issue), 2000)
        with self.assertRaises(ValueError):
            bugreport.address("https://x.example", "text")

    def test_the_command_prints_it_and_sends_nothing(self):
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            self.assertEqual(cli.main(["bug"]), 0)
        self.assertIn("What happened:", out.getvalue())
        self.assertIn("Nothing has been sent", out.getvalue())
