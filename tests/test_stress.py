"""The stress set is what its truth file says it is, and claims nothing more.

``virusmapper.simulate.stress`` writes a large synthetic read set for timing a
run on the user's own computer. These tests make small ones, a few megabytes,
and check them against their truth files: the sizes, the counts, the shape of
every record, where each read was cut from, and that the set can be refused,
stopped and repeated.

None of these need BLAST+.
"""

import collections
import hashlib
import json
import os
import re
import shutil
import sys
import tempfile
import unittest
from unittest import mock

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)

from tests.test_constraints import claims_in  # noqa: E402
from virusmapper.core import constraints, seqio  # noqa: E402
from virusmapper.core.catalogue import Catalogue  # noqa: E402
from virusmapper.simulate import stress  # noqa: E402
from virusmapper.simulate.insert_model import DEFAULT_INSERT_LENGTHS  # noqa: E402

CATALOGUE = os.path.join(REPO, "testdata", "catalogue")
SMALL = {"size_gb": 0.003, "virus_only_gb": 0.001, "background_mb": 0.2}
FASTQ_ROLES = ("mixed_r1", "mixed_r2", "virus_only_r1", "virus_only_r2")
SETS = ("mixed", "virus_only")

ROOT = None
RUNS = {}


def setUpModule():
    """Three small sets, shared by the tests that only read them."""

    global ROOT
    ROOT = tempfile.mkdtemp(prefix="virusmapper-stress-")
    for name, seed in (("first", 2026), ("again", 2026), ("other", 7)):
        RUNS[name] = stress.generate(os.path.join(ROOT, name), CATALOGUE, seed=seed, **SMALL)


def tearDownModule():
    shutil.rmtree(ROOT, ignore_errors=True)


def digest(path):
    with open(path, "rb") as handle:
        return hashlib.sha256(handle.read()).hexdigest()


def records(path):
    """Each record as its four lines. Fails on a file that is not whole records."""

    with open(path, "rb") as handle:
        lines = handle.read().split(b"\n")
    if lines.pop() != b"" or len(lines) % 4:
        raise AssertionError(path + " is not a whole number of four-line records")
    return [tuple(lines[at:at + 4]) for at in range(0, len(lines), 4)]


def source_code(header):
    """The source a read name states: ``000`` is the background."""

    return header.split(b" ")[0].rsplit(b":", 1)[1].decode("ascii")


def background_of(run):
    names = dict(seqio.read_fasta(run["files"]["background_fasta"]))
    return next(iter(names.values()))


class StressDirectory(unittest.TestCase):
    """A fresh folder for a test that generates a set of its own."""

    def setUp(self):
        self.out = tempfile.mkdtemp(prefix="virusmapper-stress-one-")
        self.addCleanup(shutil.rmtree, self.out, True)

    def generate(self, **arguments):
        for name, value in SMALL.items():
            arguments.setdefault(name, value)
        return stress.generate(self.out, CATALOGUE, **arguments)


class DeterminismTests(unittest.TestCase):
    def test_the_same_arguments_give_byte_identical_files(self):
        for name in stress.FILE_NAMES.values():
            with self.subTest(file=name):
                self.assertEqual(
                    digest(os.path.join(ROOT, "first", name)),
                    digest(os.path.join(ROOT, "again", name)),
                )

    def test_another_seed_gives_other_files(self):
        for name in stress.FILE_NAMES.values():
            with self.subTest(file=name):
                self.assertNotEqual(
                    digest(os.path.join(ROOT, "first", name)),
                    digest(os.path.join(ROOT, "other", name)),
                )

    def test_the_mixed_set_does_not_change_with_the_virus_only_set(self):
        """Each job draws from its own stream, so one size does not move the other."""

        out = tempfile.mkdtemp(prefix="virusmapper-stress-one-")
        self.addCleanup(shutil.rmtree, out, True)
        run = stress.generate(out, CATALOGUE, size_gb=0.003, virus_only_gb=0,
                              background_mb=0.2)
        for role in ("mixed_r1", "mixed_r2", "background_fasta"):
            self.assertEqual(digest(run["files"][role]), digest(RUNS["first"]["files"][role]))


class SizeTests(unittest.TestCase):
    def test_each_set_is_within_one_percent_of_the_size_asked_for(self):
        files = RUNS["first"]["files"]
        for name, asked in (("mixed", SMALL["size_gb"]), ("virus_only", SMALL["virus_only_gb"])):
            written = sum(os.path.getsize(files["%s_r%d" % (name, mate)]) for mate in (1, 2))
            self.assertAlmostEqual(written, asked * 1e9, delta=0.01 * asked * 1e9)

    def test_the_truth_file_gives_the_bytes_of_every_file(self):
        run = RUNS["first"]
        for role, path in run["files"].items():
            if role != "truth":
                self.assertEqual(run["bytes"][stress.FILE_NAMES[role]], os.path.getsize(path))
        for name in SETS:
            for mate in ("r1", "r2"):
                self.assertEqual(
                    run["bytes"][run["sets"][name][mate]],
                    run["sets"][name]["pairs"] * run["record_bytes"],
                )


class RecordTests(unittest.TestCase):
    def test_every_record_is_four_lines_with_bases_and_qualities_of_read_length(self):
        run = RUNS["first"]
        length = run["parameters"]["read_length"]
        self.assertEqual(length, 101)
        for role in FASTQ_ROLES:
            for header, bases, plus, quality in records(run["files"][role]):
                self.assertTrue(header.startswith(b"@VMSTRESS:"), header)
                self.assertEqual(plus, b"+")
                self.assertEqual(len(bases), length)
                self.assertEqual(len(quality), length)
                self.assertFalse(bases.strip(b"ACGT"), bases)
                self.assertTrue(all(33 <= symbol <= 73 for symbol in quality), quality)
                self.assertEqual(len(header) + 2 * length + 5, run["record_bytes"])

    def test_the_two_mates_have_equal_counts_that_match_the_truth_file(self):
        run = RUNS["first"]
        for name in SETS:
            first = records(run["files"][name + "_r1"])
            second = records(run["files"][name + "_r2"])
            self.assertEqual(len(first), len(second))
            self.assertEqual(len(first), run["sets"][name]["pairs"])
            self.assertGreater(len(first), 1000)

    def test_mates_share_a_name_and_no_name_is_used_twice(self):
        run = RUNS["first"]
        for name in SETS:
            first = [record[0] for record in records(run["files"][name + "_r1"])]
            second = [record[0] for record in records(run["files"][name + "_r2"])]
            self.assertEqual(len(set(first)), len(first))
            for one, two in zip(first, second):
                self.assertEqual(one.split(b" ")[0], two.split(b" ")[0])
                self.assertTrue(one.endswith(b" 1:N:0:SYNTH"), one)
                self.assertTrue(two.endswith(b" 2:N:0:SYNTH"), two)

    def test_a_read_length_other_than_the_default_is_kept(self):
        out = tempfile.mkdtemp(prefix="virusmapper-stress-one-")
        self.addCleanup(shutil.rmtree, out, True)
        run = stress.generate(out, CATALOGUE, size_gb=0.001, virus_only_gb=0.0005,
                              background_mb=0.05, read_length=76)
        for role in FASTQ_ROLES:
            for _header, bases, _plus, quality in records(run["files"][role]):
                self.assertEqual((len(bases), len(quality)), (76, 76))


class TruthTests(unittest.TestCase):
    def test_the_counts_per_source_add_up(self):
        for run in RUNS.values():
            for name in SETS:
                counts = run["sets"][name]
                by_accession = sum(counts["pairs_by_accession"].values())
                self.assertEqual(by_accession, counts["virus_pairs"])
                self.assertEqual(counts["background_pairs"] + by_accession, counts["pairs"])

    def test_the_mixed_set_has_the_share_of_virus_pairs_asked_for(self):
        counts = RUNS["first"]["sets"]["mixed"]
        self.assertEqual(counts["virus_pairs"], round(0.02 * counts["pairs"]))
        self.assertGreater(counts["background_pairs"], counts["virus_pairs"])

    def test_the_read_names_agree_with_the_counts(self):
        run = RUNS["first"]
        codes = {entry["code"]: entry.get("accession", "background") for entry in run["sources"]}
        self.assertEqual(codes["000"], "background")
        for name in SETS:
            counts = run["sets"][name]
            for mate in ("_r1", "_r2"):
                seen = collections.Counter(
                    codes[source_code(record[0])] for record in records(run["files"][name + mate])
                )
                self.assertEqual(seen.pop("background", 0), counts["background_pairs"])
                expected = {key: n for key, n in counts["pairs_by_accession"].items() if n}
                self.assertEqual(dict(seen), expected)

    def test_every_genome_of_the_catalogue_is_a_source(self):
        run = RUNS["first"]
        accessions = sorted(reference.accession for reference in Catalogue.load(CATALOGUE))
        self.assertEqual(len(accessions), 5)
        for name in SETS:
            self.assertEqual(sorted(run["sets"][name]["pairs_by_accession"]), accessions)
        self.assertTrue(all(run["sets"]["virus_only"]["pairs_by_accession"].values()))
        self.assertEqual(run["catalogue"]["genomes_skipped"], [])

    def test_the_virus_only_set_has_no_background_pairs(self):
        run = RUNS["first"]
        counts = run["sets"]["virus_only"]
        self.assertEqual(counts["background_pairs"], 0)
        self.assertEqual(counts["virus_pairs"], counts["pairs"])
        for mate in ("virus_only_r1", "virus_only_r2"):
            for record in records(run["files"][mate]):
                self.assertNotEqual(source_code(record[0]), "000")

    def test_virus_pairs_are_among_the_background_pairs_not_after_them(self):
        run = RUNS["first"]
        codes = [source_code(record[0]) for record in records(run["files"]["mixed_r1"])]
        quarter = len(codes) // 4
        for part in range(4):
            in_part = codes[part * quarter:(part + 1) * quarter]
            self.assertTrue(any(code != "000" for code in in_part))
            self.assertIn("000", in_part)
        virus = [at for at, code in enumerate(codes) if code != "000"]
        gaps = {later - earlier for earlier, later in zip(virus, virus[1:])}
        self.assertGreater(len(gaps), 10, "placed at random, not at a fixed step")

    def test_the_truth_file_holds_every_parameter_and_the_seed(self):
        run = RUNS["other"]
        self.assertEqual(run["seed"], 7)
        self.assertEqual(
            run["parameters"],
            {
                "catalogue": CATALOGUE, "size_gb": 0.003, "virus_only_gb": 0.001, "seed": 7,
                "virus_share": 0.02, "identity": 97, "background_mb": 0.2, "read_length": 101,
                "error_rate": 0.002,
            },
        )

    def test_what_is_returned_is_the_truth_file_with_the_paths_added(self):
        run = RUNS["first"]
        with open(run["files"]["truth"], encoding="utf-8") as handle:
            on_disk = json.load(handle)
        returned = dict(run)
        files = returned.pop("files")
        self.assertEqual(returned, on_disk)
        self.assertEqual(sorted(files), sorted(stress.FILE_NAMES))
        for role, path in files.items():
            self.assertTrue(os.path.isabs(path))
            self.assertEqual(path, os.path.join(ROOT, "first", stress.FILE_NAMES[role]))
            self.assertTrue(os.path.isfile(path))


class ClaimTests(unittest.TestCase):
    """Synthetic reads timed on one computer: the files say so and say no more."""

    def test_the_note_says_the_data_are_synthetic_and_what_they_measure(self):
        note = RUNS["first"]["note"]
        self.assertIn("Synthetic data", note)
        self.assertIn("no sample was sequenced", note)
        self.assertIn("how much memory it uses on this computer", note)
        self.assertIn("they measure nothing else", note)
        self.assertIn("not evidence about detection on real samples", note)

    def test_the_module_says_it_too(self):
        text = " ".join(stress.__doc__.split())
        self.assertIn("not evidence about detection on real samples", text)
        self.assertIn("It is not a plant genome", text)
        self.assertIn("not a plant genome", RUNS["first"]["background"]["description"])

    def test_no_performance_figure_is_stated_anywhere(self):
        with open(RUNS["first"]["files"]["truth"], encoding="utf-8") as handle:
            truth = handle.read()
        with open(stress.__file__, encoding="utf-8") as handle:
            source = handle.read()
        with open(RUNS["first"]["files"]["background_fasta"], encoding="ascii") as handle:
            fasta_header = handle.readline()
        for text in (truth, source, fasta_header):
            self.assertEqual(claims_in(text), [])
            for term in constraints.PROHIBITED_METRICS + ("accuracy",):
                self.assertIsNone(re.search(r"\b%s\b" % re.escape(term), text.lower()), term)


class BackgroundTests(unittest.TestCase):
    def test_the_fasta_has_the_stated_length_and_only_acgt(self):
        run = RUNS["first"]
        with open(run["files"]["background_fasta"], "rb") as handle:
            lines = handle.read().split(b"\n")
        self.assertEqual(lines.pop(), b"")
        self.assertTrue(lines[0].startswith(b">stress_background "))
        bases = b"".join(lines[1:])
        self.assertEqual(len(bases), 200000)
        self.assertEqual(len(bases), run["background"]["bases"])
        self.assertEqual(set(bases), set(b"ACGT"))
        self.assertTrue(all(len(line) == 70 for line in lines[1:-1]))
        self.assertTrue(0 < len(lines[-1]) <= 70)

    def test_its_gc_content_is_the_one_stated(self):
        run = RUNS["first"]
        bases = background_of(run)
        gc = (bases.count("G") + bases.count("C")) / len(bases)
        self.assertAlmostEqual(gc, 0.36, delta=0.01)
        self.assertAlmostEqual(gc, run["background"]["gc_content"], places=4)


class ReadOriginTests(StressDirectory):
    """With no changed base anywhere, every read can be found where its name says."""

    def test_reads_are_the_two_ends_of_a_fragment_of_the_source_named(self):
        run = self.generate(size_gb=0.001, virus_only_gb=0.0005, background_mb=0.05,
                            identity=100, error_rate=0)
        genomes = {reference.accession: reference.sequence.upper()
                   for reference in Catalogue.load(CATALOGUE)}
        sources = {
            entry["code"]: genomes[entry["accession"]] if "accession" in entry
            else background_of(run)
            for entry in run["sources"]
        }
        for name in SETS:
            self.assertEqual(run["sets"][name]["reads_with_substituted_base"], 0)
            pairs = zip(records(run["files"][name + "_r1"]), records(run["files"][name + "_r2"]))
            for first, second in pairs:
                source = sources[source_code(first[0])]
                forward = first[1].decode("ascii")
                far_end = seqio.reverse_complement(second[1].decode("ascii"))
                begin = source.find(forward)
                end = source.find(far_end) + len(far_end)
                self.assertGreaterEqual(begin, 0, first[0])
                self.assertGreaterEqual(source.find(far_end), 0, second[0])
                self.assertIn(end - begin, DEFAULT_INSERT_LENGTHS)

    def test_a_read_with_an_error_differs_from_its_source_in_one_base(self):
        run = self.generate(size_gb=0.001, virus_only_gb=0, background_mb=0.05, identity=100)
        background = background_of(run)
        reads = [record for record in records(run["files"]["mixed_r1"])
                 if source_code(record[0]) == "000"]
        changed = 0
        for _header, bases, _plus, _quality in reads:
            read = bases.decode("ascii")
            if read in background:
                continue
            changed += 1
            # One wrong base leaves at least one end of the read intact.
            at = background.find(read[:40])
            if at < 0:
                at = background.find(read[-40:]) - (len(read) - 40)
            original = background[at:at + len(read)]
            self.assertEqual(sum(a != b for a, b in zip(read, original)), 1)
        # error_rate * read_length is 0.202; the bounds are wide of any seed.
        self.assertGreater(changed, 0.12 * len(reads))
        self.assertLess(changed, 0.30 * len(reads))
        self.assertLessEqual(changed, run["sets"]["mixed"]["reads_with_substituted_base"])


class FreeSpaceTests(StressDirectory):
    def usage(self, free):
        return collections.namedtuple("usage", "total used free")(10 ** 12, 10 ** 12 - free, free)

    def test_a_disk_that_is_too_full_is_refused_before_anything_is_written(self):
        with mock.patch("shutil.disk_usage", return_value=self.usage(1000000)) as asked:
            with self.assertRaises(ValueError) as raised:
                self.generate()
        asked.assert_called_once_with(self.out)
        message = str(raised.exception)
        self.assertRegex(message, r"needs 0\.0044\d* GB")
        self.assertRegex(message, r"0\.001 GB are available\.$")
        self.assertEqual(message.count(". "), 0, "one sentence")
        self.assertEqual(os.listdir(self.out), [])

    def test_the_margin_is_five_percent_over_what_is_written(self):
        written = sum(RUNS["first"]["bytes"].values())
        written += os.path.getsize(RUNS["first"]["files"]["truth"])
        with mock.patch("shutil.disk_usage", return_value=self.usage(written)):
            with self.assertRaises(ValueError):
                self.generate()
        self.assertEqual(os.listdir(self.out), [])
        with mock.patch("shutil.disk_usage", return_value=self.usage(int(written * 1.06))):
            self.generate()
        self.assertEqual(sorted(os.listdir(self.out)), sorted(stress.FILE_NAMES.values()))

    def test_the_folder_is_made_when_it_does_not_exist(self):
        nested = os.path.join(self.out, "a", "b")
        run = stress.generate(nested, CATALOGUE, **SMALL)
        self.assertTrue(os.path.isfile(run["files"]["truth"]))


class StopTests(StressDirectory):
    def test_stop_removes_the_partial_files_and_raises(self):
        partial = os.path.join(self.out, stress.FILE_NAMES["mixed_r1"])
        seen = []

        def stop():
            seen.append(os.path.isfile(partial) and os.path.getsize(partial))
            return bool(seen[-1])

        with self.assertRaises(stress.StressStopped):
            self.generate(size_gb=0.05, stop=stop)
        self.assertTrue(seen[-1], "it was stopped with a FASTQ file partly written")
        self.assertLess(seen[-1], 0.02e9)
        self.assertEqual(os.listdir(self.out), [])

    def test_a_stop_asked_for_at_once_writes_nothing(self):
        with self.assertRaises(stress.StressStopped):
            self.generate(stop=lambda: True)
        self.assertEqual(os.listdir(self.out), [])

    def test_a_stop_asked_for_at_once_leaves_an_earlier_set_alone(self):
        self.generate()
        before = {name: digest(os.path.join(self.out, name)) for name in os.listdir(self.out)}
        self.assertEqual(len(before), 6)
        with self.assertRaises(stress.StressStopped):
            self.generate(seed=3, stop=lambda: True)
        after = {name: digest(os.path.join(self.out, name)) for name in os.listdir(self.out)}
        self.assertEqual(after, before)

    def test_stop_is_asked_at_least_every_100000_pairs(self):
        asked = []
        run = self.generate(size_gb=0.06, virus_only_gb=0.03, stop=lambda: asked.append(1))
        pairs = run["sets"]["mixed"]["pairs"] + run["sets"]["virus_only"]["pairs"]
        self.assertGreater(pairs, 150000)
        self.assertGreaterEqual(len(asked), pairs // stress.PAIRS_PER_BLOCK)
        self.assertLessEqual(stress.PAIRS_PER_BLOCK, 100000)

    def test_progress_gives_the_pairs_written_and_the_percent_done(self):
        messages = []
        with mock.patch.object(stress, "_PROGRESS_EVERY", 40000):
            run = self.generate(size_gb=0.05, virus_only_gb=0.01, progress=messages.append)
        pairs = run["sets"]["mixed"]["pairs"] + run["sets"]["virus_only"]["pairs"]
        self.assertEqual(pairs, 117647)
        self.assertEqual(len(messages), 4, messages)
        self.assertIn("0 of 117647 read pairs written (0 percent)", messages[0])
        self.assertIn("40000 of 117647 read pairs written (34 percent)", messages[1])
        self.assertIn("80000 of 117647 read pairs written (68 percent)", messages[2])
        self.assertIn("117647 of 117647 read pairs written (100 percent)", messages[3])

    def test_a_failure_part_way_removes_the_files_too(self):
        partial = os.path.join(self.out, stress.FILE_NAMES["mixed_r1"])
        seen = []

        def progress(message):
            if os.path.isfile(partial):
                seen.append(os.path.getsize(partial))
                raise RuntimeError("the window was closed")

        with mock.patch.object(stress, "_PROGRESS_EVERY", 20000):
            with self.assertRaises(RuntimeError):
                self.generate(size_gb=0.05, progress=progress)
        self.assertEqual(len(seen), 1)
        self.assertLess(0, seen[0])
        self.assertEqual(os.listdir(self.out), [])

    def test_a_failure_in_the_last_message_keeps_the_finished_set(self):
        def progress(message):
            if "finished" in message:
                raise RuntimeError("the window was closed")

        with self.assertRaises(RuntimeError):
            self.generate(progress=progress)
        self.assertEqual(sorted(os.listdir(self.out)), sorted(stress.FILE_NAMES.values()))
        for name in stress.FILE_NAMES.values():
            self.assertEqual(
                digest(os.path.join(self.out, name)), digest(os.path.join(ROOT, "first", name))
            )


class ReplacingTests(StressDirectory):
    def test_zero_skips_the_virus_only_set(self):
        run = self.generate(virus_only_gb=0)
        self.assertIsNone(run["sets"]["virus_only"])
        self.assertNotIn("virus_only_r1", run["files"])
        self.assertEqual(
            sorted(os.listdir(self.out)),
            sorted(name for name in stress.FILE_NAMES.values() if "virus_only" not in name),
        )
        self.assertEqual(sorted(run["bytes"]), sorted(
            name for role, name in stress.FILE_NAMES.items()
            if role != "truth" and "virus_only" not in role))

    def test_an_earlier_set_in_the_folder_is_replaced_whole(self):
        self.generate()
        mine = os.path.join(self.out, "notes.txt")
        with open(mine, "w", encoding="utf-8") as handle:
            handle.write("not a stress file")
        run = self.generate(virus_only_gb=0, seed=3)
        self.assertEqual(
            sorted(os.listdir(self.out)),
            sorted(["notes.txt"] + [os.path.basename(path) for path in run["files"].values()]),
        )

    def test_the_space_of_the_set_being_replaced_counts_as_free(self):
        self.generate()
        usage = collections.namedtuple("usage", "total used free")(10 ** 12, 10 ** 12, 0)
        with mock.patch("shutil.disk_usage", return_value=usage):
            with self.assertRaises(ValueError):
                self.generate(size_gb=0.006)
            self.assertEqual(len(os.listdir(self.out)), 6, "a refusal removes nothing")


class ArgumentTests(StressDirectory):
    def test_bad_arguments_are_refused_and_named(self):
        bad = (
            ("size_gb", 0), ("size_gb", -1), ("size_gb", float("nan")), ("size_gb", "10"),
            ("size_gb", 1e-9),
            ("virus_only_gb", -0.5), ("virus_only_gb", float("inf")),
            ("virus_share", 0), ("virus_share", 1), ("virus_share", 1.5), ("virus_share", -0.1),
            ("identity", 49), ("identity", 101), ("identity", None),
            ("read_length", 29), ("read_length", 101.0), ("read_length", True),
            ("background_mb", -1), ("background_mb", 0), ("background_mb", 0.0004),
            ("error_rate", -0.001), ("error_rate", 0.02),
            ("seed", "2026"), ("seed", 1.5),
        )
        for name, value in bad:
            with self.subTest(argument=name, value=value):
                with self.assertRaises(ValueError) as raised:
                    self.generate(**{name: value})
                self.assertIn(name, str(raised.exception))
        self.assertEqual(os.listdir(self.out), [])

    def test_the_limits_themselves_are_accepted(self):
        run = self.generate(size_gb=0.001, virus_only_gb=0, background_mb=0.0005,
                            identity=50, read_length=30, error_rate=1 / 30, virus_share=0.5)
        counts = run["sets"]["mixed"]
        self.assertEqual(counts["virus_pairs"], round(counts["pairs"] / 2))
        self.assertEqual(counts["reads_with_substituted_base"], 2 * counts["pairs"])

    def catalogue_of(self, sequences):
        folder = tempfile.mkdtemp(prefix="virusmapper-stress-catalogue-")
        self.addCleanup(shutil.rmtree, folder, True)
        with open(os.path.join(folder, "sequences.fasta"), "w", encoding="ascii") as handle:
            for accession, bases in sequences.items():
                handle.write(">%s made up for a test\n%s\n" % (accession, bases))
        document = {
            "catalogue_id": "stress-test",
            "sequence_file": "sequences.fasta",
            "records": [
                {"accession": accession, "molecule": {"length": len(bases)},
                 "taxonomy": {"name": "Made up " + accession}}
                for accession, bases in sequences.items()
            ],
        }
        with open(os.path.join(folder, "catalogue.json"), "w", encoding="utf-8") as handle:
            json.dump(document, handle)
        return folder

    def test_a_catalogue_with_no_genome_as_long_as_a_fragment_is_refused(self):
        catalogue = self.catalogue_of({"SHORT_1": "ACGT" * 100, "SHORT_2": "GATTACA" * 20})
        with self.assertRaises(ValueError) as raised:
            stress.generate(self.out, catalogue, **SMALL)
        self.assertIn("no genome of at least 500 bases", str(raised.exception))
        self.assertFalse(os.path.exists(os.path.join(self.out, stress.FILE_NAMES["truth"])))

    def test_a_short_genome_beside_a_long_one_is_cut_within_its_length(self):
        """The fragment is limited to the genome, as the small simulator limits it."""

        catalogue = self.catalogue_of({
            "LONG_1": "ACGTTGCAAGCTTAGGCATC" * 40,
            "SHORT_1": "GATTACAGATTTACCAGGAT" * 10,
            "TINY_1": "ACGT" * 10,
            "ODD_1": "ACGT" * 100 + "**",
        })
        run = stress.generate(self.out, catalogue, size_gb=0.001, virus_only_gb=0.001,
                              background_mb=0.05)
        counts = run["sets"]["virus_only"]["pairs_by_accession"]
        self.assertEqual(sorted(counts), ["LONG_1", "SHORT_1"])
        self.assertTrue(all(counts.values()))
        self.assertEqual(
            run["catalogue"]["genomes_skipped"],
            [{"accession": "TINY_1", "reason": "shorter than one read"},
             {"accession": "ODD_1", "reason": "characters that are not nucleotide codes"}],
        )
        for role in ("virus_only_r1", "virus_only_r2"):
            for _header, bases, _plus, quality in records(run["files"][role]):
                self.assertEqual((len(bases), len(quality)), (101, 101))


if __name__ == "__main__":
    unittest.main()
