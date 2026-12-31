"""A masked catalogue is searched with its mask.

``db build --mask`` wrote the masked regions as lower case in the catalogue,
and the search took no notice of them: ``makeblastdb`` does not read the case
of its input, and ``blastn -soft_masking`` is about the reads. A catalogue said
"masked" and was searched in full. These tests pin what is true now, so that it
cannot go back:

* reads from inside a masked region find nothing, and reads from outside it
  find exactly what they find without the mask;
* the mask is asked for only where the index holds it, so a catalogue that is
  not masked, and an index built before this, are searched as they always were;
* lower case alone is never taken for a mask: a catalogue built from GenBank
  files is lower case from end to end;
* nothing is built without the mask and without saying so.

The search tests need BLAST+ on PATH and skip without it.
"""

import importlib.util
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)

from virusmapper.core import aligner, blast, build, index, pipeline, seqio, tools  # noqa: E402

GENOMES = os.path.join(REPO, "testdata", "genomes", "viruses_of_resolution.fasta")

#: The region of the first genome that the tests mask, counted from 0.
MASKED = (2000, 3000)


def available(*names):
    return all(tools.find(name).available for name in names)


HAS_BLAST = available("blastn", "makeblastdb")
HAS_MASK = HAS_BLAST and available("convert2blastmask")
HAS_MASKERS = HAS_MASK and available("dustmasker", "windowmasker")
HAS_BLASTDBCMD = HAS_MASK and available("blastdbcmd")


def genomes():
    return [(name.split()[0], sequence.upper()) for name, sequence in seqio.read_fasta(GENOMES)]


def write_fasta(path, records):
    with open(path, "w", encoding="utf-8", newline="\n") as handle:
        for name, sequence in records:
            handle.write(">%s\n" % name)
            for start in range(0, len(sequence), 70):
                handle.write(sequence[start:start + 70] + "\n")
    return path


def lower_case(path):
    """``{name: [(start, end), ...]}`` of the lower case in a FASTA file."""

    return {
        name.split()[0]: [(found.start(), found.end())
                          for found in re.finditer("[a-z]+", sequence)]
        for name, sequence in seqio.read_fasta(path)
    }


def declare_masked(catalogue, masking=None):
    """Write into ``catalogue.json`` what ``db build --mask`` writes there."""

    path = os.path.join(catalogue, "catalogue.json")
    with open(path, "r", encoding="utf-8") as handle:
        document = json.load(handle)
    document["masking"] = masking if masking is not None else {
        "written_as": "lower case in sequences.fasta", "basis": "a test"}
    with open(path, "w", encoding="utf-8", newline="\n") as handle:
        json.dump(document, handle, indent=2)


def make_catalogue(work, name, masked=True, declared=True):
    """Five genomes, the first with ``MASKED`` in lower case when ``masked``."""

    records = genomes()
    if masked:
        accession, sequence = records[0]
        start, end = MASKED
        records[0] = (accession, sequence[:start] + sequence[start:end].lower() + sequence[end:])
    source = write_fasta(os.path.join(work, name + ".fasta"), records)
    out = os.path.join(work, name)
    build.build([source], out)
    if declared:
        declare_masked(out)
    return out


def reads(inside):
    """Reads of 150 bases from the first genome, wholly inside or outside ``MASKED``."""

    _accession, sequence = genomes()[0]
    first = MASKED[0] + 50 if inside else 5000
    return [("%s_%02d" % ("inside" if inside else "outside", number),
             sequence[first + number * 50:first + number * 50 + 150])
            for number in range(14)]


def search(stem, queries, work, name):
    """Run the search and return its hits as comparable rows."""

    query = write_fasta(os.path.join(work, name + ".query.fasta"), queries)
    table = os.path.join(work, name + ".tsv")
    blast.DiscontiguousMegablast(stem).run(query, table)
    return sorted(
        (hit.query_id, hit.reference, hit.subject_start, hit.subject_end,
         hit.identity_percent, hit.aligned_length)
        for hit in blast.parse_tabular(table))


class Work(unittest.TestCase):
    def setUp(self):
        self.work = tempfile.mkdtemp(prefix="virusmapper-mask-")
        self.addCleanup(shutil.rmtree, self.work, ignore_errors=True)

    def indexed(self, name, **options):
        catalogue = make_catalogue(self.work, name, **options)
        stem, _records, _built = index.build(catalogue, force=True)
        return catalogue, stem


@unittest.skipUnless(HAS_MASK, "BLAST+ with convert2blastmask is not installed")
class TheSearchUsesTheMask(Work):
    def test_reads_from_inside_a_masked_region_find_nothing(self):
        _catalogue, masked = self.indexed("masked")
        _catalogue, plain = self.indexed("plain", masked=False, declared=False)
        # The same reads do match the same sequences when nothing is masked,
        # so finding nothing is the mask and not the reads.
        self.assertEqual(len({row[0] for row in search(plain, reads(True), self.work, "p")}), 14)
        self.assertEqual(search(masked, reads(True), self.work, "m"), [])

    def test_reads_from_outside_find_what_they_find_without_the_mask(self):
        _catalogue, masked = self.indexed("masked")
        _catalogue, plain = self.indexed("plain", masked=False, declared=False)
        without = search(plain, reads(False), self.work, "p")
        self.assertEqual(len({row[0] for row in without}), 14)
        self.assertEqual(search(masked, reads(False), self.work, "m"), without)

    def test_a_whole_run_counts_no_read_from_inside_the_mask(self):
        catalogue, _stem = self.indexed("masked")
        fastq = os.path.join(self.work, "reads.fastq")
        with open(fastq, "w", encoding="utf-8", newline="\n") as handle:
            for name, sequence in reads(True) + reads(False):
                handle.write("@%s\n%s\n+\n%s\n" % (name, sequence, "I" * len(sequence)))
        result = pipeline.run(r1=fastq, database=catalogue,
                              output_root=os.path.join(self.work, "out"))
        self.assertEqual(result.payload["run"]["total_reads"], 28)
        self.assertEqual(result.payload["run"]["reads_aligned"], 14)
        self.assertEqual(result.manifest["catalogue_mask"], "used")

    def test_the_mask_data_is_written_as_text_and_survives_windows_line_ends(self):
        """On Windows the mask data comes out with a carriage return on every line.

        The binary form was broken by that and ``makeblastdb`` stopped with
        "error while reading masks". The text form is not. The carriage returns
        are put in by hand here, so that the test means the same on every system.
        """

        asked = []
        run = index._run

        def with_windows_line_ends(command, program, sequences):
            completed = run(command, program, sequences)
            if program == "convert2blastmask":
                asked.append(command[command.index("-outfmt") + 1])
                path = command[command.index("-out") + 1]
                with open(path, "rb") as handle:
                    data = handle.read()
                with open(path, "wb") as handle:
                    handle.write(data.replace(b"\r\n", b"\n").replace(b"\n", b"\r\n"))
            return completed

        with mock.patch.object(index, "_run", with_windows_line_ends):
            _catalogue, stem = self.indexed("masked")
        self.assertEqual(asked, ["maskinfo_asn1_text"])
        self.assertEqual(index.soft_mask_id(stem), index.MASK_ID)
        self.assertEqual(search(stem, reads(True), self.work, "inside"), [])

    def test_the_option_names_the_mask_of_the_index(self):
        _catalogue, stem = self.indexed("masked")
        argv = blast.DiscontiguousMegablast(stem).argv("q.fasta", "o.tsv")
        self.assertEqual(argv[argv.index("-db_soft_mask") + 1], index.MASK_ID)
        self.assertEqual(index.soft_mask_id(stem), "vm_mask")

    def test_the_index_holds_the_lower_case_of_the_catalogue_and_no_more(self):
        _catalogue, stem = self.indexed("masked")
        record = index.read_mask(stem)
        self.assertTrue(record["applied"])
        self.assertEqual(record["masked_bases"], MASKED[1] - MASKED[0])
        self.assertEqual(record["masked_records"], 1)
        self.assertEqual(record["records"], 5)
        if HAS_BLASTDBCMD:
            self.assertEqual(index._stored_mask_bases(stem), MASKED[1] - MASKED[0])
            self.assertIn("reads the same number", record["checked"])

    def test_the_names_in_a_masked_index_still_match_the_catalogue(self):
        """The sequences are indexed under local names; a hit must still name the accession."""

        _catalogue, stem = self.indexed("masked")
        accession = genomes()[0][0]
        self.assertEqual({row[1] for row in search(stem, reads(False), self.work, "m")},
                         {accession})

    def test_a_folder_with_a_comma_in_its_name(self):
        """makeblastdb reads ``-mask_data`` as a list separated by commas."""

        work = os.path.join(self.work, "plot7,run2")
        os.makedirs(work)
        catalogue = make_catalogue(work, "masked")
        stem, _records, _built = index.build(catalogue, force=True)
        self.assertEqual(index.soft_mask_id(stem), index.MASK_ID)
        self.assertEqual(search(stem, reads(True), self.work, "m"), [])
        self.assertEqual([name for name in os.listdir(catalogue) if name.startswith(".index-")],
                         [])


@unittest.skipUnless(HAS_BLAST, "BLAST+ is not installed")
class WithoutAMaskNothingChanges(Work):
    def test_a_catalogue_that_is_not_masked_is_searched_without_the_option(self):
        catalogue, stem = self.indexed("plain", masked=False, declared=False)
        self.assertNotIn("-db_soft_mask", blast.DiscontiguousMegablast(stem).argv("q", "o"))
        self.assertIsNone(index.soft_mask_id(stem))
        self.assertFalse(index.mask_owed(stem))
        self.assertEqual(index.read_mask(stem)["applied"], False)
        self.assertEqual(index._mask_files(stem), [])
        self.assertTrue(index.is_current(stem, os.path.join(catalogue, "sequences.fasta")))

    def test_lower_case_alone_is_not_a_mask(self):
        """A catalogue built from GenBank files is lower case from end to end.

        If lower case were taken for the mask, every reference of such a
        catalogue would be hidden and no read would ever be found.
        """

        records = [(name, sequence.lower()) for name, sequence in genomes()]
        source = write_fasta(os.path.join(self.work, "lower.fasta"), records)
        catalogue = os.path.join(self.work, "lower")
        build.build([source], catalogue)
        stem, _records, _built = index.build(catalogue, force=True)
        self.assertIsNone(index.soft_mask_id(stem))
        self.assertEqual(len({row[0] for row in search(stem, reads(True), self.work, "l")}), 14)

    def test_an_index_built_before_the_mask_was_carried_still_searches(self):
        """The index of an older version: plain ``makeblastdb``, nothing beside it."""

        catalogue = make_catalogue(self.work, "older")
        sequences = os.path.join(catalogue, "sequences.fasta")
        stem = os.path.join(catalogue, "sequences")
        subprocess.run(
            [tools.find("makeblastdb").path, "-in", sequences, "-dbtype", "nucl",
             "-out", stem, "-parse_seqids"], check=True, capture_output=True)

        self.assertIsNone(index.read_mask(stem))
        self.assertNotIn("-db_soft_mask", blast.DiscontiguousMegablast(stem).argv("q", "o"))
        # It finds what it found before: the masked region is searched.
        self.assertEqual(len({row[0] for row in search(stem, reads(True), self.work, "o")}), 14)
        # And it is known that the mask is owed, so that it can be said.
        self.assertTrue(index.mask_owed(stem))
        self.assertFalse(index.is_current(stem, sequences))

    def test_a_run_on_such_an_index_says_that_the_mask_is_not_in_use(self):
        catalogue = make_catalogue(self.work, "older")
        stem = os.path.join(catalogue, "sequences")
        subprocess.run(
            [tools.find("makeblastdb").path, "-in", os.path.join(catalogue, "sequences.fasta"),
             "-dbtype", "nucl", "-out", stem, "-parse_seqids"], check=True, capture_output=True)
        said = []
        query = write_fasta(os.path.join(self.work, "q.fasta"), reads(False))
        blast.DiscontiguousMegablast(stem).run(
            query, os.path.join(self.work, "o.tsv"), progress=said.append)
        told = [line for line in said if "mask" in line]
        self.assertEqual(len(told), 1)
        self.assertIn("does not use it", told[0])
        self.assertIn('virusmapper db index "%s"' % catalogue, told[0])

    def test_a_run_on_a_catalogue_without_a_mask_says_nothing_about_one(self):
        _catalogue, stem = self.indexed("plain", masked=False, declared=False)
        said = []
        query = write_fasta(os.path.join(self.work, "q.fasta"), reads(False))
        blast.DiscontiguousMegablast(stem).run(
            query, os.path.join(self.work, "o.tsv"), progress=said.append)
        self.assertEqual([line for line in said if "mask" in line], [])


@unittest.skipUnless(HAS_BLAST, "BLAST+ is not installed")
class TheManifestSaysWhetherTheMaskWasUsed(Work):
    """A reader of ``run_manifest.json`` can tell a masked search from a full one."""

    def run_on(self, catalogue):
        fastq = os.path.join(self.work, "reads.fastq")
        with open(fastq, "w", encoding="utf-8", newline="\n") as handle:
            for name, sequence in reads(False):
                handle.write("@%s\n%s\n+\n%s\n" % (name, sequence, "I" * len(sequence)))
        result = pipeline.run(r1=fastq, database=catalogue,
                              output_root=os.path.join(self.work, "out"))
        with open(os.path.join(result.directory, "run_manifest.json"), encoding="utf-8") as handle:
            return json.load(handle)["catalogue_mask"]

    def test_a_catalogue_without_a_mask(self):
        catalogue, _stem = self.indexed("plain", masked=False, declared=False)
        self.assertEqual(self.run_on(catalogue), "none")

    def test_a_masked_catalogue_whose_index_was_built_without_the_mask(self):
        catalogue = make_catalogue(self.work, "older")
        subprocess.run(
            [tools.find("makeblastdb").path, "-in", os.path.join(catalogue, "sequences.fasta"),
             "-dbtype", "nucl", "-out", os.path.join(catalogue, "sequences"), "-parse_seqids"],
            check=True, capture_output=True)
        self.assertEqual(self.run_on(catalogue), "not in the index")

    def test_the_words_for_each_case(self):
        with mock.patch.object(index, "soft_mask_id", return_value="vm_mask"), \
                mock.patch.object(index, "mask_owed", return_value=False):
            self.assertEqual(pipeline._mask_in_search("stem", "dc-megablast"), "used")
            self.assertEqual(pipeline._mask_in_search("stem", "magicblast"),
                             "not used by magicblast")
        with mock.patch.object(index, "soft_mask_id", return_value=None), \
                mock.patch.object(index, "mask_owed", return_value=True):
            self.assertEqual(pipeline._mask_in_search("stem", "dc-megablast"),
                             "not in the index")
            self.assertEqual(pipeline._mask_in_search("stem", "magicblast"),
                             "not used by magicblast")
        with mock.patch.object(index, "soft_mask_id", return_value=None), \
                mock.patch.object(index, "mask_owed", return_value=False):
            self.assertEqual(pipeline._mask_in_search("stem", "magicblast"), "none")


@unittest.skipUnless(HAS_MASK, "BLAST+ with convert2blastmask is not installed")
class IndexingAgain(Work):
    def older_index(self):
        catalogue = make_catalogue(self.work, "older")
        stem = os.path.join(catalogue, "sequences")
        subprocess.run(
            [tools.find("makeblastdb").path, "-in", os.path.join(catalogue, "sequences.fasta"),
             "-dbtype", "nucl", "-out", stem, "-parse_seqids"], check=True, capture_output=True)
        return catalogue, stem

    def test_db_index_adds_the_mask_to_an_older_index_without_being_forced(self):
        catalogue, stem = self.older_index()
        _stem, _records, built = index.build(catalogue)
        self.assertTrue(built)
        self.assertEqual(index.soft_mask_id(stem), index.MASK_ID)
        self.assertFalse(index.mask_owed(stem))
        self.assertEqual(search(stem, reads(True), self.work, "m"), [])
        # Once it holds the mask it is current, and nothing is run again.
        self.assertFalse(index.build(catalogue)[2])

    def test_an_index_made_again_by_hand_is_not_asked_for_a_mask_it_lost(self):
        """blastn only warns about a mask it cannot find, and searches without it."""

        catalogue, stem = self.indexed("masked")
        for path in index._mask_files(stem):
            os.remove(path)
        self.assertIsNone(index.soft_mask_id(stem))
        self.assertTrue(index.mask_owed(stem))
        self.assertTrue(index.build(catalogue)[2])
        self.assertEqual(index.soft_mask_id(stem), index.MASK_ID)

    def test_a_catalogue_built_again_without_a_mask_loses_the_old_one(self):
        catalogue, stem = self.indexed("masked")
        self.assertTrue(index._mask_files(stem))
        declare_masked(catalogue, masking=False)
        index.build(catalogue, force=True)
        self.assertEqual(index._mask_files(stem), [])
        self.assertEqual(index.read_mask(stem)["applied"], False)
        self.assertNotIn("-db_soft_mask", blast.DiscontiguousMegablast(stem).argv("q", "o"))
        self.assertEqual(len({row[0] for row in search(stem, reads(True), self.work, "a")}), 14)

    def test_a_catalogue_masked_later_over_an_index_made_without_a_mask(self):
        """Built again with ``--mask --no-index`` into a folder that had an index."""

        catalogue, stem = self.indexed("later", masked=True, declared=False)
        self.assertFalse(index.mask_owed(stem))
        declare_masked(catalogue)
        self.assertTrue(index.mask_owed(stem))
        self.assertIsNone(index.soft_mask_id(stem))
        self.assertTrue(index.build(catalogue)[2])
        self.assertEqual(search(stem, reads(True), self.work, "m"), [])

    def test_a_masked_catalogue_with_nothing_in_lower_case_gets_a_plain_index(self):
        """What a small set of ordinary genomes gives: the maskers find nothing."""

        catalogue, stem = self.indexed("nothing", masked=False, declared=True)
        record = index.read_mask(stem)
        self.assertFalse(record["applied"])
        self.assertEqual(record["masked_bases"], 0)
        self.assertFalse(index.mask_owed(stem))
        self.assertTrue(index.is_current(stem, os.path.join(catalogue, "sequences.fasta")))
        self.assertEqual(len({row[0] for row in search(stem, reads(True), self.work, "n")}), 14)


@unittest.skipUnless(HAS_BLAST, "BLAST+ is not installed")
class NothingIsBuiltWithoutTheMask(Work):
    def test_without_convert2blastmask_the_index_is_not_built_and_the_reason_is_given(self):
        catalogue = make_catalogue(self.work, "masked")
        real = tools.find

        def find(name):
            return tools.ExternalTool(name) if name == "convert2blastmask" else real(name)

        with mock.patch.object(tools, "find", find):
            with self.assertRaises(index.IndexBuildError) as caught:
                index.build(catalogue, force=True)
        message = str(caught.exception)
        self.assertIn("convert2blastmask", message)
        self.assertIn("was not found", message)
        self.assertIn("No index was built", message)
        self.assertIn("virusmapper doctor", message)
        self.assertFalse(index.exists(os.path.join(catalogue, "sequences")))

    def test_masking_asks_for_convert2blastmask_before_it_starts(self):
        """Better known before the masking than after it."""

        real = tools.find

        def find(name):
            return tools.ExternalTool(name) if name == "convert2blastmask" else real(name)

        with mock.patch.object(tools, "find", find):
            with self.assertRaises(tools.ToolError) as caught:
                build.build([GENOMES], os.path.join(self.work, "masked"), mask=True)
        self.assertIn("convert2blastmask", str(caught.exception))

    def test_a_catalogue_that_is_lower_case_from_end_to_end_is_refused(self):
        records = [(name, sequence.lower()) for name, sequence in genomes()]
        source = write_fasta(os.path.join(self.work, "lower.fasta"), records)
        catalogue = os.path.join(self.work, "lower")
        build.build([source], catalogue)
        declare_masked(catalogue)
        if not HAS_MASK:
            self.skipTest("convert2blastmask is not installed")
        with self.assertRaises(index.IndexBuildError) as caught:
            index.build(catalogue, force=True)
        self.assertIn("every base", str(caught.exception))
        self.assertIn("No index was built", str(caught.exception))
        self.assertFalse(index.exists(os.path.join(catalogue, "sequences")))

    @unittest.skipUnless(HAS_MASK, "convert2blastmask is not installed")
    def test_an_index_that_came_out_without_its_mask_is_an_error(self):
        """makeblastdb exits with status 0 when no interval found its sequence."""

        catalogue = make_catalogue(self.work, "masked")
        with mock.patch.object(index, "_mask_files", lambda stem: []):
            with self.assertRaises(index.IndexBuildError) as caught:
                index.build(catalogue, force=True)
        self.assertIn("left the mask out", str(caught.exception))


class JoiningRegions(unittest.TestCase):
    """No program is needed for these."""

    def test_regions_of_two_programs_become_one_list(self):
        self.assertEqual(build._union([(10, 20), (40, 50)], [(15, 30), (60, 70)]),
                         [(10, 30), (40, 50), (60, 70)])
        self.assertEqual(build._union([(0, 5)], [(5, 9)]), [(0, 9)])
        self.assertEqual(build._union([], []), [])

    def test_only_the_regions_are_written_in_lower_case(self):
        self.assertEqual(build._lower_regions("acgtACGTacgt", [(2, 5), (8, 10)]),
                         "ACgtaCGTacGT")
        self.assertEqual(build._lower_regions("acgt", []), "ACGT")

    def test_the_interval_output_of_a_masker_is_read_with_both_ends_included(self):
        work = tempfile.mkdtemp(prefix="virusmapper-mask-")
        self.addCleanup(shutil.rmtree, work, ignore_errors=True)
        path = os.path.join(work, "found.txt")
        with open(path, "w", encoding="utf-8") as handle:
            handle.write(">first\n574 - 580\n1500 - 1619\n>second\n>third\n0 - 0\n")
        self.assertEqual(build._read_intervals(path, 3),
                         [[(574, 581), (1500, 1620)], [], [(0, 1)]])
        with self.assertRaises(build.BuildError):
            build._read_intervals(path, 4)


def made_up_genomes():
    """Ten genomes with an ordinary sequence repeated in them, one with a plain run.

    The repeat is what WindowMasker finds in this set and DustMasker does not;
    the run of one base is what DustMasker finds.
    """

    import random

    rng = random.Random(20261230)

    def ordinary(length):
        return "".join(rng.choice("ACGT") for _ in range(length))

    unit = ordinary(400)
    records = []
    for number in range(10):
        parts = []
        for _copy in range(6):
            parts += [ordinary(1100), unit]
        parts.append(ordinary(1100))
        if number == 0:
            parts.append("A" * 150)
            parts.append(ordinary(600))
        records.append(("MADEUP_%02d.1" % number, "".join(parts)))
    return unit, records


@unittest.skipUnless(HAS_MASKERS, "DustMasker, WindowMasker or convert2blastmask is not installed")
class MaskingWithBothPrograms(Work):
    def setUp(self):
        super().setUp()
        self.unit, records = made_up_genomes()
        self.source = write_fasta(os.path.join(self.work, "made-up.fasta"), records)
        self.catalogue = os.path.join(self.work, "made-up")
        self.metadata = build.build([self.source], self.catalogue, mask=True)
        self.sequences = os.path.join(self.catalogue, "sequences.fasta")

    def found_by(self, program, *arguments):
        """Run one masker by hand and return its regions for each sequence."""

        out = os.path.join(self.work, program + ".intervals")
        subprocess.run([tools.find(program).path, "-in", self.source, "-out", out,
                        "-outfmt", "interval"] + list(arguments),
                       check=True, capture_output=True)
        return build._read_intervals(out, 10)

    def test_the_regions_of_both_programs_are_in_the_catalogue(self):
        """WindowMasker's output used to replace DustMasker's instead of joining it."""

        dust = self.found_by("dustmasker", "-window", "64", "-level", "20", "-linker", "1")
        counts = os.path.join(self.work, "counts")
        subprocess.run([tools.find("windowmasker").path, "-in", self.source, "-infmt", "fasta",
                        "-mk_counts", "-out", counts], check=True, capture_output=True)
        window = self.found_by("windowmasker", "-infmt", "fasta", "-ustat", counts,
                               "-dust", "false")
        self.assertTrue(any(dust), "DustMasker found nothing in the test set")
        self.assertTrue(any(window), "WindowMasker found nothing in the test set")
        self.assertNotEqual(dust, window)

        written = lower_case(self.sequences)
        names = [name for name, _sequence in made_up_genomes()[1]]
        for number, name in enumerate(names):
            self.assertEqual(written[name], build._union(dust[number], window[number]), name)

    def test_the_catalogue_says_how_much_was_masked(self):
        masking = self.metadata["masking"]
        written = lower_case(self.sequences)
        bases = sum(end - start for regions in written.values() for start, end in regions)
        self.assertGreater(bases, 0)
        self.assertEqual(masking["masked_bases"], bases)
        self.assertEqual(masking["masked_records"], sum(1 for regions in written.values()
                                                        if regions))
        self.assertEqual(masking["masked_regions"], sum(len(r) for r in written.values()))
        self.assertEqual(masking["dust_parameters"], {"window": 64, "level": 20, "linker": 1})

    def test_the_sequences_are_the_same_apart_from_their_case(self):
        before = {name: sequence for name, sequence in made_up_genomes()[1]}
        for name, sequence in seqio.read_fasta(self.sequences):
            self.assertEqual(sequence.upper(), before[name.split()[0]])

    def test_the_index_holds_what_the_catalogue_says(self):
        stem, _records, _built = index.build(self.catalogue, force=True)
        record = index.read_mask(stem)
        self.assertTrue(record["applied"])
        self.assertEqual(record["masked_bases"], self.metadata["masking"]["masked_bases"])

    def test_a_read_from_the_repeat_finds_nothing_and_did_before(self):
        """The repeat is ordinary sequence: without the mask the same read is found."""

        stem, _records, _built = index.build(self.catalogue, force=True)
        # A stretch of the repeat that is masked in every one of its copies.
        _name, first = next(iter(seqio.read_fasta(self.sequences)))
        always = [True] * len(self.unit)
        for _name, sequence in seqio.read_fasta(self.sequences):
            for copy in re.finditer(self.unit, sequence.upper()):
                for offset in range(len(self.unit)):
                    always[offset] = always[offset] and sequence[copy.start() + offset].islower()
        runs = [(found.start(), found.end())
                for found in re.finditer("1+", "".join("1" if flag else "0" for flag in always))]
        start, end = max(runs, key=lambda run: run[1] - run[0])
        self.assertGreaterEqual(end - start, 150, "the repeat is not masked in every copy")
        read = [("repeat", self.unit[start:start + 150])]
        self.assertEqual(search(stem, read, self.work, "masked"), [])

        plain = os.path.join(self.work, "plain")
        build.build([self.source], plain)
        plain_stem, _records, _built = index.build(plain, force=True)
        self.assertEqual(len({row[1] for row in search(plain_stem, read, self.work, "plain")}), 10)


@unittest.skipUnless(HAS_BLASTDBCMD, "blastdbcmd or convert2blastmask is not installed")
class ImportKeepsAMask(Work):
    def test_the_mask_of_a_blast_database_comes_through_import(self):
        """blastdbcmd writes upper case unless it is asked for a mask by its number."""

        catalogue, stem = self.indexed("masked")
        imported = os.path.join(self.work, "imported")
        metadata = build.import_database(stem, imported)
        self.assertEqual(lower_case(os.path.join(imported, "sequences.fasta")),
                         lower_case(os.path.join(catalogue, "sequences.fasta")))
        masking = metadata["masking"]
        self.assertEqual(masking["kept_from"], "the imported BLAST database")
        self.assertEqual(masking["masked_bases"], MASKED[1] - MASKED[0])
        self.assertEqual([mask["name"] for mask in masking["masks"]], [index.MASK_ID])

        new_stem, _records, _built = index.build(imported, force=True)
        self.assertEqual(index.soft_mask_id(new_stem), index.MASK_ID)
        self.assertEqual(search(new_stem, reads(True), self.work, "i"), [])
        self.assertEqual(len({row[0] for row in search(new_stem, reads(False), self.work, "o")}),
                         14)

    def test_a_database_without_a_mask_is_imported_without_one(self):
        _catalogue, stem = self.indexed("plain", masked=False, declared=False)
        self.assertEqual(build._database_masks(stem), [])
        metadata = build.import_database(stem, os.path.join(self.work, "imported"))
        self.assertIsNone(metadata["masking"])


class TheProgramIsListed(unittest.TestCase):
    def test_the_doctor_looks_for_convert2blastmask_and_does_not_require_it(self):
        self.assertIn("convert2blastmask", tools.OPTIONAL)
        self.assertNotIn("convert2blastmask", tools.REQUIRED)

    def test_the_bundle_carries_convert2blastmask(self):
        path = os.path.join(REPO, "packaging", "fetch_blast.py")
        spec = importlib.util.spec_from_file_location("fetch_blast", path)
        fetch = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(fetch)
        self.assertIn("convert2blastmask", fetch.WANTED)

    def test_the_record_of_the_mask_is_removed_with_the_index_files(self):
        """Whoever deletes ``sequences.n*`` to remove an index removes the record too."""

        self.assertTrue(os.path.basename(index.mask_record_path("x/sequences"))
                        .startswith("sequences.n"))


class MagicBlastAndTheMask(Work):
    """Magic-BLAST is not given the mask, and a run says so."""

    def test_the_mask_is_not_passed_to_magicblast(self):
        argv = aligner.MagicBlast("anything").argv("q.fasta", "o.sam")
        self.assertNotIn("-db_soft_mask", argv)

    @unittest.skipUnless(HAS_MASK and available("magicblast"), "Magic-BLAST is not installed")
    def test_a_magicblast_run_on_a_masked_catalogue_says_the_mask_is_not_used(self):
        _catalogue, stem = self.indexed("masked")
        said = []
        query = write_fasta(os.path.join(self.work, "q.fasta"), reads(True))
        out = os.path.join(self.work, "o.sam")
        aligner.MagicBlast(stem).run(query, out, progress=said.append)
        self.assertIn(aligner.MASK_NOT_USED, said)
        # And it is true: the reads from inside the masked region are aligned.
        with open(out, "r", encoding="utf-8") as handle:
            aligned = {line.split("\t")[0] for line in handle if not line.startswith("@")}
        self.assertEqual(len(aligned), 14)

    @unittest.skipUnless(HAS_BLAST and available("magicblast"), "Magic-BLAST is not installed")
    def test_a_magicblast_run_on_a_plain_catalogue_says_nothing_about_a_mask(self):
        _catalogue, stem = self.indexed("plain", masked=False, declared=False)
        said = []
        query = write_fasta(os.path.join(self.work, "q.fasta"), reads(False))
        aligner.MagicBlast(stem).run(query, os.path.join(self.work, "o.sam"),
                                     progress=said.append)
        self.assertNotIn(aligner.MASK_NOT_USED, said)


if __name__ == "__main__":
    unittest.main()
