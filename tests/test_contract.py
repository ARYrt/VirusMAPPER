"""What a run writes is what the documents say, and the numbers stay where they are.

Four things are held here, each against real runs of the bundled samples:

1. ``docs/project/DATA_CONTRACT.md`` lists the files of a results folder, the
   columns of the summary table and the keys of every JSON file. A run must
   write exactly those. A new key, column or file with no line in the contract
   fails, and so does a line in the contract for something no run writes.
2. Every file a person reads carries the confirmation notice or the constraint
   block. A new kind of file fails until this file says which it carries.
3. ``tests/golden/demo_numbers.json`` records every number of the three
   samples. A change that moves a number fails, also when the calls stay.
4. The defaults are those of ``Thresholds.DEFAULTS``, in the help text, in
   ``docs/arguments.md`` and in the contract, and a run records them.

The contract is read by its marks: ``<!-- contract:NAME -->`` stands before a
JSON example or a table, and the functions below read what follows it.

The samples are simulated reads. Nothing here says how the tool does on a real
sample, and no test in this file measures that.

The classes that run the samples need BLAST+ and skip without it.
"""

import contextlib
import copy
import io
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)
sys.path.insert(0, os.path.join(REPO, "scripts"))

import make_golden  # noqa: E402

from virusmapper.core import constraints, flags, pdfcanvas, report  # noqa: E402
from virusmapper.core.evidence import Thresholds  # noqa: E402

CONTRACT = os.path.join(REPO, "docs", "project", "DATA_CONTRACT.md")
ARGUMENTS = os.path.join(REPO, "docs", "arguments.md")
CATALOGUE = os.path.join(REPO, "testdata", "catalogue")
READS = os.path.join(REPO, "testdata", "reads")

#: Cases where a check of this file found a fault in ``virusmapper/`` that is
#: not repaired yet. Each entry names one exact case, and the check that found
#: it leaves out that case and no other. The same check fails when the fault
#: is gone and its entry is still here, so the list cannot go stale.
KNOWN_UNTIL_FIXED = ()

#: Said when a file and the contract do not list the same keys.
HOW_TO_REPAIR = (
    "\n%s and docs/project/DATA_CONTRACT.md (mark `contract:%s`) do not agree:\n  %s\n"
    "If the change to the program is intended, change the example in the contract in the "
    "same commit. A key that is not in every file also goes into the table of optional "
    "keys under the example."
)


def read(path):
    """Return the text of a file."""

    with open(path, encoding="utf-8") as handle:
        return handle.read()


def load(path):
    """Return the content of a JSON file."""

    with open(path, encoding="utf-8") as handle:
        return json.load(handle)


def has_blastn():
    """Return True if the two BLAST+ programs that a run needs are on this computer."""

    from virusmapper.core import tools

    return tools.find("blastn").available and tools.find("makeblastdb").available


# --- reading the contract -------------------------------------------------------


def marked_part(name):
    """Return the text of the contract that follows the mark ``contract:NAME``."""

    text = read(CONTRACT)
    mark = "<!-- contract:%s -->" % name
    if text.count(mark) != 1:
        raise AssertionError(
            "docs/project/DATA_CONTRACT.md must hold the mark %s once, and holds it %d times"
            % (mark, text.count(mark)))
    return text.split(mark, 1)[1].lstrip("\n")


def has_mark(name):
    """Return True if the contract holds the mark ``contract:NAME``."""

    return "<!-- contract:%s -->" % name in read(CONTRACT)


def without_comments(block):
    """Return a commented JSON example with its ``//`` comments removed."""

    lines = []
    for line in block.splitlines():
        kept = []
        inside = False
        for index, character in enumerate(line):
            if character == '"' and (index == 0 or line[index - 1] != "\\"):
                inside = not inside
            if not inside and line.startswith("//", index):
                break
            kept.append(character)
        lines.append("".join(kept))
    return "\n".join(lines)


def example(name):
    """Return the JSON example under a mark of the contract, as Python data."""

    part = marked_part(name)
    opening = "```jsonc\n"
    if not part.startswith(opening):
        raise AssertionError("the mark contract:%s is not followed by a jsonc example" % name)
    block = part[len(opening):].split("\n```", 1)[0]
    try:
        return json.loads(without_comments(block))
    except ValueError as error:
        raise AssertionError(
            "the example under contract:%s is not JSON once its comments are removed: %s"
            % (name, error)) from error


def plain(cell):
    """Return a table cell without the backticks or the bold marks around it."""

    return cell.strip("*").strip("`")


def table(name):
    """Return the rows of the table under a mark of the contract, without its two head lines."""

    rows = []
    for line in marked_part(name).splitlines():
        if not line.startswith("|"):
            break
        rows.append([cell.strip() for cell in line.strip().strip("|").split("|")])
    if len(rows) < 3:
        raise AssertionError("the mark contract:%s is not followed by a table" % name)
    return rows[2:]


def optional_keys(name):
    """Return the key paths that the contract lists as optional for one example."""

    if not has_mark(name + "-optional"):
        return set()
    return {plain(row[0]) for row in table(name + "-optional")}


def key_differences(documented, written, optional=(), path=""):
    """Return one line for each key that is written and not documented, or the reverse.

    ``documented`` is an example of the contract and ``written`` is what a run
    wrote. An empty ``{}`` or ``[]`` in the example stands for a block that
    another example describes, and is not compared. A block that is ``null``
    in the file is not compared either: null means not determined. A path
    ``block.*`` among the optional keys lets a block hold more keys than the
    example, and lets it be empty.
    """

    lines = []
    if isinstance(documented, list):
        if documented and isinstance(documented[0], dict) and isinstance(written, list):
            for item in written:
                lines.extend(key_differences(documented[0], item, optional, path + "[]"))
        return _unique(lines)
    if not isinstance(documented, dict):
        if isinstance(written, dict) and written:
            lines.append("`%s` is an object in the file, and the contract shows a single value"
                         % path)
        return lines
    if not documented or written is None:
        return lines
    if not isinstance(written, dict):
        lines.append("`%s` is an object in the contract, and is not one in the file" % path)
        return lines
    more_allowed = (path + ".*") in optional
    if more_allowed and not written:
        return lines
    for key in written:
        if key not in documented and not more_allowed:
            lines.append("`%s` is written, and the contract has no line for it"
                         % _join(path, key))
    for key, value in documented.items():
        where = _join(path, key)
        if key not in written:
            if where not in optional:
                lines.append("`%s` is in the contract, and is not written" % where)
            continue
        lines.extend(key_differences(value, written[key], optional, where))
    return _unique(lines)


def _join(path, key):
    """Return the dotted path of a key inside the block at ``path``."""

    return path + "." + key if path else key


def _unique(lines):
    """Return the lines in their order, each one once."""

    return list(dict.fromkeys(lines))


def field(record, path):
    """Return the value at a dotted path of a record, such as ``reads.total``."""

    value = record
    for key in path.split("."):
        value = value[key]
    return value


# --- making runs ------------------------------------------------------------------


class Run:
    """One results folder as it is on disk: its files, its results and its manifest."""

    def __init__(self, directory, kept=False, host=False):
        """Read the names of the files, the manifest and the results of one folder."""

        self.directory = directory
        self.names = sorted(os.listdir(directory))
        self.manifest = load(os.path.join(directory, "run_manifest.json"))
        results = [name for name in self.names if name.endswith("_results.json")]
        self.payload = load(os.path.join(directory, results[0])) if results else None
        self.sample = self.payload["run"]["sample"] if self.payload else None
        #: True if the run was asked to keep its intermediate files.
        self.kept = kept
        #: True if the run was given a host database.
        self.host = host

    def path(self, ending):
        """Return the path of the file of this run whose name is the sample and an ending."""

        return os.path.join(self.directory, self.sample + ending)

    def hits(self):
        """Return every line of the hits file as a dictionary."""

        with open(self.path("_hits.jsonl"), encoding="utf-8") as handle:
            return [json.loads(line) for line in handle if line.strip()]

    def pattern_of(self, name):
        """Return a file name of this run as the contract writes it, with ``<sample>``."""

        if self.sample and name.startswith(self.sample):
            return "<sample>" + name[len(self.sample):]
        return name


def run_sample(name, output_root, database=CATALOGUE):
    """Run one bundled sample with the default settings and return its folder as a Run."""

    from virusmapper.core import pipeline

    result = pipeline.run(
        r1=os.path.join(READS, name + "_R1.fastq.gz"),
        r2=os.path.join(READS, name + "_R2.fastq.gz"),
        database=database, output_root=output_root,
    )
    return Run(result.directory)


def command(*arguments):
    """Run ``virusmapper`` with these arguments and return its exit code and what it printed."""

    from virusmapper.cli import main

    printed = io.StringIO()
    with contextlib.redirect_stdout(printed), contextlib.redirect_stderr(io.StringIO()):
        code = main(list(arguments))
    return code, printed.getvalue()


#: The runs that every class below reads, made once for the whole file.
_SHARED = {}


def demo_runs():
    """Run the three bundled samples once for this file, and return them by sample name."""

    if "runs" not in _SHARED:
        code, _printed = command("db", "index", CATALOGUE)
        if code != 0:
            raise unittest.SkipTest("could not build the demo BLAST index")
        _SHARED["directory"] = tempfile.mkdtemp(prefix="virusmapper-contract-")
        _SHARED["runs"] = {
            name: run_sample(name, os.path.join(_SHARED["directory"], name))
            for name in make_golden.SAMPLES
        }
    return _SHARED["runs"]


def tearDownModule():
    """Remove the folder that holds the runs of this file."""

    if "directory" in _SHARED:
        shutil.rmtree(_SHARED.pop("directory"), ignore_errors=True)
        _SHARED.pop("runs", None)


@unittest.skipUnless(has_blastn(), "BLAST+ not on PATH")
class RealRunTests(unittest.TestCase):
    """The base of the classes that read the three runs. It holds no test of its own."""

    @classmethod
    def setUpClass(cls):
        """Take the three runs, which are made by the first class that asks for them."""

        cls.runs = demo_runs()
        cls.work = tempfile.mkdtemp(prefix=cls.__name__ + "-", dir=_SHARED["directory"])

    def assertDocumented(self, name, written, what):
        """Fail if a block of a file does not have exactly the keys of a contract example."""

        lines = key_differences(example(name), written, optional_keys(name))
        self.assertEqual(lines, [], HOW_TO_REPAIR % (what, name, "\n  ".join(lines)))


# --- 1. the reader of the contract works -------------------------------------------


class ContractReaderTests(unittest.TestCase):
    """The comparison itself has to work, or the tests below prove nothing."""

    EXAMPLES = ("hit-record", "flag-record", "evidence-record", "results-json", "results-run",
                "manifest", "host-database", "constraints")

    def test_every_marked_example_is_json_once_its_comments_are_removed(self):
        """Each example of the contract can be read by a program."""

        for name in self.EXAMPLES:
            self.assertIsInstance(example(name), dict, name)

    def test_an_example_agrees_with_itself(self):
        """A file with exactly the documented keys gives no line."""

        for name in self.EXAMPLES:
            self.assertEqual(
                key_differences(example(name), example(name), optional_keys(name)), [], name)

    def test_a_new_key_needs_a_line_in_the_contract(self):
        """A key that the contract does not show is named, at the top and inside a block."""

        record = example("evidence-record")
        record["p_value"] = 0.01
        record["reads"]["per_strand"] = [1, 2]
        self.assertEqual(
            key_differences(example("evidence-record"), record),
            ["`p_value` is written, and the contract has no line for it",
             "`reads.per_strand` is written, and the contract has no line for it"])

    def test_a_documented_key_that_is_not_written_is_named(self):
        """A key of the contract that a file lacks is named, inside a list too."""

        manifest = example("manifest")
        del manifest["status"]
        del manifest["stages"][0]["dropped"]
        self.assertEqual(
            key_differences(example("manifest"), manifest, optional_keys("manifest")),
            ["`status` is in the contract, and is not written",
             "`stages[].dropped` is in the contract, and is not written"])

    def test_an_optional_key_may_be_missing_and_no_other(self):
        """Only the keys in the table of optional keys may be left out."""

        manifest = example("manifest")
        del manifest["catalogue_mask"]
        del manifest["report_pdf"]["error"]
        self.assertEqual(
            key_differences(example("manifest"), manifest, optional_keys("manifest")), [])
        self.assertEqual(
            key_differences(example("manifest"), manifest),
            ["`catalogue_mask` is in the contract, and is not written",
             "`report_pdf.error` is in the contract, and is not written"])

    def test_a_block_that_is_null_is_not_compared_and_an_open_block_may_hold_more(self):
        """Null means not determined, and ``catalogue`` holds the catalogue's own keys."""

        manifest = example("manifest")
        manifest["report_pdf"] = None
        manifest["catalogue"]["description"] = "a key of the catalogue's own"
        self.assertEqual(
            key_differences(example("manifest"), manifest, optional_keys("manifest")), [])
        manifest["resources"]["gpu_memory_mb"] = 1
        self.assertEqual(
            key_differences(example("manifest"), manifest, optional_keys("manifest")),
            ["`resources.gpu_memory_mb` is written, and the contract has no line for it"])

    def test_every_optional_key_is_a_key_of_its_example(self):
        """The table of optional keys cannot name a key that the example does not show."""

        for name in self.EXAMPLES:
            documented = example(name)
            for path in sorted(optional_keys(name)):
                node = documented
                for key in path.replace("[]", "").split("."):
                    if key == "*":
                        break
                    node = node[0] if isinstance(node, list) else node
                    self.assertIn(key, node, "%s: optional key %s" % (name, path))
                    node = node[key]

    def test_comments_are_removed_and_text_in_quotes_is_kept(self):
        """Two slashes inside a string are not the start of a comment."""

        block = '{ "path": "a//b",   // the path\n  "count": 1 }'
        self.assertEqual(json.loads(without_comments(block)), {"path": "a//b", "count": 1})


# --- 2. the contract and the code, without a run -----------------------------------


class ContractAndCodeTests(unittest.TestCase):
    """What the contract says and what the code holds, where no run is needed to compare."""

    def test_the_summary_columns_of_the_contract_are_those_of_the_code_in_order(self):
        """Section 5.6 lists ``report.SUMMARY_COLUMNS``, one row for each, in order."""

        documented = tuple(plain(row[0]) for row in table("summary-columns"))
        self.assertEqual(
            documented, report.SUMMARY_COLUMNS,
            "The columns of *_summary.tsv are not the ones in section 5.6 of "
            "docs/project/DATA_CONTRACT.md. Change the table there in the same commit.")

    def test_the_flag_table_of_the_contract_is_the_vocabulary_of_the_code(self):
        """Section 3 lists every flag of ``flags.VOCABULARY`` with its stage and severity."""

        documented = {plain(row[0]): (plain(row[1]), plain(row[2])) for row in table("flags")}
        in_code = {name: (stage, severity)
                   for name, (stage, severity, _meaning) in flags.VOCABULARY.items()}
        self.assertEqual(
            documented, in_code,
            "The flags of virusmapper/core/flags.py are not the ones in section 3 of "
            "docs/project/DATA_CONTRACT.md. Change the table there in the same commit.")

    def test_the_constraints_example_has_the_keys_of_the_block_the_code_writes(self):
        """Section 5.1 shows every key of ``constraints.as_record()`` and no other."""

        lines = key_differences(example("constraints"), constraints.as_record())
        self.assertEqual(lines, [], HOW_TO_REPAIR % (
            "constraints.as_record()", "constraints", "\n  ".join(lines)))

    def test_the_quality_floor_counts_sequences_and_removes_nothing(self):
        """Section 4.1: ``--min-base-phred`` changes one flag, and no read and no base.

        If the floor is made to remove or mask something, this fails on
        purpose: change sections 3 and 4.1 of the contract in the same commit.
        """

        from virusmapper.core import dedup
        from virusmapper.core.flags import FlagSet

        work = tempfile.mkdtemp(prefix="virusmapper-contract-floor-")
        self.addCleanup(shutil.rmtree, work, ignore_errors=True)
        reads = os.path.join(READS, "demo_negative_R1.fastq.gz")
        written = {}
        for floor in (0, 41):
            raised = FlagSet()
            path = os.path.join(work, "floor-%d.fasta" % floor)
            collapsed, count = dedup.collapse([reads], path, min_base_phred=floor, flags=raised)
            written[floor] = (read(path), collapsed.total_reads, count,
                              "input_quality_low" in raised)
        self.assertEqual(written[0][:3], written[41][:3])
        self.assertEqual((written[0][3], written[41][3]), (False, True))

    def test_a_failed_run_writes_a_manifest_with_the_documented_keys(self):
        """A run that cannot read its catalogue leaves a manifest, and only a manifest."""

        from virusmapper.core import pipeline

        work = tempfile.mkdtemp(prefix="virusmapper-contract-failed-")
        self.addCleanup(shutil.rmtree, work, ignore_errors=True)
        with self.assertRaises((FileNotFoundError, KeyError, ValueError, OSError)):
            pipeline.run(r1=os.path.join(READS, "demo_negative_R1.fastq.gz"),
                         database=os.path.join(work, "no-such-catalogue"),
                         output_root=os.path.join(work, "out"))
        (folder,) = os.listdir(os.path.join(work, "out"))
        failed = Run(os.path.join(work, "out", folder))
        self.assertEqual(failed.manifest["status"], "failed")
        self.assertEqual(failed.manifest["catalogue"], {})
        self.assertNotIn("catalogue_mask", failed.manifest)
        lines = key_differences(example("manifest"), failed.manifest, optional_keys("manifest"))
        self.assertEqual(lines, [], HOW_TO_REPAIR % (
            "run_manifest.json of a failed run", "manifest", "\n  ".join(lines)))
        self.assertEqual(failed.names, sorted(expected_files(failed)))
        self.assertEqual(failed.manifest["constraints"], constraints.as_record())


# --- 3. the results folder against the contract (rules 1 and 12) -------------------

#: When a file of section 5.2 is in the folder, by the words of the column "Written".
#: A new wording in that column needs a line here that says when it applies.
WRITTEN = {
    "every run": lambda run: True,
    "every completed run": lambda run: run.manifest["status"] == "completed",
    "with the default search": lambda run: (
        run.payload is not None and run.payload["run"]["aligner"] == "dc-megablast"),
    "only with `--aligner magicblast`": lambda run: (
        run.payload is not None and run.payload["run"]["aligner"] == "magicblast"),
    "only when a reference is called `detected` or `weak`": lambda run: (
        run.payload is not None
        and any(record["call"] in ("detected", "weak") for record in run.payload["viruses"])),
    "only with `--keep-intermediates`": lambda run: run.kept,
    "only with `--keep-intermediates` and `--host-db`": lambda run: run.kept and run.host,
    "only by `virusmapper report`": lambda run: False,
}

BLOCK = "the constraint block"
NOTICE = "the confirmation notice"

#: What each file a person reads carries, by its name in section 5.2 of the contract.
#: A new kind of file needs a line here, or a line with a reason in NEEDS_NEITHER.
CARRIES = {
    "run_manifest.json": BLOCK,
    "<sample>_results.json": BLOCK,
    "<sample>_summary.tsv": NOTICE,             # in the comment lines above the header
    "<sample>_consensus.fasta": NOTICE,         # its short form, in every header
    "<sample>_report.pdf": NOTICE,              # on every page
    "<sample>_report_light.pdf": NOTICE,
    "<sample>_report_full.pdf": NOTICE,
    "<sample>_report_full_light.pdf": NOTICE,
}

#: The files that carry neither, each with the reason. Read section 5.1 of the
#: contract before a name is added: a file that states a call, a score or the
#: name of a virus is a file a person reads, and belongs in CARRIES.
NEEDS_NEITHER = {
    "<sample>_hits.jsonl": (
        "A program reads it, not a person. Every line is one alignment record of section 2, "
        "all with the same keys, so a line of words would break the format. A line holds an "
        "accession and positions: no call, no score, no name of a virus. The manifest beside "
        "it lists the file with its checksum and carries the constraint block."),
    "<sample>_hits.tsv": (
        "BLAST+ writes this table itself, and VirusMAPPER does not change it. It holds "
        "alignments only: no call, no score, no name of a virus."),
    "<sample>.sam": (
        "Magic-BLAST writes this file itself, and VirusMAPPER does not change it."),
    "<sample>_nr.fasta": (
        "It holds the reads of the sample and no result, and is kept only on request."),
    "<sample>_nr_nohost.fasta": (
        "It holds the reads of the sample and no result, and is kept only on request."),
}


def expected_files(run):
    """Return the file names that section 5.2 of the contract says this run's folder holds."""

    names = []
    for row in table("results-folder"):
        when = row[1]
        if when not in WRITTEN:
            raise AssertionError(
                "Section 5.2 of the contract says a file is written %r. tests/test_contract.py "
                "does not know these words: add them to WRITTEN with the rule they stand for."
                % when)
        if WRITTEN[when](run):
            names.append(plain(row[0]).replace("<sample>", run.sample or ""))
    return names


def pages_of(path):
    """Return the words of each page of a PDF file, one text for each page."""

    return [" ".join(page) for page in pdfcanvas.text_of(path)]


def what_is_missing_in(path, pattern):
    """Return what a file should carry and does not, or an empty text if it carries it."""

    if CARRIES[pattern] == BLOCK:
        return "" if load(path).get("constraints") == constraints.as_record() else BLOCK
    if pattern.endswith(".pdf"):
        texts = pages_of(path)
    elif pattern.endswith(".fasta"):
        texts = [line for line in read(path).splitlines() if line.startswith(">")]
        return "" if texts and all(
            constraints.fasta_header_notice() in text for text in texts) else NOTICE
    else:
        texts = [" ".join(line for line in read(path).splitlines() if line.startswith("#"))]
    return "" if texts and all(constraints.CONFIRMATION in text for text in texts) else NOTICE


class ResultsFolderTests(RealRunTests):
    """The files of the three runs are the files, columns and keys of the contract."""

    def test_the_folder_holds_exactly_the_files_the_contract_lists(self):
        """Section 5.2 names every file of a results folder, and no run writes another."""

        for name, run in self.runs.items():
            self.assertEqual(
                run.names, sorted(expected_files(run)),
                "The results folder of %s does not hold the files that section 5.2 of "
                "docs/project/DATA_CONTRACT.md lists. A new file needs a row in that table, "
                "and a line in CARRIES or NEEDS_NEITHER of tests/test_contract.py." % name)

    def test_the_consensus_file_is_there_only_when_a_reference_is_called(self):
        """The two samples with a call have the file, and the sample with none has not."""

        self.assertIn("demo_positive_R1_consensus.fasta", self.runs["demo_positive"].names)
        self.assertIn("demo_divergent_R1_consensus.fasta", self.runs["demo_divergent"].names)
        self.assertNotIn("demo_negative_R1_consensus.fasta", self.runs["demo_negative"].names)

    def test_the_header_of_the_summary_table_is_the_documented_columns_in_order(self):
        """The header line is section 5.6 of the contract and ``SUMMARY_COLUMNS``."""

        documented = [plain(row[0]) for row in table("summary-columns")]
        for name, run in self.runs.items():
            lines = read(run.path("_summary.tsv")).splitlines()
            comments = [line for line in lines if line.startswith("#")]
            header = lines[len(comments)].split("\t")
            self.assertEqual(len(comments), 3, name)
            self.assertEqual(header, documented, name)
            self.assertEqual(header, list(report.SUMMARY_COLUMNS), name)

    def test_the_results_file_has_exactly_the_documented_keys(self):
        """The seven keys of section 4.4, and the keys of its ``run`` block."""

        for name, run in self.runs.items():
            self.assertDocumented("results-json", run.payload, "*_results.json of " + name)
            self.assertDocumented("results-run", run.payload["run"],
                                  "the run block of " + name)
            self.assertIsNone(run.payload["run"]["host_subtraction"], name)

    def test_every_evidence_record_has_exactly_the_documented_keys(self):
        """Each record of ``viruses`` has the keys of section 4, at every depth."""

        seen = 0
        for name, run in self.runs.items():
            for record in run.payload["viruses"]:
                seen += 1
                self.assertDocumented("evidence-record", record,
                                      "the record of %s in %s" % (record["reference"], name))
                self.assertEqual(len(record["position_bins"]), 100)
                self.assertEqual(record["consensus"]["called_positions"],
                                 record["consensus"]["reference_length"])
        self.assertGreater(seen, 0)

    def test_every_hit_line_has_exactly_the_documented_keys(self):
        """Each line of ``*_hits.jsonl`` has the nine keys of section 2."""

        documented = sorted(example("hit-record"))
        seen = 0
        for name, run in self.runs.items():
            for line in run.hits():
                seen += 1
                if sorted(line) != documented:
                    self.assertDocumented("hit-record", line, "a line of *_hits.jsonl of " + name)
        self.assertGreater(seen, 0)

    def test_the_manifest_has_exactly_the_documented_keys(self):
        """``run_manifest.json`` has the keys of section 5, at every depth."""

        for name, run in self.runs.items():
            self.assertDocumented("manifest", run.manifest, "run_manifest.json of " + name)
            self.assertEqual(run.manifest["catalogue"], run.payload["catalogue"], name)

    def test_every_flag_record_has_exactly_the_documented_keys(self):
        """A raised flag is one record of section 3, in the results and in the manifest."""

        for name, run in self.runs.items():
            self.assertEqual(run.payload["flags"], run.manifest["flags"], name)
            self.assertTrue(run.manifest["flags"], name)
            for record in run.manifest["flags"]:
                self.assertDocumented("flag-record", record,
                                      "the flag %s of %s" % (record["flag"], name))
                self.assertIn(record["flag"], flags.VOCABULARY)

    def test_the_constraint_block_in_a_file_has_exactly_the_documented_keys(self):
        """The block of section 5.1 is in the results file and in the manifest."""

        for name, run in self.runs.items():
            self.assertDocumented("constraints", run.payload["constraints"],
                                  "the constraints of *_results.json of " + name)
            self.assertDocumented("constraints", run.manifest["constraints"],
                                  "the constraints of run_manifest.json of " + name)

    def test_every_kind_of_file_is_said_to_carry_a_notice_or_to_need_none(self):
        """Each file of section 5.2 is in CARRIES or in NEEDS_NEITHER, and in one only."""

        listed = {plain(row[0]) for row in table("results-folder")}
        self.assertEqual(set(CARRIES) & set(NEEDS_NEITHER), set())
        self.assertEqual(
            set(CARRIES) | set(NEEDS_NEITHER), listed,
            "Section 5.2 of the contract and tests/test_contract.py do not name the same "
            "files. For a new file, say in CARRIES whether it carries the confirmation notice "
            "or the constraint block, or say in NEEDS_NEITHER why it needs neither.")
        for pattern, reason in NEEDS_NEITHER.items():
            self.assertGreater(len(reason), 40, pattern)

    def test_every_file_a_person_reads_carries_the_notice_or_the_constraint_block(self):
        """Each file of the three folders carries what CARRIES says, read from the file."""

        for name, run in self.runs.items():
            for entry in run.names:
                pattern = run.pattern_of(entry)
                self.assertIn(
                    pattern, set(CARRIES) | set(NEEDS_NEITHER),
                    "%s wrote %s, a kind of file that tests/test_contract.py does not know. "
                    "Say in CARRIES whether it carries the confirmation notice or the "
                    "constraint block, or say in NEEDS_NEITHER why it needs neither."
                    % (name, entry))
                if pattern in CARRIES:
                    self.assertEqual(
                        what_is_missing_in(os.path.join(run.directory, entry), pattern), "",
                        "%s of %s does not carry %s" % (entry, name, CARRIES[pattern]))

    def test_the_other_reports_that_report_writes_carry_the_notice_too(self):
        """The light and the full PDF have the names of section 5.2 and the notice."""

        run = self.runs["demo_positive"]
        folder = os.path.join(self.work, "copy")
        shutil.copytree(run.directory, folder)
        for extra in (("--paper", "light"), ("--full",), ("--full", "--paper", "light")):
            code, _printed = command("report", folder, "--pdf", *extra)
            self.assertEqual(code, 0, extra)
        written = sorted(set(os.listdir(folder)) - set(run.names))
        self.assertEqual(written, [run.sample + ending for ending in (
            "_report_full.pdf", "_report_full_light.pdf", "_report_light.pdf")])
        for entry in written:
            pattern = run.pattern_of(entry)
            self.assertEqual(what_is_missing_in(os.path.join(folder, entry), pattern), "", entry)

    def test_the_text_report_carries_the_confirmation_notice(self):
        """What ``virusmapper report`` prints holds the notice, for a sample with no hit too."""

        for name, run in self.runs.items():
            code, printed = command("report", run.directory)
            self.assertEqual(code, 0, name)
            flat = " ".join(printed.replace("!", " ").split())
            self.assertIn(constraints.CONFIRMATION, flat, name)
            self.assertIn(constraints.SCOPE, flat, name)

    def test_every_record_and_every_file_says_that_confirmation_is_required(self):
        """``confirmation_required`` is true on the file and on each record."""

        for name, run in self.runs.items():
            self.assertIs(run.payload["confirmation_required"], True, name)
            for record in run.payload["viruses"]:
                self.assertIs(record["confirmation_required"], True, name)


# --- 4. numbers, not only calls (rule 15) -------------------------------------------

#: Said when a number of the bundled samples is not the recorded one.
NUMBERS_MOVED = (
    "\nThe numbers of the bundled samples changed:\n  %s\n"
    "If that is intended, run `python3 scripts/make_golden.py` and say why in "
    "docs/project/CHANGELOG.md, in the same commit.\n"
    "If it is not intended, look at the change: the calls can stay the same while a number "
    "moves."
)


class GoldenFileTests(unittest.TestCase):
    """The recorded numbers and the script that writes them, without a run."""

    def test_the_file_is_what_the_script_would_write(self):
        """Nobody changed ``demo_numbers.json`` by hand: it is the script's own text."""

        self.assertEqual(
            read(make_golden.GOLDEN), make_golden.as_text(make_golden.read_golden()),
            "tests/golden/demo_numbers.json is not as scripts/make_golden.py writes it. "
            "Do not edit it by hand: run the script.")

    def test_it_holds_the_three_samples_and_the_references_of_testdata_json(self):
        """The recorded references are the ones whose calls ``testdata.json`` records."""

        recorded = make_golden.read_golden()
        expected = {sample["sample"]: sorted(sample["expected_calls"])
                    for sample in load(os.path.join(REPO, "testdata", "testdata.json"))["samples"]}
        self.assertEqual({name: sorted(numbers["references"])
                          for name, numbers in recorded.items()}, expected)

    def test_every_numeric_field_of_the_contract_s_record_is_recorded(self):
        """A number of the evidence record of section 4 has a place in the file."""

        documented = sorted(make_golden.numeric_fields(example("evidence-record")))
        for name, numbers in make_golden.read_golden().items():
            for reference, fields in numbers["references"].items():
                self.assertEqual(sorted(fields), documented, "%s %s" % (name, reference))

    def test_a_moved_number_is_named_with_both_values(self):
        """One changed number gives one line that says where, what was, and what is."""

        recorded = make_golden.read_golden()
        fresh = copy.deepcopy(recorded)
        fresh["demo_positive"]["references"]["NC_001616.1"]["evenness"] = 0.5
        fresh["demo_positive"]["references"]["NC_001616.1"]["position_bins"][1] += 1
        fresh["demo_divergent"]["run"]["reads_aligned"] = 1
        self.assertEqual(make_golden.differences(recorded, fresh), [
            "demo_divergent run.reads_aligned: recorded 2292, this run 1",
            "demo_positive NC_001616.1 evenness: recorded 0.9927, this run 0.5",
            "demo_positive NC_001616.1 position_bins: 1 of 100 places differ, the first at "
            "place 2: recorded 8, this run 9"])

    def test_a_reference_that_comes_or_goes_is_named(self):
        """A reference that is reported now, or no longer, is one line each."""

        recorded = make_golden.read_golden()
        fresh = copy.deepcopy(recorded)
        gone = fresh["demo_positive"]["references"].pop("NC_011620.1")
        fresh["demo_negative"]["references"]["NC_011620.1"] = gone
        self.assertEqual(make_golden.differences(recorded, fresh), [
            "demo_negative NC_011620.1: reported now and not recorded",
            "demo_positive NC_011620.1: recorded and not reported now"])


class GoldenNumberTests(RealRunTests):
    """A fresh run of the three samples gives the recorded numbers, exactly.

    The numbers were the same with BLAST+ 2.12, 2.16 and 2.17, each with an
    index it built itself, so no tolerance is used: every number is compared
    with ``==``.
    """

    def test_the_numbers_of_the_bundled_samples_are_the_recorded_ones(self):
        """Read totals and every numeric field of every record, against the file."""

        fresh = {name: make_golden.numbers_of(run.payload) for name, run in self.runs.items()}
        moved = make_golden.differences(make_golden.read_golden(), fresh)
        self.assertEqual(moved, [], NUMBERS_MOVED % "\n  ".join(moved[:40]))

    def test_the_recorded_calls_and_the_recorded_numbers_are_of_the_same_run(self):
        """The calls of ``testdata.json`` belong to the references the numbers are for."""

        samples = load(os.path.join(REPO, "testdata", "testdata.json"))["samples"]
        for sample in samples:
            run = self.runs[sample["sample"]]
            calls = {record["reference"]: record["call"] for record in run.payload["viruses"]}
            self.assertEqual(calls, sample["expected_calls"], sample["sample"])


#: The fields of ``*_results.json`` that two runs of one sample do not share.
RESULTS_VARY = (
    "run.run_id",              # a new random id for each run
    "run.results_folder",      # the name holds the date, the time and the id
    "run.started_at",
)

#: The fields of ``run_manifest.json`` that two runs of one sample do not share,
#: found by reading ``virusmapper/core/manifest.py`` and ``pipeline.py``.
MANIFEST_VARIES = (
    "run_id",
    "results_folder.name",                         # holds the date, the time and the id
    "results_folder.fields.date",
    "results_folder.fields.time",
    "results_folder.fields.id",
    "started_at",
    "finished_at",
    "stages[].duration_s",
    "outputs",                                     # compared apart, by `outputs_of`
    "report_pdf.seconds",
    "resources.peak_memory_mb.virusmapper",
    "resources.peak_memory_mb.search_programs",
)

#: A whole line of the PDF report that two runs of one sample do not share.
PDF_VARIES = (
    r"results-(TEST|RUN)-\S+",                         # the folder name
    r"[0-9a-f]{12}",                                   # the run id
    r"\d{4}-\d\d-\d\d \d\d:\d\d:\d\d [+-]\d\d:\d\d",     # when the run started
    r".* Run [0-9a-f]{12}, sample .*",                 # the line at the foot of each page
    r"[0-9a-f]{16}",                                   # the checksum of the results file
)

VARIES = "(varies)"


def without(document, paths):
    """Return a copy of a document with the value at each dotted path replaced by a mark."""

    masked = copy.deepcopy(document)
    for path in paths:
        _mask(masked, path.split("."))
    return masked


def _mask(node, parts):
    """Replace the value at a path given as a list of keys; ``key[]`` means every item."""

    key, rest = parts[0], parts[1:]
    many = key.endswith("[]")
    key = key[:-2] if many else key
    if not isinstance(node, dict) or key not in node:
        return
    if many:
        for item in node[key]:
            _mask(item, rest)
    elif rest:
        _mask(node[key], rest)
    else:
        node[key] = VARIES


def outputs_of(manifest):
    """Return the output files of a manifest without what differs between two runs.

    The path holds the folder, so only the file name is kept. The results file
    holds the run id, so its checksum varies. The PDF prints times and memory,
    so its size and its checksum vary.
    """

    rows = []
    for entry in manifest["outputs"]:
        varies = {"results_json": ("sha256",), "report_pdf": ("sha256", "bytes")}
        row = dict(entry, path=os.path.basename(entry["path"]))
        for key in varies.get(entry["kind"], ()):
            row[key] = VARIES
        rows.append(row)
    return rows


def pdf_lines_that_differ(first, second):
    """Return the lines of two PDF reports that differ and are not allowed to.

    Each report is given as its pages, and a page as its lines of text. A line
    may differ if it is one of ``PDF_VARIES``, if it is the peak memory, or if
    it is a number of seconds in the table of stages.
    """

    found = []
    if [len(page) for page in first] != [len(page) for page in second]:
        return ["the two reports do not have the same number of lines on each page"]
    for one, two in zip(first, second):
        in_seconds = False
        for index, (left, right) in enumerate(zip(one, two)):
            if left == "Seconds":
                in_seconds = True
            elif left.startswith("Seconds are "):
                in_seconds = False
            if left == right:
                continue
            allowed = any(re.fullmatch(pattern, left) and re.fullmatch(pattern, right)
                          for pattern in PDF_VARIES)
            allowed = allowed or (index > 0 and one[index - 1] == "Peak memory")
            allowed = allowed or (in_seconds and re.fullmatch(r"\d+\.\d\d", left)
                                  and re.fullmatch(r"\d+\.\d\d", right))
            if not allowed:
                found.append("%r / %r" % (left, right))
    return found


class SameAgainTests(RealRunTests):
    """One sample run twice: everything is the same but times, dates, ids and memory."""

    @classmethod
    def setUpClass(cls):
        """Run the positive sample a second time."""

        super().setUpClass()
        cls.first = cls.runs["demo_positive"]
        cls.second = run_sample("demo_positive", os.path.join(cls.work, "again"))

    def test_the_two_folders_are_not_the_same_folder(self):
        """Each run has its own id and its own folder, so nothing was read twice."""

        self.assertNotEqual(self.first.directory, self.second.directory)
        self.assertNotEqual(self.first.manifest["run_id"], self.second.manifest["run_id"])
        self.assertEqual(self.first.names, self.second.names)

    def test_the_tables_the_hits_and_the_consensus_are_the_same_bytes(self):
        """Four files hold no time and no id, and are the same byte for byte."""

        for ending in ("_summary.tsv", "_hits.jsonl", "_hits.tsv", "_consensus.fasta"):
            with open(self.first.path(ending), "rb") as one, \
                    open(self.second.path(ending), "rb") as two:
                self.assertEqual(one.read(), two.read(), ending)

    def test_the_results_file_differs_only_in_the_id_the_folder_and_the_start(self):
        """Every record, flag and threshold is the same; three fields of ``run`` vary."""

        self.assertEqual(without(self.first.payload, RESULTS_VARY),
                         without(self.second.payload, RESULTS_VARY))

    def test_the_manifest_differs_only_in_ids_times_and_memory(self):
        """What is left of the manifest without ``MANIFEST_VARIES`` is the same."""

        self.assertEqual(without(self.first.manifest, MANIFEST_VARIES),
                         without(self.second.manifest, MANIFEST_VARIES))
        self.assertEqual(outputs_of(self.first.manifest), outputs_of(self.second.manifest))

    def test_the_pdf_report_differs_only_in_ids_times_memory_and_one_checksum(self):
        """Every other line of the two PDF reports is the same, page by page."""

        self.assertEqual(
            pdf_lines_that_differ(pdfcanvas.text_of(self.first.path("_report.pdf")),
                                  pdfcanvas.text_of(self.second.path("_report.pdf"))), [])

    def test_a_line_that_may_not_differ_is_found(self):
        """The comparison of two PDF reports sees a changed figure and allows a changed time."""

        lines = [line for page in pdfcanvas.text_of(self.first.path("_report.pdf"))
                 for line in page]
        changed = list(lines)
        changed[changed.index("2,400")] = "2,401"
        seconds = changed.index("Seconds") + 4
        self.assertRegex(changed[seconds], r"^\d+\.\d\d$")
        changed[seconds] = "99.99"
        self.assertEqual(pdf_lines_that_differ([lines], [changed]), ["'2,400' / '2,401'"])
        changed[changed.index("min reads") + 1] = "11.00"
        self.assertEqual(pdf_lines_that_differ([lines], [changed]),
                         ["'2,400' / '2,401'", "'10' / '11.00'"])

    def test_the_pdf_that_report_writes_again_is_the_pdf_of_the_run(self):
        """Section 5.4: the report written later cannot differ, and the manifest stays true.

        Both parts fail today, for the two cases in ``KNOWN_UNTIL_FIXED``.
        """

        from virusmapper.core.catalogue import file_sha256

        folder = os.path.join(self.work, "again-pdf", os.path.basename(self.first.directory))
        shutil.copytree(self.first.directory, folder)
        name = self.first.sample + "_report.pdf"
        before = pdfcanvas.text_of(os.path.join(folder, name))
        code, _printed = command("report", folder, "--pdf")
        self.assertEqual(code, 0)
        after = pdfcanvas.text_of(os.path.join(folder, name))

        own_row = [name, "report_pdf"]
        listed = [page for page in after if name in page
                  and page[page.index(name):page.index(name) + 2] == own_row]
        if "report --pdf lists the report it replaces" in KNOWN_UNTIL_FIXED:
            self.assertTrue(listed, "This fault is repaired. Remove its line from "
                            "KNOWN_UNTIL_FIXED in tests/test_contract.py.")
            for page in listed:
                del page[page.index(name):page.index(name) + 4]
        self.assertEqual(before, after)

        (entry,) = [item for item in load(os.path.join(folder, "run_manifest.json"))["outputs"]
                    if item["kind"] == "report_pdf"]
        true_now = entry["sha256"] == file_sha256(os.path.join(folder, name))
        if "report --pdf leaves the old checksum in the manifest" in KNOWN_UNTIL_FIXED:
            self.assertFalse(true_now, "This fault is repaired. Remove its line from "
                             "KNOWN_UNTIL_FIXED in tests/test_contract.py.")
        else:
            self.assertTrue(true_now, "the manifest does not hold the checksum of the PDF")


# --- 5. numbers shown equal numbers computed (rule 17) ------------------------------

#: How a cell of ``*_summary.tsv`` is made from a field, by the words of section 5.6.
SUMMARY_FORMS = {
    "text": lambda cell, value: cell == str(value),
    "number": lambda cell, value: make_golden.is_number(value) and float(cell) == value,
    "true or false": lambda cell, value: isinstance(value, bool) and cell == str(value).lower(),
    "names joined by `;`": lambda cell, value: cell == ";".join(value),
}

#: How a cell of the text report is made from a field, by the words of section 5.6.
TEXT_FORMS = {
    "text": lambda cell, value: cell == str(value),
    "text, 30 characters at most": lambda cell, value: cell == " ".join(str(value)[:30].split()),
    "number": lambda cell, value: make_golden.is_number(value) and float(cell) == value,
    "times 100, one decimal, then %": lambda cell, value: cell == "%.1f%%" % (100 * value),
    "one decimal, then %": lambda cell, value: cell == "%.1f%%" % value,
    "one decimal": lambda cell, value: cell == "%.1f" % value,
}


def rows_of_the_text_report(printed):
    """Return the head line of the table of a text report and its rows, cut into cells.

    A row is cut from the right, because the name of a reference has spaces
    in it and the call and the five figures have none.
    """

    lines = printed.splitlines()
    start = next(index for index, line in enumerate(lines) if line.startswith("ACCESSION"))
    rows = []
    for line in lines[start + 1:]:
        if not line.strip():
            break
        if line.startswith(" "):
            continue
        parts = line.split()
        rows.append([parts[0], " ".join(parts[1:-6])] + parts[-6:])
    return " ".join(lines[start].split()), rows


class ShownNumberTests(RealRunTests):
    """A number that a person sees is the number in ``*_results.json``."""

    def with_records(self):
        """Return the runs that report a reference: the positive and the divergent sample."""

        return {name: run for name, run in self.runs.items() if run.payload["viruses"]}

    def test_two_samples_report_a_reference_and_one_reports_none(self):
        """The tests below read three records in two runs, and not an empty list."""

        self.assertEqual(sorted(self.with_records()), ["demo_divergent", "demo_positive"])
        self.assertEqual(self.runs["demo_negative"].payload["viruses"], [])

    def test_every_cell_of_the_summary_table_is_the_field_of_the_results_file(self):
        """Each cell is the field that section 5.6 names, with no rounding of its own."""

        columns = table("summary-columns")
        for form in {row[2] for row in columns}:
            self.assertIn(form, SUMMARY_FORMS, "section 5.6 uses words this test does not know")
        for name, run in self.runs.items():
            lines = [line for line in read(run.path("_summary.tsv")).split("\n")
                     if line and not line.startswith("#")]
            self.assertEqual(len(lines) - 1, len(run.payload["viruses"]), name)
            for line, record in zip(lines[1:], run.payload["viruses"]):
                cells = line.split("\t")
                self.assertEqual(len(cells), len(columns), name)
                for cell, (column, path, form) in zip(cells, columns):
                    value = field(record, plain(path))
                    self.assertTrue(
                        SUMMARY_FORMS[form](cell, value),
                        "%s %s: the column %s shows %r, and the results file has %r"
                        % (name, record["reference"], column, cell, value))

    def test_every_cell_of_the_text_report_is_the_field_after_the_documented_rounding(self):
        """Each cell is the field that section 5.6 names, shown as that section says."""

        columns = table("text-report-columns")
        for form in {row[2] for row in columns}:
            self.assertIn(form, TEXT_FORMS, "section 5.6 uses words this test does not know")
        for name, run in self.with_records().items():
            code, printed = command("report", run.directory)
            self.assertEqual(code, 0, name)
            head, rows = rows_of_the_text_report(printed)
            self.assertEqual(head, " ".join(plain(row[0]) for row in columns), name)
            self.assertEqual(len(rows), len(run.payload["viruses"]), name)
            for cells, record in zip(rows, run.payload["viruses"]):
                for cell, (column, path, form) in zip(cells, columns):
                    value = field(record, plain(path))
                    self.assertTrue(
                        TEXT_FORMS[form](cell, value),
                        "%s %s: the column %s shows %r, and the results file has %r"
                        % (name, record["reference"], plain(column), cell, value))

    def test_the_reads_of_a_reference_are_its_lines_in_the_hits_file(self):
        """``reads.unique`` is the count of lines, and ``reads.total`` the reads they stand for."""

        for name, run in self.runs.items():
            lines, reads = {}, {}
            for hit in run.hits():
                lines[hit["reference"]] = lines.get(hit["reference"], 0) + 1
                reads[hit["reference"]] = (
                    reads.get(hit["reference"], 0) + hit["query_multiplicity"])
            self.assertEqual(sorted(lines),
                             sorted(record["reference"] for record in run.payload["viruses"]),
                             name)
            total = run.payload["run"]["total_reads"]
            for record in run.payload["viruses"]:
                where = "%s %s" % (name, record["reference"])
                self.assertEqual(record["reads"]["unique"], lines[record["reference"]], where)
                self.assertEqual(record["reads"]["total"], reads[record["reference"]], where)
                self.assertEqual(sum(record["position_bins"]), record["reads"]["unique"], where)
                self.assertEqual(record["reads"]["rpm"],
                                 round(1000000.0 * record["reads"]["total"] / total, 2), where)

    def test_the_read_totals_of_the_run_count_each_read_once(self):
        """``reads_aligned`` is the reads of the distinct sequences in the hits file."""

        for name, run in self.runs.items():
            block = run.payload["run"]
            each_once = {hit["query_id"]: hit["query_multiplicity"] for hit in run.hits()}
            self.assertEqual(block["reads_aligned"], sum(each_once.values()), name)
            self.assertEqual(block["reads_unaligned"],
                             block["total_reads"] - block["reads_aligned"], name)
            self.assertEqual(block["total_reads"], run.manifest["inputs"][0]["reads"], name)
            self.assertEqual(block["collapsed_reads"], run.manifest["stages"][0]["out"], name)

    def test_in_the_bundled_samples_no_read_counts_for_two_references(self):
        """Here the reads of the records add up to ``reads_aligned``: no sequence has two lines."""

        for name, run in self.runs.items():
            hits = run.hits()
            self.assertEqual(len({hit["query_id"] for hit in hits}), len(hits), name)
            self.assertEqual(sum(record["reads"]["total"] for record in run.payload["viruses"]),
                             run.payload["run"]["reads_aligned"], name)

    def test_a_read_is_counted_for_one_reference_and_a_tie_is_named(self):
        """With one genome under two names, each read is counted once, and the tie is said.

        This is what sections 2 and 4.4 of the contract say. The bundled
        samples cannot show it, so a catalogue is made here that holds Potato
        virus Y twice. Every read fits both records equally well: one record
        takes them all, says that all of them are tied, and names the other.
        """

        from virusmapper.core import seqio

        folder = os.path.join(self.work, "two-names")
        os.makedirs(folder)
        document = load(os.path.join(CATALOGUE, "catalogue.json"))
        (record,) = [item for item in document["records"] if item["accession"] == "NC_001616.1"]
        twin = dict(copy.deepcopy(record), accession="TWIN_OF_PVY.1")
        document.update(catalogue_id="two-names", catalogue_class="custom",
                        records=[record, twin], record_count=2)
        with open(os.path.join(folder, "catalogue.json"), "w", encoding="utf-8") as handle:
            json.dump(document, handle)
        with open(os.path.join(folder, "sequences.fasta"), "w", encoding="utf-8") as handle:
            for header, sequence in seqio.read_fasta(os.path.join(CATALOGUE, "sequences.fasta")):
                if header.split()[0] == "NC_001616.1":
                    handle.write(">NC_001616.1\n%s\n>TWIN_OF_PVY.1\n%s\n" % (sequence, sequence))
        code, _printed = command("db", "index", folder)
        self.assertEqual(code, 0)
        run = run_sample("demo_positive", os.path.join(self.work, "two-names-out"), folder)

        records = run.payload["viruses"]
        aligned = run.payload["run"]["reads_aligned"]
        self.assertEqual([item["reference"] for item in records], ["NC_001616.1"])
        (only,) = records
        self.assertEqual(only["reads"]["total"], aligned)
        self.assertEqual(only["reads"]["tied"], aligned)
        self.assertEqual(only["tied_with"], ["TWIN_OF_PVY.1"])
        self.assertIn("ref_reads_tied", only["flags"])
        self.assertLessEqual(only["reads"]["rpm"], 1000000.0)
        # Every alignment is still in the hits file: two for a sequence, one counted.
        per_sequence = {}
        for hit in run.hits():
            per_sequence.setdefault(hit["query_id"], []).append(hit)
        self.assertEqual({len(lines) for lines in per_sequence.values()}, {2})
        self.assertEqual({sum(1 for line in lines if line["counted"])
                          for lines in per_sequence.values()}, {1})
        self.assertEqual({line["reference"] for lines in per_sequence.values()
                          for line in lines if line["counted"]}, {"NC_001616.1"})
        # The manifest says how many alignments were found and how many were not counted.
        (scored,) = [stage for stage in run.manifest["stages"] if stage["name"] == "consensus"]
        self.assertEqual(scored["in"], 2 * len(per_sequence))
        self.assertEqual(scored["dropped"], len(per_sequence))
        self.assertEqual(run.manifest["manifest_version"], "1.3")


# --- 6. defaults in one place (rule 20) ---------------------------------------------

#: A default as a help string or a row of the arguments page writes it: (default 10).
WRITTEN_DEFAULT = re.compile(r"\(default:? (`[^`]+`|-?[0-9][0-9.e-]*)")
#: The other form of the arguments page: `dark` (the default).
NAMED_DEFAULT = re.compile(r"`([^`]+)` \((?:[^()`]*, )?(?:the )?default\)")


def commands():
    """Return the options of every command by its path; the program itself is ``virusmapper``."""

    import argparse

    from virusmapper.cli import build_parser

    found = {}

    def walk(parser, path):
        """Collect the options of one parser, then those of its subcommands."""

        own = []
        for action in parser._actions:
            if isinstance(action, argparse._SubParsersAction):
                for name, child in action.choices.items():
                    walk(child, path + [name])
            elif long_name(action) and long_name(action) != "--help":
                own.append(action)
        found[" ".join(path) or "virusmapper"] = own

    walk(build_parser(), [])
    return found


def long_name(action):
    """Return the name of an option that starts with two hyphens, or None."""

    return next((name for name in action.option_strings if name.startswith("--")), None)


def help_of(action):
    """Return the help text of an option as argparse would print it."""

    text = action.help or ""
    try:
        return text % dict(vars(action), prog="virusmapper")
    except (KeyError, TypeError, ValueError):
        return text


def has_default(action):
    """Return True if the parser gives an option a number or a word when it is left out."""

    import argparse

    default = action.default
    return (default is not None and not isinstance(default, bool)
            and default != argparse.SUPPRESS)


def same_value(written, default):
    """Return True if a default written in a document is the default of the program."""

    written = written.strip("`")
    try:
        return float(written) == float(default)
    except (TypeError, ValueError):
        return written == str(default)


def sections_of_the_arguments_page():
    """Return the text under the headings of the arguments page, by the command they name.

    A heading names its command in backticks: ``## `run` ...`` or
    ``### `db build```. Several headings may name the same command.
    """

    sections = {}
    current = None
    fenced = False
    for line in read(ARGUMENTS).splitlines():
        if line.startswith("```"):
            fenced = not fenced
        if line.startswith("#") and not fenced:
            heading = re.match(r"#{2,3} `([a-z ]+)`", line)
            current = heading.group(1) if heading else None
            continue
        if current is not None:
            sections.setdefault(current, []).append(line)
    return {name: "\n".join(lines) for name, lines in sections.items()}


def row_of(section, option):
    """Return the table row of an option in a section of the arguments page, or no text."""

    for line in section.splitlines():
        if line.startswith("| `%s` |" % option):
            return line
    return ""


def default_tables_of_the_arguments_page():
    """Return ``{option: default}`` from every table of the page with a column Default."""

    found = {}
    position = None
    for line in read(ARGUMENTS).splitlines():
        cells = [cell.strip() for cell in line.strip().strip("|").split("|")]
        if not line.startswith("|"):
            position = None
        elif "Default" in cells and position is None:
            position = cells.index("Default")
        elif position is not None and not set(cells[0]) <= set("-: "):
            found[plain(cells[0])] = cells[position]
    return found


def threshold_of(option):
    """Return the name of the threshold that an option sets: --min-reads sets min_reads."""

    return option.lstrip("-").replace("-", "_")


class DefaultsTests(unittest.TestCase):
    """``Thresholds.DEFAULTS`` is the code. Every place that writes a default agrees with it."""

    def test_every_threshold_is_an_option_of_run_with_the_same_name(self):
        """``min_reads`` is set by ``--min-reads``, and so on for each of the eleven."""

        options = {action.dest: long_name(action) for action in commands()["run"]}
        for name in Thresholds.DEFAULTS:
            self.assertIn(name, options, "run has no option for the threshold " + name)
            self.assertEqual(threshold_of(options[name]), name)

    def test_every_default_in_a_help_string_is_the_default_of_the_program(self):
        """"(default 0.5)" in a help text is the value the program uses."""

        thresholds_seen = []
        for path, actions in commands().items():
            for action in actions:
                written = WRITTEN_DEFAULT.search(help_of(action))
                where = "the help of %s %s" % (path, long_name(action))
                if written and has_default(action):
                    self.assertTrue(
                        same_value(written.group(1), action.default),
                        "%s says %s, and the parser's default is %r"
                        % (where, written.group(1), action.default))
                if path == "run" and action.dest in Thresholds.DEFAULTS:
                    # The help says the default in words, or the parser holds
                    # it and argparse prints it. One of the two must be there.
                    stated = written.group(1) if written else (
                        action.default if has_default(action) else None)
                    self.assertIsNotNone(stated, where + " does not state its default")
                    self.assertTrue(
                        same_value(str(stated), Thresholds.DEFAULTS[action.dest]),
                        "%s says %s, and Thresholds.DEFAULTS says %s"
                        % (where, stated, Thresholds.DEFAULTS[action.dest]))
                    thresholds_seen.append(action.dest)
        self.assertEqual(sorted(thresholds_seen), sorted(Thresholds.DEFAULTS))

    def test_the_contract_lists_every_threshold_with_its_default(self):
        """Section 4.1 of the contract has one row for each threshold, with its value."""

        documented = {threshold_of(plain(row[0])): row[1] for row in table("thresholds")}
        self.assertEqual(sorted(documented), sorted(Thresholds.DEFAULTS))
        for name, written in documented.items():
            self.assertTrue(
                same_value(written, Thresholds.DEFAULTS[name]),
                "Section 4.1 of docs/project/DATA_CONTRACT.md gives %s the default %s, and "
                "Thresholds.DEFAULTS says %s" % (name, written, Thresholds.DEFAULTS[name]))

    def test_the_example_manifest_of_the_contract_names_every_threshold(self):
        """``parameters.resolved`` in section 5 shows the eleven thresholds by name."""

        resolved = example("manifest")["parameters"]["resolved"]
        self.assertEqual(sorted(resolved), sorted(Thresholds.DEFAULTS))

    def test_the_arguments_page_lists_every_threshold_with_its_default(self):
        """The table of thresholds in ``docs/arguments.md`` has each one, with its value."""

        documented = {threshold_of(option): written
                      for option, written in default_tables_of_the_arguments_page().items()}
        self.assertEqual(sorted(documented), sorted(Thresholds.DEFAULTS))
        for name, written in documented.items():
            self.assertTrue(
                same_value(written, Thresholds.DEFAULTS[name]),
                "docs/arguments.md gives %s the default %s, and Thresholds.DEFAULTS says %s"
                % (name, written, Thresholds.DEFAULTS[name]))

    def test_every_option_of_every_command_is_under_the_heading_of_that_command(self):
        """Not only the options of ``run``: each command's options are in its own part."""

        sections = sections_of_the_arguments_page()
        for path, actions in commands().items():
            if not actions:
                continue
            self.assertIn(path, sections,
                          "docs/arguments.md has no heading that names `%s`" % path)
            for action in actions:
                option = long_name(action)
                self.assertTrue(
                    re.search(r"(?<![\w-])%s(?![\w-])" % re.escape(option), sections[path]),
                    "docs/arguments.md does not name %s under the heading of `%s`"
                    % (option, path))

    def test_every_default_written_in_the_arguments_page_is_the_default_of_the_parser(self):
        """A row that says "(default 10)" or "`dark` (the default)" agrees with the parser."""

        sections = sections_of_the_arguments_page()
        compared = 0
        for path, actions in commands().items():
            for action in actions:
                row = row_of(sections.get(path, ""), long_name(action))
                written = [found.group(1) for found in (
                    WRITTEN_DEFAULT.search(row), NAMED_DEFAULT.search(row)) if found]
                where = "docs/arguments.md, %s %s" % (path, long_name(action))
                for value in written:
                    compared += 1
                    self.assertTrue(same_value(value, action.default),
                                    "%s: the page says %s, and the parser's default is %r"
                                    % (where, value, action.default))
                if has_default(action):
                    self.assertTrue(written, where + ": the row does not state the default, "
                                    "which is %r. Write it as (default %s)."
                                    % (action.default, action.default))
        self.assertGreater(compared, 15)


class ChangedRunTests(RealRunTests):
    """One run from the command line: a changed threshold, a host database and kept files."""

    @classmethod
    def setUpClass(cls):
        """Cast Potato virus X as the host, and run the positive sample with ``--min-reads 5``."""

        super().setUpClass()
        from virusmapper.core import seqio, tools

        fasta = os.path.join(cls.work, "pvx-as-host.fasta")
        with open(fasta, "w", encoding="utf-8") as handle:
            for header, sequence in seqio.read_fasta(os.path.join(CATALOGUE, "sequences.fasta")):
                if header.split()[0] == "NC_011620.1":
                    handle.write(">%s\n%s\n" % (header.split()[0], sequence))
        stem = os.path.join(cls.work, "pvx-as-host")
        subprocess.run([tools.find("makeblastdb").path, "-in", fasta, "-dbtype", "nucl",
                        "-out", stem], check=True, capture_output=True)
        out = os.path.join(cls.work, "out")
        cls.code, cls.printed = command(
            "run", "--r1", os.path.join(READS, "demo_positive_R1.fastq.gz"),
            "--r2", os.path.join(READS, "demo_positive_R2.fastq.gz"),
            "--db", CATALOGUE, "--out", out, "--host-db", stem,
            "--min-reads", "5", "--keep-intermediates", "--yes")
        (folder,) = os.listdir(out)
        cls.changed = Run(os.path.join(out, folder), kept=True, host=True)

    def test_the_manifest_of_a_default_run_records_every_threshold_at_its_default(self):
        """``parameters.resolved`` is ``Thresholds.DEFAULTS``, and nothing is overridden."""

        for name, run in self.runs.items():
            parameters = run.manifest["parameters"]
            self.assertEqual(parameters["resolved"], Thresholds.DEFAULTS, name)
            self.assertEqual(parameters["overridden"], [], name)
            self.assertEqual(run.payload["thresholds"], Thresholds.DEFAULTS, name)
            self.assertNotIn("threshold_overridden",
                             [record["flag"] for record in run.manifest["flags"]], name)

    def test_an_override_on_the_command_line_is_written_into_the_manifest(self):
        """``--min-reads 5`` is the resolved value, and is named with the default it replaced."""

        self.assertEqual(self.code, 0)
        parameters = self.changed.manifest["parameters"]
        self.assertEqual(parameters["resolved"], dict(Thresholds.DEFAULTS, min_reads=5))
        self.assertEqual(parameters["overridden"], [
            {"name": "min_reads", "default": Thresholds.DEFAULTS["min_reads"], "value": 5}])

    def test_the_override_is_in_the_results_file_and_raises_its_flag(self):
        """The results file holds the changed value, and both files hold the flag."""

        self.assertEqual(self.changed.payload["thresholds"],
                         dict(Thresholds.DEFAULTS, min_reads=5))
        for records in (self.changed.payload["flags"], self.changed.manifest["flags"]):
            (raised,) = [record for record in records
                         if record["flag"] == "threshold_overridden"]
            self.assertEqual(raised["detail"], self.changed.manifest["parameters"]["overridden"])
        self.assertIn("threshold_overridden", self.printed)

    def test_the_folder_of_such_a_run_holds_exactly_the_files_the_contract_lists(self):
        """With ``--keep-intermediates`` and ``--host-db`` two more files of 5.2 are there."""

        self.assertEqual(self.changed.names, sorted(expected_files(self.changed)))
        for ending in ("_nr.fasta", "_nr_nohost.fasta"):
            self.assertIn(self.changed.sample + ending, self.changed.names)
        for entry in self.changed.names:
            self.assertIn(self.changed.pattern_of(entry), set(CARRIES) | set(NEEDS_NEITHER))

    def test_the_host_record_has_exactly_the_documented_keys(self):
        """The record of section 5 is in the manifest and in ``run.host_subtraction``."""

        self.assertDocumented("host-database", self.changed.manifest["host_database"],
                              "host_database of run_manifest.json")
        self.assertEqual(self.changed.payload["run"]["host_subtraction"],
                         self.changed.manifest["host_database"])
        self.assertGreater(self.changed.manifest["host_database"]["reads_removed"], 0)

    def test_its_files_have_exactly_the_documented_keys(self):
        """A run with a host stage and a flag with detail still has only documented keys."""

        self.assertDocumented("manifest", self.changed.manifest, "run_manifest.json")
        self.assertDocumented("results-json", self.changed.payload, "*_results.json")
        self.assertDocumented("results-run", self.changed.payload["run"], "the run block")
        self.assertEqual([stage["name"] for stage in self.changed.manifest["stages"]],
                         ["dedup", "host", "search", "consensus", "report"])
        for record in self.changed.payload["viruses"]:
            self.assertDocumented("evidence-record", record, "a record")
        for record in self.changed.manifest["flags"]:
            self.assertDocumented("flag-record", record, "the flag " + record["flag"])
        self.assertEqual(sorted({tuple(sorted(line)) for line in self.changed.hits()}),
                         [tuple(sorted(example("hit-record")))])


if __name__ == "__main__":
    unittest.main()
