"""Filter Magic-BLAST output and build a coverage consensus per reference."""

import os
import re
import time

import pandas as pd

from virusmapper.alignment import BlastnAligner
from virusmapper.references import ReferenceCatalog
from virusmapper.reporting import (
    CoveragePlotter,
    ScaffoldReportWriter,
    SummaryTableImage,
    sample_output_paths,
)
from virusmapper.scaffold import ScaffoldCoder, ScaffoldSequence


class ShortSamFilter:
    """Drop header rows, secondary alignments (FLAG 256), and Phred <= 30."""

    COLUMNS = [
        "ID",
        "MULTIPLICITY",
        "PHRED",
        "REFERENCE",
        "POSITION",
        "READ",
    ]

    def write(self, magicblast_path, short_sam_path):
        if os.path.isfile(short_sam_path):
            os.remove(short_sam_path)

        with open(magicblast_path, "r") as lines:
            for line in lines:
                if re.match("^@", line):
                    continue
                fields = line.split()
                if fields[3] != "256" and float(fields[2]) > 30:
                    with open(short_sam_path, "a+") as handle:
                        print(
                            fields[0]
                            + "\t"
                            + fields[1]
                            + "\t"
                            + fields[2]
                            + "\t"
                            + fields[4]
                            + "\t"
                            + fields[5]
                            + "\t"
                            + fields[11],
                            file=handle,
                        )

    def read(self, short_sam_path):
        table = pd.read_csv(
            short_sam_path,
            delimiter="\t",
            header=None,
            names=self.COLUMNS,
        )
        return table.sort_values(by=["REFERENCE", "POSITION"])


class SamProcessor:
    """Build scaffolds for references that clear the coverage threshold.

    One reference with a single collapsed read is skipped. Reads that would
    run past the reference length are skipped. The pairwise BLASTn step and
    the plot/file writers are collaborators; this class only owns the
    coverage matrix and the majority-base decision.
    """

    def __init__(self, config, state, progress, on_no_similarity):
        self.config = config
        self.state = state
        self.progress = progress
        self.on_no_similarity = on_no_similarity
        self.blast = BlastnAligner(config)
        self.plots = CoveragePlotter(state)
        self.summary_image = SummaryTableImage(state)
        self.writer = ScaffoldReportWriter()

    def process(self):
        if self.state.flag_sam_proc != 0:
            return
        self.state.flag_sam_proc = 1

        catalog = ReferenceCatalog.load(self.config.database_table)
        ShortSamFilter().write(self.config.magicblast_sam, self.config.short_sam)

        if not os.path.isfile(self.config.short_sam):
            self._no_similarity()
            return

        self.progress.status("Processing alignment")
        print("Processing alignment...\n")
        ordered = ShortSamFilter().read(self.config.short_sam)
        if self.state.pros != 0:
            return

        self._assemble(catalog, ordered)
        time.sleep(5)
        _consensus_path, summary_path = sample_output_paths(self.config, self.state)
        if os.path.isfile(summary_path):
            image_path = os.path.join(
                self.state.path_to_sr, self.state.name_main + "_summary.png"
            )
            self.summary_image.save(summary_path, image_path)
            self.state.pros = 3
            self.state.flag_sam_proc = 1
            return
        self._no_similarity()

    def _no_similarity(self):
        self.on_no_similarity()

    def _assemble(self, catalog, ordered):
        read_counts = {}
        phred_sums = {}
        phred_copies = {}
        consensus_path, summary_path = sample_output_paths(self.config, self.state)

        for accession in ordered.REFERENCE.unique():
            length = catalog.length.get(accession)
            matrix = pd.DataFrame(0, index=range(12), columns=range(length + 10))
            rows = ordered.loc[ordered["REFERENCE"] == accession]
            reference = catalog.sequence.get(accession)
            if len(rows.index) == 1:
                continue

            for _index, row in rows.iterrows():
                self.progress.pump()
                self._fold_read(
                    accession,
                    row,
                    length,
                    matrix,
                    catalog,
                    read_counts,
                    phred_sums,
                    phred_copies,
                )

            if accession not in read_counts:
                continue
            self._emit_scaffold(
                accession,
                matrix,
                reference,
                length,
                catalog,
                read_counts,
                phred_sums,
                phred_copies,
                consensus_path,
                summary_path,
            )

    def _fold_read(
        self,
        accession,
        row,
        length,
        matrix,
        catalog,
        read_counts,
        phred_sums,
        phred_copies,
    ):
        multiplicity = row["MULTIPLICITY"]
        phred_average = row["PHRED"]
        start = int(row["POSITION"])
        read = row["READ"]
        if (start + len(read)) > length:
            return

        subject = catalog.sequence.get(accession)
        full_subject, full_query, start_subject = self.blast.align(
            accession, subject, read
        )
        self._tally(accession, multiplicity, phred_average, read_counts, phred_sums, phred_copies)
        self._paint(matrix, full_subject, full_query, start_subject, multiplicity)
        self.blast.cleanup()

    def _tally(self, accession, multiplicity, phred_average, read_counts, phred_sums, phred_copies):
        if accession not in read_counts:
            read_counts[accession] = multiplicity
            phred_sums[accession] = phred_average
            phred_copies[accession] = 1
            return

        read_counts[accession] = int(read_counts.get(accession)) + int(multiplicity)
        phred_sums[accession] = float(phred_sums.get(accession)) + float(phred_average)
        phred_copies[accession] = float(phred_copies.get(accession)) + 1

    def _paint(self, matrix, subject_alignment, query_alignment, start_subject, multiplicity):
        subject_chars = ScaffoldCoder.to_chars(subject_alignment)
        query_chars = ScaffoldCoder.to_chars(query_alignment)
        position = start_subject - 1
        query_index = 0

        for base in subject_chars:
            if base == ".":
                matrix.iat[0, position] = 1
                matrix.iat[1, position] = matrix.loc[1].iat[position] + multiplicity
            else:
                query_base = query_chars[query_index]
                if query_base == "A":
                    matrix.iat[2, position] = 2
                    matrix.iat[3, position] = matrix.loc[3].iat[position] + multiplicity
                if query_base == "T":
                    matrix.iat[4, position] = 3
                    matrix.iat[5, position] = matrix.loc[5].iat[position] + multiplicity
                if query_base == "C":
                    matrix.iat[6, position] = 5
                    matrix.iat[7, position] = matrix.loc[7].iat[position] + multiplicity
                if query_base == "G":
                    matrix.iat[8, position] = 7
                    matrix.iat[9, position] = matrix.loc[9].iat[position] + multiplicity
                if query_base == "-":
                    matrix.iat[10, position] = 9
                    matrix.iat[11, position] = matrix.loc[11].iat[position] + multiplicity
            position += 1
            query_index += 1

    def _emit_scaffold(
        self,
        accession,
        matrix,
        reference,
        length,
        catalog,
        read_counts,
        phred_sums,
        phred_copies,
        consensus_path,
        summary_path,
    ):
        codes, depths = self._majority(matrix)
        scaffold = ScaffoldCoder.translate(codes, reference)
        deepest = max(depths)
        uncovered = depths.count(0)
        covered_fraction = (length - uncovered) / length
        if covered_fraction <= self.config.COVERAGE_FRACTION:
            return

        self.progress.pump()
        title = catalog.description.get(accession) + " [" + accession + "]"
        positions = list(range(1, len(depths) + 1))
        frame = pd.DataFrame(
            {"Genome position (nt)": positions, "No. of reads": depths}
        )
        image_path = os.path.join(
            self.state.path_to_sr, self.state.name_main + "_" + accession + ".png"
        )
        self.plots.save(frame, title, image_path, deepest)
        self.progress.pump()

        limit_percent = round(self.config.COVERAGE_FRACTION * 100)
        self.progress.pump()
        phred_average = round(
            float(phred_sums.get(accession)) / float(phred_copies.get(accession)),
            2,
        )
        trimmed = ScaffoldSequence.trim_terminal_ambiguous(scaffold)
        metrics = ScaffoldSequence.metrics(trimmed)
        self.writer.append(
            consensus_path,
            summary_path,
            catalog,
            accession,
            phred_average,
            trimmed,
            metrics,
            read_counts.get(accession),
            limit_percent,
        )

    @staticmethod
    def _majority(matrix):
        codes = []
        depths = []
        for _index, row in matrix.transpose().iterrows():
            match = int(row[1])
            adenine = int(row[3])
            thymine = int(row[5])
            cytosine = int(row[7])
            guanine = int(row[9])
            deletion = int(row[11])

            if (
                match > adenine
                and match > thymine
                and match > cytosine
                and match > guanine
                and match > deletion
            ):
                codes.append(int(row[0]))
                depths.append(int(row[1]))

            if (
                adenine > match
                and adenine > thymine
                and adenine > cytosine
                and adenine > guanine
                and adenine > deletion
            ):
                codes.append(int(row[2]))
                depths.append(int(row[3]))

            if (
                thymine > adenine
                and thymine > match
                and thymine > cytosine
                and thymine > guanine
                and thymine > deletion
            ):
                codes.append(int(row[4]))
                depths.append(int(row[5]))

            if (
                cytosine > adenine
                and cytosine > thymine
                and cytosine > match
                and cytosine > guanine
                and cytosine > deletion
            ):
                codes.append(int(row[6]))
                depths.append(int(row[7]))

            if (
                guanine > adenine
                and guanine > thymine
                and guanine > cytosine
                and guanine > match
                and guanine > deletion
            ):
                codes.append(int(row[8]))
                depths.append(int(row[9]))

            if (
                deletion > match
                and deletion > adenine
                and deletion > thymine
                and deletion > cytosine
                and deletion > guanine
            ):
                codes.append(int(row[10]))
                depths.append(int(row[11]))

            if (
                match == adenine
                and match == thymine
                and match == cytosine
                and match == guanine
                and match == deletion
            ):
                codes.append(0)
                depths.append(int(row[1]))
        return codes, depths
