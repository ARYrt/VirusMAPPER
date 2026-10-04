"""Collapse FASTQ reads to a non-redundant FASTA file."""

import os
from operator import itemgetter

from virusmapper.fastq import FastqInput

_COMPLEMENT = {
    "A": "T",
    "T": "A",
    "G": "C",
    "C": "G",
    "N": "N",
}


def complement(sequence):
    """Base complement. The original helper does not reverse the sequence."""

    return "".join(_COMPLEMENT[nucleotide] for nucleotide in sequence)


def group_by_key(pairs, destination):
    """Group ``(key, value)`` pairs into lists on ``destination``."""

    for key, value in pairs:
        destination.setdefault(key, []).append(value)
    return destination


class NonRedundantSequenceBuilder:
    """Write one FASTA record per distinct sequence (or its complement).

    The canonical sequence is the lexicographically smaller of the read and
    its complement. Quality is the mean Phred of the copies that collapsed
    into that sequence. UI refreshes go through ``progress`` so this class
    does not own widgets.
    """

    def __init__(self, config, state):
        self.config = config
        self.state = state

    def build(self, primary_path, mate_path, progress):
        progress.status("Generating non-redundant sequences")
        print("\nGenerating non-redundant sequences...\n")
        progress.pump_idle()

        source = FastqInput(primary_path, mate_path)
        multiplicities = {}
        phred_totals = {}

        for path in source.paths:
            with source.open(path) as handle:
                self._consume(handle, multiplicities, phred_totals, progress)

        phred_means = {}
        for sequence in phred_totals:
            progress.pump()
            total = phred_totals.get(sequence)
            copies = multiplicities.get(sequence)
            phred_means[sequence] = float(round(total / copies, 2))

        ranked = sorted(multiplicities.items(), key=itemgetter(1), reverse=True)
        by_sequence = {}
        group_by_key(ranked, by_sequence)

        self.state.name_main = source.sample_name
        sample_dir = os.path.join(
            self.config.root,
            self.config.RESULTS_DIRNAME,
            "Results_" + self.state.name_main,
        )
        self.state.path_to_sr = sample_dir
        if not os.path.isdir(sample_dir):
            os.mkdir(sample_dir)

        fasta_path = self.config.under_results(
            self.state.path_to_sr, source.sample_name
        ) + "_nr.fasta"

        progress.status("Saving non redundant sequences")
        print("Saving non redundant sequences...\n")
        self._write_fasta(fasta_path, by_sequence, phred_means, progress)
        return fasta_path

    def _consume(self, lines, multiplicities, phred_totals, progress):
        count = 0
        sequence_parts = []
        pair = []
        pair_again = []
        phred_sum = 0

        for line in lines:
            count += 1
            text = line.strip()
            progress.pump()

            if count == 2:
                sequence_parts.append(text)
                pair.append(text)
                pair.append(complement(text))
                pair.sort()
                canonical = pair[0]
                if canonical not in multiplicities:
                    copies = 1
                else:
                    copies = multiplicities.get(canonical) + 1
                multiplicities[canonical] = copies

            if count == 4:
                for symbol in text:
                    phred_sum = phred_sum + int(ord(symbol) - 33)
                mean_phred = round(phred_sum / int(len(text)))
                pair_again.append(sequence_parts[0])
                pair_again.append(complement(sequence_parts[0]))
                pair_again.sort()
                canonical = pair_again[0]

                if canonical not in phred_totals:
                    phred_totals[canonical] = mean_phred

                copies = multiplicities.get(canonical)
                if canonical in phred_totals and copies > 1:
                    # Sum matches the original, which reads the total back
                    # through the complement-pair built on the sequence line.
                    phred_totals[pair_again[0]] = phred_totals.get(pair[0]) + mean_phred

                phred_sum = 0
                count = 0
                sequence_parts = []
                pair = []
                pair_again = []

    def _write_fasta(self, fasta_path, by_sequence, phred_means, progress):
        count = 0
        for sequence in by_sequence:
            progress.pump()
            count += 1
            mean_phred = phred_means.get(sequence)
            copies = by_sequence.get(sequence)
            copies_text = str(copies).replace("[", "", 1).replace("]", "", 1)
            with open(fasta_path, "a+") as fasta_file:
                print(
                    ">SEQ_"
                    + str(count)
                    + "\t"
                    + str(copies_text)
                    + "\t"
                    + str(mean_phred),
                    file=fasta_file,
                )
                print(sequence + "\n", file=fasta_file)
