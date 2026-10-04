"""Turn the numeric coverage matrix into a scaffold sequence."""

import re


class ScaffoldCoder:
    """Map the matrix codes back to nucleotides, as the SAM step always has."""

    @staticmethod
    def to_chars(text):
        return [char for char in text]

    @staticmethod
    def from_chars(characters):
        encoded = ""
        for element in characters:
            encoded += str(element)
        return encoded

    @classmethod
    def translate(cls, codes, reference):
        """Match codes stay upper-case; substitutions are written in lower-case."""

        index = 0
        scaffold = []
        for code in codes:
            if code == 1:
                scaffold.append(reference[index].capitalize())
            if code == 2:
                scaffold.append("a")
            if code == 3:
                scaffold.append("t")
            if code == 5:
                scaffold.append("c")
            if code == 7:
                scaffold.append("g")
            if code == 9:
                scaffold.append("-")
            if code == 0:
                scaffold.append("n")
            index += 1
        return cls.from_chars(scaffold)


class ScaffoldSequence:
    """Trim terminal ``n`` bases and report coverage plus identity."""

    @staticmethod
    def trim_terminal_ambiguous(sequence):
        leading = re.match("^[n]+", sequence)
        if leading:
            trimmed = sequence.replace(leading.group(0), "", 1)
        else:
            trimmed = sequence

        reversed_sequence = trimmed[::-1]
        trailing = re.match("^[n]+", reversed_sequence)
        if trailing:
            reversed_sequence = reversed_sequence.replace(trailing.group(0), "", 1)
        return reversed_sequence[::-1]

    @staticmethod
    def metrics(sequence):
        ambiguous = sequence.count("n")
        length = len(sequence)
        covered = length - ambiguous
        coverage = int(((covered / length) * 100))
        exact_matches = len(re.findall(r"[A-Z]", sequence))
        identity = int((((1 - (covered - exact_matches) / covered)) * 100))
        return {
            "length": length,
            "coverage": coverage,
            "identity": identity,
        }
