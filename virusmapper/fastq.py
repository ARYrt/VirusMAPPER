"""Open the FASTQ files the interface already accepts."""

import gzip


class FastqInput:
    """Single- or paired-end FASTQ, plain or gzip, using file 1's extension.

    Both mates are opened with gzip when the primary name ends in ``.gz``,
    which is how the original four-way branch behaved. The sample name is the
    primary basename cut at the first dot, and the basename split is on ``/``.
    """

    def __init__(self, primary, mate=""):
        self.primary = primary
        self.mate = mate or ""

    @property
    def gzipped(self):
        extension = self.primary[::-1].split(".")[0][::-1]
        return extension in ["gz"]

    @property
    def paths(self):
        if self.mate != "":
            return [self.primary, self.mate]
        return [self.primary]

    def open(self, path):
        if self.gzipped:
            return gzip.open(path, "rt")
        return open(path, "r")

    @property
    def sample_name(self):
        name = self.primary[::-1].split("/")[0][::-1]
        return name.split(".")[0]
