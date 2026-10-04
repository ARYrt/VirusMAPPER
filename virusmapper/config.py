"""Install layout: directories, tool filenames, and the coverage threshold."""

import os


class AppConfig:
    """Paths and filenames VirusMAPPER has always used next to the script."""

    RESULTS_DIRNAME = "Results"
    DATABASE_DIRNAME = "Databases"
    DATABASE_NAME = "viral_refseqs"
    DATABASE_TABLE = "database_viral.tsv"
    ICON_NAME = "ico_virusmapper_.ico"
    MAGICBLAST_SAM = "magicblast_out.sam"
    SHORT_SAM = "short_sam.tsv"
    TEMP_QUERY = "tempQuery.fasta"
    TEMP_SUBJECT = "tempSubject.fasta"
    TEMP_BLAST = "tempOut.txt"
    COVERAGE_FRACTION = 0.1

    def __init__(self, root):
        self.root = root
        self.results_dir = os.path.join(root, self.RESULTS_DIRNAME)
        self.database_dir = os.path.join(root, self.DATABASE_DIRNAME)
        self.database = os.path.join(self.database_dir, self.DATABASE_NAME)
        self.database_table = os.path.join(self.database_dir, self.DATABASE_TABLE)
        self.icon = os.path.join(self.database_dir, self.ICON_NAME)
        self.magicblast_sam = os.path.join(self.results_dir, self.MAGICBLAST_SAM)
        self.short_sam = os.path.join(self.results_dir, self.SHORT_SAM)
        self.temp_query = os.path.join(self.results_dir, self.TEMP_QUERY)
        self.temp_subject = os.path.join(self.results_dir, self.TEMP_SUBJECT)
        self.temp_blast = os.path.join(self.results_dir, self.TEMP_BLAST)

    @classmethod
    def from_install(cls):
        """Root is the directory that contains ``VirusMAPPER.py``."""

        package_dir = os.path.dirname(os.path.realpath(__file__))
        return cls(os.path.dirname(package_dir))

    def ensure_results_dir(self):
        if not os.path.isdir(self.results_dir):
            os.mkdir(self.results_dir)

    def under_results(self, *parts):
        """Join under ``Results``, dropping earlier parts when one is absolute.

        Sample output directories are stored as absolute paths, and the
        original ``os.path.join(repo, "Results", absolute_sample_dir, name)``
        calls rely on that join rule.
        """

        return os.path.join(self.root, self.RESULTS_DIRNAME, *parts)
