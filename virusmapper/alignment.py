"""Magic-BLAST orchestration and the per-read BLASTn check."""

import os
import re
import subprocess
import time


class MagicBlastAligner:
    """Launch Magic-BLAST against the installed viral reference database."""

    def __init__(self, config, state):
        self.config = config
        self.state = state

    def run(self, query_fasta):
        argv = [
            "magicblast",
            "-db",
            self.config.database,
            "-query",
            query_fasta,
            "-reftype",
            "transcriptome",
            "-infmt",
            "fasta",
            "-outfmt",
            "sam",
            "-no_unaligned",
            "-out",
            self.config.magicblast_sam,
        ]
        # An argument list is required on POSIX. A single command string with
        # shell=False is treated as the executable name and never starts.
        self.state.magicblast_process = subprocess.Popen(argv, shell=False)
        time.sleep(5)
        self.state.ver = 1


class AlignmentMonitor:
    """Decide that Magic-BLAST has finished when its SAM stops changing.

    The interface polls about every five seconds. Forty-one unchanged
    timestamps (the original ``len > 40`` check against the sample from
    thirty-six polls earlier) mark the aligner as done.
    """

    def __init__(self, config, state):
        self.config = config
        self.state = state

    def poll(self):
        process = getattr(self.state, "magicblast_process", None)
        if (
            process is not None
            and process.poll() is not None
            and os.path.isfile(self.config.magicblast_sam)
        ):
            self.state.check_mb_proc = 3
            self.state.ver = 3
            return

        modified = os.path.getmtime(self.config.magicblast_sam)
        self.state.checker_time.append(modified)

        if len(self.state.checker_time) > 40:
            last = self.state.checker_time[-1]
            earlier = self.state.checker_time[-36]
            if last == earlier:
                self.state.check_mb_proc = 3
            if self.state.check_mb_proc == 3:
                self.state.ver = 3


class BlastnAligner:
    """Pairwise ``blastn -outfmt 3`` of one collapsed read against one subject."""

    def __init__(self, config):
        self.config = config

    def align(self, subject_id, subject_seq, read):
        with open(self.config.temp_subject, "w") as subject_file:
            print(">" + subject_id, file=subject_file)
            print(subject_seq, file=subject_file)

        with open(self.config.temp_query, "w") as query_file:
            print(">read_nr", file=query_file)
            print(read, file=query_file)

        argv = [
            "blastn",
            "-subject",
            self.config.temp_subject,
            "-max_hsps",
            "1",
            "-outfmt",
            "3",
            "-query",
            self.config.temp_query,
            "-out",
            self.config.temp_blast,
        ]
        process = subprocess.Popen(argv, shell=False, stderr=subprocess.DEVNULL)
        process.wait()
        return self._parse(self.config.temp_blast)

    @staticmethod
    def _parse(path):
        start_subject = 2000000
        full_subject = ""
        full_query = ""

        with open(path, "r") as result:
            for line in result:
                if re.match("^Query_1", line):
                    full_query += line.strip().split()[2]
                if re.match("^Subject_1", line):
                    full_subject += line.strip().split()[2]
                    subject_start = int(line.strip().split()[1])
                    if subject_start < start_subject:
                        start_subject = subject_start
        return full_subject, full_query, start_subject

    def cleanup(self):
        for path in (
            self.config.temp_blast,
            self.config.temp_subject,
            self.config.temp_query,
        ):
            if os.path.isfile(path):
                os.remove(path)
