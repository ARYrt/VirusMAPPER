"""Run Magic-BLAST once per sample and wait for it properly.

Two legacy behaviours are gone. Completion was inferred from the SAM file's
mtime being unchanged across about forty-one five-second polls, which a slow
flush or a coarse filesystem gets wrong in either direction; and a non-zero
exit was treated as success, so a crashed aligner was reported as a finished
run over whatever partial SAM existed. ``subprocess.run`` with a checked
return code replaces both.

The per-read pairwise ``blastn`` is gone too: it spawned one process and
rewrote the whole reference genome to disk for every collapsed read, which was
the dominant cost of a run. The CIGAR the aligner already reports carries the
same information.
"""

import os
import subprocess

from virusmapper.core import tools


class AlignerError(RuntimeError):
    pass


class MagicBlast:
    name = "magicblast"

    def __init__(self, database, threads=None):
        self.database = database
        self.threads = threads

    def argv(self, query_fasta, out_sam):
        argv = [
            "magicblast",
            "-db", self.database,
            "-query", query_fasta,
            "-infmt", "fasta",
            "-outfmt", "sam",
            "-no_unaligned",
            "-reftype", "transcriptome",
            "-out", out_sam,
        ]
        if self.threads:
            argv += ["-num_threads", str(self.threads)]
        return argv

    def run(self, query_fasta, out_sam, progress=None):
        tools.require("magicblast")
        os.makedirs(os.path.dirname(os.path.abspath(out_sam)), exist_ok=True)
        argv = self.argv(query_fasta, out_sam)
        if progress is not None:
            progress("aligning with magicblast")
        completed = subprocess.run(argv, capture_output=True, text=True, check=False)
        if completed.returncode != 0:
            raise AlignerError(
                "magicblast exited with status %d: %s"
                % (completed.returncode, (completed.stderr or "").strip()[:2000])
            )
        if not os.path.isfile(out_sam):
            raise AlignerError("magicblast reported success but wrote no SAM file")
        return out_sam
