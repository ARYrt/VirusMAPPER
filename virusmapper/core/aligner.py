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

from virusmapper.core import index as index_module
from virusmapper.core import tools

#: Said during a Magic-BLAST run on a masked catalogue. Magic-BLAST has the
#: option that names a mask in the index, and in the one version it was tried
#: with here (the 1.6.0 binary of bioconda's package) the option changed
#: nothing: reads from inside a masked region aligned as before. So the option
#: is not passed, and the run says that the mask is not in use.
MASK_NOT_USED = (
    "this catalogue is masked, and Magic-BLAST does not use the mask; only the "
    "default search (dc-megablast) does"
)


class AlignerError(RuntimeError):
    """The error raised when Magic-BLAST fails or writes no SAM file."""

    pass


class MagicBlast:
    """The Magic-BLAST search, which builds and runs the magicblast command."""

    name = "magicblast"

    def __init__(self, database, threads=None):
        """Store the database and the number of threads."""

        self.database = database
        self.threads = threads

    def argv(self, query_fasta, out_sam):
        """Build the magicblast command for one run, as a list of arguments."""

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

    def run(self, query_fasta, out_sam, progress=None, stop=None):
        """Run Magic-BLAST and return the path of the SAM file it wrote."""

        tools.require("magicblast")
        os.makedirs(os.path.dirname(os.path.abspath(out_sam)), exist_ok=True)
        argv = self.argv(query_fasta, out_sam)
        if progress is not None:
            progress("aligning with magicblast")
            if index_module.soft_mask_id(self.database) or index_module.mask_owed(self.database):
                progress(MASK_NOT_USED)
        completed = tools.execute(argv, stop=stop)
        if completed.returncode != 0:
            raise AlignerError(
                "magicblast exited with status %d: %s"
                % (completed.returncode, (completed.stderr or "").strip()[:2000])
            )
        if not os.path.isfile(out_sam):
            raise AlignerError("magicblast reported success but wrote no SAM file")
        return out_sam
