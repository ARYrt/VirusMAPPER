"""The stages of a run, named once.

The PDF report, the documents and the optional window take the names from
here, so a stage is called the same thing wherever a person reads about it.
The command line prints one line for each of these stages, in this order, and
names it by what is being done at that moment ("Grouping identical reads" for
"Read and collapse"). ``key`` is the name a stage carries in
``run_manifest.json``.
"""

#: (key, title, optional, what it does, what it reads, what it writes)
STAGES = (
    ("dedup", "Read and collapse", False,
     "Read the FASTQ files and collapse identical reads, a read and its reverse "
     "complement counting as the same sequence. Each distinct sequence keeps the "
     "number of reads it stands for.",
     "FASTQ (one file, or two mates)", "non-redundant sequences with read counts"),
    ("host", "Remove host reads", True,
     "Only when a host database is given: search the non-redundant sequences "
     "against it and set aside those that are plainly host. The number removed is "
     "counted and reported.",
     "non-redundant sequences, host database", "sequences that are not plainly host"),
    ("search", "Search", False,
     "Search what is left against the reference catalogue with BLAST+ "
     "(blastn, dc-megablast).",
     "sequences, reference catalogue", "alignments to references"),
    ("consensus", "Score", False,
     "Count each sequence for the one reference it fits best, then pile the "
     "counted alignments up on each reference: reads, breadth and depth of "
     "coverage, identity, a consensus sequence, the read-distribution score, the "
     "call and the QC flags.",
     "alignments, catalogue", "one evidence record per reference"),
    ("report", "Write the report", False,
     "Write the results JSON, the summary table, the alignments, the consensus "
     "FASTA, the PDF report and the run manifest into the run's own folder.",
     "evidence records", "the files in the results folder"),
)

TITLES = {key: title for key, title, _optional, _what, _reads, _writes in STAGES}


def title(key):
    """The display name of a manifest stage, or the key itself if unknown."""

    return TITLES.get(key, key)
