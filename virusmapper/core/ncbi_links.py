"""Ready-made searches on NCBI's own pages, for a first reference catalogue.

Nothing in this module contacts NCBI. These are links a person opens in a
browser, and the steps from the page that opens to a catalogue VirusMAPPER can
search. ``virusmapper db links`` prints them, ``docs/own-database.md`` shows
them, and the optional window reads the same values, so the three cannot say
different things.

What has and has not been checked
---------------------------------
Every link was written from NCBI's published documentation. None of them has
been opened by the people who wrote this: the computer it was written on could
not reach ``ncbi.nlm.nih.gov``. Each preset therefore carries ``tested: False``
and every place that shows a link shows :data:`UNTESTED` beside it. The steps
say what to set by hand on the page, so a link that opens the right page with
the wrong filters still gets you there.

What a preset is not
--------------------
A preset is a starting point, not a curated screening database. What NCBI
returns for it changes from week to week, a stated host is whatever the
submitter wrote, and nobody has reviewed the records for you. Read the list
before you build from it, and record the query with ``--query`` so the
catalogue can be rebuilt.
"""

NCBI_VIRUS = "NCBI Virus"
NUCLEOTIDE = "NCBI Nucleotide"

UNTESTED = (
    "Written from NCBI's documentation. Before you download, check that the filters "
    "on the page match the title here."
)

_VIRUS_BASE = "https://www.ncbi.nlm.nih.gov/labs/virus/vssi/#/virus"
_VIRUS_QUERY = "?VirusLineage_ss=Viruses,%20taxid:10239&HostLineage_ss=taxid:{taxid}" \
               "&SeqType_s=Nucleotide"


def _virus_preset(preset_id, title, host, taxid):
    """Build one preset: an NCBI Virus search for virus sequences of one host."""

    return {
        "id": preset_id,
        "site": NCBI_VIRUS,
        "title": title,
        "url": _VIRUS_BASE + _VIRUS_QUERY.format(taxid=taxid),
        "query": "NCBI Virus: Virus = Viruses (taxid 10239); Host = %s (taxid %d); "
                 "Sequence type = Nucleotide" % (host, taxid),
        "by_hand": (
            "On the left of the page: under Virus type Viruses and pick "
            "\"Viruses, taxid:10239\"; under Host type %s and pick the entry ending "
            "\"taxid:%d\"; under Sequence Type choose Nucleotide." % (host, taxid)
        ),
        "tested": False,
        "note": "The host is the one the submitter stated for the sequence. Many records "
                "state none and are left out by this filter.",
    }


#: The presets, in the order they are offered. The first is the default.
PRESETS = (
    _virus_preset(
        "solanaceae",
        "Virus sequences whose stated host is in Solanaceae (potato, tomato, pepper, "
        "tobacco and their relatives)",
        "Solanaceae", 4070),
    _virus_preset(
        "potato",
        "Virus sequences whose stated host is potato (Solanum tuberosum)",
        "Solanum tuberosum", 4113),
    _virus_preset(
        "plants",
        "Virus sequences whose stated host is any green plant",
        "Viridiplantae", 33090),
    {
        "id": "refseq-viruses",
        "site": NUCLEOTIDE,
        "title": "Every virus reference sequence (RefSeq), whatever its host",
        "url": "https://www.ncbi.nlm.nih.gov/nuccore/"
               "?term=Viruses%5BOrganism%5D+AND+srcdb_refseq%5BPROP%5D",
        "query": "Viruses[Organism] AND srcdb_refseq[PROP]",
        "by_hand": (
            "In the search box at the top of the Nucleotide page type "
            "Viruses[Organism] AND srcdb_refseq[PROP] and press Search."
        ),
        "tested": False,
        "note": "One reference genome per virus species NCBI has curated, and not only "
                "plant viruses. It is large: narrow it before you download, for example "
                "by adding AND Potyvirus[Organism] to the search box.",
    },
)

#: Further filters worth setting on the NCBI Virus page, by hand, once it is open.
NARROWING = (
    "Under \"Nucleotide Completeness\" tick \"complete\", so that fragments are left out.",
    "Under \"Sequence Type\" tick \"RefSeq\" for one curated reference per species, or "
    "leave it unticked to keep every isolate.",
)

#: From the page a link opens to a file on disk, for each site.
DOWNLOAD = {
    NCBI_VIRUS: (
        "Check the number of sequences above the table. If it is in the tens of "
        "thousands, narrow the filters first (see below).",
        "Press \"Download All Results\" above the table, or tick the rows you want and "
        "press \"Download\".",
        "Step 1 of the box that opens: choose \"Nucleotide\" under Sequence data "
        "(FASTA format). Press Next.",
        "Step 2: choose \"Download All Records\" (or the selected ones). Press Next.",
        "Step 3: keep \"Use default\" for the FASTA title line. Press Download.",
        "The browser saves a file named like sequences.fasta. Move it into a folder of "
        "its own, for example my_database.",
    ),
    NUCLEOTIDE: (
        "Check the number of records above the list. Narrow the search if it is more "
        "than you mean to keep.",
        "Press \"Send to\" at the top right of the list.",
        "Choose \"Complete Record\", then \"File\", then the format \"GenBank (full)\".",
        "Press \"Create File\". The browser saves a file named like sequence.gb.",
        "Move the file into a folder of its own, for example my_database.",
    ),
}

#: Why the two downloads differ, for the person choosing between them.
FORMAT_NOTE = {
    NCBI_VIRUS: (
        "A FASTA file states a name and a sequence and nothing else. The catalogue is "
        "built, but family, genus, host, country and whether a genome is circular are "
        "not in it. State them with --metadata, or take the GenBank route."
    ),
    NUCLEOTIDE: (
        "A GenBank file states the family, the genus, the host, the country and whether "
        "the genome is circular, and the catalogue records all of them."
    ),
}

#: Things that are true of every preset and that a first-time builder needs once.
GOOD_TO_KNOW = (
    "No NCBI account and no API key are needed for any of this. VirusMAPPER itself "
    "contacts nothing: it reads the file you saved.",
    "A search that returns nothing you recognise is a search to stop and read, not to "
    "build from. Sort the list and look at it.",
    "Records NCBI marked UNVERIFIED are left out of the catalogue unless you ask for "
    "them, and the build names every record it left out.",
    "The catalogue is only as good as this list. A virus that is not in it cannot be "
    "reported, and an empty report is not evidence that a sample is free of viruses.",
)

DEFAULT = PRESETS[0]["id"]


def preset(preset_id):
    """The preset with this id. Raises ``KeyError`` naming the ids that exist."""

    for entry in PRESETS:
        if entry["id"] == preset_id:
            return entry
    raise KeyError("no preset named %r; the presets are: %s"
                   % (preset_id, ", ".join(entry["id"] for entry in PRESETS)))


def command_for(files, out, query=None, description=None):
    """The ``db build`` command for files a person has downloaded, as one line."""

    words = ["virusmapper", "db", "build"] + [_quote(name) for name in files]
    words += ["--out", _quote(out)]
    if query:
        words += ["--query", _quote(query, force=True)]
    if description:
        words += ["--description", _quote(description, force=True)]
    return " ".join(words)


def _quote(value, force=False):
    """Put a value in double quotes where a command line needs them.

    Double quotes, which Windows and the Unix shells both take.
    """

    value = str(value)
    if not force and value and not any(character in value for character in " \t\"'&|<>()^%!"):
        return value
    return "\"" + value.replace("\"", "'") + "\""


def steps(preset_id=DEFAULT, folder="my_database", out="my_catalogue"):
    """The numbered steps for one preset, from the link to a first run.

    Returns a list of plain sentences, in order. The link is the first step and
    carries the notice that it was not tested.
    """

    entry = preset(preset_id)
    site = entry["site"]
    saved = "sequences.fasta" if site == NCBI_VIRUS else "sequence.gb"
    lines = ["Open this link in your browser: %s" % entry["url"],
             "If the page opens without the filters set, set them by hand. %s"
             % entry["by_hand"]]
    lines.extend(DOWNLOAD[site])
    lines.append("Build the catalogue: %s" % command_for(
        ["%s/%s" % (folder, saved)], out, query=entry["query"],
        description="what this catalogue is for, in your own words"))
    lines.append("Look at what was built: virusmapper db info %s" % out)
    lines.append("Use it: virusmapper run --r1 reads_R1.fastq --r2 reads_R2.fastq "
                 "--db %s --out results" % out)
    return lines


def render(preset_id=None):
    """The text ``virusmapper db links`` prints: every preset, or one with its steps."""

    lines = []
    if preset_id is None:
        lines.append("Ready-made searches on NCBI's own pages. Pick one, then run")
        lines.append("`virusmapper db links NAME` for its numbered steps.")
        lines.append("")
        for entry in PRESETS:
            lines.append("%s  (%s)" % (entry["id"], entry["site"]))
            lines.append("    %s" % entry["title"])
            lines.append("    %s" % entry["url"])
            lines.append("    %s" % entry["note"])
            lines.append("")
        lines.append("About every link: %s" % UNTESTED)
        lines.append("")
        lines.extend(GOOD_TO_KNOW)
        return "\n".join(lines)
    entry = preset(preset_id)
    lines.append("%s  (%s)" % (entry["title"], entry["site"]))
    lines.append("")
    for number, line in enumerate(steps(preset_id), start=1):
        lines.append("%2d. %s" % (number, line))
    lines.append("")
    lines.append("About the link: %s" % UNTESTED)
    lines.append("About the file: %s" % FORMAT_NOTE[entry["site"]])
    lines.append("About the list: %s" % entry["note"])
    if entry["site"] == NCBI_VIRUS:
        lines.append("")
        lines.append("To narrow the list on the page:")
        for line in NARROWING:
            lines.append("  - %s" % line)
    return "\n".join(lines)
