#!/usr/bin/env python3
"""Build the small PVY/PVX demo FASTQ files and the viral BLAST database.

Windows are slices of the public NCBI reference genomes, not the full
chromosomes, so Magic-BLAST and the per-read BLASTn step stay short.

Accessions
----------
- Potato virus Y (Potyvirus, Potyviridae): NC_001616.1, nt 1-360.
  PubMed 2732709. Organism recorded as Potato virus Y.
- Potato virus X (Potexvirus, Alphaflexiviridae): NC_011620.1, nt 2-361.
  PubMed 3404114. Strain X3, isolated from Nicotiana tabacum.

Reads are 90 nt exact tiles of those windows. A tile is kept only when it
sorts before its own base-complement, because VirusMAPPER collapses each
read to min(sequence, complement) before alignment. Tiles are split across
testfile_1.fastq and testfile_2.fastq.

Everything is written to tests/thesis_demo/: this is the thesis version's
demonstration set, kept because tests of the current engine still read it.
"""

import os
import subprocess
import urllib.request

ROOT = os.path.dirname(os.path.dirname(os.path.realpath(__file__)))
DEMO_DIR = os.path.join(ROOT, "tests", "thesis_demo")
DATABASE_DIR = os.path.join(DEMO_DIR, "Databases")
WINDOW = 360
READ_LENGTH = 90
STEP = 30
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")

RECORDS = (
    {
        "accession": "NC_001616.1",
        "start0": 0,
        "description": "Potato virus Y",
        "family": "Potyviridae",
        "genus": "Potyvirus",
        "pubmed": "2732709",
        "host": "-",
        "isolate": "-",
        "country": "-",
    },
    {
        "accession": "NC_011620.1",
        "start0": 1,
        "description": "Potato virus X",
        "family": "Alphaflexiviridae",
        "genus": "Potexvirus",
        "pubmed": "3404114",
        "host": "Nicotiana tabacum",
        "isolate": "X3",
        "country": "-",
    },
)


def fetch_fasta():
    ids = ",".join(record["accession"] for record in RECORDS)
    url = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
        "?db=nucleotide&rettype=fasta&retmode=text&id=" + ids
    )
    with urllib.request.urlopen(url, timeout=60) as response:
        text = response.read().decode("ascii")
    sequences = {}
    name = None
    chunks = []
    for line in text.splitlines():
        if line.startswith(">"):
            if name:
                sequences[name] = "".join(chunks).upper()
            name = line[1:].split()[0]
            chunks = []
        else:
            chunks.append(line.strip())
    if name:
        sequences[name] = "".join(chunks).upper()
    return sequences


def tiles(sequence):
    kept = []
    start = 0
    while start + READ_LENGTH <= len(sequence):
        read = sequence[start : start + READ_LENGTH]
        if read <= read.translate(COMPLEMENT):
            kept.append((start, read))
        start += STEP
    return kept


def fastq_record(name, sequence):
    return "@" + name + "\n" + sequence + "\n+\n" + ("I" * len(sequence)) + "\n"


def covered_bases(read_starts):
    bases = set()
    for start in read_starts:
        bases.update(range(start, start + READ_LENGTH))
    return len(bases)


def main():
    os.makedirs(DATABASE_DIR, exist_ok=True)
    genomes = fetch_fasta()
    windows = []
    fastq_one = []
    fastq_two = []
    for record in RECORDS:
        genome = genomes[record["accession"]]
        window = genome[record["start0"] : record["start0"] + WINDOW]
        if len(window) != WINDOW:
            raise SystemExit("short genome window for " + record["accession"])
        read_rows = tiles(window)
        if len(read_rows) < 2:
            raise SystemExit("need at least two reads for " + record["accession"])
        covered = covered_bases([start for start, _read in read_rows])
        # The consensus matrix pads 10 columns. Coverage must clear 10%.
        if (covered - 10) / WINDOW <= 0.1:
            raise SystemExit("coverage too low for " + record["accession"])
        windows.append((record, window, read_rows, covered))
        for index, (start, read) in enumerate(read_rows):
            label = (
                record["accession"].split(".")[0]
                + "_"
                + str(record["start0"] + start + 1)
            )
            record_text = fastq_record(label, read)
            if index % 2 == 0:
                fastq_one.append(record_text)
            else:
                fastq_two.append(record_text)

    with open(os.path.join(DEMO_DIR, "testfile_1.fastq"), "w") as handle:
        handle.writelines(fastq_one)
    with open(os.path.join(DEMO_DIR, "testfile_2.fastq"), "w") as handle:
        handle.writelines(fastq_two)

    fasta_path = os.path.join(DATABASE_DIR, "viral_refseqs.fasta")
    with open(fasta_path, "w") as handle:
        for record, window, _reads, _covered in windows:
            handle.write(">" + record["accession"] + "\n" + window + "\n")

    tsv_path = os.path.join(DATABASE_DIR, "database_viral.tsv")
    with open(tsv_path, "w") as handle:
        for record, window, _reads, _covered in windows:
            gc = round((window.count("G") + window.count("C")) / len(window) * 100, 2)
            columns = [
                record["accession"],
                record["description"]
                + " nt "
                + str(record["start0"] + 1)
                + "-"
                + str(record["start0"] + WINDOW),
                record["family"],
                record["genus"],
                record["pubmed"],
                str(WINDOW),
                record["host"],
                record["isolate"],
                record["country"],
                "genomic RNA",
                "partial",
                str(gc),
                window,
            ]
            handle.write("\t".join(columns) + "\n")

    for name in os.listdir(DATABASE_DIR):
        if name.startswith("viral_refseqs.") and name != "viral_refseqs.fasta":
            os.remove(os.path.join(DATABASE_DIR, name))
    subprocess.check_call(
        [
            "makeblastdb",
            "-in",
            fasta_path,
            "-dbtype",
            "nucl",
            "-parse_seqids",
            "-out",
            os.path.join(DATABASE_DIR, "viral_refseqs"),
        ]
    )
    for record, _window, read_rows, covered in windows:
        print(
            record["accession"],
            "nt",
            record["start0"] + 1,
            "-",
            record["start0"] + WINDOW,
            "reads",
            len(read_rows),
            "covered_nt",
            covered,
        )


if __name__ == "__main__":
    main()
