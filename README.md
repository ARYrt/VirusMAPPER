## VirusMAPPER
<!--Hi-->
![Running](/images/VirusMAPPER.gif)

Degeneration of planting material due to the accumulation of viral pathogens is a problem that affects potato crops in Colombia. In order to offer alternatives for the identification of these infectious agents, an analysis platform was developed in Python, which allows to process next generation sequence data through two alignment tools, Magic-BLAST and BLAST, also including a decision algorithm that filters the results and builds a consensus with the partial and/or complete genomes of the viral pathogens that are listed as a possible health risk according to the country's authorities.

### Supported files

This program support single or paired-end reads from Illumina sequencing technology in FASTQ format (or fastq.gz):

>@seq_ID                              [1]
>
>CTCAGCTAAATACTTTGACACCNGTANNANNNN    [2]
> 
> \+                                  [3]
>
>BBDEBDDDDHHHHFHEEEEEEEE#3AC#####   [4]

FASTQ file is composed of four lines. [1] This line includes a unique ID and information such as flow cell lane information. [2] This line includes the nucleotides of the sequence. [3] A separator item (+). [4] This line includes quality values about sequences; this quality is denominated Phred Score and is described in ASCII symbols, every simbol has a respective number asociated and a higher number signifies higher acurracy of each nucleotide.


### Pipeline

![Pipeline](/images/flow_chart2.png)

### Code structure

The command line is the native interface; the desktop window is an optional
front end over the same engine. Both call `virusmapper.core.pipeline.run`, which
imports no UI toolkit.

| Module | Responsibility |
| --- | --- |
| `virusmapper/cli.py` | `run`, `doctor`, `db`, `report`, `gui` |
| `virusmapper/core/seqio.py` | FASTQ and FASTA input, IUPAC-safe, streaming |
| `virusmapper/core/dedup.py` | Reverse-complement canonical collapse |
| `virusmapper/core/catalogue.py` | Reference catalogue, JSON or the legacy TSV |
| `virusmapper/core/blast.py` | dc-megablast search and its tabular hits |
| `virusmapper/core/aligner.py` | Magic-BLAST, as an alternative backend |
| `virusmapper/core/sam.py` | SAM parsing, CIGAR-aware |
| `virusmapper/core/pileup.py` | Per-position counts and the consensus call |
| `virusmapper/core/evidence.py` | Breadth, depth, RPM, evenness, dispersion, confidence |
| `virusmapper/core/report.py` | FASTA, TSV, JSON and the text report |
| `virusmapper/core/manifest.py` | `run_manifest.json` |
| `virusmapper/core/flags.py` | The QC flag vocabulary |
| `virusmapper/core/paths.py` | Install, data and output locations |
| `virusmapper/core/pipeline.py` | Stage order |
| `virusmapper/ui.py`, `workflow.py` | The optional Tk window and its worker thread |

### Command line

```sh
# check the installation and every external tool
virusmapper doctor

# run the shipped demo data
virusmapper run --r1 testfile_1.fastq --r2 testfile_2.fastq \
                --db Databases/viral_refseqs --out results/

# your own database, and a host database to subtract first
virusmapper run --r1 sample_R1.fastq.gz --r2 sample_R2.fastq.gz \
                --db /path/to/my-catalogue --host-db /path/to/potato_masked \
                --out results/

# re-print a finished run, or get it as JSON
virusmapper report results/run_<id>
virusmapper report results/run_<id> --json
```

`virusmapper run --help` lists every threshold. Overriding any of them prints a
warning before the run starts and records the override on the report, so a
result produced with non-default settings cannot be mistaken for a default one.

Each run writes a directory containing `run_manifest.json` (tool versions and
checksums, catalogue version and checksum, every resolved parameter, per-stage
counts), `*_summary.tsv`, `*_results.json`, `*_hits.jsonl` and, for anything
reported, `*_consensus.fasta`.

### How a result is judged

A reference with any retained alignment is reported. The thresholds decide
whether it is called `detected`, `weak` or `below_threshold` — they never decide
whether you get to see it. Alongside breadth, median depth, read count and
identity, the report carries three statistics reimplemented from the published
PVDP method (Gutiérrez et al. 2021, §2.4): coverage **evenness**, **dispersion**
of hits against a uniform distribution, and a **confidence** derived from them.

Confidence is an empirical logistic fit over evenness and dispersion. It says
how much the distribution of hits along the reference resembles a true positive.
**It is not a probability that the plant is infected**, and it is never labelled
one.

High-throughput sequencing does not establish causality. Every detection needs
confirmation by an independent targeted assay, as EPPO PM 7/151 requires; the
report says so on every run.

### Performance

These timings are from the thesis version, which spawned one `blastn` process
per collapsed read. That step is gone, so they no longer describe the current
code; they are kept here as the historical baseline. The test data
(*testfile_1.fastq* - *testfile_2.fastq*) was tested on the following computer
equipment:

| Operating system | Processor| RAM | Total execution time (min) |  
| :---: | :---: | :---: | :---: |
| Windows 7 64-bit | Intel Core i5-2300 CPU @ 2,80 GHz | 8 GB | 9,71 |
| Windows 10 64-bit | Intel Core i5-6200U CPU @ 2,40 GHz | 4 GB | 18,77 |
| Windows 10 64-bit | Intel Core i5-8265U CPU @ 1,80 GHz | 8 GB | 14,24 |

----

### Installation

Sequence alignment is done through Magic-BLAST and BLAST+, the algorithms for automatic execution and filtering are written in Python.

<a name="Prerequisites"></a>
### Prerequisites

The default search needs **BLAST+** only. Magic-BLAST is needed just for
`--aligner magicblast`. Python 3.9 or later.

**1. BLAST+**

Please go to official [BLAST+](https://blast.ncbi.nlm.nih.gov/Blast.cgi?CMD=Web&PAGE_TYPE=BlastDocs&DOC_TYPE=Download) page and install the correct version for you operative system. To verify that the tool works correctly, enter to the terminal or the command prompt and type: 

```sh
blastn
```

The installation was **successful** if you get the following message:

```markdown
BLAST query/options error : Either a BLAST database or subject sequence(s) must be specified
Please refer to the BLAST+ user manual.
```

**2. Magic-BLAST**

Please go to official [Magic-BLAST](https://ncbi.github.io/magicblast/doc/download.html) page and install the correct version for you operative system. To verify that the tool works correctly, enter to the terminal or the command prompt and type: 

```sh
magicblast
```

The installation was **successful** if you get the following message:

```markdown
BLAST query/options error : Either a BLAST database or subject sequence(s) must be specified
Please refer to the BLAST+ user manual.
```

**3. Python**

Please go to official [Python](https://www.python.org/downloads/) page and install the correct version (3.9+) for you operative system. To verify that the tool works correctly, enter to the terminal or the command prompt and type: 

```sh
python  --version
```

The installation was **successful** if you get a message like:

```markdown
Python 3.7 (or superior)
```

<ins>Important</ins>: *If you have a version lower than Python 3, the tool may not work correctly.*

If you get an **error** like:

```markdown
"python" is not recognized as an internal or external command, operable program or batch file.
```

Use the same command, but instead of **python** try **py**. A third option is to try **python3**. If none of the previous solutions work, check the Issues section.

<ins>**More important**</ins>:

Install VirusMAPPER and its dependencies with pip, from the repository root:

```sh
python -m pip install .
```

That gives you the `virusmapper` command. The desktop window and the coverage
plots need two more packages, which the command line does not:

```sh
python -m pip install ".[gui]"
```

----

### Download

Before downloading the files make sure you meet the essential [prerequisites](#Prerequisites), i.e. **Python**, **BLAST+** and **Magic-BLAST**. 

You can obtain VirusMAPPER at the following [link](https://drive.google.com/drive/folders/1NBjtZpNYpZfPIJHLkxxLK43vpdDl5YPu?usp=sharing).

Once the download is complete, locate the file in your preferred folder and unzip it; when you do this you will find the following structure:

```markdown
----->VirusMAPPER.py
       
----->Databases (7 files)
       >database_viral.tsv
       >viral_refseqs.(nhr, nin, nog, nsd, nsi, nsq).
       
----->testfile_1.fastq

----->testfile_2.fastq
```

Now you can continue with the next section.

***The last update of the viral database was made on June, 2020.***

### Demo reads

This repository also includes a small paired-end set so Process can be tried without the Drive package. `testfile_1.fastq` and `testfile_2.fastq` are 90 nt tiles of two public NCBI reference windows, and `Databases/` holds the matching table and BLAST index.

| Virus | Accession | Window (1-based) | Family / genus | PubMed |
| --- | --- | --- | --- | --- |
| Potato virus Y | NC_001616.1 | 1-360 | Potyviridae / Potyvirus | 2732709 |
| Potato virus X | NC_011620.1 | 2-361 | Alphaflexiviridae / Potexvirus | 3404114 |

PVX strain X3 was isolated from *Nicotiana tabacum*. Rebuild the files with `python scripts/make_pvy_pvx_demo.py` (needs network access to NCBI and `makeblastdb` on `PATH`).

----

### Tutorial

Open the terminal or the command prompt **as administrator** and go to the folder where the downloaded files are located.

<ins>Help:</ins> If you want to know how to move between folders in the terminal or command prompt, check the following [link](https://biotecnologiamicrobianaunalmed.github.io/terminal-basics/).

You can access the program by writing the following line:

```markdown
python VirusMAPPER.py
```

Wait a moment while the user interface loads.

If you get an **error** like:

```markdown
"python" is not recognized as an internal or external command, operable program or batch file.
```

Use the same command, but instead of **python** try **py**. A third option is to try **python3**. If none of the previous solutions work, check the Issues section.

----

### Issues

- **Anaconda user's**:

> python **AND** py **AND** python3 ... is not recognized as an internal or external command, operable program or batch file.

You may have python installed through Anaconda, in this case you must open the Anaconda prompt.

### References

Boratyn GM, Thierry-Mieg J, Thierry-Mieg D, Busby B, Madden T.L. (2019) "Magic-BLAST, an accurate RNA-seq aligner for long and short reads." BMC Bioinformatics. 2019 Jul 25;20(1):405.

Zhang Z., Schwartz S., Wagner L., & Miller W. (2000), "A greedy algorithm for aligning DNA sequences" J Comput Biol 2000; 7(1-2):203-14.

### Support

Having troubles? Please contact us.
