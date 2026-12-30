# VirusMAPPER on Windows 11 — first run

Everything here uses the test files that come with the download. Nothing is
sent anywhere. No internet connection is needed after the download.

> **What this is.** VirusMAPPER is a screening and triage tool, not a
> diagnostic. It reports that reads align to a reference; it does not report
> that a plant is infected. Every reported record needs confirmation by an
> independent targeted assay, as EPPO PM 7/151 asks. No sensitivity, false
> positive rate or limit of detection is stated for it, because none has been
> measured.

About fifteen minutes, most of it reading. Read section 1 before you start,
because Windows will interrupt you and it helps to know why.

---

## 1. Windows will warn you. Here is why, and what to do

This download is **not signed**. There is no code-signing certificate for this
project — one was deliberately not bought, because an EV certificate costs
several hundred dollars a year and a research group with no distribution
agreement cannot justify it. Everything below follows from that, and none of
it is a sign that something is wrong with the file.

You will meet two or three of these:

**Microsoft Defender SmartScreen, on the download.** Edge may mark the archive
as "not commonly downloaded" and offer to discard it. Choose **Keep**. In Edge
this is under the `…` next to the download, then *Keep*, then *Show more*,
then *Keep anyway*.

**Mark of the Web, on the archive.** Windows tags anything downloaded from the
internet. If you unpack a tagged archive, every file inside is tagged too.
Right-click the `.zip`, choose **Properties**, and if there is an **Unblock**
checkbox at the bottom, tick it and press OK — *before* you unpack. That saves
you from clearing the tag on each file afterwards.

**SmartScreen again, on first run.** A blue box saying "Windows protected your
PC". Click **More info**, then **Run anyway**. The publisher will show as
"Unknown publisher". That is what unsigned means.

**Possibly your antivirus.** Programs packed with PyInstaller are sometimes
flagged by heuristics, because malware uses the same packer. If your antivirus
quarantines `virusmapper.exe`, that is a false positive from the packing
method, not a detection of anything in the code. You can add an exclusion for
the folder, or build from source instead (see `PACKAGING.md`).

### What to check instead of a signature

Since there is no signature, check the hash. The release page carries a
`.sha256` file beside each archive. In PowerShell:

```powershell
Get-FileHash .\virusmapper-<version>-windows-x64.zip -Algorithm SHA256
```

Compare the result with the contents of the `.sha256` file. They must match
character for character. And get the archive from the project's own releases
page, not from a copy someone sent you.

If none of this is acceptable in your environment — some university machines
are locked down and you cannot approve an unsigned program — say so, because
the alternative is a managed install, not a workaround.

## 2. Unpack

Unblock the `.zip` first (section 1), then right-click it and choose
**Extract All**. Put it somewhere you can write to, such as:

```
C:\Users\<you>\VirusMAPPER\
```

Do **not** put it in `C:\Program Files`. The program does not need to be there
and would not be able to write its index.

Open **Windows Terminal** or **PowerShell** in that folder: shift-right-click
the folder background and choose *Open in Terminal*, or:

```powershell
cd "$env:USERPROFILE\VirusMAPPER\virusmapper-<version>-windows-x64"
```

Everything after this is typed into that window. A double-click does not run
this program usefully — it is a command line tool, and it will tell you so and
close.

## 3. Check that it works

```powershell
.\virusmapper.exe doctor
```

You should see `[ok  ]` beside `blastn` and `makeblastdb`, each with its version
and where it was found, then a `self-test` line, and the last line
`Everything a run needs is present.`

`doctor` does not just look for the programs. It starts each one, and then it
indexes a small sequence and searches it, so `[ok  ]` means the pair worked on
this machine a moment ago. If a program is there but cannot start, the line
reads `[FAIL]` with the reason and the last line is `NOT READY`. Do not go on
past that: a run would fail the same way.

BLAST+ comes inside the download, so you do not have to install it yourself.
If you already have your own BLAST+ on `PATH`, yours is the one that runs, and
`doctor` shows you which.

`magicblast` and `minimap2` show as `none`. That is normal. The default search
does not use them.

`doctor` also prints where results go. On Windows that is under
`%LOCALAPPDATA%\virusmapper\results`. The program never writes into its own
folder, so it works from a read-only or network location.

## 4. Build the index for the demo database

```powershell
.\virusmapper.exe db index testdata\catalogue
```

```
indexed 5 records at testdata\catalogue\sequences
```

Run it again and it says the index is already current. It is not rebuilt
unless the sequences changed or you pass `--force`.

A run builds a missing index by itself, so this step is not strictly needed.
It is shown because it is also the repair: an index is written by one BLAST+
and is not always readable by another, so if a run ever stops with a message
about an index it cannot read, `db index --force` on that catalogue fixes it.

## 5. Run the positive sample

PowerShell continues a line with a backtick:

```powershell
.\virusmapper.exe run `
  --r1 testdata\reads\demo_positive_R1.fastq.gz `
  --r2 testdata\reads\demo_positive_R2.fastq.gz `
  --db testdata\catalogue `
  --out .\my-first-run
```

Or on one line, which is less error-prone:

```powershell
.\virusmapper.exe run --r1 testdata\reads\demo_positive_R1.fastq.gz --r2 testdata\reads\demo_positive_R2.fastq.gz --db testdata\catalogue --out .\my-first-run
```

A few seconds. You should get:

```
ACCESSION      CLOSEST REFERENCE              CALL                READS        RPM  BREADTH   IDENT   CONF
NC_001616.1    Potato virus Y                 detected             2400   500000.0    99.7%   97.2% 100.0
NC_011620.1    Potato virus X                 detected             2400   500000.0   100.0%   97.1% 100.0
```

The report opens with a four-line notice saying what the tool is, and closes
with the same constraints in full. The table sits between them.

Reads aligned to two references, and the other three in the catalogue are not
reported at all. That is the expected answer: this sample was simulated from
PVY and PVX only, at 97 percent identity. `testdata\testdata.json` records what
each sample was made from and what it should produce.

The column is headed `CLOSEST REFERENCE`, not "virus", on purpose. The name on
a row is the reference the reads sit closest to. Whether that species is what
is in the sample is a judgement made from `CALL`, `IDENT` and the flags
together, which is why they are printed on the same row.

Look in the folder the last line of the output names. It is inside
`.\my-first-run\` and is called
`results-{kind}-{sample}-{database}-{date}-{time}-{id}`, for example
`results-TEST-demo_positive_R1-virusmapper_demo-20261230-094501-a1b2c3`: `TEST`
because this is the demo catalogue (a run against any other is `RUN`), then the
sample, the catalogue, the date and time the run started, and the start of the
run's id. In it:

| File | What it is |
| --- | --- |
| `*_results.json` | every number behind the table, per reference |
| `*_summary.tsv` | the same table; opens in Excel |
| `*_hits.tsv`, `*_hits.jsonl` | every retained alignment |
| `*_consensus.fasta` | the reconstructed genome for each reference |
| `*_report.pdf` | the report as pages: figures, tables and the run record |
| `run_manifest.json` | inputs, tool versions and checksums, every stage |

A `.tsv` opens in Excel, but Excel will mangle accessions and dates if you let
it guess. Use *Data → From Text/CSV*, set the delimiter to Tab, and set every
column to **Text** rather than General.

## 6. Run the negative control, then the divergent sample

```powershell
.\virusmapper.exe run --r1 testdata\reads\demo_negative_R1.fastq.gz --r2 testdata\reads\demo_negative_R2.fastq.gz --db testdata\catalogue --out .\my-first-run
```

```
No reference in this catalogue had a retained alignment.
A virus absent from the catalogue above cannot be reported, so this is not evidence that the sample is free of viruses.
```

That is the expected result, and it is worth running once. A tool that cannot
report nothing is not telling you anything when it reports something. Note the
second line, though: an empty table means nothing in *this catalogue* matched.
It says nothing about a virus the catalogue does not contain.

```powershell
.\virusmapper.exe run --r1 testdata\reads\demo_divergent_R1.fastq.gz --r2 testdata\reads\demo_divergent_R2.fastq.gz --db testdata\catalogue --out .\my-first-run
```

This one was simulated at 85 percent identity to PVY, below the 90 percent
species demarcation:

```
ACCESSION      CLOSEST REFERENCE              CALL                READS        RPM  BREADTH   IDENT   CONF
NC_001616.1    Potato virus Y                 weak                 2292   955000.0   100.0%   86.2% 100.0
                 -> below the species demarcation: evidence of a virus in genus Potyvirus, NOT of Potato virus Y.
```

Read that row carefully, because it is the single most important thing this
tool does. `CONF` is 100.0 and the call is still **`weak`**. The reads are
evidence of *a potyvirus*. They are not evidence of Potato virus Y, and the
line under the row says so in words. A tool that printed "Potato virus Y,
detected" here would be wrong.

It is also why `CONF` must never be read alone. It is a read-distribution
score: it measures whether the reads are spread along the reference the way
they are in a true positive. Here they are, perfectly, because a related virus
covers the genome just as evenly. It is not a probability that the plant is
infected, and it does not know which species it is looking at. `IDENT` does.

### The PDF report, and one report over several runs

Each of the three runs left a PDF in its own folder, named for the sample:
`demo_positive_R1_report.pdf`, `demo_negative_R1_report.pdf` and
`demo_divergent_R1_report.pdf`. Open one. It shows where the reads went,
identity against abundance for each reference, the same table as above with
call, identity, score and flags on one row, where the alignments fall along
each reference, and on its last page the time of every stage and the memory the
run needed. Every page carries the confirmation notice, and says that the score
is not a probability of infection.

One command makes a single report over all three:

```powershell
.\virusmapper.exe consolidate .\my-first-run
```

It writes a new folder inside `.\my-first-run`, named
`consolidated-3_runs-{date}-{time}`, with `consolidated_report.pdf`, the table
`consolidated_table.tsv` and `consolidated.json`, which names every run that
went in. Nothing is searched again. Because these three are runs on the demo
catalogue, the first page is marked INCLUDES TEST RUNS.

To write one run's PDF again, or a copy on white for printing, give its folder
to `report` with `--pdf`, and add `--paper light` for the printing copy.

With a catalogue of your own the list can get long: a read counts for every
reference it aligns to, so one virus with many isolates in the catalogue comes
back as many references. When a run reports more than 20 of them, the report
and the PDF show one row per *name group* (references whose names start the
same, such as every "Potato virus Y" record) and say how many references each
group has. Nothing is dropped: every reference keeps its row in
`SAMPLE_summary.tsv`, and `report` with `--full` shows them all. A name group
is a way to read a long list, not a species assignment.

## 7. The arguments

Every option is written down in **[docs\arguments.md](arguments.md)**, which is
shared by all three systems. The short version:

```powershell
.\virusmapper.exe run --help
```

The four you will actually use are `--r1`, `--r2`, `--db` and `--out`.
`--host-db` matters for real samples. Every threshold is an argument, and
overriding one prints a warning and is recorded on the report.

## 8. Make it easier to start

**On `PATH`, for this user only.** In PowerShell, once:

```powershell
$folder = (Get-Location).Path
[Environment]::SetEnvironmentVariable(
  "Path",
  [Environment]::GetEnvironmentVariable("Path", "User") + ";$folder",
  "User")
```

Close and reopen the terminal. Then `virusmapper doctor` works from anywhere.
Do not move `virusmapper.exe` out of its folder on its own — it needs the files
beside it.

**A Start menu shortcut for the window.** Right-click `virusmapper.exe`, *Send
to → Desktop (create shortcut)*, then open the shortcut's **Properties** and
add ` gui` to the end of the Target box, after the closing quote:

```
"C:\Users\<you>\VirusMAPPER\...\virusmapper.exe" gui
```

That opens the desktop window instead of closing immediately. Move the
shortcut into
`%APPDATA%\Microsoft\Windows\Start Menu\Programs` to get it in the Start menu.
You can set an icon in the same Properties dialog.

The command line is the real interface and the window is a convenience;
anything the window can do, `run` can do.

## 9. The optional window

```powershell
.\virusmapper.exe gui
```

The window is a front end over the same engine. It shows the database it will
search before you run anything, with a **Choose...** button to pick another
catalogue folder, and it starts on the demo catalogue so that it works straight
away. That demo catalogue is five genomes and the window says so. Choose your
own before using it on real material; see [own-database.md](own-database.md).

When a run finishes, the window opens the same text report the command line
prints, word for word: the notice at the top, the table with `CALL`, `IDENT`
and `CONF` on one row, the line under any record below the species
demarcation, the QC flags, and the constraints at the foot. Coverage figures
appear if `matplotlib` is installed and are skipped if it is not.

The command line is the real interface and the window is a convenience;
anything the window can do, `run` can do.

## Installing from source instead

Everything above uses the zip download. To run from a checkout of the
repository, which is how a change is tested before there is a download, and
which avoids SmartScreen because nothing was downloaded as a program. You need
[Python](https://www.python.org/downloads/windows/) 3.9 or newer, with *Add
python.exe to PATH* ticked in its installer, and Git.

In PowerShell:

```powershell
git clone https://github.com/ARYrt/VirusMAPPER.git
cd VirusMAPPER
git checkout dev
py -m venv .venv
.\.venv\Scripts\python -m pip install -e .
```

No licence has been granted yet, so reading and trying the code is fine and
redistributing it is not. Nothing else is installed with it, because
the engine uses only the standard library.

BLAST+ does not come with a source install. Fetch NCBI's own build into the
checkout:

```powershell
.\.venv\Scripts\python packaging\fetch_blast.py --version 2.17.0 --platform windows --out blast
```

That downloads the archive from NCBI, checks it against the checksum NCBI
publishes, and keeps the programs this tool uses **and the `.dll` files beside
them**. The DLLs matter: `blastn.exe` without them is found and cannot start,
and Windows reports that only as exit status 3221225781. The script finishes
by starting `blastn` with nothing else on `PATH` to lean on, and stops with an
error if it does not start.

Put both folders on `PATH` for this terminal:

```powershell
$env:Path = "$PWD\.venv\Scripts;$PWD\blast;$env:Path"
```

Then check it, from the top of the checkout:

```powershell
virusmapper doctor
```

From here on, **type `virusmapper` wherever this page says
`.\virusmapper.exe`**. Every step from section 3 onward is otherwise the same,
and `testdata\` is at the top of the checkout. The `$env:Path` line lasts
until you close the terminal; section 8 shows how to make a `PATH` change
permanent, using these two folders instead of the download's.

The window needs `tkinter`, which the python.org installer includes. Coverage
figures need `matplotlib`:
`.\.venv\Scripts\python -m pip install -e ".[report]"`.

## If something goes wrong

| What you see | What it means |
| --- | --- |
| `is not recognized as the name of a cmdlet` | you left off the `.\` |
| `Windows protected your PC` | section 1. *More info* → *Run anyway* |
| `access is denied` writing output | you unpacked into `Program Files`. Move it |
| `[MISS] blastn` in `doctor` | the archive was unpacked incompletely; unpack again |
| `[FAIL] blastn` in `doctor`, or `blastn exited with status 3221225781` | `blastn.exe` is there but its `.dll` files are not beside it. In the download they are in `_internal\blast`; from source, run `fetch_blast.py` again |
| a message about an index it cannot read | `db index --force` on that catalogue |
| very long paths failing | move the folder closer to `C:\`, or enable long paths |
| the window closes instantly | you double-clicked it. Use a terminal, or add ` gui` |

## What this tool does not tell you

This is a screening and triage tool. It is not a diagnostic, and the wording of
every output is chosen so that it cannot be mistaken for one.

- **A reported record means reads aligned to that reference.** It does not mean
  the plant is infected, and it does not establish that the named species is
  what is present. Sequencing does not establish causality.
- **Confirmation is always required.** EPPO standard PM 7/151 asks for a
  high-throughput result to be confirmed by an independent targeted assay. So
  does this tool, on every record, in a field called `confirmation_required`
  that is always true and that no option can switch off.
- **`CONF` is not a probability of infection.** It is a read-distribution
  score, an empirical fit over how evenly the reads cover the reference,
  trained on the twelve characterised datasets of Gutiérrez et al. 2021. Read
  it with the call, the flags and the identity, as the divergent sample shows.
- **No performance figure exists for it.** There has been no wet-lab
  validation, and no sensitivity, false positive rate or limit of detection has
  been measured. None is stated anywhere, and a test fails the build if one
  appears.
- **An empty table is not a clean bill of health.** A virus that is not in the
  catalogue cannot be reported.

The derivation of the score is in `DATA_CONTRACT.md` section 4.2. The limits
above are written once, in `virusmapper/core/constraints.py`, and every output
takes its wording from there.
