# VirusMAPPER on Windows 11 — first run

Everything here uses the test files that come with the download. Nothing is
sent anywhere. No internet connection is needed after the download.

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

You should see `blastn` and `makeblastdb` found, and the last line
`Everything a run needs is present.` They come inside the download, so you do
not have to install BLAST+ yourself. If you already have your own BLAST+ on
`PATH`, yours is the one that runs, and `doctor` shows you which.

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

Run it again and it says the index is already current.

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
ACCESSION      VIRUS              CALL        READS        RPM  BREADTH   CONF
NC_001616.1    Potato virus Y     detected     2400   500000.0    99.7% 100.0
NC_011620.1    Potato virus X     detected     2400   500000.0   100.0% 100.0
```

Two viruses detected, and the other three references in the catalogue are not
reported at all. That is the right answer: this sample was simulated from PVY
and PVX only, at 97 percent identity. `testdata\testdata.json` records what
each sample was made from and what it should produce.

In `.\my-first-run\run_<id>\`:

| File | What it is |
| --- | --- |
| `*_results.json` | every number behind the table, per reference |
| `*_summary.tsv` | the same table; opens in Excel |
| `*_hits.tsv`, `*_hits.jsonl` | every retained alignment |
| `*_consensus.fasta` | the reconstructed genome for each reference |
| `run_manifest.json` | inputs, tool versions and checksums, every stage |

A `.tsv` opens in Excel, but Excel will mangle accessions and dates if you let
it guess. Use *Data → From Text/CSV*, set the delimiter to Tab, and set every
column to **Text** rather than General.

## 6. Run the negative control, then the divergent sample

```powershell
.\virusmapper.exe run --r1 testdata\reads\demo_negative_R1.fastq.gz --r2 testdata\reads\demo_negative_R2.fastq.gz --db testdata\catalogue --out .\my-first-run
```

```
No reference had a retained alignment.
```

That is the expected result, and it is worth running once. A detection tool
that cannot report nothing is not telling you anything when it reports
something.

```powershell
.\virusmapper.exe run --r1 testdata\reads\demo_divergent_R1.fastq.gz --r2 testdata\reads\demo_divergent_R2.fastq.gz --db testdata\catalogue --out .\my-first-run
```

This one was simulated at 85 percent identity to PVY, below the 90 percent
species demarcation. The call comes back **`weak`**, not `detected`, with:

```
[warn] ref_below_species_demarcation - identity below the species demarcation:
       evidence of a virus in the genus, not of this species
```

Read that carefully, because it is the single most important thing this tool
does. The reads are evidence of *a potyvirus*. They are not evidence of Potato
virus Y. A tool that printed "Potato virus Y, detected" here would be wrong.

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

## If something goes wrong

| What you see | What it means |
| --- | --- |
| `is not recognized as the name of a cmdlet` | you left off the `.\` |
| `Windows protected your PC` | section 1. *More info* → *Run anyway* |
| `access is denied` writing output | you unpacked into `Program Files`. Move it |
| `blastn` missing in `doctor` | the archive was unpacked incompletely; unpack again |
| very long paths failing | move the folder closer to `C:\`, or enable long paths |
| the window closes instantly | you double-clicked it. Use a terminal, or add ` gui` |

## What this tool does not tell you

A detection is evidence that sequences matching a reference are present in the
reads. It is not a diagnosis. Sequencing does not establish causality, and
every report says so. EPPO standard PM 7/151 asks for confirmation of a
high-throughput result by an independent targeted assay, and so does this
tool, on every record, in a field called `confirmation_required` that is
always true.

The confidence percentage is a confidence that the *distribution of hits along
the reference* looks like a true positive. It is not a probability that the
plant is infected. See `DATA_CONTRACT.md` section 4.2 for the derivation.
