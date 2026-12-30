# VirusMAPPER on macOS — first run

Everything here uses the test files that come with the download. Nothing is
sent anywhere. No internet connection is needed after the download.

About fifteen minutes, most of it reading. Read section 1 before you start,
because macOS will block the program and the message it shows is misleading.

---

## 1. macOS will block it. Here is why, and what to do

This download is **not signed and not notarized**. There is no Apple Developer
account for this project — one was deliberately not bought, because it costs
99 US dollars a year and a research group with no distribution agreement
cannot justify it. Everything below follows from that.

macOS is stricter than Windows here. Gatekeeper does not merely warn: it
refuses. And the message it shows is the unhelpful part, because on recent
macOS it reads like a virus warning:

> **"virusmapper" cannot be opened because the developer cannot be verified.**

or, on macOS 15 and later:

> **"virusmapper" Not Opened. Apple could not verify "virusmapper" is free of
> malware that may harm your Mac or compromise your privacy.**

Apple has not found anything. Apple has not looked. That sentence means only
that the file carries no notarization ticket, which is exactly what an
unsigned build is.

### Clearing the quarantine flag

The reliable way, and the one to use:

```bash
xattr -dr com.apple.quarantine ./virusmapper-<version>-macos-arm64
```

Run that on the **unpacked folder**, once, before you run anything. `-d`
deletes the attribute, `-r` does it recursively, because the bundled `blastn`
and `makeblastdb` carry the flag too and will each be blocked separately
otherwise.

Check it worked:

```bash
xattr -l ./virusmapper-<version>-macos-arm64/virusmapper
```

No output means no quarantine flag.

**Do not** run `sudo spctl --master-disable`. Some guides suggest it. It turns
Gatekeeper off for everything on the machine, which is a much larger change
than this program needs, and on a shared lab Mac it is not yours to make.

The per-app route also exists if you prefer clicking: try to open it, let it
be refused, then **System Settings → Privacy & Security**, scroll to Security,
and press **Open Anyway** beside the message. On macOS 15 you have to try
opening it first for the button to appear. You may need to do this once per
bundled binary, which is why `xattr -dr` is simpler.

### What to check instead of a signature

The release page carries a `.sha256` file beside each archive:

```bash
shasum -a 256 -c virusmapper-<version>-macos-arm64.tar.gz.sha256
```

And get the archive from the project's own releases page, not from a copy
someone sent you.

If none of this is acceptable in your environment — a managed Mac may not let
you clear quarantine at all — say so, because the alternative is a managed
install or a `pip install` from source, not a workaround.

## 2. Unpack

```bash
tar -xzf virusmapper-<version>-macos-arm64.tar.gz
xattr -dr com.apple.quarantine virusmapper-<version>-macos-arm64
cd virusmapper-<version>-macos-arm64
```

Note the architecture in the filename. `macos-arm64` is for Apple silicon
(M1 and later). `macos` is the Intel build. `uname -m` tells you which you
have: `arm64` or `x86_64`. The Intel build runs on Apple silicon through
Rosetta 2, but more slowly, so take the matching one.

## 3. Check that it works

```bash
./virusmapper doctor
```

You should see `blastn` and `makeblastdb` found, and the last line
`Everything a run needs is present.` They come inside the download, so you do
not have to install BLAST+ or Homebrew. If you already have your own BLAST+ on
`PATH`, yours is the one that runs, and `doctor` shows you which.

`magicblast` and `minimap2` show as `none`. That is normal. The default search
does not use them.

`doctor` also prints where results go. On macOS that is
`~/Library/Application Support/virusmapper/results`. The program never writes
into its own folder.

If `doctor` itself is blocked, go back to section 1 — the `xattr -dr` step was
missed or did not cover the folder.

## 4. Build the index for the demo database

```bash
./virusmapper db index testdata/catalogue
```

```
indexed 5 records at testdata/catalogue/sequences
```

Run it again and it says the index is already current.

## 5. Run the positive sample

```bash
./virusmapper run \
  --r1 testdata/reads/demo_positive_R1.fastq.gz \
  --r2 testdata/reads/demo_positive_R2.fastq.gz \
  --db testdata/catalogue \
  --out ./my-first-run
```

A few seconds. You should get:

```
ACCESSION      VIRUS              CALL        READS        RPM  BREADTH   CONF
NC_001616.1    Potato virus Y     detected     2400   500000.0    99.7% 100.0
NC_011620.1    Potato virus X     detected     2400   500000.0   100.0% 100.0
```

Two viruses detected, and the other three references in the catalogue are not
reported at all. That is the right answer: this sample was simulated from PVY
and PVX only, at 97 percent identity. `testdata/testdata.json` records what
each sample was made from and what it should produce.

In `./my-first-run/run_<id>/`:

| File | What it is |
| --- | --- |
| `*_results.json` | every number behind the table, per reference |
| `*_summary.tsv` | the same table, for Numbers or Excel |
| `*_hits.tsv`, `*_hits.jsonl` | every retained alignment |
| `*_consensus.fasta` | the reconstructed genome for each reference |
| `run_manifest.json` | inputs, tool versions and checksums, every stage |

## 6. Run the negative control, then the divergent sample

```bash
./virusmapper run \
  --r1 testdata/reads/demo_negative_R1.fastq.gz \
  --r2 testdata/reads/demo_negative_R2.fastq.gz \
  --db testdata/catalogue --out ./my-first-run
```

```
No reference had a retained alignment.
```

That is the expected result, and it is worth running once. A detection tool
that cannot report nothing is not telling you anything when it reports
something.

```bash
./virusmapper run \
  --r1 testdata/reads/demo_divergent_R1.fastq.gz \
  --r2 testdata/reads/demo_divergent_R2.fastq.gz \
  --db testdata/catalogue --out ./my-first-run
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

Every option is written down in **[docs/arguments.md](arguments.md)**, which is
shared by all three systems. The short version:

```bash
./virusmapper run --help
```

The four you will actually use are `--r1`, `--r2`, `--db` and `--out`.
`--host-db` matters for real samples. Every threshold is an argument, and
overriding one prints a warning and is recorded on the report.

## 8. Put it on PATH

```bash
mkdir -p ~/.local/bin
ln -sf "$PWD/virusmapper" ~/.local/bin/virusmapper
```

Add `~/.local/bin` to your `PATH` if it is not already — in `~/.zshrc`, since
zsh is the default shell on macOS:

```bash
echo 'export PATH="$HOME/.local/bin:$PATH"' >> ~/.zshrc
```

Open a new terminal. Then `virusmapper` works from anywhere. Do not move the
executable out of its folder on its own — it needs the files beside it.

For the desktop window, `./virusmapper gui`. It needs `tkinter`, which is in
the bundle. The command line is the real interface and the window is a
convenience; anything the window can do, `run` can do.

There is no `.app` and no Dock icon. An `.app` that is neither signed nor
notarized is *worse* on macOS than a command line tool: Finder refuses it more
firmly and the per-app override is harder. If a Dock icon matters, that is a
reason to revisit the decision not to buy a Developer account, not something
to work around.

## If something goes wrong

| What you see | What it means |
| --- | --- |
| `cannot be opened because the developer cannot be verified` | section 1 |
| `Apple could not verify ... free of malware` | section 1. Apple has not looked |
| `zsh: permission denied: ./virusmapper` | `chmod +x ./virusmapper` |
| `bad CPU type in executable` | wrong architecture; take the other build |
| `blastn` blocked but `virusmapper` runs | `xattr -dr` was not recursive |
| `operation not permitted` reading your reads | macOS privacy: grant Terminal access to that folder under Privacy & Security → Files and Folders |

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
