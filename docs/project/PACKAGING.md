# VirusMAPPER 2.0 — Packaging and First Use (Phase 2)

> **Superseded in part, 2026-12-30.** This document was the Phase 2 plan. The
> plan has now been built, and the implementation is the authority where the two
> differ:
>
> | For | Read |
> | --- | --- |
> | First use on your system | [`docs/walkthrough-windows.md`](../walkthrough-windows.md), [`-linux`](../walkthrough-linux.md), [`-macos`](../walkthrough-macos.md) |
> | Every option | [`docs/arguments.md`](../arguments.md) |
> | Bringing your own database | [`docs/own-database.md`](../own-database.md) |
> | How a bundle is built | [`packaging/`](../../packaging/) and `.github/workflows/release.yml` |
> | Why it is unsigned | `docs/project/DECISIONS.md` ADR-011, ADR-012 |
>
> Two things changed from the plan below. BLAST+ is **bundled**, not listed as a
> prerequisite, because it is in the public domain — which is what made "install
> and first use as simple as possible" achievable at all. And the route is a
> **portable archive** on all three systems rather than an installer: with no
> code-signing certificate, an installer adds a SmartScreen prompt and a
> Gatekeeper refusal without adding anything a user wants.

**Status:** draft for review. **Date:** 2026-12-30. **Branch:** `dev`.
Design only. Nothing has been built and no release has been made.

Requirements from the intake form: installation and first use **as simple as possible**; the CLI
is the native interface and the UI is an extra; **no code-signing certificates**, so the unsigned
path and its warnings must be documented; **test files ship in the download**; users must be able
to bring their own databases, with instructions to download, select, install and run; and each of
the three systems gets a command walkthrough that is a short tutorial over the test files plus an
introduction to the arguments.

## 1. The blocker that comes first

`AppConfig.from_install` sets the application root to the directory containing `VirusMAPPER.py`
and creates `Results/` inside it (`config.py:34-43`). In Program Files, `/usr`, a read-only
AppImage mount or a macOS `.app` bundle, that directory is not writable and **the application
cannot start**. No packaging work is worth doing before this is separated: code and data in the
install location, outputs in a user-chosen directory or the OS data directory, created with
`makedirs`.

## 2. What ships

| Component | In the installer | Notes |
| --- | --- | --- |
| `virusmapper` CLI | yes | the native interface |
| Optional desktop window | yes | a local page, no extra dependency; `virusmapper-window` opens it with a double-click |
| BLAST+ (`blastn`, `makeblastdb`) and Magic-BLAST | yes | NCBI states BLAST is public domain, so it redistributes freely |
| BLAST+ helpers (`dustmasker`, `windowmasker`, `convert2blastmask`, `blastdbcmd`) | yes | for a masked catalogue and for importing a BLAST database; taken from the same NCBI archive by `packaging/fetch_blast.py`, which stops if one is not in it |
| minimap2 (optional backend) | yes | MIT |
| Bowtie2 | **no** | GPL-3; copyleft on a bundled installer is avoidable, and nothing requires it |
| Test FASTQ + a small demo catalogue | **yes** | required: the walkthrough runs on them |
| Production reference catalogue | **no** | built by `db build` or fetched as a versioned release asset |

GitHub Releases caps a single file at 2 GB, which is another reason the catalogue is a separate,
checksummed asset: it can be updated without reshipping the application, and its version becomes a
manifest field rather than an installer detail.

## 3. Per-OS route

| OS | Format | Notes |
| --- | --- | --- |
| Windows 11 | portable `.zip` **and** an Inno Setup `.exe` | portable first; it needs no administrator rights, which the current README's "open the terminal as administrator" does |
| Linux | `.AppImage` **and** a `.tar.gz` | AppImage tolerates a large payload and needs no install. Flatpak's sandbox fights reading users' FASTQ directories and bundled non-Flatpak binaries |
| macOS | `.dmg` with a `.app`, plus a `.tar.gz` | universal2 or two arch builds |

For the scientific stack itself, conda `constructor` or `pixi`/`pixi-pack` are the realistic
routes, since BLAST+, Magic-BLAST and minimap2 all exist as conda packages and a lockfile pins
them exactly. PyInstaller freezes the Python layer but does not solve shipping a few hundred
megabytes of native toolchain.

## 4. Unsigned installation — what users will see

No certificates, so this is documented rather than avoided, prominently and per OS. **Publishing
SHA-256 sums for every artifact in the release notes is not optional here** — it is the only
integrity check a user has without a signature.

**Windows 11.** SmartScreen shows "Windows protected your PC" on first run of an unsigned
installer. The user clicks *More info* → *Run anyway*. Defender may also quarantine it. The
portable `.zip` reduces but does not remove this, and files from the internet carry the
mark-of-the-web; *Properties → Unblock* clears it. Document the exact SHA-256 so a cautious user
can verify before running.

**macOS.** Gatekeeper is stricter: an unsigned, unnotarized app is refused outright, not merely
warned about. The documented path is *System Settings → Privacy & Security → Open Anyway* after
the first refusal, or `xattr -d com.apple.quarantine /Applications/VirusMAPPER.app`. Right-click →
Open no longer reliably bypasses it on current macOS. **For a lab on managed Macs this may be
blocked by policy**, so the `.tar.gz` plus a `pixi`/conda environment should be documented as the
fallback.

**Linux.** No signature gate. `chmod +x VirusMAPPER-x.y.z.AppImage` and run. On some
distributions FUSE must be installed, or `--appimage-extract-and-run` used.

If a certificate is obtained later, signing is a release-workflow change only; nothing in the
application depends on it.

## 5. First use, on all three systems

The walkthrough is the acceptance test for "as simple as possible": **install, then one command
that produces a result on the shipped test data.**

```
# 1. Check the install found its tools
virusmapper doctor

# 2. Run the shipped test data against the shipped demo catalogue
virusmapper run --r1 testdata/testfile_1.fastq --r2 testdata/testfile_2.fastq \
                --db testdata/demo-catalogue --out results/

# 3. Read the result
virusmapper report results/<run-id> --format html
```

`virusmapper doctor` exists because of the audit: nothing today checks that `magicblast` and
`blastn` are on `PATH`, so a missing tool surfaces as an uncaught `FileNotFoundError` from inside
a Tk callback (`docs/project/AUDIT_REPORT.md` §3.3). `doctor` resolves every external tool, prints its version
and path, verifies the catalogue checksums, and exits non-zero with a plain message naming what is
missing and how to install it.

Three documents, one per OS, each differing only in install steps, shell quoting and paths —
`docs/walkthrough-windows.md`, `docs/walkthrough-linux.md`, `docs/walkthrough-macos.md` — each
covering: install, `doctor`, the test run, reading the output, every argument with its default,
and installing your own database.

## 6. Bring your own database

```
# A catalogue published as a release asset
virusmapper db install https://github.com/ARYrt/VirusMAPPER/releases/download/db-2026.12.0/vm-solanaceae-co.tar.zst

# Your own FASTA — indexed and catalogued locally
virusmapper db install ./my_viruses.fasta --name my-viruses

# An existing BLAST database
virusmapper db install /path/to/blastdb --name lab-db --type blastdb

# A host database for subtraction
virusmapper run --r1 … --db my-viruses --host-db /path/to/potato_masked
```

`db install` validates what it is given, builds the index if needed, writes a `catalogue.json` with
a checksum, and **reports honestly what metadata is missing**. A user's bare FASTA has no ICTV
mapping, no host metadata and no curation record; the run manifest will say so, and the report will
show it, rather than presenting a self-built database as if it were curated.

## 7. CI

`ci.yml` on a `{ubuntu, windows, macos}` matrix: lint, type check, unit tests, and an integration
run over the shipped test files with **no network access** — the NCBI client is exercised against
recorded fixtures only. `release-candidate.yml` on `qa` additionally builds all three artifacts and
smoke-tests each on its own runner by executing the walkthrough above, which is the only way to
catch a packaging regression before a user does.
