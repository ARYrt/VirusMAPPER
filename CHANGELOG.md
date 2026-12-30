# Changelog

## [Unreleased] — 2.0.0.dev0

The rework. The thesis version is tagged `v1.0-thesis` and `master` still holds
it unchanged.

### Interface

- **The command line is now the native interface.** `virusmapper run`,
  `doctor`, `db` and `report`, with every threshold as an argument.
  `python VirusMAPPER.py` still opens the desktop window, which is now an
  optional front end over the same engine.
- Added `virusmapper doctor`, which resolves every external tool, prints its
  version and path, and says what is missing and how to install it. Nothing
  previously checked that the aligners existed.
- Added `dc-megablast` as the default search, with the parameters calibrated in
  Gutiérrez et al. 2021 (`template_type coding/optimal`, `template_length` 21,
  matching the group's own `virusBLAST`). Magic-BLAST remains available with
  `--aligner magicblast`, and is no longer a required tool.
- Added `virusmapper db build`, which turns GenBank flat files you already have
  into a reference catalogue, with optional DustMasker and WindowMasker masking.
  No network access and no API key. See `docs/own-database.md`.
- Added `virusmapper db index`, so first use is two commands rather than a
  `makeblastdb` incantation the user has to get right.
- Added `virusmapper simulate`, which generates test reads at a known identity
  from any FASTA.

### Distribution

- **Portable bundles for Windows, Linux and macOS**, built by
  `.github/workflows/release.yml` from `packaging/virusmapper.spec`. Each one
  carries the Python runtime, the tool, the test files and the BLAST+ binaries,
  so there is nothing to install first.
- **`packaging/fetch_blast.py`** downloads the official BLAST+ release, verifies
  NCBI's published md5, and extracts only `blastn`, `makeblastdb`, `dustmasker`
  and `windowmasker`. BLAST+ is in the public domain, so it is redistributed
  unmodified.
- The bundles are **unsigned**, by decision (ADR-012). A SHA-256 is published
  beside each archive, and each walkthrough documents what that operating
  system shows the user — SmartScreen and Mark of the Web on Windows, a
  Gatekeeper refusal and `xattr -dr com.apple.quarantine` on macOS, nothing on
  Linux.
- **`.github/workflows/promote-to-master.yml`** gates `qa` to `master` on a
  required reviewer in a GitHub environment, a typed confirmation, `qa` actually
  being ahead, and CI being uniformly green on that commit. The merge is
  `--ff-only`.
- Walkthroughs for each system in `docs/walkthrough-{windows,linux,macos}.md`,
  with the option reference shared in `docs/arguments.md` so the three cannot
  drift. CI runs the same commands the walkthroughs tell a user to type, on all
  three systems.

### Test data

- **`testdata/` is generated, not committed as opaque blobs.**
  `scripts/make_testdata.py` builds all of it from the five reference genomes
  with a fixed seed, and CI fails if the committed bytes and the generator
  disagree. 936 KB in total.
- Three samples, each with its expected answer written down in
  `testdata/testdata.json` and asserted in `tests/test_testdata.py`:
  `demo_positive` (PVY and PVX at 97% identity, both detected, the other three
  references absent), `demo_negative` (a synthetic non-viral sequence, nothing
  reported) and `demo_divergent` (PVY at 85% identity, reported as a divergent
  virus in the genus, never as PVY).
- `virusmapper.simulate` is `ARYrt/Reads-Simulator` folded in as a sub-package,
  with its own 17 tests. Same author, MIT, so no licence question.
- The old two-accession PVY/PVX demo is superseded: it was built so that its
  reads passed the broken canonicalization, so it stopped being representative
  once that was fixed.

### Fixed — results that were wrong

- **Reads are now collapsed by reverse complement.** The previous code used the
  plain complement without reversing, so opposite-strand reads never collapsed
  together and every multiplicity, depth and read count was wrong in a
  strand-dependent way.
- **A tie in the consensus vote no longer deletes a genome position.** It
  resolves to an IUPAC ambiguity code and is counted. Previously nothing was
  appended, the call list grew shorter than the genome, and every base after
  the tie was paired with the wrong reference base.
- **Breadth of coverage is computed from the reference length**, not from the
  length of the call list, which the previous bug caused it to overstate.
- **Alignment gaps no longer shift the reference frame.** The pileup is built
  from the CIGAR string, or from the aligned sequences BLAST reports. The
  previous painter advanced reference and query together on every character, so
  one insertion displaced everything downstream.
- **The SAM FLAG is tested bitwise.** It was compared to the string `"256"`, so
  272, 2048, 2304 and every other combined flag entered the pileup.
- Removed the per-read pairwise `blastn`: it spawned one process and rewrote the
  whole reference genome to disk for every collapsed read.
- Detection no longer rests on a bare 10% breadth gate. Breadth, median depth,
  read count, identity, E-value, RPM, evenness and the published confidence
  statistic all have explicit floors, and a hit below them is reported as
  `weak` rather than dropped.
- **The identity floor is now applied to the call.** It was in the threshold
  table and on the command line and was never checked, so a sample simulated at
  85% identity to PVY came back as "Potato virus Y, detected". Found by writing
  the `demo_divergent` test sample.
- **A hit below the species demarcation now raises a flag that reaches the
  report.** It was recorded in the JSON and nowhere a reader would see it, so
  the text report named a species the reads were only similar to.
- **A minus-strand BLAST hit is placed on the reference strand.** For
  `sstart > send` both aligned strings are in the query's orientation, so the
  query base must be complemented before it is painted. Found by simulating
  reads at a known 95% identity and getting 40–80% back with 1,037 spurious tie
  positions; after the fix all five genomes reconstruct at 95.00–95.01% with
  zero ties.
- "Avg. Identity" is reported as what it measures, over covered positions, with
  its basis stated, and no longer divides by zero on an empty scaffold.
- The full IUPAC alphabet and lower-case bases no longer raise `KeyError`.
- `input_quality_low` is counted on a read's mean Phred, not its minimum. Every
  101 nt read has a base under Q20, so the flag fired on 100% of reads in every
  run and told the reader nothing. The floor is advisory on the dc-megablast
  path either way, because BLAST takes no qualities.
- `virusmapper doctor` no longer reports a working installation as broken.
  Magic-BLAST was listed as required when the default search needs only
  `blastn` and `makeblastdb`, and an absent optional tool was shown as `MISS`.
- BLAST accessions are normalised, so `ref|NC_001616.1|` reconciles against the
  catalogue instead of aborting the run.
- `-soft_masking true` is passed explicitly, so a catalogue built with
  `db build --mask` behaves the same way whatever BLAST's task defaults do.
- Gzip is detected per file by its magic bytes. Previously both mates followed
  the first file's extension, so a plain R1 with a gzipped R2 read binary as
  text with no error.

### The PVDP statistics are closed

- The two scaling points the paper left open were settled against the group's
  own `selectionOfPositives.py` (the paper cites `outputTables.py`, which does
  not exist). Both readings this implementation had already chosen from the
  paper are the ones the script uses: the cumulative sum is on a 0–100 scale
  (`100/N`, not `1/N`), and `N` is the hit count for the virus being scored.
  The residual carries an offset the paper omits, so a uniform histogram gives
  exactly zero — verified.
- Coefficients carried at the script's precision:
  `logit(P) = −4.43302 + 14.64103·E − 0.08278·D`.
- `confidence_basis` is now `pvdp-2021-logistic` and the
  `confidence_scaling_unverified` flag is **retired**. It stays in the closed
  vocabulary with a description saying so, so reports from earlier builds still
  read back.
- The group's own output table heads that column `Certainty`, which
  independently confirms the naming decision in ADR-006.
- `-RPM`, `-counts` and `-eveness` are parsed by PVDP and never applied, and
  `counts` is overwritten before use. VirusMAPPER applies them. A VirusMAPPER
  result therefore **does not reproduce** a PVDP result; it is a stricter
  version of one, and is labelled that way.

### Fixed — behaviour

- The pipeline runs on a real worker thread. Both previous workers were built as
  `Thread(target=f())`, which calls the target immediately on the calling thread
  and hands `Thread` the value `None`, so everything ran inside the Tk callback.
- The Tk event loop is no longer pumped once per input line.
- Magic-BLAST's exit code is checked. Completion was previously inferred from
  the output file's modification time being unchanged across about forty-one
  polls, and a non-zero exit was treated as success.
- Output files are opened for writing, not appending. A second run over the
  same sample previously appended to the first run's results.
- **Output no longer goes inside the install directory**, which made the tool
  unstartable from any read-only install location. It goes to a directory given
  with `--out` or to the OS data directory.
- Temporary files are per run. They were fixed paths in one shared directory.
- A missing external tool, an unwritable directory and a catalogue that
  disagrees with the BLAST index now fail with a message naming the remedy.

### Added

- `run_manifest.json` for every run, written on failure as well as success,
  recording tool versions and checksums, the catalogue version and checksum,
  every resolved parameter and which were overridden, per-stage counts, and the
  checksum of every output.
- A closed QC flag vocabulary. Every stage that suppresses, clips or
  down-weights data raises a flag that appears on the report.
- Machine-readable outputs: `*_results.json`, `*_hits.jsonl`, `*_summary.tsv`,
  alongside the consensus FASTA, whose headers are now sanitized.
- Evenness, dispersion and the confidence statistic, reimplemented from
  Gutiérrez et al. 2021 §2.4 with the paper cited. **Reported as confidence,
  never as probability** — the published derivation is an empirical logistic
  fit over coverage evenness and dispersion, not a probability of infection.
- Support for circular references, so viroids and segmented circular genomes do
  not need a second coordinate model later.
- `pyproject.toml` with pinned dependency ranges, a `.gitignore`, and a CI
  workflow covering Linux, Windows and macOS.

### Removed

- `tests/test_refactor.py`, which asserted the legacy behaviour including the
  defects above. Replaced by `tests/test_engine.py`, whose tests argue for
  correct biology and name the defect each one pins shut.
- The legacy engine modules, superseded by `virusmapper/core/`.

### Not done, deliberately

- No `LICENSE` file, and no PVDP code or database is included. The detection
  statistics are reimplemented from the published paper with citation. See
  `PVDP_REVIEW_QUESTIONS.md`.
- No language-model or reinforcement-learning feature. See `DECISIONS.md`
  ADR-007.
