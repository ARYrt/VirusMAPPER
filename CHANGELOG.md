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
  Gutiérrez et al. 2021 (`template_type coding/optimal`, `template_length` 18).
  Magic-BLAST remains available with `--aligner magicblast`.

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
  read count, identity, E-value and the published confidence statistic all have
  explicit floors, and a hit below them is reported as `weak` rather than
  dropped.
- "Avg. Identity" is reported as what it measures, over covered positions, with
  its basis stated, and no longer divides by zero on an empty scaffold.
- The full IUPAC alphabet and lower-case bases no longer raise `KeyError`.
- Gzip is detected per file by its magic bytes. Previously both mates followed
  the first file's extension, so a plain R1 with a gzipped R2 read binary as
  text with no error.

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
