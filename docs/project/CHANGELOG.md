# Changelog

## [Unreleased] — 2.0.0

The rework. The thesis version is kept unchanged on the branch `thesis-v1.0`
(commit `206cb4d`). The tag `v1.0-thesis` has not been created on GitHub yet.

### A download of BLAST+ that fails is said in plain words

- **No Python error on the screen.** When the download of BLAST+ could not
  reach NCBI, the screen showed forty lines of Python and then a message that
  sent the person to the same download again. Now it says what happened, one
  thing to do, and the exact message as a detail, like every other failure.
- **The reason is told apart.** No connection, a server that does not answer,
  a server that answers with an error, a file that is not the one NCBI
  published, programs that do not start, and a folder that cannot be written
  each have their own words and their own exit code of
  `packaging/fetch_blast.py` (3 to 7; 1 is an error nobody foresaw).
- **It tries three times**, with a wait of 2 and then 4 seconds, and gives up
  on a server that is silent for 60 seconds. Until now one lost connection
  ended it, and a silent server could hold it without end.
- **It is said once.** After a download that failed, the command no longer
  adds that BLAST+ is missing, and the start files no longer add a guess.
- **A computer without internet** is told the other way: copy the folder
  `blast` from a VirusMAPPER folder on another computer with the same system.
- Not tried: the download itself from NCBI, which the computers of the checks
  do on Windows only, and a real computer with its network cable out.

### Each read is counted once

- **A read is counted for one reference: the one it fits best.** Until now a
  read was counted for every reference it aligned to, up to 50. A catalogue
  with two records of one virus gave two findings for the same reads, and the
  RPM of one run could add up to more than a million (ADR-038).
- **A tie is named, not decided.** When a read fits several references equally
  well, the references are taken in turn, each time the one that the most of
  the remaining reads fit best. The record then says how many of its reads
  were such reads (`reads.tied`) and names the other references (`tied_with`),
  the flag `ref_reads_tied` is raised, and the text report and the PDF print a
  line under the row. The tool does not say which of the tied references is in
  the sample.
- **Nothing is dropped without a word.** Every alignment stays in
  `SAMPLE_hits.jsonl`, with `counted` true or false, and the manifest records
  how many were not counted.
- **Runs from before and after are not comparable** where a read aligned to
  more than one reference. The manifest is version 1.3 for that reason, and a
  report over several runs says so when it joins runs counted in both ways.
- **The numbers of the three bundled samples did not move**: no read in them
  aligns to two references. `tests/golden/demo_numbers.json` was written again
  only because each record has the new figure `reads.tied`, which is 0 there.
- Not done: a count per genus, and a mark for near-ties (roadmap, item 5).

### The base rules are held by tests

- **A run is tried with every connection refused.** The three bundled samples,
  `doctor`, `storage`, `report`, `consolidate` and `bug` are run while each
  way to another computer is closed. No module of the engine imports a network
  module, and the engine needs the standard library only. Until now this was
  held by a sentence in four documents.
- **BLAST+ no longer reports its use to NCBI.** NCBI's BLAST+ can send a short
  usage report to NCBI when a search ends, unless it is told not to. Every
  program is now started with that report turned off (`BLAST_USAGE_REPORT=false`,
  the switch that NCBI's manual names). A test asks BLAST+ itself and it
  answers "Phone home disabled" (ADR-037).
- **The data contract is compared with real runs.** `DATA_CONTRACT.md` listed
  keys and files as they were planned, and some were never written. It now
  lists what a run writes, and `tests/test_contract.py` fails when the page and
  a run differ in either direction. No file changed for this: only the page.
- **The numbers of the three bundled samples are kept** in
  `tests/golden/demo_numbers.json`. A change that moves one fails until the
  file is written again on purpose with `scripts/make_golden.py`.
- **One list of words for all the wording checks** (`tests/wording.py`): no
  performance figure, no word of diagnosis, the score never a probability, no
  note about how the project is run. It reads the documents, the code, the
  project page and every file of a run, sentence by sentence.
- **Nothing of a laboratory can be tracked by accident.** A test holds which
  data files are in the repository and why, that `.gitignore` leaves out
  reads, results, keys and passwords, and that no file holds a secret in a
  usual form.
- **The thesis version is watched.** On every run a CI job asks GitHub where
  the branch `thesis-v1.0` points and fails when it is not commit `206cb4d`.
  A ruleset for the branch is written down in `.github/rulesets/`.
- **The release page says what is in force.** Since 30 December 2026 GitHub
  refuses a deletion or a force push of `master`, `dev` and `qa`, and `master`
  takes only a commit that has passed the six checks
  ([`release-gate.md`](release-gate.md)).
- **On CI a job without BLAST+ fails.** Before, the tests that search would
  skip and the job stayed green.

### Fixed: found by the new checks

- **`report RUN --pdf` left the run's record out of date.** The report that
  was written again had another size and checksum than the manifest said. The
  manifest's line for the report is now corrected, and the report no longer
  lists itself on its own last page.
- **An `N` in a read could count as a match.** Identity could then pass 100%.
  An `N` is never a match now.
- **The flag for uneven coverage ignored `--min-evenness`.** It used a fixed
  0.5. It now uses the same floor as the call.
- **Every failure of every command is said in the plain form.** A `db` command
  without its second word, lists of different lengths, a "no" at the threshold
  warning and `report` on a folder without results printed a line of their own
  form.
- **`--version` prints the same line as the top of a run**:
  "VirusMAPPER 2.0, v2.0.0".
- **Five sentences** in the documents could be read as more than the tool may
  say. They are reworded.

### The report is read inside the window

- **A bar over the result stays in place** while the page scrolls. It holds the
  tabs *Overview* and *Report*, the databases of the analysis, and the buttons
  to copy, print, open the folder and open the PDF.
- **The Report tab shows the pages of the PDF**, with zoom, the page number, and
  dark or white pages. The joined report over several databases is read in the
  same way.
- The window draws the pages itself from the PDF, in `gui/preview.py`. No package
  is added, and it works offline.

### A click on the name goes to New analysis

- **VirusMAPPER 2.0**, at the top of the side panel, is a button now. From any
  page it leads to *New analysis*.

### No Python errors in the terminal when a browser drops a connection

- Safari often ends a connection early. The terminal behind the window then
  showed a long Python error, although nothing was wrong. Now it stays quiet.
  Any other error is still printed.

### Its own icon on the taskbar and in the Dock

- The window is one of Edge or Chrome, which could show a globe or their own
  icon. Now it has VirusMAPPER's icon on the Windows taskbar, on the taskbar of
  a Linux desktop, and in the Dock of a Mac, where its name stands too.
- On a Mac, closing the window ends the program, as on the other systems.
- On a Linux desktop that uses Wayland for the window, the browser's icon stays.

### A Quit button

- **Quit**, at the foot of the side panel, asks and then ends the program. While
  something is running it says so, and staying is the first choice.
- Closing the window with its X while something is running asks first too.

### A calendar in History, and a second click on a database

- **History has a calendar** beside the list of periods. One click shows one
  day, a second click makes a range, and a dot marks the days that have runs.
- **A second click on a database** in the side panel takes it out of the
  analysis. A chosen database shows the number of its slot.

### A tool to free disk space

- *Disk space* has **Free up space**. It lists results and databases that nobody
  has used for 6 months, 1 year or 2 years, with their size. Nothing is ticked
  for you. What you tick goes to the bin, and only emptying the bin deletes it.
- A database counts from the last result made with it. The demo database, *My
  files* and folders of your own are never listed.

### Building a database asks simple questions

- Each question shows a recommended answer, chosen already, and one other. The
  explanation is behind a small *i*.
- The window reads the chosen files first. With GenBank files there is nothing
  to do about names. With FASTA files a table of names is recommended. The
  question about `UNVERIFIED` records appears only for GenBank files.
- A line beside *Build* says what is still missing.

### The window says when reads fit two references

- The detail of a match shows the same sentence as the report when some of its
  reads fit another reference equally well.
- `virusmapper gui --mode window` says in the plain form what to do when no
  window can be opened.

### A new opening for the README

- **An animation of 43 seconds follows one sample** from its reads to its report.
  The figures come from a real run of the bundled sample `demo_positive`.
  `scripts/make_opening.js` draws it. The recording of the real window moved
  down, to the section about the window.

### Up to four databases for one analysis in the window

- **New analysis has slots for databases.** Drag a database from the side panel
  into a slot, or click it. One is enough.
- **Each filled slot is a run of its own.** The same reads are searched once for
  each database, one after the other, and every run has its own folder and
  results. The databases are never searched together (ADR-036).
- **The results are shown with one tab for each database**, and one report puts
  them side by side.
- **A database is drawn as a flat card** with its label, date, sequences, bases
  and size.
- **Every function of the window's code starts with one plain line** that says
  what it does.

### A robot, a printable report and a first-start message

- **A robot does the laboratory work while a run is going**, in place of the
  laboratory worker. The fifteen jobs are the same. Its moves run into each
  other, and the page test now measures that no joint changes place or speed in
  a jump. The drawing still says nothing about the result.
- **"Open PDF printable version"** on the Result page opens the same report on
  white pages, which uses less ink. It is written beside the dark one.
  One report over several results has the same button, and its white version
  goes into the folder already made.
- **"Start VirusMAPPER" on Windows notices when it is started from inside the
  ZIP** and says in a small window how to extract it first.
- **In a low window every page of the side panel stays in sight.**
- **New pictures and a new teaser**, photographed on Windows, Linux and macOS.

### A first run from a downloaded copy works by itself

- **The command line finds the BLAST+ that the start file downloaded.** The
  start files put BLAST+ into the `blast` folder of the copy, and only the
  window was shown that folder. A command typed in a terminal looked where the
  system looks, found nothing and stopped, one command after the check had said
  that everything was present. Programs are now looked for in that folder too,
  after the computer's own.
- **The search finds it too.** The index step started `makeblastdb` by the
  path that was found; the search and the host filter started `blastn` by its
  bare name, so on a computer with no BLAST+ of its own the index was built
  and the search then stopped with "blastn could not be run". Every program
  is now started by the path that the lookup found, in one place, and a test
  runs the whole bundled sample with a search path that holds no BLAST+.
- **A message names the command that works where you are.** A downloaded copy
  has no `virusmapper` command, only `python -m virusmapper`. "What to do"
  lines and notes are written the way the copy was started.
- **A missing BLAST+ is offered, not explained.** In a terminal, the first
  command that needs it asks whether to download it now, does so with the same
  script and version as the start files, and starts again. Nothing is
  downloaded without a yes. A run asks before its first line, and the name
  and the settings are printed once.
- **A folder with a space in its name works.** BLAST+ cut the name of a
  database at a space, so a copy in `VirusMAPPER-dev (2)`, or a user name with
  a space, could not index or search. BLAST+ is now given a second name of the
  folder that has no space: the short name Windows keeps for it, or elsewhere
  a link in the temporary folder that is removed when the command ends. The
  folder is never renamed or moved. Checked with BLAST+ 2.12, 2.16 and 2.17,
  which do not behave alike here. A Windows disk that keeps no short names
  gets a plain message that asks for a folder without a space.
- **Errors are said in plain words.** Every command ends a failure with
  `Not done.` and what happened, `What to do:` and one action, and `Detail:`
  with the exact message. A run that reached its end says
  `Done. The run finished without errors.`
- **The check says that an optional program needs nothing**:
  `not installed. It is optional: nothing to do.`
- **The mask step works on Windows.** `convert2blastmask` writes its output as
  text there, which broke the binary form of the mask data; the text form is
  used now.
- Not run on Windows or macOS by hand. The tests for all of this run on the
  three systems on GitHub, and the download itself is not part of them.

### Every function and class starts with one plain line

- **A one-line brief in common English is the first line of every docstring**
  in the package, outside the window's files, which follow with the window's
  own work. 243 briefs are new and about 95 first lines are reworded, with the
  old text kept below. No code changed. `tests/test_docstrings.py` keeps the
  rule.

### The joined report names each run's catalogue

- **When the runs of a joined report searched different catalogues, each run's
  catalogue is written beside its sample**: under the bars, in the column
  heads, in the companion table and in the heading over its figure. A report
  over one catalogue is unchanged.

### A masked catalogue is searched with its mask

- **`db build --mask` now has an effect on the search.** It wrote the masked
  regions as lower case in the catalogue, and the search took no notice of
  them, so a catalogue that said "masked" was searched in full. The mask is
  now stored inside the search index when the index is built, and the default
  search asks for it. A read cannot start a match inside a masked region.
  Reads from outside the masked regions find what they found before.
- **A catalogue masked with an earlier version has to be indexed again**, with
  `virusmapper db index <catalogue>`. Until then a run on it works as before,
  searches the masked regions too, and says so in one line. Results from a
  masked catalogue before and after this change are not comparable.
- **The regions of both maskers are kept.** The catalogue held WindowMasker's
  regions and had lost DustMasker's. The two are now joined, and
  `catalogue.json` records how many bases, records and regions were masked.
- **`db import` keeps the mask of a BLAST database** that was built with one.
- **Nothing is built without the mask.** The index of a masked catalogue needs
  `convert2blastmask`, which is part of BLAST+ and is now among the programs
  the bundles carry. Where it is missing, the command stops and says so.
- **`--aligner magicblast` does not use the mask**, and a Magic-BLAST run on a
  masked catalogue says so.
- A catalogue that is not masked is indexed and searched exactly as before. A
  small file, `sequences.nmask.json`, is written beside every index and says
  whether the index holds a mask, and the run manifest says whether the mask
  took part in the search (`catalogue_mask`). Decision record: ADR-035.
- Checked on Linux with BLAST+ 2.12.0 and 2.17.0. Not checked on Windows, on
  macOS or in a built bundle.

### PVDP credited for its constants, and an invented run code

- **PVDP is credited for what comes from its scripts.** `core/evidence.py`,
  the README and `NOTICE` said that no PVDP source was used. The three
  full-precision coefficients of the score and the default template length do
  come from PVDP's own scripts, which are under the MIT licence, and the
  files now say so. The calculation is unchanged.
- **The run code in simulated reads is openly invented.** It is now
  `VMSIM:1:SIMULATED:1`. The earlier one, carried over from the 2020
  simulator, looked like a real sequencing run. The demo reads are rebuilt:
  their headers changed, their bases and qualities did not.
- **`.gitignore` covers secrets, PDF files and sequencing reads.** Only the
  simulated test files are tracked.

### The terminal says what a command is doing, one line per step

- **A long command prints its name, what it is going to work on, and one line
  for each step.** The reads, the catalogue, the host database and the results
  folder are repeated as they were given, with every setting that was changed.
  The name of a step is written when the step starts, and what it did and how
  long it took when it ends. `Finished in` gives the time of the whole command.
  Plain text, no colour, and the look and the words are VirusMAPPER's own.
- **A run is five steps**: grouping identical reads, removing host reads,
  searching the catalogue, scoring each reference, writing the files. Removing
  host reads is a line also when no host database was given, and says
  `skipped (no host database)`.
- `db build`, `db import`, `stress` and `benchmark` print in the same form.
  `doctor`, `storage`, `report`, `consolidate` and the commands whose answer is
  a line or two print as before.
- **A step that fails ends its line with `stopped`**, and only the error
  follows. No report is printed over nothing.
- The name, the settings and the steps go to the error stream and the result to
  the standard output, as the progress lines did before. `--json` prints JSON
  only.
- The text report keeps its form. Its numbers of reads and of references
  searched are grouped (`4,800`), and a run ends by saying where its files are
  and which one to open first, in place of `Results written to`.
- Scoring reports about twenty progress lines (`scored N of M references`) and
  no longer one line for each reference, which on a large catalogue was
  thousands of lines.
- New: `virusmapper/core/console.py`, `tests/test_console.py`, ADR-034. The
  terminal pictures in the README are redrawn from real runs.

### The README says where the easy part ends

- The first part of the README ends with "That's it": a reader whose program
  opened and showed a first result is done. "In detail" then says what it is,
  a long and dense reference that is also where the important things are said
  in full, with a table of what to read for which question and the one part
  to read if only one is read.

### Public pages keep to what a user needs

- **The README's status table, the project page and the guides say what the
  tool is and does**, and no longer carry notes about how the project is run.
  The plain fact stays in each: the program runs on your own computer and
  uploads nothing, and no laboratory has reviewed or endorsed this version.
- **Removed from the repository:** three documents of project notes. They are
  kept outside the repository.
- **The decision records and this change log follow the same rule.** Six
  records were shortened to what was decided, and two of those to one line
  that keeps their number.
- `tests/test_public_pages.py` keeps such notes out of the pages a user reads.

### The name is VirusMAPPER 2.0

- **Where the name stands as a title or a label it is now "VirusMAPPER 2.0"**,
  on the author's word: the title of the README, of the three walkthroughs
  and of the project page, the head and the foot of every PDF report, the
  first line of the text report, the head of `virusmapper doctor`, the subject
  of a bug report, `NOTICE` and the title in `CITATION.cff`. One constant
  holds it, `virusmapper.DISPLAY_NAME`. The thesis version of 2020 stays
  "VirusMAPPER".
- **Nothing a link or a command depends on changed.** The repository, the
  `virusmapper` command and package, the start files, every folder and file
  name, the names of result folders and the folder where the program keeps its
  data are as they were. Inside a sentence the plain name is still used, so
  the scope statement and the confirmation notice read as before.
  `tests/test_name.py` holds both halves.
- **The version is 2.0.0**, on the author's word, and a report writes the name
  and the version as "VirusMAPPER 2.0, v2.0.0". No release is published: the
  number says which version this is, not that an installer exists. The
  README's terminal pictures were drawn again from real runs.
- **The author's name is written "Ary Rivillas"** in `LICENSE`,
  `NOTICE`, `CITATION.cff`, the README, the project page and the package. The
  2021 article is cited with the name as it was published.
- Decision record ADR-033.

### A folder that is short to look at

- **The top of the folder went from 33 names to 10 in the download.** The
  project's documents moved to `docs/project/`, the pictures to `docs/images/`
  (the pictures of the window to `docs/images/window/`, where the README and
  the project page both read them), and the thesis version's demonstration
  files to `tests/thesis_demo/`. Every link and every mention was rewritten
  with the move; `tests/test_layout.py` follows each link between the
  documents to a file.
- **"Download ZIP" leaves out what only a developer needs**: `tests/`,
  `scripts/`, `benchmarks/`, `site/`, `.github/`, the two git settings files
  and `CITATION.cff`. They are marked `export-ignore` in `.gitattributes` and
  are still in the repository; `git clone` gets all of it. The licence and the
  notice stay in the download.
- **The single file `VirusMAPPER.py` at the top is removed.** It only opened
  the window. The start files and `python -m virusmapper gui` do that. The
  thesis version of that file is unchanged on the branch `thesis-v1.0`.
- **The README says what each of the ten things is**, at the end of its first
  part, and `docs/README.md` lists the guides.
- **Web addresses of the moved documents changed.** A link from outside to,
  for example, `blob/dev/DECISIONS.md` now needs `blob/dev/docs/project/DECISIONS.md`.
- Decision records ADR-031 (long reports shown by name group, which the
  section "Reports as pages" below describes) and ADR-032 (this layout) are
  written.

### Open source under the MIT licence

- **The `LICENSE` file is added, and it is MIT.** Decided by the author on 30
  December 2026. It carries two copyright lines. The first is the one the thesis source has
  declared since 2020, word for word: "Biotecnologia Microbiana Research
  Group, Universidad Nacional de Colombia - Sede Medellín". The second is
  "Ary Rivillas", 2026, for this version.
- **`NOTICE`** says where each part of the code comes from: the thesis and its
  rework, two earlier tools by the same author, and the method reimplemented
  from the published PVDP article. It repeats the copyright notice of the
  group's own copies of the pipeline, credits it for the three
  coefficients of the score and the default template length, and says that no
  PVDP source file and no PVDP database is included.
- **`CITATION.cff`**, in Citation File Format 1.2.0, checked against the
  format's published schema. GitHub's "Cite this repository" reads it. Its
  references are the 2021 article and the pipeline's repository.
- **The README ends with one section, "Acknowledgements and references".** It
  says that this is the code of the author's degree work and its current
  update, cites the article, links the pipeline's repository as referenced
  and not used, and says that the MIT licence covers the source code here
  and does not replace the rights in the published article.
- **Gone:** the caution picture `images/licence-caution.svg` and its narrow
  copy, the words "intended MIT, not yet granted" and "do not redistribute"
  in the README, the walkthroughs, `docs/project/CONTRIBUTING.md` and the
  project page, and the test that failed when a `LICENSE` file appeared.
  `virusmapper.LICENCE_STATUS` and `virusmapper.LICENCE_NOTICE` keep their
  names and now say "Licence: MIT." and "Free to use, change and share. Keep
  the LICENSE file with every copy."
- **Every copy carries the licence.** `pyproject.toml` declares
  `license = "MIT"` and lists `LICENSE` and `NOTICE` as licence files, so a
  wheel holds both, and the portable bundle copies both beside the program.
  Building now needs setuptools 77 or later, the first that knows these keys.

### On `master`

- **`master` holds the rework since 30 December 2026** (ADR-025). It was fast-forwarded to a commit that passed all six CI jobs on
  `qa`; no forced push, no merge commit, and the thesis commit stays in its
  history.
- **`master` was moved forward on 31 December 2026**, to what `dev` held that
  day, in the same way: by hand, fast-forward only, after all six CI jobs
  passed on that commit on `qa`.
- **That is not a release and not an endorsement, and every status line says so.**
  No installer has been published and no version tagged, and no laboratory has
  reviewed or endorsed this version.
- **Corrected while doing it.** The changelog said the thesis version was tagged
  `v1.0-thesis`; that tag exists on nobody's copy of GitHub. The gate's
  description said the rulesets were entered; they are files to be entered,
  and are not in force until they are.

### Reports as pages, several runs in one report, and speed that can be measured

- **Every run leaves a PDF report in its own folder**, `<sample>_report.pdf`. It
  shows where the reads went, identity against abundance for each reference,
  the table of references with call, identity, score and flags on one row, the
  position histogram of each reference, the QC flags, the four constraint
  paragraphs, and a run record with the seconds of each stage, the processors,
  the peak memory and the checksums of the files. Every page carries the
  confirmation notice and says the score is not a probability of infection.
  `virusmapper report RUN --pdf` writes it again, and `--paper light` writes a
  copy on white for printing. A run whose results are complete never fails
  because the PDF could not be written; the manifest records what happened.
- **A long list of references is shown by name group.** The author ran the
  demo sample against a catalogue of 36,521 references and got a report of 56
  pages whose figure was one blot of marks. The cause is
  not the report: a read is counted for every reference it aligns to, up to 50,
  so one virus with many isolates in the catalogue is reported once for each
  of them. When a run reports more than 20 references, the PDF, the
  consolidated PDF and the text report now show one mark and one row per
  *name group*: the references whose names start the same, up to the word
  virus or viroid and the letter or number after it. Each group is shown by
  its leading reference, with that reference's own call, identity, score and
  flags, and a line saying how many references the group has and what their
  calls are. On a stand-in catalogue with 660 isolates of two viruses the run
  report went from 18 pages to 3 and the text report from 469 lines to 65.
  Nothing is dropped and no call is changed: every reference keeps its row in
  `<sample>_summary.tsv`, `<sample>_results.json` and
  `consolidated_table.tsv`, and `virusmapper report RUN --full` (with or
  without `--pdf`) gives every reference its row. A name group is made from
  the names in the catalogue. It is not a species assignment, and the report
  says so where it uses one. The counting itself is unchanged, and is item 5
  of `docs/project/ROADMAP.md`. The two notes above the figure no longer print over each
  other, and a name is no longer written across the demarcation line.
- **The university green marks the structure of the PDF pages.** The line
  under the page header, the line over the footer, a bar before the title and
  before each section heading, and the rule under each table header are drawn
  in `#94B43B` (darkened to `#76902F` on white paper), so that the sections
  are easy to find. It never marks a result: no mark in a figure, no call,
  identity, score or flag and no word is drawn in green, because on a result
  green would read as healthy. Tests hold both halves of that rule.
- **`virusmapper consolidate RUN [RUN ...]`** writes one PDF, the companion
  table as TSV and a JSON record over several finished runs. It searches
  nothing again: every figure is copied from the runs' own results files, and
  the record names each file with its checksum. The table holds this tool's
  own columns and no comparison, rank or test between samples. Runs that are
  not alike are named as such on the first page.
- **The PDFs are drawn by the program itself**, with a small PDF writer made
  from the Python standard library (`core/pdfcanvas.py`), so the report is
  written on every system, the download does not grow, and nothing new has to
  be installed or pinned (ADR-027). matplotlib stays an optional extra for the
  coverage figures and is not used for the reports.
- **`--threads` now does what it says.** BLAST+ shares a search between threads
  by pieces of the database unless told otherwise, and a small virus catalogue
  has too little to share: measured here, four threads took as long as one. On
  a catalogue under 4 million bases VirusMAPPER now passes `-mt_mode 1`, which
  shares the reads out instead (BLAST+ 2.12 and later). On the 4-processor
  machine this was written on, the search of about 392,000 synthetic reads
  against the demo catalogue went from 24 seconds to 9, and the output was the
  same file, byte for byte. On a larger catalogue sharing the reads is the slow
  way (113 million bases: 89 seconds against 24), so there BLAST+ is left to
  share the database, as before. The first version of this change shared the
  reads at every size and was corrected the same day, before it left `dev`.
  The manifest records how the threads were shared, for the search and for the
  host step (`resources.threads_shared`, `resources.threads_shared_host`).
  Without `--threads` the search still runs on one processor, as before
  (ADR-028).
- **No graphics card is used, and the tool now says so.** BLAST+ runs on the
  processor only. The manifest has recorded `gpu_used: false` all along; the
  PDF report, the stage diagram and `docs/stress-test.md` now say it in words,
  with what does make a run faster.
- **`virusmapper stress --out DIR`** writes a large synthetic read set on the
  user's own computer: 10 GB of read pairs by default, 2% cut from the
  catalogue's genomes and the rest random background, a second set of virus
  reads only, the background as FASTA for a host database, and a truth file.
  A fixed seed gives the same bytes again. `docs/stress-test.md` is the guide
  for Windows and Linux. A program writes every read; a run on them measures
  speed and memory and nothing else.
- **`virusmapper benchmark`** is a repeatable speed measurement: a fixed,
  seeded workload run on one processor, on all processors, and on all
  processors with host reads removed, with the time of every stage, the peak
  memory and what the computer is. The table in the README is built from the
  measurement files in `benchmarks/` by `scripts/make_benchmark_table.py`, and
  a test fails if the table holds a row with no file behind it (ADR-029). The
  thesis version's 2020 timings stay in the README as a dated historical note.
  `.github/workflows/benchmark.yml` measures the three systems GitHub lends.
- **`virusmapper db links`** prints links that open a ready-made search on
  NCBI's own pages (virus sequences whose stated host is Solanaceae, potato, or
  any green plant; every virus reference sequence) and numbered steps from that
  page to `db build`. **None of the links has been opened by the people who
  wrote them**: they come from NCBI's documentation, each link asks to check
  the filters on the page, and the steps say what to set by hand. `db build` now reads the
  title line NCBI Virus writes (`accession |title`).
- **Corrected.** `docs/own-database.md` and the README's example put
  `"Solanaceae"[Host]` in a Nucleotide query. `[Host]` is not in NCBI's list of
  Nucleotide search fields; the clause is withdrawn and the host presets use
  NCBI Virus, which does filter by host.
- **The stages of a run have one set of names**, in `core/stages.py`: Read and
  collapse, Remove host reads (optional), Search, Score, Write the report. The
  PDF, the stage diagram in the README and the window take them from there.
  The manifest gains a `report` stage.

### Result folders, and what a run records

- **A run's folder has a name a person can read.** It was `run_<12 hex>`, which
  said nothing about what was inside. It is now
  `results-{kind}-{sample}-{database}-{date}-{time}-{id}`, for example
  `results-TEST-demo_positive_R1-virusmapper_demo-20261230-094501-a1b2c3`.
  `kind` is `TEST` for a run against the bundled demo catalogue and `RUN` for
  every other; `sample` is the sample name, at most 40 characters; `database`
  is the catalogue's id, at most 30; `date` and `time` are when the run
  started, local time; `id` is the first six characters of the run id. The run
  id itself is unchanged, and stays whole in the manifest and the results JSON.
- **Hyphens separate the six fields, so no field contains one.** Inside a
  field every character that is not a letter, a digit, `.` or `_` is written
  `_`, the hyphen included; repeats of `_` collapse; `.` and `_` are stripped
  from both ends; a field with nothing left is `unnamed`. The result is a valid
  name on Windows, macOS and Linux. `core/paths.py` writes the name
  (`results_folder_name`) and reads it back (`parse_results_folder`).
- **A run that fails still leaves a manifest, in a folder with a name.** The
  folder is named for the catalogue, so the catalogue is now read before the
  folder is made. When it cannot be read, the folder is `RUN` with the base
  name of the `--db` path as its database field, the manifest written there
  says `failed` and why, and the error is raised as before.
- **Folders written by earlier builds are still read.** `virusmapper report`
  looks at what a folder holds, not at what it is called, so a `run_<id>`
  folder prints as it always did.
- **The results JSON says what kind of run it was and where the reads went.**
  The `run` block gains `results_folder`, `kind`, `started_at`,
  `reads_aligned` and `reads_unaligned`. `reads_aligned` counts reads with at
  least one retained alignment to a reference, each read once however many
  references it aligned to; the per-reference totals count such a read once
  per reference and so can add up to more. `reads_unaligned` is the total less
  the reads removed as host and the reads aligned.
- **Each per-reference record carries the histogram behind its score.**
  `position_bins` is the hundred counts that `evenness`, `dispersion` and
  `confidence_percent` are computed from, so the shape of the distribution can
  be drawn or recomputed without the hits file. It sums to `reads.unique`.
- **Each per-reference record says what the reference's own record states**, in
  `source`: host, country and segment. These describe the specimen the
  reference was sequenced from, not the sample that was screened. A catalogue
  made by `db build` or `db import` already stored host and country under
  `specimen`; they were written and never read back, and now are.
- **Manifest version 1.2**, additive over 1.1. `results_folder` holds the name,
  the pattern, the kind and the six fields taken apart, so a program does not
  have to parse a name. `resources` holds the threads asked for and the peak
  memory of VirusMAPPER and of the search programs, in megabytes, on a failed
  run as on a completed one. A figure that cannot be read is `null` and a run
  never fails over it. Windows gives none for the search programs. On Linux
  the figure for the search programs is exact only when it is above
  VirusMAPPER's own, and is an upper bound otherwise; `docs/project/DATA_CONTRACT.md` §5.3
  says why.
- **Not changed:** the sample name, which is still the first reads file's name
  up to its first dot, so the bundled positive sample is `demo_positive_R1`;
  the names of the files inside the folder; and the text report.

### The tool uploads nothing

Decided by the thesis author on 30 December 2026 (ADR-024).

- **The installed tool uploads nothing.** It contacts nothing during a run and
  needs no service to work, so a person's sequence data stays on the computer
  where the tool runs. It is stated in the README, the roadmap, the
  contributing rules and on the project page.
- **No online version is offered.**
- The README gains **Licence and provenance**: which parts are the project's
  own, which are reimplemented from the published PVDP paper, and what
  comes from the pipeline.

### What the tool may claim

Directed by the thesis author, 30 December 2026. Recorded as ADR-018 to ADR-021.

- **VirusMAPPER is a screening and triage tool, not a diagnostic, and now says
  so itself.** `virusmapper/core/constraints.py` is the single source of the
  wording: the scope, what a reported record means, what `confidence` is, the
  confirmation requirement (EPPO PM 7/151), and that no wet-lab validation and
  no performance figure exists. Every interface takes it from there.
- **The constraints travel with every output**: a notice at the top of the text
  report and four paragraphs at its foot, a `constraints` block in
  `*_results.json` and `run_manifest.json` (manifest version 1.1), three comment
  lines and two columns (`below_species_demarcation`, `confirmation_required`)
  in `*_summary.tsv`, a notice on every consensus FASTA header, and the call,
  identity and score together in every coverage figure's title.
- **Neutral wording.** The result table is headed `CLOSEST REFERENCE`, a row is
  "reads aligned to", and a record below the species demarcation says in words
  that the reads are evidence at genus level and not of the species named.
- **`confidence` is described everywhere as a read-distribution score**, fitted
  on twelve datasets, not a probability of infection, and is never shown
  without the call, the identity and the flags.
- **No performance figure can be merged by accident.** A detector for a
  performance term standing beside a figure runs over every output and every
  document in the repository.
- **The 27 April 2020 database is labelled a thesis test database** throughout:
  built for the thesis, by the thesis author's account exercised then against
  real laboratory NGS outputs, curation provenance undocumented, not an audited
  reference catalogue.
- Added `docs/project/CONTRIBUTING.md`: co-maintenance as a rule, with what a change must
  update and what is not accepted.

### The window

- **A new optional window**, `virusmapper gui`, in place of the Tk one: a local
  page, dark throughout, shown in a native window, Edge, Chrome or
  the default browser (ADR-030). No dependency is added to the install.
- **The call, the identity and the flags are in the same row, always**, and the
  notice asking for an independent assay is on every view.
- **The database is chosen, added or built from the window**, and its class and
  size are shown before a run. The old window had one fixed database.
- **Progress is real.** The engine reports its stages, a run can be stopped, and
  the animation follows them.
- **A run starts by pulling a rocket up and letting go.** It fills the side
  panel, its thrust is a rain of bases, and it flies until the run ends. A short
  pull or a stray
  click starts nothing, the keyboard and a plain button do the same, and with
  something missing a press on the rocket leads to the part that needs an answer.
- **The form to build a database is one short window.** The NCBI steps open in a
  small panel that can be moved, resized and left open while the form is filled
  in. Masking is no longer offered there, because it does not change the search
  yet: the index is built without it.
- **Disk space** is shown in the side panel and by `virusmapper storage`:
  results, databases, BLAST+, the program, and how much of it is sequence files.
  Only VirusMAPPER's own folders are counted.
- **More of the university's green, as a guide for the eye**: section marks, table
  heads, labels, step numbers and finished steps. It is never on a name, a call or
  a figure of a result, where it would read as healthy, and a test checks that.
- The window's name is **VirusMAPPER 2.0**. The command, the package, the
  repository and the files keep theirs.
- **Files**, a small file manager for VirusMAPPER's own folders. It makes, renames
  and moves; a result or a database moves whole, nothing is written over, and
  removing means a bin that is emptied only by typing DELETE. Results sorted into
  folders stay in History.
- **A database can be dragged onto the analysis** from a list under Databases in
  the side panel, or clicked.
- **A welcome on the first start**, with a switch for each action done by dragging.
  Settings has the same switches.
- **Report a bug**, in the side panel and as `virusmapper bug`: two questions, and
  the version, system and last error filled in. It opens an email or a GitHub
  issue for the person to send. Nothing is sent by the program, and file names
  and folders are taken out.
- **History can be searched and filtered** by result, database, date and kind. It
  shows every run, by month; before, runs past the newest 60 were not listed.
- Page titles are centred over their page.
- About names Claude Code among the software used to build this version.
- A database takes less room in the window: its name and size are on it, and its
  description, version and folder are behind its info icon.
- Databases are listed by name. With more than six, the list in the side panel has a
  search box, and a new analysis shows only the chosen database.
- The version is at the foot of the side panel, below lines that set BLAST+ and disk
  space, the actions, and the version apart.
- Disk space in the side panel has an info icon that says what is counted.
- **Every threshold has an info icon** with an explanation in plain words, and
  databases are drawn as databases.
- **The laboratory worker moves calmly.** Arms, body and feet no longer jump
  between two positions, and a test measures it.
- **A template for the metadata table**, in the window and as `virusmapper db
  template`, with a row for each sequence. A table may now be separated by
  tabs, commas or semicolons, as Excel saves it.
- *Open folder* puts the folder in front of the window on all three systems.
- **Start files for people who do not use a terminal**: `Start VirusMAPPER.bat`
  on Windows and `start.sh` on Linux and macOS. They install nothing, fetch
  BLAST+ from NCBI once if the computer has none, and open the window. The
  README now begins with them, and the reference follows as a second part.
- The university's institutional green, #94B43B, as an accent. No call is ever
  shown in green, which would read as "healthy".
- A new icon, a plant whose bloom is a virus particle, in green. Drawn for this
  tool; it uses no emblem of the university.
- The author's mark in About, a double helix in a rain of bases.
- About shows how a run works, as a diagram of this tool's own steps.
- In History, tick several results and make one report of them. Each result has
  *Open PDF report*.
- Building a first database starts from a ready-made NCBI search, opened in your
  own browser, with the steps to follow there. The program fetches nothing.
- The run history, with the calls, identity range and flags of each run.
- The credits, the group and the funding of the thesis version, in About.
- `gui` takes `--mode` and `--port`. The portable download carries
  `virusmapper-window`, which opens the window with a double-click.
- Removed the matplotlib coverage figures and the `report` extra with them. The
  window draws depth itself; the per-position files are unchanged.

### Databases

- **`virusmapper db build` now reads FASTA as well as GenBank**, told apart by
  content, and takes `--metadata` (a table stating what the sequence files do
  not: name, family, genus, topology, host, country, segment), `--description`
  and `--query`. An unknown column or a row for a sequence that is not there is
  an error.
- **Added `virusmapper db import`**, which adopts a thesis-format table or an
  existing BLAST nucleotide database as a catalogue. `--thesis-test-db` stamps
  the result as the 2020 snapshot and records whether its size matches the
  documented one.
- Catalogues carry a `catalogue_class` (`custom`, `demo`, `thesis_test`,
  `legacy_table`), printed above every result.
- **A run builds a missing BLAST index itself**, so first use needs no separate
  step. `db index` remains, and `db index --force` repairs one.
- **Fixed: JSON catalogues recorded no checksum in the run manifest.** The
  documentation promised one. `catalogue_sha256` and `sequence_sha256` are now
  computed from the files when a catalogue is loaded.
- **Removed the committed BLAST index** `Databases/viral_refseqs.n*`. It is a
  derived file and was not readable by every build of BLAST+ (ADR-022). Rebuild
  it with `makeblastdb -in Databases/viral_refseqs.fasta -dbtype nucl -out
  Databases/viral_refseqs -parse_seqids`.

### Fixed — found by installing on a real Windows machine

- **`blastn` could not start on Windows.** `packaging/fetch_blast.py` kept only
  the `.exe` files, and NCBI's Windows build needs the DLLs shipped beside
  them. The script now keeps them, and finishes by starting the fetched
  `blastn` with nothing else on `PATH`. The release check runs the bundle the
  same way; the build machine had those libraries elsewhere on its own `PATH`,
  which is what hid this.
- **`doctor` reported a `blastn` that could not start as present.** It now runs
  every tool, then indexes a short sequence and searches it. A program that is
  found but does not run is `[FAIL]`, the last line is `NOT READY`, and the
  exit status is non-zero.
- **The window searched a 720-base demo with no way to choose another
  database.** It now shows the catalogue it will search, with its class, and
  has a button to choose one, which it remembers.
- **The window hid the species warning.** It printed a count of "viruses" and
  nothing else. It now shows the same text report as the command line — call,
  identity, score and flags together — and a status line that says what kind of
  result it is.
- The three walkthroughs gained installing from source, the window, and what
  `doctor` prints now.
- The window needs only tkinter, which comes with Python. Pillow is no longer
  used; the `gui` extra now adds matplotlib alone, for the coverage figures.

### Fixed — `--host-db` did nothing

- **`--host-db` was accepted, written into the run manifest, and ignored.** No
  read was ever subtracted, while the documentation said host reads were
  removed first. A run with the option looked host-filtered and was not.
  Reported from the interface work.
- It now does what it says (`virusmapper/core/hostfilter.py`). A read is removed
  only when its best megablast alignment to the host database covers at least
  80% of the read at 90% identity or better, E-value 1e-10 or lower. That is
  conservative on purpose, since a virus read removed by mistake is a missed
  detection, so some host reads get through. These thresholds are this tool's
  own and are not taken from PVDP's host filter.
- The report prints what was removed and against which database, or that no
  host subtraction was done. The manifest records the database, the checksum of
  its sequence files, the thresholds and the counts, as a `host` stage. New flag
  `host_reads_subtracted`. RPM is still per million reads of the sample.
- A path that is not a BLAST database stops the run before it starts.

### Fixed — CI had been failing on `dev`

Every push to `dev` since the rework had a red build, and it had not been
looked at. Three separate causes:

- Windows: a test assumed `/proc` is unwritable, which on Windows created
  `C:\proc`.
- macOS: the committed BLAST index could not be opened by Homebrew's BLAST+.
- Linux: the runner image no longer offers Python 3.9. The matrix is now 3.9
  and 3.13 on Windows and macOS, 3.10 and 3.13 on Linux.

A fourth appeared on the first build after those: BLAST+ 2.16 on the Linux
runner reports an unreadable index as "Database memory map file error" where
Homebrew's reports "File is not an LMDB file", so the advice to rebuild it was
only given for one wording. Both are now recognised.

Building the portable bundle locally found two more faults that would have
broken the download: the test files and documentation were placed where the
walkthrough's commands could not find them, and the window could not start
from a bundle because it imported a library the bundle excluded.

### The gate in front of `master`

- **`master` is to be locked from GitHub's side, not only by the workflow.** Three
  rulesets, kept as files in `.github/rulesets/`, to be entered in the
  repository's settings and not in force until they are: `master` cannot be deleted or force-pushed and accepts only a commit
  that passed all six CI jobs; nothing may update it except a deploy key; `dev`
  and `qa` cannot be deleted or rewritten. `docs/project/release-gate.md` is the account.
- **Fixed — the promotion workflow could not be started.** It runs only by
  hand, and GitHub starts a workflow by hand only when its file is on the
  default branch or it has run before. `master` does not hold it, so asking
  GitHub to start it was answered "Not Found". A change to the file now runs it
  once, promoting nothing, which is enough for it to be started from `qa`.
- **Fixed — the promotion would have been refused by any rule strict enough to
  matter.** It pushed with the built-in Actions token, which a personal
  repository cannot exempt from a ruleset. It now pushes with a deploy key held
  as a secret of the `release` environment, so the key is released only after
  the reviewer approves, and the Actions token has no write permission at all.
- The promotion must be started from `qa`, promotes the commit it was started
  on and not whatever `qa` has become since, and says before anyone is asked to
  approve if `master` cannot be fast-forwarded.
- `tests/test_release_gate.py` keeps the CI jobs, the ruleset files, the
  workflow and the document in agreement. **None of the path has run end to end
  yet**: the first promotion is its first real test, and the document says so.

### Project page

- **The GitHub Pages site is rebuilt.** It used to be the thesis version's
  README rendered by a Jekyll theme from `master` (`_config.yml`). It is now a
  page in `site/`, built by `scripts/build_site.py` and deployed by
  `.github/workflows/pages.yml` from `dev`.
- It says first that this is a **development version with no release**, offers no
  download and links no release, and takes its statements about what the tool
  may claim from `core/constraints.py`. Install steps per system link to the
  three walkthroughs. Search engines are asked not to index it while there is
  no release. `tests/test_site.py` holds it to all of that, and the
  workflow does not deploy a page that fails.
- **One theme, and it is dark.** No light variant, and the page does not follow
  the visitor's system setting. Its colours are the dark palette of the
  program's own window, and the README's terminal captures use the same family.
  The contrast of every pairing of text and background is measured by a test.
- `site/media/` is where the interface's teaser and screenshots go; the page
  shows them as soon as the files exist (`site/README.md`).
- `_config.yml` is removed, since nothing renders the README as a site any
  more. The branch `thesis-v1.0` still has it.

### README

- **A caution picture by the licence status**, `images/licence-caution.svg`:
  "Licence: intended MIT, not yet granted. Until the file lands: read the code,
  try it, and do not redistribute it." It carries its own dark background, so it
  reads on a light page and on a dark one, and its alt text says the same words.
  The words are `virusmapper.LICENCE_STATUS` and `virusmapper.LICENCE_NOTICE`,
  and a test holds the constant, the picture and the alt text together. It goes
  when the `LICENSE` file arrives. *It went on 30 December 2026.*
- Rewritten for the above: a scope and disclaimer banner at the top, and
  sections for interpreting results, the thesis test database, custom
  databases, and maintenance and contributions.
- **The thesis-era pictures are gone.** The animation of the old window and
  the old pipeline diagram showed a tool that no longer exists; the branch
  `thesis-v1.0` still has both. In their place are captures of real runs of the
  current command line, regenerated by `scripts/make_readme_images.py`.
- `testdata/testdata.json` gained `expected_calls` per sample, which the tests
  and the release check both read.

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
  matching PVDP's own search). Magic-BLAST remains available with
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

- The two scaling points the paper left open were confirmed against the group's
  own script. Both readings this implementation had already chosen from the
  paper are the ones the script uses: the cumulative sum is on a 0–100 scale
  and `N` is the hit count for the virus being scored.
  A uniform histogram gives a dispersion of exactly zero — verified.
- Coefficients carried at the script's precision:
  `logit(P) = −4.43302 + 14.64103·E − 0.08278·D`.
- `confidence_basis` is now `pvdp-2021-logistic` and the
  `confidence_scaling_unverified` flag is **retired**. It stays in the closed
  vocabulary with a description saying so, so reports from earlier builds still
  read back.
- The group's own output table heads that column `Certainty`, which
  independently confirms the naming decision in ADR-006.
- VirusMAPPER applies floors for reads per million, read count and evenness.
  A VirusMAPPER result therefore **does not reproduce** a PVDP result: the two
  can call the same sample differently.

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

- No PVDP source file or database is included. The detection statistics are
  reimplemented from the published paper with citation. See the README's
  "Licence and provenance".
- No online version. The tool uploads nothing.
- No language-model or reinforcement-learning feature. See `docs/project/DECISIONS.md`
  ADR-007.
