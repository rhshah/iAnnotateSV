# iAnnotateSV 1.7.0: pandas 3 and Python 3.11 or newer — design

Status: draft for the owner's approval, 2026-12-28; checked on the pinned versions the same day (section 3). Deleted
in the pull request that finishes it (decision
`2026-12-25-delete-finished-specs-and-plans.md`); the approach is kept in a decision record (section 6).

## 1. Intent

1.7.0 moves iAnnotateSV onto a pandas that is still maintained: pandas 2.2.2 gets no fixes and has no wheels past
Python 3.12 (owner, 2026-12-25: "pandas 3, with Python 3.11 or newer", reference-sets spec release table). The owner
asked (2026-12-28) that the places pandas 3 forces us to touch be shaped so the later API (roadmap Task L1, an
importable `annotate()`, and Task A2, an HTTP service) is easy, and approved "B, narrowed" (section 4), done
meticulously and with code hygiene (`.agents/rules/code-hygiene.md`).

A minor release: Python 3.10 users can no longer install it; the defaults and every output byte stay the same.

## 2. Goals, non-goals, anti-goals

Goals:

- G1. pandas 3.1.2 and numpy 2.4.6, exact pins, on Python 3.11, 3.12, 3.13 and 3.14. (numpy 2.4.6 is the last numpy
  with Python 3.11 wheels; 2.5 and later need 3.12. pandas 3.1.2 needs Python 3.11 or newer and numpy 2.0.2 or newer.
  Both checked on PyPI 2026-12-28.)
- G2. Output unchanged: the four golden TSVs byte for byte, and on the two golden inputs the `.json` and `.xlsx`
  outputs with the same cell values and the same cell types (a number stays a number).
- G3. The ten external columns (COSMIC count, two repeat, five census, two DGV) are built from one list per column,
  one value per SV, and assigned to the table once after the loop. This is where pandas 3 breaks the external step
  (F2), and where 2.0.0's separators change (reference-sets spec R79).
- G4. Every function changed meets the code hygiene rules (rule 5): no duplicated or dead code, messages name what
  they acted on, comments say why.

Non-goals (each is later work, named where it goes):

- Roadmap Task L1 (package imports, one entry point, `annotate()`, a settings object): after 2.0.0 (section 4).
- Loading reference data once, dropping the file round trip between `_functional.txt` and `_Annotated.txt`, raising
  instead of exiting in library code, resetting a caller's row numbering: L1 (section 6 records them).
- Fixed column types on the SV file reads (`iAnnotateSV.py:272`, `AddExternalAnnotations.ReadSVFile`): their text goes
  straight to the output, and forcing `str` could change bytes (a cell `NA`, written empty today, would print `NA`).
- The transcript pick (`AnnotateEachBreakpoint.py`, `FindTranscript.py`) and the kinase step
  (`AnnotationForKinaseDomain.py`): pandas 3 does not break them (section 3), and the last pandas major silently moved
  13 of 132 auto picks (D16).
- pyarrow as a dependency; moving the docs tools into `pyproject.toml`.

Anti-goals: any changed golden row; a JSON or XLSX number turned into text; a test that restates another; a pull
request that cannot merge because a required check no longer runs.

## 3. Findings this design rests on

Throwaway runs, none part of the repo. First pandas 3.0.3 with numpy 2.5.0 on Python 3.12. Then the pinned versions,
pandas 3.1.2 with numpy 2.4.6, in new environments on Python 3.11, 3.12, 3.13 and 3.14, and once on 3.12 with pyarrow
27.0.0 installed (pandas then backs text with pyarrow, as a user's environment may; without it pandas uses its
Python-backed `str` type, as CI and the image will).

- F1. pandas 3.1 refuses `keep_default_na='True'`, a string where a bool is meant (`ValueError: For argument
  "keep_default_na" expected type bool, received type str`; 3.0.3 still took it). Four calls pass it:
  `helper.ReadFile`, `AddExternalAnnotations.ReadSVFile` twice, `AnnotateForCosmic.ReadCosmicFusionCountsFile`. With
  today's code 39 fast tests fail and 35 error, on every Python.
- F2. The COSMIC count column is created as text (`"-"`) and then gets the `int` that
  `AnnotateForCosmic.AnnotateFromCosmicFusionCountsFile` returns (`:75`); pandas 3 raises `TypeError: Invalid value
  '12' for dtype 'str'` at `AddExternalAnnotations.py:152`, and both golden runs crash.
- F3. Written as text, the count changes the other outputs: in the JSON and XLSX it becomes text, in 5 cv6 cells and 6
  auto cells. Nor can the count's list be assigned as it is: a list of `int` and `None` becomes `float64` in pandas
  2.2.2 and 3 alike and writes `12.0` (found by the builder check, confirmed in memory). Assigned as `dtype=object`,
  today's type, it writes `12`, an empty cell and JSON `12`/`null`, the same as today's cell-by-cell writes, in both
  versions. Nullable `Int64` gives the same bytes; `object` is kept because it is what the column is today, and the
  API's types are L1's decision. No test guards this today: with the count assigned as text all 109 fast tests still
  pass on both versions (the golden test compares text), while the JSON's counts become strings (design review).
- F4. pandas 3.1 `read_csv` with `dtype='category'` infers numeric and boolean categories (its 3.1.0 release notes;
  before, categories were always text). `ReadRepeatFile` reads the label columns that way (`AnnotateForRepeatRegion.py`
  line 129), so the hg19 score column comes back as `int64` categories and `RepeatLabels` raises `TypeError` on every
  repeat hit (6 fast tests and both goldens, once F1 and F2 are fixed). Turning the numbers back into text would not
  give the file's text: a score written `007` would read `7` (and share a category with `7`), and `1e3` would read
  `1000.0`. With `na_filter=False` pandas 3.1.2 reads as non-text integers (`007`, ` 1`, `-1`), floats (`1.5`, `inf`)
  and booleans (`True`, `TRUE`, `false`); a column of mixed values, dates, `1_000`, `nan` or `NA` stays text (design
  review). Reading the labels on the
  hg19 file (5,298,130 rows; both reads, one run each, memory within about 40 MB between runs):

  | Label read | pandas 2.2.2 | pandas 3.1.2 | 3.1.2 with pyarrow |
  |---|---|---|---|
  | today: one read as `category` | 1.7 to 1.8 s, 544 to 556 MB | breaks | breaks |
  | all as text, then `category` | 2.2 s, 731 MB | 1.6 s, 745 MB | not run |
  | one column at a time as text, then `category` | 3.4 s, 576 MB | 2.0 s, 538 to 542 MB | 1.9 s, 574 MB |
  | `category`, then a column whose categories are not text read again alone as text | 1.8 s, 533 MB | 1.4 s, 580 MB | 1.3 s, 532 MB |

- F5. On pandas 3.1.2 a repeat start or end in [2**63, 2**64) is refused by pandas itself under `dtype='int64'`, so
  the `try`/`except ValueError` around `IntervalIndex(...)` in `ReadRepeatFile` (and its comment that pandas reads such
  a value as uint64) can no longer fire. The run still stops with the message naming the file; only pandas' words in
  it change (`cannot safely convert passed user dtype of int64 for uint64 dtyped data in column 1` where the index said
  `not a whole number in int64's range`). Every other malformed-repeat message (not a number, a fraction, empty, past
  2**64, widths that differ, a NUL byte, bytes that are not UTF-8) is the same word for word on 2.2.2 and 3.1.2, with
  and without pyarrow. The DGV reader does not force `int64`, so its guard still fires.
- F6. With F1's bool, F3's lists and F4's text labels in place (a throwaway spike, not the code to ship; it read the
  labels all as text, F4's second row): all 109 fast tests pass on Python 3.11, 3.12, 3.13 and 3.14 with
  `Pandas4Warning` raised as an error, and with pyarrow installed; the full golden test passes (3.11, 3.14, pyarrow);
  and on the two golden inputs the four TSVs and both JSON files are byte-identical to develop's and the XLSX files
  have the same cells with the same types (3.11 and pyarrow). The same spike on pandas 2.2.2 passes all 109 tests and
  gives the same bytes. The independent design review reran this with the picked read (F4's last row) and with
  `FutureWarning` and `DeprecationWarning` as errors too: the same results, plus identical output against develop on
  hg38, three `--rna` runs, a breakpoint `-c` file, the MSK list with `--profile msk` and `--profile none`, the edge
  SVs and a simulated live OncoKB run; PR 1 alone on 3.1.2 leaves exactly the 6 repeat-label failures.
- F7. The `"-"` each external column starts with never reaches the output: every SV's pass overwrites all ten cells
  (no cell in those columns equals `-` in either golden), and an input with no SV takes the early path in
  `ReadSVFile`.
- F8. Copy-on-write: with `mode.copy_on_write` on, pandas 2.2.2 passes all 109 tests.
- F9. `coloredlogs`, `humanfriendly` and `openpyxl` import and log on Python 3.14.10. `humanfriendly.cli`,
  `humanfriendly.testing` and `coloredlogs.converter` import `pipes` (removed in Python 3.13), but iAnnotateSV never
  imports them. The review repeated this with `poetry.lock`'s versions (humanfriendly 10.0, et_xmlfile 1.1.0,
  python-dateutil 2.9.0.post0) on 3.14 with warnings as errors: logging and XLSX writing work.
- F10. `scripts/docs_sync.py --check` passes unchanged on Python 3.11: the generated CLI blocks are the same as on 3.10.
  On 3.13 they differ (argparse's help text changed), so CI keeps checking the docs on one Python, 3.11.
- Not run locally: `poetry lock`, the Docker image on Python 3.12, and CI itself. PR 2 runs each.

## 4. Approaches

All three need F1's bool and F4's text labels; they differ in the external step.

- A. Minimal move: switch to pandas 3 and patch the break where it is (write the count as text, or make that one
  column `object`). Smallest change. Writing text breaks G2 (F3); the `object` patch keeps the cell-by-cell writes
  into a typed column that 2.0.0's separator change then reworks.
- **B, narrowed (picked).** G3's lists in the external step and the appended fact columns, plus the read-call fixes in
  section 5. About the size of A's fix. Like A's `object` patch it needs the count assigned as `object` (F3); unlike
  it, no cell is written into a typed column anywhere in the two steps, each column is assigned in one place (where
  2.0.0's separators change), and the per-SV values are already the shape an `annotate()` returns. An independent
  review (2026-12-28) narrowed it: no fixed types on the SV reads, no change to the transcript pick, no
  reference-load rework.
- C. Roadmap L1 now. Rejected for 1.7.0: settings and profile resolution change in 1.8.0 (reference-sets spec R16 to
  R22, section 9), and the defaults and separators in 2.0.0, so an `annotate()` published now would break twice; L1
  also needs the in-memory pipeline, which carries output risk that should not ship with a dependency move.

## 5. Design

Two pull requests to `develop`, so each one's golden check stands alone.

### PR 1: `feature/pandas-3-prep` (pandas 2.2.2, today's CI matrix)

- `AddExternalAnnotations.main`: the loop collects the ten columns' values in lists, one value per SV, exactly the
  values written today (the joined text for nine columns, the count as returned: an `int` or `None`, assigned with
  `dtype=object`, F3). After the loop the ten columns are assigned in today's order: `Cosmic_Fusion_Counts`, `repName-repClass-repFamily:-site1`,
  `repName-repClass-repFamily:-site2`, `CC_Chr_Band`, `CC_Tumour_Types(Somatic)`, `CC_Cancer_Syndrome`,
  `CC_Mutation_Type`, `CC_Translocation_Partner`, `DGv_Name-DGv_VarType-site1`, `DGv_Name-DGv_VarType-site2`. The
  `"-"` placeholders go (F7). The existing move of the fact and profile columns to the end stays.
- Hygiene in the two changed functions of that module:
  - `main`: the per-SV log line names the SV as `chr1:pos1>chr2:pos2` (code-hygiene rule 3;
    `.agents/skills/explain-sv/SKILL.md` quotes the line and changes with it). That text is built today only by
    `MskReport._name` (`MskReport.py:140`), so it moves to one `helper` function both call (rule 1). No `row.copy()`
    (the repeat, census, counts and DGV lookups only read the row); comments say why.
  - `ReadSVFile`: one `read_csv` call (with `keep_default_na=True`, a bool) instead of two, and the three writes
    (`.txt`, `.json`, `.xlsx`) live in one function that both paths call. Its rule stays exactly as today: a file of
    one line (the header) writes the input's columns, without the ten, and ends the run with `sys.exit()`
    (`tests/test_merge_cli.py` expects that exit; exits in library code are L1's); a file of more lines takes the
    main path. The file is read with a context manager (today's `open(...).readlines()` leaves it open). The read no
    longer sits under `if(args.verbose)` (`-v` is always on, so nothing changes, but off it would return nothing);
    its own "Reading Structural Variant File" line goes (`main` already logs the read with the file name); the no-SV
    warning's `doesnot` becomes `does not`.
- `helper.ReadFile` and `AnnotateForCosmic.ReadCosmicFusionCountsFile`: `keep_default_na=True` instead of the string
  `'True'` (pandas 2.2.2 reads both as true; pandas 3.1 refuses the string, F1).
- `AnnotateFactsAndProfile.run`: the appended block is built from one list per row (a row with a `-` site gets empty
  strings, as today) instead of setting rows into a frame created as text. Every value is already a string by
  contract (`OncoKB.Result`, `MskReport.report`), so nothing changes in the output; the block no longer depends on
  pandas accepting a set into a typed frame.
- Tests: one assertion added to `tests/test_golden.py` (no new function): the run's `t_Annotated.json` holds the
  COSMIC counts as JSON numbers, so the set of types in that column is exactly `int` and none (both golden inputs have
  counts and empty cells). It is the only test that catches the count assigned as text (F3); with the count as
  `float64` it fails too. Nothing else changes; the goldens and the existing external and facts tests guard the rest.
  The pull request pastes three checks: `regen_golden.sh` leaves the goldens unchanged; on the two golden
  inputs the JSON and XLSX match develop's cell for cell and type for type (a one-off script, not kept); and in a
  throwaway pandas 3.1.2 environment the fast suite then fails only on the repeat labels (F4), which PR 2 fixes.
- Also in PR 1: the decision record and the roadmap L1 update (section 6). No CHANGES line: no output or option
  changes; two log lines are reworded (the per-SV progress line and the no-SV warning's typo).

### PR 2: `feature/pandas-3` (off `develop` after PR 1 merges)

- Pins: `pyproject.toml` `python = ">=3.11"`, `numpy = "2.4.6"`, `pandas = "3.1.2"` (openpyxl 3.1.5 and
  coloredlogs 15.0.1 unchanged); the same pins in `setup.py` (`install_requires`, a new `python_requires=">=3.11"`,
  classifiers 3.11 to 3.14), `requirements.txt` and `requirements-dev.txt`; the classifiers in `setup.cfg`;
  `poetry.lock` regenerated by `poetry lock`. No upper bound (my call, from the design review): with `<3.15`, pip on
  Python 3.15 would skip 1.7.0, fall back to 1.6.2 and fail building pandas 2.2.2; without it, the failure names
  numpy 2.4.6, which has no 3.15 wheel. The classifiers say what is tested.
- Repeat labels (F4), test first. With the pins moved, one score in `test_external_lookups_keep_file_order`'s repeat
  file is written `007` and its expected label says `007` (no new test function or line). It fails on pandas 3.1.2
  before the fix, and it is the only test that catches turning the numbers back into text; the test's docstring gains
  the behaviour (a label keeps the file's text). Then `ReadRepeatFile` reads the label columns as `category` as today
  and reads again, alone, as text every column of that read, the chromosome column included, for which
  `pd.api.types.is_string_dtype(column.cat.categories)` is false, then makes it a category, so every label is the
  file's text. That test, not a check for integer or numeric categories (booleans and floats would still break) and not
  `== object` (pandas 3's text type is `str`, so every column would be read twice). My call, from F4's table: no slower
  and no more memory than today; one column at a time is the alternative, 0.6 s slower on hg19 and one more pass per
  label column on every file. The comment above the reads (`AnnotateForRepeatRegion.py:117-119`, "Two passes ...")
  is rewritten to say why there is a third.
- `ReadRepeatFile`'s `try`/`except ValueError` around `IntervalIndex(...)` and its uint64 comment go (F5: unreachable on
  pandas 3.1.2). The `uint64.tsv` case in `test_external_lookups_keep_file_order` still stops the run with a message
  naming the file, now pandas' message; its `# read as uint64` comment, false on 3.1.2, says what the case is now.
- CI and image: `ci.yml` matrix `3.11`, `3.12`, `3.13`, `3.14`, its docs-sync step on `3.11`; `full-assets.yml` and
  `release.yml` on `3.11` (the oldest supported); `Dockerfile` `PYTHON_VERSION="3.12"` and its label text.
  `scripts/docs_sync.py` names Python 3.10 as the version CI checks with (argparse help differs between versions): it
  names 3.11; no generated block changes (F10).
  `scripts/data_from_image.sh` reads the package from the pinned image's `python3.10` folder: that path stays while
  `.github/data-image.txt` pins a 1.6.x image, and its comment says it moves to `python3.12` with the first pin of a
  1.7.0 or later image (the script already stops with a message naming the Python if it does not).
- Required checks: the `develop` and `master` rulesets require `test (3.10)`, `test (3.11)`, `test (3.12)` and
  `secrets-scan`; PR 2's CI no longer runs `test (3.10)`. Each change needs the owner's yes when it comes up:
  - `develop`, right before PR 2 merges: `test (3.10)` goes, leaving `test (3.11)`, `test (3.12)` and `secrets-scan`,
    which both CI matrices produce, so any other pull request open against `develop` stays mergeable. Right after PR 2
    merges, `test (3.13)` and `test (3.14)` are added.
  - `master`, only right before the `release/1.7.0` pull request merges: `test (3.11)` to `test (3.14)` and
    `secrets-scan`. Until then a `hotfix/1.6.x` pull request runs master's own 3.10 to 3.12 matrix and merges as today
    (changing master with PR 2 would block it: `test (3.13)` and `test (3.14)` would never report).
  - `.agents/rules/security.md` in PR 2 says `develop` requires `test (3.11)` to `test (3.14)` and `secrets-scan`, and
    `master` the same from 1.7.0's release pull request.
- Docs and rules that name Python 3.10 or pandas 2.2.2: `AGENTS.md` (install line), `README.md`,
  `docs/get-started/install.md`, `docs/development/index.md`, `docs/development/testing.md`,
  `docs/development/docs.md` (its reason for keeping the docs tools out of `pyproject.toml` becomes: the docs build
  installs only the docs tools), `.agents/rules/docs.md`, `.agents/rules/validation-gates.md`. `docs/benchmarks.md`
  records the versions it was measured on and stays.
- CHANGES under `## Unreleased`: needs Python 3.11 or newer; pandas 3.1.2 and numpy 2.4.6; output unchanged; a repeat
  start or end from 2**63 to 2**64 - 1 still stops the run, now with pandas' message (F5).
- This design and its plan are deleted.
- Checks before the pull request, on the real code (F6 ran them on a spike): every gate in AGENTS.md on a new Python
  3.11 environment (the 3.10 `.venv` is moved aside, not deleted); the full golden test; on the two golden inputs the
  JSON and XLSX against develop's, cell for cell and type for type, in that environment (no pyarrow, as CI and the
  image) and once more in a scratch environment with pyarrow installed (goldens byte for byte too); the hg19 repeat
  read's time and peak memory against F4's table.
- Release 1.7.0 follows with the usual git-flow steps (`.agents/rules/git-flow.md`); the owner tags.

## 6. What is recorded for after 2.0.0

`.agents/memory/decisions/2026-12-28-pandas-3-at-the-edges.md`: the choice above and why C waits. Roadmap Task L1
gains the pieces the review found that an API needs, each with its risk:

- package imports, one `iannotatesv` command (today's `igv` entry points to nothing, D11), the tests' path workaround
  (`tests/support.py`) — mechanical;
- a settings object in place of the parsed arguments, after 1.8.0's resolution — mechanical;
- one in-memory pipeline instead of writing `_functional.txt` and reading it back with guessed types — output risk,
  small after PR 1;
- reference data loaded once: the reference in both views (1-based for sites, as in the file for the kinase step),
  one span table and index per `-d` length, the lists, profile, UniProt, cytobands, repeats, DGV and COSMIC — output
  risk, the largest piece;
- exceptions instead of `sys.exit` in library code, logging set up only at entry points — mechanical;
- a caller's row numbering reset before annotating (rows are matched by index label) — low risk.

Open items gained (tracker): AddExternalAnnotations' `-v` is always on (`store_true` with `default=True`); an input
with no SV gets an `_Annotated` file without the ten external columns; the goldens never run live OncoKB,
`--profile none`, `--rna`, a breakpoint `-c` file or hg38; the JSON and XLSX outputs have no golden; the
`data_from_image.sh` path when the image pin moves past 1.6.x; `ReadRepeatFile`'s `bounds[1] + 1` turns a start of
2**63 - 1 into -2**63 on both pandas versions, and the index takes it (already in today's code; found by the design
review).

## 7. Left to the builder

The local shape of the lists (ten names or a dict) and of the repeat re-read, the wording of the log line, comments and
CHANGES, the one-off comparison script, and the order of the doc edits.
