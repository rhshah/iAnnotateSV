# iAnnotateSV 1.7.0: pandas 3 and Python 3.11 or newer — design

Status: draft for the owner's approval, 2026-12-28. Deleted in the pull request that finishes it (decision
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
  one value per SV, and assigned to the table once after the loop. This is the one place pandas 3 breaks, and the
  place 2.0.0's separators change (reference-sets spec R79).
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

A throwaway run on an existing local environment: pandas 3.0.3, numpy 2.5.0, Python 3.12, no pyarrow (so pandas uses
its Python-backed `str` type, as CI and the image will).

- F1. One break. Six fast tests fail, all at `AddExternalAnnotations.py:152`: the COSMIC count column is created as
  text (`"-"`) and then gets the `int` that `AnnotateForCosmic.AnnotateFromCosmicFusionCountsFile` returns (`:79`);
  pandas 3 raises `TypeError: Invalid value '12' for dtype 'str'`. Both golden runs crash.
- F2. With only that count written as text (a patch in the throwaway run, not a proposed fix): the four golden TSVs
  are byte-identical, the rest of the fast suite passes, and no `Pandas4Warning` is raised. The two other failures in
  that run came from its setup (a test that resets `PYTHONPATH`; a test expecting the `int` the patch turned into
  text).
- F3. But a text count changes the other outputs: in the JSON and XLSX the count becomes text, in 5 cv6 cells and 6
  auto cells. Nor can the count's list be assigned as it is: a list of `int` and `None` becomes `float64` in pandas
  2.2.2 and 3.0.3 alike and writes `12.0` (found by the builder check, confirmed in memory). Assigned as
  `dtype=object`, today's type, it writes `12`, an empty cell and JSON `12`/`null`, the same as today's cell-by-cell
  writes, in both versions. Nullable `Int64` gives the same bytes; `object` is kept because it is what the column is
  today, and the API's types are L1's decision.
- F4. The `"-"` each external column starts with never reaches the output: every SV's pass overwrites all ten cells
  (no `-` in those columns in either golden), and an input with no SV takes the early path in `ReadSVFile`.
- F5. Copy-on-write: with `mode.copy_on_write` on, pandas 2.2.2 passes all 109 tests.
- F6. `coloredlogs`, `humanfriendly` and `openpyxl` import and log on Python 3.14.10. `humanfriendly.cli`,
  `humanfriendly.testing` and `coloredlogs.converter` import `pipes` (removed in Python 3.13), but iAnnotateSV never
  imports them.
- Not yet verified: pandas 3.1.2 and numpy 2.4.6 themselves, full runs on Python 3.11, 3.13 and 3.14, and a run with
  pyarrow installed. Section 5's checks cover each.

## 4. Approaches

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
  `"-"` placeholders go (F4). The existing move of the fact and profile columns to the end stays.
- Hygiene in the two changed functions of that module:
  - `main`: the per-SV log line names the SV as `chr1:pos1>chr2:pos2` (code-hygiene rule 3;
    `.agents/skills/explain-sv/SKILL.md` quotes the line and changes with it); no `row.copy()` (the repeat, census,
    counts and DGV lookups only read the row); comments say why.
  - `ReadSVFile`: one `read_csv` call (with `keep_default_na=True`, a bool) instead of two, and the three writes
    (`.txt`, `.json`, `.xlsx`) live in one function that both paths call. Its rule stays exactly as today: a file of
    one line (the header) writes the input's columns, without the ten, and ends the run with `sys.exit()`
    (`tests/test_merge_cli.py` expects that exit; exits in library code are L1's); a file of more lines takes the
    main path. The file is read with a context manager (today's `open(...).readlines()` leaves it open).
- `helper.ReadFile` and `AnnotateForCosmic.ReadCosmicFusionCountsFile`: `keep_default_na=True` instead of the string
  `'True'` (pandas reads both as true today; a bool is the documented type).
- `AnnotateFactsAndProfile.run`: the appended block is built from one list per row (a row with a `-` site gets empty
  strings, as today) instead of setting rows into a frame created as text. Every value is already a string by
  contract (`OncoKB.Result`, `MskReport.report`), so nothing changes in the output; the block no longer depends on
  pandas accepting a set into a typed frame.
- Tests: none added or changed. The behaviour does not change; the goldens and the existing external and facts tests
  guard it. The pull request pastes three checks: `regen_golden.sh` leaves the goldens unchanged; on the two golden
  inputs the JSON and XLSX match develop's cell for cell and type for type (a one-off script, not kept); and the
  throwaway pandas 3.0.3 run of F1 now passes the goldens byte for byte with no patch.
- Also in PR 1: the decision record and the roadmap L1 update (section 6). No CHANGES line: no output, option or
  message a user reads changes (the reworded line is a per-SV progress log).

### PR 2: `feature/pandas-3` (off `develop` after PR 1 merges)

- Pins: `pyproject.toml` `python = ">=3.11,<3.15"`, `numpy = "2.4.6"`, `pandas = "3.1.2"` (openpyxl 3.1.5 and
  coloredlogs 15.0.1 unchanged); the same pins in `setup.py` (`install_requires`, classifiers 3.11 to 3.14),
  `requirements.txt` and `requirements-dev.txt`; the classifiers in `setup.cfg`; `poetry.lock` regenerated by
  `poetry lock`. The upper bound is there
  because the exact numpy pin has no wheel for Python 3.15; it moves when numpy does.
- CI and image: `ci.yml` matrix `3.11`, `3.12`, `3.13`, `3.14`, its docs-sync step on `3.11`; `full-assets.yml` and
  `release.yml` on `3.11` (the oldest supported); `Dockerfile` `PYTHON_VERSION="3.12"` and its label text.
  `scripts/docs_sync.py` names Python 3.10 as the version CI checks with (argparse help differs between versions): it
  names 3.11, and `--write` is run once on 3.11 with any change to the generated pages committed.
  `scripts/data_from_image.sh` reads the package from the pinned image's `python3.10` folder: that path stays while
  `.github/data-image.txt` pins a 1.6.x image, and its comment says it moves to `python3.12` with the first pin of a
  1.7.0 or later image (the script already stops with a message naming the Python if it does not).
- Required checks: the `develop` and `master` rulesets require `test (3.10)`, which PR 2's CI no longer runs. Right
  before PR 2 merges, with the owner's yes, both rulesets change to `test (3.11)`, `test (3.12)`, `test (3.13)`,
  `test (3.14)` and `secrets-scan`; `.agents/rules/security.md` says the same in PR 2.
- Docs and rules that name Python 3.10 or pandas 2.2.2: `AGENTS.md` (install line), `README.md`,
  `docs/get-started/install.md`, `docs/development/index.md`, `docs/development/testing.md`,
  `docs/development/docs.md` (its reason for keeping the docs tools out of `pyproject.toml` becomes: the docs build
  installs only the docs tools), `.agents/rules/docs.md`, `.agents/rules/validation-gates.md`. `docs/benchmarks.md`
  records the versions it was measured on and stays.
- CHANGES under `## Unreleased`: needs Python 3.11 or newer; pandas 3.1.2 and numpy 2.4.6; output unchanged.
- This design and its plan are deleted.
- Checks before the pull request: every gate in AGENTS.md on a new Python 3.11 environment (the 3.10 `.venv` is moved
  aside, not deleted); the full golden test; one local run with pyarrow installed in a scratch environment (goldens
  byte for byte, JSON and XLSX cell for cell); the open-items check that a malformed repeat file still stops with a
  message naming it (`tests/test_external.py` covers it; it passed on 3.0.3).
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
`data_from_image.sh` path when the image pin moves past 1.6.x.

## 7. Left to the builder

The local shape of the lists (ten names or a dict), the wording of the log line and of CHANGES, the one-off comparison
script, and the order of the doc edits.
