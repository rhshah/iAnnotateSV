# Profiles and reference-set plumbing (1.8.0) Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Profiles become manifests on a reference set, resolved once at run start: `--profile legacy` and
`--profile msk-legacy` arrive, `-a` drops a profile's list, and a fit check and a provenance log run at start. The
defaults, `--profile msk`, `--profile none` and every current golden keep their bytes.

**Architecture:** `Profile.py` reads a profile's `profile.json`. A new module, `ReferenceSet.py`, reads the set's
`set.json` and resolves each input: a flag wins, else the profile or the set. It logs provenance and runs the fit check.
`main` copies the resolved paths into `args`, so `processSV` and every module after it run as they do today with
`-c`, `-rf`, `-cc` and `-cct`. Outside run start, only the list loader changes (R69, D22).

**Tech Stack:** Python 3.11+, pandas 3.1.2, the standard library's `json` and `hashlib`, pytest, Poetry packaging.

**Spec:** `docs/superpowers/specs/2026-12-23-reference-sets-and-profiles.md` (the "spec"): section 18 step 2, section
13's 1.8.0 row, sections 6-9, 11, 12 and 14, and R69 in section 15. Defect IDs are in
`docs/superpowers/specs/2026-12-03-sv-annotation-findings-and-strategy.md` (the "findings spec"), section 2.

## Global Constraints

- 1.8.0 is a minor release (P11, R52). It adds opt-in features only. A run without `--profile`, `--profile msk`
  and `--profile none` keep 1.6.0's output byte for byte, and so does every current golden (`hg19_cv6`,
  `hg19_auto`). `hg19_legacy` is a new golden, made only by `scripts/regen_golden.sh`.
- Output separators stay as in 1.x: `<=>` between values, `-` inside an entry. They change only in 2.0.0 (R79).
- The 2015 tables stay at `iAnnotateSV/data/references/{hg18,hg19,hg38}.sv.table.txt` (R7). The owner chose to
  move them into `reference_sets/refseq-2015/` in 2.0.0, not here (answers 2 and 3 below).
- Test budget (`scripts/test_budget.py`): there are 40 test functions on `develop` at `db8879c`, after the
  decision-record PR. This plan adds 1 (`test_fit_check`), for 41 of 41: the owner raised the cap to 41 for it
  (DEC-045, 2026-12-30). Every other case is a row of an existing table. If Task 0 finds more than 40 functions after
  the merge, stop and ask the owner to raise the cap.
- Duplicated source lines are at their cap of 32 (`MAX_DUPLICATE_LINES`). New code adds no duplicated lines.
- Goldens change only through `scripts/regen_golden.sh`. If a golden or a test fails, fix the code, never the test
  or the golden (AGENTS.md). Running `regen_golden.sh` and the full-data golden check needs the four hg19 LFS files
  as data, not pointers. Never run `git lfs pull` of any kind: the LFS bandwidth is used up until 2027-01-01. If a
  checkout lacks those files, ask the parent session to copy them in, and never stage them.
- A Python environment downloads packages, and that needs the owner's yes before it is built.
- Git: stage files by name, with no `git add -A` and no `commit -a`. Never amend. Never push or open a PR until the
  owner says yes. Each commit carries the `Decisions:` trailer that the decision-record PR's commit-msg hook asks
  for (Task 0).
- Security: no patient identifiers (placeholders `P-0000000`, `C-000000-L000`), and the OncoKB token is never logged.
- Edits to `AGENTS.md` and `.agents/*` (Task 6 Step 2) are made by the main session, never by a subagent:
  auto mode refuses them from a subagent even with a relayed approval.
- Python 3.11+ (since 1.7.0). Manifests are JSON, read with `json` (P2, R11).

## Review Focus

These are inputs the spec implies but no golden exercises, most likely first. Each has its test in the task named.

1. `-r hg18` with the default profile has to keep running on `references/hg18.sv.table.txt`, as it does in 1.6.0.
   `refseq-2015` has hg18. R23's stop applies only to a set without hg18, and no 1.8.0 profile uses one. Test:
   Task 2, row `msk-hg18`.
2. `--profile msk -a` has no list to drop: no `-a` warning or provenance line, only 1.6.0's one "pass -c" warning,
   and the same resolution as without `-a`. Test: Task 2, row `msk-a-noop`.
3. A versioned transcript on one side only (a listed `NM_005157.4` against a table's `NM_005157`, or the reverse)
   is a fit, not a misfit, since the pick ignores versions (D7). Test: Task 3, row `user-list`.
4. A `-c` list with padded cells, or one that lists a gene twice, gets the same pick as a clean list (R69). Test: Task
   1, in `test_read_canonical_file`.
5. An sdist built without `iAnnotateSV/data/reference_sets/**` has profiles naming a set it lacks, and
   `check_data.py dist` has to fail on it. Test: Task 5, row `set-missing`.

## Owner answers this plan rests on

All were relayed by the parent session (answers 1 and 2) or given in this session (answer 3). The owner's words are
quoted.

1. Fit-check scope, 2026-12-29: "B". Warnings go only to what the user supplied: their own `-c` list, or their
   `-rf` table. When a run uses only shipped files, the known mismatches are logged once, as counts at INFO, with
   the names at DEBUG. Default runs warn no more than they do today. This changes R17.
2. R7, 2026-12-29: "B". Move the 2015 tables into `reference_sets/refseq-2015/`. This changes R7.
3. Move timing, 2026-12-30: "A". The move waits for 2.0.0 and its other breaking changes. 1.8.0's
   `refseq-2015/set.json` points at today's paths, which is R7 as written. Task 6 records the 2.0.0 move,
   with its footprint, in the spec beside R7 (DEC-033). The move breaks documented `-rf` paths, and no bridge keeps
   them all working.

## Rulings (calls this plan makes; the owner can overturn any)

- Profile names: `PROFILE_NAMES = ("msk", "msk-legacy", "legacy")` plus `PROFILE_ALIASES = {"none": "legacy"}`.
  1.6.0's `--profile none` gives exactly what `legacy` gives, with or without `-c` (R49, measured in the spec).
  `default` arrives in 1.9.0.
- `profiles/msk/profile.json` gives `msk` its 1.6.0 meaning: `refseq-2015`, no list, the MSK wording (R48).
  `profiles/msk-legacy/profile.json` names today's `profiles/msk/*` files (R14).
- The 1.8.0 reader accepts only the fields 1.8.0 uses. `transcript_list` is `null` or a path. `"reference-set"`
  and the per-build object (R13) come with the profiles that use them (1.9.0, 2.0.0), and so do `gene_rule`,
  `transcript_list_source`, `built_by`, `counts` and a build's `default_list`. Every other value stops the run as a
  broken manifest (R11). This keeps out code that no manifest exercises (`code-hygiene.md`). The spec's
  `msk-legacy` example carries `"gene_rule": "table-order"`; the 1.8.0 file leaves it out, which R13 reads as
  `"table-order"`. `special_transcripts` (R70) comes with `msk` in step 6.
- `sha256` is an object keyed by field name, in each build object and in `wording`, as R12 and R13 place it. A
  profile's `transcript_list` has no sha256 of its own: in 1.8.0 the only list path, `msk-legacy`'s, is also the
  wording's `transcripts`, and that file is checked.
- Provenance (R18) leaves out source pins for now: `refseq-2015` has none, and the pins come with the first set that
  has sources (step 4). It logs the sha256 of every file the resolution gives the run from the profile or the set.
  The kinase fallback list is logged only when a list applies, and the COSMIC files only when the run writes the
  external columns.
- R17's version-difference line waits for versioned tables (step 4). The 2015 tables have no versions.
- R21: a set without the run's build stops the run even with `-rf`, because the set also gives the kinase fallback
  list and the COSMIC files. The message names `--profile legacy` and `-rf`.
- R20: `msk` without `-c` keeps 1.6.0's warning text byte for byte. `msk-legacy -a` gets the same opening with
  "drop -a". Both come from `resolve`, so `test_resolve` can see them.
- R69 also covers the kinase step: `AnnotationForKinaseDomain.run` takes the gene dicts that `processSV` reads, so
  `FindCT` and the kinase step see the same rows. Today the kinase step reads the file again with pandas: first row,
  no trim. Defect ID D22. No golden changes, because no shipped list repeats a gene or pads a cell
  (checked at `bf8628c` for `canonicalInfo/*.txt` and `profiles/msk/canonical_transcripts.tsv`). The dict's first
  field is the column the kinase step reads today (`Transcripts`): `ReadTranscriptFile` keeps `row[1:2]` for a list
  with `Reported_Transcript` and `row[1:]` for a two-column list. A listed gene with no transcript field now gives
  None, where pandas gave NaN, which is truthy and was looked up as `nan`. The only such rows shipped are cv6's two
  space-separated lines (`CDKN2Ap14ARF    NM_058195`, `CDKN2Ap16INK4A  NM_000077`), whose keys match no gene. A
  list saved with Windows line ends needs no code: `ReadTranscriptFile` opens it in text mode, which already reads
  `\r\n` as `\n` (the reviewer ran it at `bf8628c`).
- P2's reason for JSON (no `tomllib` on Python 3.10) no longer holds since 1.7.0. JSON stays anyway: profile names
  are fixed (R15), so users never write manifests. The plan does not edit the spec's P2 text.
- Goldens: `regen_golden.sh` keeps today's two commands (the defaults this minor promises) and adds `hg19_legacy`.
  `test_golden` adds two rows: `hg19_legacy`, and `hg19_cv6` run as `--profile msk-legacy`, which the spec measured
  equal on those 30 SVs (section 11). `--profile msk-legacy -a` gets no golden row. `test_resolve` covers `-a`, and
  past resolution it runs the same code as `msk` without a list.

## Decisions that apply

`python3 scripts/decisions.py applies` on every path below printed the entries marked with a path; the others are
cited for what they govern. Each has a stance (DEC-040's task-start step).

| DEC | Decision | Paths here | Stance |
|---|---|---|---|
| DEC-001 | Do not merge `feature/index_fix_py3` | `AnnotationForKinaseDomain.py` (Task 1) | follows: the index lookups stay; no `isinstance(x, int)` check arrives |
| DEC-004 | Data in the repository, in LFS at 1 MB or more | `iAnnotateSV/data/**`, `check_data.py` | follows: manifests are plain git; no LFS line changes |
| DEC-005 | MSK profile on by default | `Profile.py`, `MskReport.py`, `data/profiles/**` | follows: `msk` stays the default; `none` is `legacy`, which drops the wording |
| DEC-006 | OncoKB is a live call | none (`OncoKB.py` untouched) | follows: the no-token warning's MSK clause keys on "the profile has wording" |
| DEC-008 | Output rule | `AnnotateFactsAndProfile.py`, `OutputColumns.py`, goldens | follows: no column moves; `hg19_legacy` is a new golden |
| DEC-009 | Code hygiene, staging by name | every `.py`, `pyproject.toml` | follows: no new duplicated lines (cap 32); logging configured only in `main` |
| DEC-010 | hg38 parity; split per build only when the size check fails | `check_data.py`, `pyproject.toml` | follows: the `include` adds the manifests; no split |
| DEC-011 | Design and plan committed before code | `docs/superpowers/**` | follows: this plan (63dc9a9) precedes the code |
| DEC-015 | The agent playbook pieces | `AGENTS.md` (Task 6) | follows: the layout line gains `ReferenceSet.py`; the blocks stay |
| DEC-017 | Scripts may print | `pyproject.toml` | follows: unchanged |
| DEC-018 | Goldens only through `regen_golden.sh` | goldens, `regen_golden.sh` | follows: `hg19_legacy` comes only from `regen_golden.sh` |
| DEC-020 | The run log is kept | `iAnnotateSV.py` | follows: `basicConfig` is untouched; resolution logs into it |
| DEC-025 | One pointer-and-hash check for `tree` and `dist` | `check_data.py` | follows: `check_manifests` reuses that helper (Task 5) |
| DEC-031 | Test rules and budget; raising a cap needs an entry | `tests/**`, `test_budget.py` | follows, as DEC-045 raises the cap: `develop` had 40 of 40 after the merge (Task 0); `test_fit_check` makes 41 of 41 |
| DEC-032 | Plotting removed | `iAnnotateSV.py`, `pyproject.toml` | follows: `-p` unchanged |
| DEC-033 | The reference-sets spec holds the 1.8.0-2.0.0 decisions | the spec, `data/profiles/**` | follows: the spec's P, Q and R items below; owner answers 1-3 change R17 and R7, recorded in the spec (Task 6) |
| DEC-034 | CI takes the LFS data from the release image | none | follows: nothing moves in 1.8.0; the 2.0.0 move's footprint names the fallback it needs |
| DEC-035 | Finished specs and plans are deleted | `docs/superpowers/**` | follows: Task 7 deletes this plan; the spec stays (steps 3-6 remain) |
| DEC-036 | A numpy interval index, not polars or Rust | `pyproject.toml` | follows: lookups unchanged |
| DEC-037 | One test per behavior | `tests/**` | follows: rows, each proved by a break; the PR lists behavior, input and break |
| DEC-038 | pandas 3 at the edges | `pyproject.toml` | follows: no new pandas reads; Task 1 drops the kinase step's second read of the list |
| DEC-039 | One decision record | none | follows: no entry is added; under DEC-033 the four decisions of Task 6 Step 3 stay in the spec until it is deleted |
| DEC-040 | Decisions read before work, checked after | `AGENTS.md` | follows: this table is the task-start step; every commit carries `Decisions:` |
| DEC-041 | A changed golden row names its defect or DEC ID | goldens, `AGENTS.md` | follows: no existing golden row changes; the `hg19_legacy` commit names DEC-033 (spec R37) |
| DEC-044 | Checks that cannot fail | `tests/**`, `pyproject.toml` | follows: every raise check of a broad error also checks its message or exit code |
| DEC-045 | The test-function cap is 41, for the 1.8.0 fit check | `test_budget.py`, `testing.md` | follows: added for this plan; `test_fit_check` is the 41st |

The spec's own items (DEC-033):

| Spec item | Governs | Here |
|---|---|---|
| P1, P4, P5, P10, P11 | 2015 output, MSK columns, layouts, versions | follows |
| P2 | JSON manifests | follows (its reason is stale; see Rulings) |
| P3, P8, R48, R49 | the profiles; `msk` and `none` until 2.0.0 | follows: three of the four profiles; `none` is `legacy`; the 2.0.0 warnings are not built here |
| R1-R3, R44-R46 | layouts and output contract | follows |
| R4, R8, R9, R11-R15 | sets, manifests, the shipped table | follows, with the reader rulings above |
| R7 | where the 2015 tables live | follows in 1.8.0; **changes** in 2.0.0 (owner answers 2 and 3) |
| R16, R18-R23 | resolution, provenance, warnings, stops | follows, with the R18, R20 and R21 rulings above |
| R17 | fit check | **changes** (owner answer 1); the version line waits for step 4 |
| R37, R42, R43 | goldens and budget | follows; R38 does not arise, since `-a` is taken |
| R53, R54, R59, R60 | CHANGES, docs, packaging, release gate | follows: the 1.8.0 docs; R54's last bullet (entries in `.agents/decisions.md`) waits for the spec's deletion (DEC-033) |
| R69 | list loader | follows, extended to the kinase step (ruling); D22 |

---

### Task 0: Merge the decision record and map the citations

The decision-record PR (branch `feature/decision-record`) must be merged into `develop` first. Never touch that
branch or its folder.

**Files:**
- Modify: this plan, the "Decisions that apply" table only (add a DEC column)

- [ ] **Step 1: Merge `develop`**

Run: `git fetch origin && git merge --no-ff origin/develop`
Expected: a merge commit that brings in `.agents/decisions.md` and the commit-msg hook. If git stops on a
conflict, stop and report it. Then run `test -f .agents/decisions.md`: if it fails ("Already up to date", or a merge
without the file), the decision-record PR has not merged; stop and report, since Tasks 0 and 6 need that file.

- [ ] **Step 2: Turn on the hooks and read the trailer format**

Run: `git config core.hooksPath .githooks && sed -n 1,80p .githooks/commit-msg`
Expected: the hook's `Decisions:` trailer rule. Use that exact form in every commit below.

- [ ] **Step 3: Map each decision file to its DEC ID, and count the test functions**

For each file named in "Decisions that apply", find its entry in `.agents/decisions.md` and add the ID to the
table. Then run `python scripts/test_budget.py --report-only`.
Expected: "test functions" is at most 40. More than 40: stop and ask the owner to raise the cap (Global
Constraints).

- [ ] **Step 4: Commit**

```bash
git add -- docs/superpowers/plans/2026-12-29-profiles-plumbing.md
git commit -m "docs: map profiles-plumbing plan citations to DEC IDs" -m "Decisions: <the IDs the hook asks for>" -- docs/superpowers/plans/2026-12-29-profiles-plumbing.md
```

### Task 1: One list loader for the pick and the kinase step (R69, D22)

**Files:**
- Modify: `iAnnotateSV/helper.py` (`ReadTranscriptFile`)
- Modify: `iAnnotateSV/AnnotationForKinaseDomain.py` (`run`, `chosenTranscript`)
- Modify: `iAnnotateSV/iAnnotateSV.py` (`processSV`: read the fallback list once and pass both dicts)
- Modify: `docs/superpowers/specs/2026-12-03-sv-annotation-findings-and-strategy.md` (section 2: a D22 row)
- Modify: `CHANGES.md` (`## Unreleased`)
- Test: `tests/test_canonical.py::test_read_canonical_file`, `tests/test_kinase.py` (the `kda.run` call's arguments only)

**Interfaces:**
- Produces: `helper.ReadTranscriptFile(infile) -> dict[str, list[str]]`. Each cell is stripped of surrounding
  whitespace. A repeated gene keeps its first row, and one WARNING names the file and every repeated
  gene. The header line stays a row keyed by its first cell, as today.
- Produces: `AnnotationForKinaseDomain.run(svDFA, refPath, ctDict, fallbackDict, upPath, verbose, bkpMode=False)`.
  `ctDict` is the `-c` gene dict (`{}` in breakpoint mode) and `fallbackDict` is the kinase fallback list read by
  `ReadTranscriptFile`.
- Produces: `chosenTranscript(gene, rowTranscript, ctDict, fallbackDict, bkpMode)`. Breakpoint mode is as today.
  In gene mode, a gene in `ctDict` takes its row's first field, or None when the row has none. Otherwise it takes
  `fallbackDict`'s the same way, else None.

- [ ] **Step 1: Write the failing assertions**

Append to `test_read_canonical_file`, and add `caplog` to its parameters:

```python
    p.write_text('Gene\tTranscripts\nABL1 \t NM_005157\nABL1\tNM_007313\n')
    assert hp.ReadCanonicalFile(str(p)) == ('gene', {'Gene': ['Transcripts'], 'ABL1': ['NM_005157']})
    assert [r.getMessage() for r in caplog.records if r.levelname == 'WARNING' and 'ABL1' in r.getMessage()] != []
```

Add to its docstring: "and a gene list whose padded cells never match, or whose repeated gene silently
keeps its last row (D22)".

- [ ] **Step 2: Run it and see it fail**

Run: `python -m pytest tests/test_canonical.py::test_read_canonical_file -q`
Expected: FAIL. The dict holds `'ABL1 '` and `'ABL1'` as separate keys.

- [ ] **Step 3: Implement the loader, then the kinase step**

`ReadTranscriptFile`: strip every cell, keep the first row of a repeated gene, and give one WARNING. Its text:
`"iAnnotateSV: %s lists %d genes more than once; the first row of each is used: %s" % (infile, n, ", ".join(sorted(repeated)))`.
`kda.run`: drop the `-c` file read (the "assay specific canonical transcript file is incorrect" branch) and the
`allctPath` read (the "all canonical transcript file is incorrect" exit). `processSV`: in gene mode, read
`fallback = hp.ReadTranscriptFile(args.allCanonicalTranscriptsPath)` once and pass `ctDict` and `fallback` to
`kda.run`. In breakpoint mode, pass `{}` and `{}` with `bkpMode=True`. In `tests/test_kinase.py`, the call becomes
`kda.run(pd.DataFrame(columns=range(12)), "", {}, {}, str(path), False)`. It still stops on the bad UniProt file,
which is read before any list.

- [ ] **Step 4: Run the fast suite, then the goldens on full data**

Run: `python -m pytest tests -q -m "not full"`
Expected: all pass.
Run: `bash scripts/regen_golden.sh && git status --porcelain tests/fixtures/golden`
Expected: prints nothing (no shipped list repeats a gene or pads a cell).

- [ ] **Step 5: Record D22 and its CHANGES line**

Add a D22 row to the findings spec's section 2 table, after D21, in its four columns:
- Defect: a `-c` gene list that repeats a gene kept the last row in the transcript pick and the first in the kinase
  step; a cell padded with spaces never matched.
- Where: `helper.ReadTranscriptFile`, `AnnotationForKinaseDomain.chosenTranscript`.
- Evidence: the reference-sets spec's R69; the transcripts repo's lists repeat genes and pad cells. Fixed in 1.8.0:
  one loader, cells trimmed, the first row kept with one warning; no golden changes.

Add to `CHANGES.md` under `## Unreleased` (create the heading at the end of the file):

`RS:A -c gene list is read once, for the transcript pick and the kinase step alike: each cell is trimmed of spaces, and a gene listed twice keeps its first row, with one warning naming the repeated genes. Before, the pick kept a repeated gene's last row and the kinase step its first, and a padded cell never matched (D22). No golden changes.`

- [ ] **Step 6: Commit**

```bash
git add -- iAnnotateSV/helper.py iAnnotateSV/AnnotationForKinaseDomain.py iAnnotateSV/iAnnotateSV.py tests/test_canonical.py tests/test_kinase.py docs/superpowers/specs/2026-12-03-sv-annotation-findings-and-strategy.md CHANGES.md
git commit -m "fix: one -c list loader for the pick and the kinase step (D22)" -m "Decisions: <IDs>"
```

### Task 2: Manifests and run-start resolution

**Files:**
- Create: `iAnnotateSV/data/reference_sets/refseq-2015/set.json`
- Create: `iAnnotateSV/data/profiles/msk/profile.json`, `iAnnotateSV/data/profiles/msk-legacy/profile.json`,
  `iAnnotateSV/data/profiles/legacy/profile.json`
- Create: `iAnnotateSV/ReferenceSet.py`
- Modify: `iAnnotateSV/helper.py` (`PACKAGE_DATA`, `ReadManifest`, `CheckKeys`; `DataPath` uses `PACKAGE_DATA`)
- Modify: `iAnnotateSV/Profile.py`
- Create: `tests/test_reference_set.py` (`test_resolve`, moved and reworked from `tests/test_profile.py::test_load_profile`)
- Modify: `tests/test_profile.py` (delete `test_load_profile`; `test_canonical_list` stays)

**Interfaces:**
- Produces, in `helper.py`:
  - `PACKAGE_DATA: str`, the package's `data` folder.
  - `ReadManifest(rel: str, required: frozenset) -> tuple[str, dict]`. It reads `DataPath(rel)` as JSON and returns
    `(path, data)`. A missing file, bad JSON, a `format` other than 1, an unknown key or a missing key stops the run:
    `SystemExit("iAnnotateSV: manifest %s: %s" % (path, problem))`. The problem is one of `does not exist`,
    `not valid JSON (...)`, `format is X, expected 1`, `unknown key K`, `missing key K`.
  - `CheckKeys(obj: dict, required: frozenset, path: str, where: str = "") -> None`. The key check, for the top
    level (`ReadManifest` calls it with `where=""`) and for a nested object. `path` is the manifest's path; the
    problem names the key as `WHERE.K`, or `K` at the top level: `iAnnotateSV: manifest PATH: unknown key
    builds.hg19.colour`.
- Produces, in `Profile.py`:
  - `PROFILE_NAMES = ("msk", "msk-legacy", "legacy")`, `PROFILE_ALIASES = {"none": "legacy"}`, and
    `CHOICES = PROFILE_NAMES + tuple(PROFILE_ALIASES)`.
  - `class Manifest(NamedTuple): name: str; path: str; data: dict`. `name` is the profile's name with any alias
    resolved.
  - `read_manifest(name: str) -> Manifest`. An unknown name raises ValueError, as `load_profile` does today.
    `transcript_list` must be None or a str. `wording` is None or an object with exactly `rules` (`"msk"`),
    `transcripts`, `hotspots`, `tumour_suppressors`, `kinase_domains_cds`, `oncokb_fallback_fusions`, and `sha256`
    (keyed by those five path fields). Each wording path must exist (through `DataPath`), else it stops:
    `iAnnotateSV: manifest PATH: wording.NAME names FILE, which does not exist`. `load_wording` reads every wording
    file of a profile that has wording, so checking them here keeps `main` from meeting a missing file first.
  - `load_wording(manifest: Manifest) -> Profile | None`. It is today's `load_profile` body, reading the paths in
    `manifest.data["wording"]`.
  - `load_profile(name: str) -> Profile | None`, which is `load_wording(read_manifest(name))`. `tests/support.py`'s
    `MSK` keeps using it.
- Produces, in `ReferenceSet.py`:
  - `class Resolved(NamedTuple)` with fields `profile: str`, `manifest: str`, `set_name: str`, `set_manifest: str`,
    `table: str`, `set_table: str` (the set's table for the build as the manifest writes it, relative to
    `iAnnotateSV/data/` and not passed through `DataPath`: `MskReport` reads it only when it needs it, R9),
    `transcript_list: str | None`, `kinase_fallback_list: str`,
    `cosmic_census: str`, `cosmic_fusion_counts: str`, `wording: dict | None` (field -> path), and
    `flags: tuple[str, ...]`. `flags` holds the flags, out of `-rf -c -a -cc -cct`, that set a value; `-a` is
    there only when it dropped a list.
  - `read_set(name: str) -> tuple[str, dict]`. It uses `ReadManifest` with `format name description builds`, and
    `CheckKeys` on every build: each holds exactly `table kinase_fallback_list cosmic_census cosmic_fusion_counts
    sha256 sources`. It checks no file.
  - `resolve(manifest, build, table=None, transcript_list=None, drop_list=False, cosmic_census=None, cosmic_fusion_counts=None, external=True) -> Resolved`.
    It applies R16's precedence. It stops when the set has no `build`. It passes through `helper.DataPath`, checks
    and hashes only the files the run reads from the profile or the set:
    - the set's table, unless `-rf` (with `-rf` the set's table is neither checked nor hashed, so an `-rf` run works
      when that table is an LFS pointer, as `test_hg38_facts.py`'s third run needs);
    - the profile's `transcript_list`, unless `-c` or `-a`;
    - the kinase fallback list, when a list applies;
    - the two COSMIC files, when `external` and no flag replaced them.

    A missing one stops the run with `iAnnotateSV: manifest PATH: FIELD names FILE, which does not exist` (FIELD is
    `transcript_list` or `builds.BUILD.NAME`). A pointer stops it with `DataPath`'s RuntimeError, as a run without
    `-rf` does today. Only the run's build is looked at, so an hg38 run works in a checkout whose hg19 table is a
    pointer. It logs provenance and gives the warnings listed in Step 4.

- [ ] **Step 1: Write the manifests**

Each file is JSON with a 2-space indent, keys in the order shown, and a final newline. The sha256 values were
measured at `bf8628c` (hg19's equals its LFS oid).

`reference_sets/refseq-2015/set.json`:

```json
{"format": 1, "name": "refseq-2015",
 "description": "RefSeq transcript tables of about 2015, without versions; the owner recalls UCSC's Table Browser as their source.",
 "builds": {
  "hg18": {"table": "references/hg18.sv.table.txt", "kinase_fallback_list": "canonicalInfo/canonical_transcripts.txt",
           "cosmic_census": "cosmic/cancer_gene_census.tsv", "cosmic_fusion_counts": "cosmic/cosmic_fusion_counts.tsv",
           "sha256": {"table": "dcafe884e31a4d850c4e3f91d6839a1871b2670ed0b2a3ec469ee9d932614855",
                      "kinase_fallback_list": "069bc07961c44b16275c540904efd66db3279b6c06e25672daf860debef6f694",
                      "cosmic_census": "9bfcd57090d741e2f0b22a3587d3ffc1c600770afdde9d9b6c0bf6346ce08365",
                      "cosmic_fusion_counts": "b10a0e189b6134e6816f472e1d19ef1426683b9fc6556f8a18aa1267fe8c5869"},
           "sources": []},
  "hg19": {"table": "references/hg19.sv.table.txt", "...": "as hg18, with table sha256 e3cb4593f77326b187121a6423f6accce083f2b459713eb878f08f89d6f43b84"},
  "hg38": {"table": "references/hg38.sv.table.txt", "...": "as hg18, with table sha256 837700fc2f43c0174cd5f0e306f056a2217c72d13996ce205d5a5f35ffe5fc08"}}}
```

(Write hg19 and hg38 out in full, like hg18. The `"..."` lines are shorthand in this plan only.)

`profiles/msk/profile.json` and `profiles/msk-legacy/profile.json` share one `wording` object:

```json
"wording": {"rules": "msk",
            "transcripts": "profiles/msk/canonical_transcripts.tsv",
            "hotspots": "profiles/msk/hotspots.txt",
            "tumour_suppressors": "profiles/msk/tumour_suppressors.txt",
            "kinase_domains_cds": "profiles/msk/kinase_domains_cds.tsv",
            "oncokb_fallback_fusions": "profiles/msk/oncokb_fusions_2019-01.tsv",
            "sha256": {"transcripts": "ede643d2c143353c6bfb620c9bbfbcb66424b12b59a185a3555e2d7736abb98c",
                       "hotspots": "39a5a5501578f3712efbb84a51cf5bd809b01ea8930430d090900d99afd35a8d",
                       "tumour_suppressors": "e7fe09eb7a595bb9c0fcd5387ff53f41d3cb1a355d443d8f02de13d87e906ef7",
                       "kinase_domains_cds": "8c8addd7833e75a0085f93096304acb3dcfaaa72c4f45cf62160f1257eddff1d",
                       "oncokb_fallback_fusions": "b00cd56e2971b264e79c25bf4035c5604c25467b2ac57f2549592a9531a27c56"}}
```

| Profile | `description` | `reference_set` | `transcript_list` | `wording` |
|---|---|---|---|---|
| `msk` | "The 2015 tables, no transcript list (the auto pick) and the MSK wording: 1.6.0's default." | `refseq-2015` | `null` | the object above |
| `msk-legacy` | "The 2015 tables, the MSK list of sv_annotator with cv6 winning, and the MSK wording (sv_annotator parity)." | `refseq-2015` | `"profiles/msk/canonical_transcripts.tsv"` | the object above |
| `legacy` | "The 2015 tables, no transcript list (the auto pick) and no MSK wording: 1.6.0's --profile none." | `refseq-2015` | `null` | `null` |

- [ ] **Step 2: Write the failing table**

Delete `test_load_profile` from `tests/test_profile.py`, and its `pytest` import if nothing else uses it. Create
`tests/test_reference_set.py`:

```python
"""Run-start resolution: which files a profile and the flags give a run (R16), the manifests' stops (R11, R21), the
sha256 warning (R19), the provenance lines (R18) and the run-start warnings (R16, R20)."""
import json

import pytest
from support import CV6, MINI_TABLE, PACKAGE, PROFILES, use_test_data

import Profile
import ReferenceSet

SET = 'reference_sets/refseq-2015/set.json'


def _edit(rel, change):
    def apply(tmp_path, monkeypatch):
        data = json.loads((PACKAGE / 'data' / rel).read_text())
        change(data)
        (tmp_path / rel).parent.mkdir(parents=True, exist_ok=True)
        (tmp_path / rel).write_text(json.dumps(data))
        monkeypatch.setenv('IANNOTATESV_DATA_DIR', str(tmp_path))
    return apply


@pytest.mark.parametrize('name,build,flags,edit,expect', [
    pytest.param('msk', 'hg19', {}, None, {'transcript_list': None, 'profile': True}, id='msk'),
    pytest.param('msk', 'hg18', {}, None, {'table': 'references/hg18.sv.table.txt'}, id='msk-hg18'),
    pytest.param('msk-legacy', 'hg19', {}, None,
                 {'transcript_list': 'profiles/msk/canonical_transcripts.tsv', 'flags': ()}, id='msk-legacy'),
    pytest.param('msk', 'hg19', {'drop_list': True}, None, {'flags': (), 'warn': 'pass -c', 'n_warnings': 1},
                 id='msk-a-noop'),
    pytest.param('msk-legacy', 'hg19', {'drop_list': True}, None,
                 {'transcript_list': None, 'flags': ('-a',), 'warn': 'drop -a to match sv_annotator'}, id='msk-legacy-a'),
    pytest.param('msk-legacy', 'hg19', {'transcript_list': str(CV6), 'drop_list': True}, None,
                 {'transcript_list': str(CV6), 'warn': '-a is ignored'}, id='c-beats-a'),
    pytest.param('legacy', 'hg38', {'table': str(MINI_TABLE)}, None,
                 {'table': str(MINI_TABLE), 'set_table': 'references/hg38.sv.table.txt',
                  'log': ['profile legacy', 'reference set refseq-2015', '-rf replaces the set\'s table',
                          'cosmic/cancer_gene_census.tsv, sha256 9bfcd570']}, id='rf-hg38-provenance'),
    pytest.param('legacy', 'hg38', {}, _edit(SET, lambda m: m['builds'].pop('hg38')), {'stop': r'no hg38 .*--profile legacy.*-rf'}, id='set-without-build'),
    pytest.param('legacy', 'hg38', {}, _edit('profiles/legacy/profile.json', lambda m: m.update(colour='blue')),
                 {'stop': r'profiles/legacy/profile\.json: unknown key colour'}, id='unknown-key'),
    pytest.param('legacy', 'hg38', {}, _edit('profiles/legacy/profile.json', lambda m: m.update(format=2)),
                 {'stop': 'format is 2, expected 1'}, id='format'),
    pytest.param('msk', 'hg38', {}, _edit('profiles/msk/profile.json', lambda m: m['wording'].update(hotspots='profiles/msk/nothere.txt')),
                 {'stop': r'hotspots names .*nothere\.txt, which does not exist'}, id='missing-file'),
    pytest.param('msk', 'hg38', {}, _edit('profiles/msk/profile.json', lambda m: m['wording']['sha256'].update(hotspots='0' * 64)),
                 {'warn': 'profiles/msk/hotspots.txt differs from its manifest'}, id='sha256'),
    pytest.param('nope', 'hg19', {}, None, {'unknown': True}, id='names'),
])
def test_resolve(name, build, flags, edit, expect, tmp_path, monkeypatch, caplog):
    """Catches: `msk` getting a list or a misread wording file in 1.8.0; `msk-legacy` not reaching its list; hg18
    runs stopped by R23 on a set that has
    hg18; `-a` logged or warned when there is no list; `-a` not dropping a list, `-c` losing to `-a` or no warning;
    `-rf` ignored or changing the set's other files; provenance lines missing; a set without the build, an unknown
    key, another format or a missing named file not stopping the run; a changed package file without its warning;
    `--profile` names that differ from the folders holding a `profile.json` (R15), and `none` not being `legacy`
    (R49)."""
    (edit or (lambda t, m: use_test_data(m)))(tmp_path, monkeypatch)
    caplog.set_level('INFO')
    if 'unknown' in expect:
        assert sorted(Profile.PROFILE_NAMES) == sorted(p.parent.name for p in PROFILES.glob('*/profile.json'))
        assert Profile.read_manifest('none').name == 'legacy' and Profile.load_profile('none') is None
        with pytest.raises(ValueError):
            Profile.read_manifest(name)
        return
    if 'stop' in expect:
        with pytest.raises(SystemExit, match=expect['stop']):
            ReferenceSet.resolve(Profile.read_manifest(name), build, **flags)
        return
    r = ReferenceSet.resolve(Profile.read_manifest(name), build, **flags)
    for field in ('table', 'set_table', 'transcript_list'):
        if field in expect:
            got = getattr(r, field)
            assert got is None if expect[field] is None else got.endswith(expect[field])
    assert 'flags' not in expect or r.flags == expect['flags']
    if expect.get('profile'):
        p = Profile.load_profile(name)
        assert p.canonical['ABL1'] == ('NM_005157.4', 'NM_005157')
        assert 'ALK' in p.hotspots and 'BCR:ABL1' in p.fallback_fusions and 'EGFR' in p.panel
        assert p.kinase_cds.set_index('gene').loc['ALK', ['cds_from', 'cds_to']].tolist() == [3349, 4146]
    warnings = [x.getMessage() for x in caplog.records if x.levelname == 'WARNING']
    assert ('warn' not in expect or sum(expect['warn'] in w for w in warnings) == 1)
    assert 'n_warnings' not in expect or len(warnings) == expect['n_warnings']
    assert all(any(s in x.getMessage() for x in caplog.records if x.levelname == 'INFO') for s in expect.get('log', []))
```

Check that `tests/support.py` exports `PACKAGE`, `PROFILES`, `CV6`, `MINI_TABLE` and `use_test_data`. It does at
`bf8628c`.

- [ ] **Step 3: Run it and see it fail**

Run: `python -m pytest tests/test_reference_set.py -q`
Expected: collection fails with `No module named 'ReferenceSet'`.

- [ ] **Step 4: Implement**

`helper.py`: add `PACKAGE_DATA`, `ReadManifest` and `CheckKeys` with the problem texts in Interfaces. `DataPath`
builds its package path from `PACKAGE_DATA`.

`Profile.py`: the names, `Manifest`, `read_manifest`, `load_wording`, and `load_profile` as a two-line wrapper.

`ReferenceSet.py`: `Resolved`, `read_set`, `resolve`, and a private `_sha256(path) -> str` (hashlib, 1 MiB
blocks). `resolve` emits these messages, and its tests match these texts:

| When | Level | Text |
|---|---|---|
| the set has no `build` (with `-rf` too) | stop | `iAnnotateSV: profile P uses reference set S, which has no BUILD table; choose a profile whose set has BUILD (--profile legacy has hg18, hg19 and hg38), with -rf for another table` |
| `-c` and `-a` together | WARNING | `iAnnotateSV: -a is ignored: -c gives the transcript list` |
| wording, no list, `-a` dropped the profile's list | WARNING | `iAnnotateSV: the MSK columns use auto-selected transcripts; drop -a to match sv_annotator` |
| wording, no list otherwise | WARNING | `iAnnotateSV: the MSK columns use auto-selected transcripts; pass -c %s to match sv_annotator` with the wording's `transcripts` path (today's text, byte for byte) |
| a file read from `PACKAGE_DATA` whose sha256 differs from the manifest (R19) | WARNING | `iAnnotateSV: FILE differs from its manifest MANIFEST: sha256 ACTUAL, expected EXPECTED` |
| always, first (R18) | INFO | `iAnnotateSV: profile P: MANIFEST` then `iAnnotateSV: reference set S: SET_MANIFEST` |
| each file from the profile or set that the run reads | INFO | `iAnnotateSV: reads FIELD FILE, sha256 HEX` (FIELD is `table`, `transcript_list`, `kinase_fallback_list`, `cosmic_census`, `cosmic_fusion_counts`, or `wording.NAME`) |
| each flag in `flags` | INFO | `iAnnotateSV: -rf replaces the set's table: PATH`; the same form for `-c` (`the profile's transcript list`), `-cc` and `-cct` (`the set's cosmic_census`, `cosmic_fusion_counts`); `iAnnotateSV: -a drops the profile's transcript list` |

Which files are hashed: the files listed under `resolve` in Interfaces, and the wording files. A file outside
`PACKAGE_DATA` (one from `IANNOTATESV_DATA_DIR`) is hashed and logged but not compared.

- [ ] **Step 5: Run the table and the fast suite**

Run: `python -m pytest tests/test_reference_set.py tests/test_profile.py -q && python -m pytest tests -q -m "not full"`
Expected: all pass. The CLI does not use `resolve` yet, so nothing else moves.

- [ ] **Step 6: Commit**

```bash
git add -- iAnnotateSV/data/reference_sets/refseq-2015/set.json iAnnotateSV/data/profiles/msk/profile.json iAnnotateSV/data/profiles/msk-legacy/profile.json iAnnotateSV/data/profiles/legacy/profile.json iAnnotateSV/ReferenceSet.py iAnnotateSV/helper.py iAnnotateSV/Profile.py tests/test_reference_set.py tests/test_profile.py
git commit -m "feat: profile and reference-set manifests, resolved at run start" -m "Decisions: <IDs>"
```

### Task 3: The fit check (R17, as the owner changed it)

**Files:**
- Modify: `iAnnotateSV/ReferenceSet.py` (`fit_check`)
- Test: `tests/test_reference_set.py::test_fit_check` (the plan's one new test function)

**Interfaces:**
- Consumes: `Profile.Profile` (`panel`, `hotspots`, `tumour_suppressors`, `fallback_fusions` as `A:B`, and
  `kinase_cds` with `gene` and `transcript`); `helper.StripVersion`.
- Produces: `fit_check(ref, listed, breakpoints, fallback, wording, user_list, user_table) -> None`.
  - `ref` is the table as loaded (`#name`, `name2`).
  - `listed` is the gene dict, `{}` when there is none.
  - `breakpoints` is `id -> (gene, transcript)` or None.
  - `fallback` is the kinase fallback dict, `{}` when no gene list applies.
  - `wording` is a Profile or None.
  - `user_list` means `-c` gave the list, and `user_table` means `-rf` gave the table.

  Transcripts are compared without versions on both sides. A row keyed `gene` in any case (a header line) is left
  out of `listed` and `fallback`, and so is a row with no field.

Kinds, and the sentence each writes:

| Kind (label) | Checked | Sentence after `iAnnotateSV: fit check, LABEL: ` |
|---|---|---|
| `transcript list`, `kinase fallback list` | the row's first field not in `#name` | `N of TOTAL listed transcripts are not in this table: NAMES; CONSEQUENCE`. CONSEQUENCE is `their genes fall back to the lowest zone` for the transcript list and `their genes get no kinase domain` for the fallback list. NAMES are `GENE NM_x`. |
| same two | the first field in `#name` but the gene not among that transcript's `name2` | `N listed genes have another name in this table: NAMES; the list does not reach them`. NAMES are `GENE (NAME2 here)`, with NAME2 the first `name2` of that transcript. |
| `panel`, `hotspots`, `tumour suppressors`, `fallback fusions` (both genes of each `A:B`), `kinase domains` (genes) | not in `name2` | `N of TOTAL genes are not gene names in this table: NAMES` |
| `kinase domains` (transcripts), `breakpoint file` | not in `#name` | `N of TOTAL transcripts are not in this table: NAMES` |

A kind with nothing to report writes nothing. The level is WARNING when `user_table` is set, or when `user_list` is
set and the kind is `transcript list` or `breakpoint file`. `kinase domains` (transcripts) is always INFO:
`place_kinase_domains` places a transcript the `-rf` table lacks on the set's table (R9) and warns itself when it
cannot, so on an RNA run's Ensembl table the miss is expected. A WARNING lists the first 10 names in sorted order, then
`, ...` if there are more. Otherwise the line is INFO, with `: NAMES` replaced by ` (names at DEBUG)`. Each line,
WARNING or INFO, is followed by one DEBUG line: the full sentence with every name.

- [ ] **Step 1: Write the failing table**

```python
REF = pd.DataFrame({'#name': ['NM_1', 'NM_2'], 'name2': ['A', 'B2']})
LISTED = {'Gene': ['Transcripts'], 'A': ['NM_1.3'], 'B': ['NM_2'], 'C': ['NM_9']}


@pytest.mark.parametrize('listed,breakpoints,words,user_list,user_table,warn,info', [
    pytest.param(LISTED, None, False, True, False,
                 ['transcript list: 1 of 3 listed transcripts are not in this table: C NM_9; their genes fall back',
                  'transcript list: 1 listed genes have another name in this table: B (B2 here)'], [], id='user-list'),
    pytest.param(LISTED, None, True, False, False, [],
                 ['transcript list: 1 of 3 listed transcripts are not in this table (names at DEBUG)',
                  'transcript list: 1 listed genes have another name in this table (names at DEBUG)',
                  'panel: 1 of 1 genes are not gene names in this table (names at DEBUG)',
                  'kinase domains: 1 of 1 transcripts are not in this table (names at DEBUG)'], id='shipped'),
    pytest.param({'A': ['NM_1']}, None, True, True, True,
                 ['panel: 1 of 1 genes are not gene names in this table: P'],
                 ['kinase domains: 1 of 1 transcripts are not in this table (names at DEBUG)'], id='user-table'),
    pytest.param({}, {'x1': ('A', 'NM_7')}, False, True, False,
                 ['breakpoint file: 1 of 1 transcripts are not in this table: NM_7'], [], id='breakpoints'),
])
def test_fit_check(listed, breakpoints, words, user_list, user_table, warn, info, caplog):
    """Catches a list that misfits the table being applied without a word (R17), a version difference counted as a
    misfit, shipped files (the list and the wording's gene lists) warning on every run instead of one INFO line each
    (owner, 2026-12-29), wording lists left unchecked against a user's `-rf` table, the kinase table's transcripts
    warning on an `-rf` table although the set's table places them (R9), a fitting list writing a line, and
    breakpoint transcripts left unchecked."""
    caplog.set_level('DEBUG')
    kinase = pd.DataFrame({'gene': ['A'], 'transcript': ['NM_5']})
    wording = Profile.Profile('t', {}, {'P'}, set(), set(), kinase, set())
    ReferenceSet.fit_check(REF, listed, breakpoints, {}, wording if words else None, user_list, user_table)
    by_level = {lvl: [r.getMessage() for r in caplog.records if r.levelname == lvl] for lvl in ('WARNING', 'INFO')}
    assert len(by_level['WARNING']) == len(warn) and all(any(w in m for m in by_level['WARNING']) for w in warn)
    assert len(by_level['INFO']) == len(info) and all(any(i in m for m in by_level['INFO']) for i in info)
```

In the `user-table` row, `A NM_1` fits and writes nothing, the panel gene `P` misfits, and the kinase table's gene
`A` fits while its `NM_5` misses (INFO). In the `shipped` row the wording is there but nothing was given by the user,
so every line is INFO. Add `import pandas as pd` to the file's imports, after `import json` (Task 2 created the file
without it, since nothing there uses pandas).

- [ ] **Step 2: Run it and see it fail**

Run: `python -m pytest tests/test_reference_set.py::test_fit_check -q`
Expected: FAIL with `AttributeError: module 'ReferenceSet' has no attribute 'fit_check'`.

- [ ] **Step 3: Implement `fit_check`**

One private helper writes a kind's lines (level, sentence, names). One function per comparison: a dict against
`#name` and `name2`, and a gene set against `name2`. No kind has its own copy of the logging.

- [ ] **Step 4: Run it and see it pass**

Run: `python -m pytest tests/test_reference_set.py -q && python scripts/test_budget.py --report-only`
Expected: all pass; the duplicated-lines figure is unchanged.

- [ ] **Step 5: Commit**

```bash
git add -- iAnnotateSV/ReferenceSet.py tests/test_reference_set.py
git commit -m "feat: fit check of lists against the table at run start" -m "Decisions: <IDs>"
```

### Task 4: Wire run start into the CLI; `-a`; the `hg19_legacy` golden

**Files:**
- Modify: `iAnnotateSV/iAnnotateSV.py` (`main`, `processSV`)
- Modify: `iAnnotateSV/AnnotateFactsAndProfile.py` (`run`: `set_table`), `iAnnotateSV/MskReport.py` (`place_kinase_domains`, `_shipped_table`) for R9
- Modify: `scripts/regen_golden.sh`
- Create: `tests/fixtures/golden/hg19_legacy_functional.tsv`, `tests/fixtures/golden/hg19_legacy_annotated.tsv` (only through `regen_golden.sh`)
- Modify: `tests/test_golden.py`
- Modify: `docs/reference/cli.md` (only through `python scripts/docs_sync.py --write`), `CHANGES.md`

**Interfaces:**
- Consumes: `Profile.CHOICES`, `Profile.read_manifest`, `Profile.load_wording`, `ReferenceSet.resolve`,
  `ReferenceSet.fit_check`, `ReferenceSet.Resolved` (Task 2, Task 3), and
  `kda.run(svDFA, refPath, ctDict, fallbackDict, ...)` (Task 1).
- Produces: `processSV(svDF, refDF, txIndex, args, profile, resolved)`.
  `afp.run(annDF, sites, refDF, build, profile, token, url, given=None, set_table=None)`.
  `MskReport.place_kinase_domains(ref, profile, set_table=None)`. `MskReport._shipped_table(rel)` keeps today's body,
  with `hp.DataPath(rel)` in place of `hp.DataPath("references/%s.sv.table.txt" % build)` (R9): its `RuntimeError`
  catch and its existence check stay, and so do both warnings. `place_kinase_domains` calls it only when `set_table`
  is given and `ref` lacks a kinase transcript, as it does today with `build`. Update both docstrings and
  `AnnotateFactsAndProfile.run`'s: "the set's table" in place of `references/<build>.sv.table.txt`.
  `tests/support.py:138` calls `place_kinase_domains(_facts_table(), MSK)` without a third argument and needs no
  change.

- [ ] **Step 1: Add the golden rows (failing)**

In `tests/test_golden.py`, the parameters become `name,svs,flags`:

```python
@pytest.mark.parametrize('name,svs,flags', [
    ('hg19_cv6', TEST_DATA, f'-c {CV6}'), ('hg19_auto', BIG_TEST_DATA, ''),
    ('hg19_legacy', BIG_TEST_DATA, '--profile legacy'), ('hg19_cv6', TEST_DATA, '--profile msk-legacy')])
```

The `run_cli` line becomes `run_cli(f'-r hg19 -i {svs} {flags} -ofp t -o {tmp_path}')`. The rest is unchanged.

In `scripts/regen_golden.sh`, add after the `auto` run:

```bash
python iAnnotateSV/iAnnotateSV.py -r hg19 -i iAnnotateSV/data/test/bigTestData.txt \
    --profile legacy -ofp legacy -o "$out"
```

Add the two `cp` lines for `legacy_functional.txt` and `legacy_Annotated.txt` to `hg19_legacy_*.tsv`, and change
the header comment's "four golden files" to "six golden files".

- [ ] **Step 2: Run it and see it fail**

Run: `python -m pytest tests/test_golden.py -q`
Expected: FAIL. `--profile legacy` is not a valid choice, and the `hg19_legacy` files do not exist.

- [ ] **Step 3: Implement `main` and `processSV`**

- `-a/--autoSelect`: `action="store_true"`, `dest="dropList"`, `default=False`. The help text:
  `"Drop the profile's transcript list, so each breakpoint takes the auto pick; -c wins over it"`.
- `--profile`: `choices=Profile.CHOICES`, with the default `"msk"` unchanged. The help text:
  `"Profile: the reference set, transcript list and wording a run uses [msk]: msk (2015 tables, no list, MSK wording), msk-legacy (msk with sv_annotator's list), legacy (2015 tables, no list, no wording); none is legacy"`.
- Order at run start:
  1. logging, as today;
  2. `CheckGivenPaths`, with today's list, moved up;
  3. `manifest = Profile.read_manifest(args.profile)` and `profile = Profile.load_wording(manifest)`;
  4. the no-token warning, whose MSK clause now keys on `profile is not None`;
  5. first in the valid-build branch, before the defaults block (whose `WarnIfMissing(args.uniprot,
     args.canonicalTranscripts and ...)` must see the profile's list), `resolved = ReferenceSet.resolve(...)` from
     `args.refFile`, `args.canonicalTranscripts`, `args.dropList`, `args.ccFilename`, `args.cctFilename` and
     `external=not args.noExternal`;
  6. right after it, `args.refFile`, `args.canonicalTranscripts`, `args.ccFilename`, `args.cctFilename` and
     `args.allCanonicalTranscriptsPath` take the resolved values, and
     `args.autoSelect = resolved.transcript_list is None`. The defaults block then keeps only the repeat, DGV,
     UniProt and cytoband lines.

  The repeat, DGV, UniProt and cytoband defaults stay as they are (R8). Remove the old MSK warning (now in
  `resolve`) and `if args.canonicalTranscripts: args.autoSelect = False`.
- `processSV`: after the lists are read and before the SV loop, call
  `ReferenceSet.fit_check(refDF, ctDict, bkpDict, fallback, profile, "-c" in resolved.flags, "-rf" in resolved.flags)`.
  `ctDict` is the gene dict from `ReadCanonicalFile` in gene mode, else `{}`. `bkpDict` is its dict in breakpoint
  mode, else None. `fallback` is the dict Task 1 reads in gene mode, else `{}`. With no list at all, all three are
  empty and only the wording lists are checked.
  Pass `set_table=resolved.set_table` to `afp.run`, and on from there to `place_kinase_domains`.

- [ ] **Step 4: Run the fast suite without the new golden**

Run: `python -m pytest tests -q -m "not full" -k "not hg19_legacy"`
Expected: all pass, `hg19_cv6` under `--profile msk-legacy` included. If that row fails, stop and report it: the
spec measured those bytes as equal (section 11), and a golden is never changed to make a row pass.

- [ ] **Step 5: Make the new golden and check that nothing else moved**

Run: `bash scripts/regen_golden.sh && git status --porcelain tests/fixtures/golden`
Expected: only `?? tests/fixtures/golden/hg19_legacy_functional.tsv` and `?? tests/fixtures/golden/hg19_legacy_annotated.tsv`.
Run: `python scripts/golden_diff.py tests/fixtures/golden/hg19_auto_functional.tsv tests/fixtures/golden/hg19_legacy_functional.tsv`
and the same for `_annotated`.
Expected: four `removed column` lines (`Note`, `Annotation`, `Position`, `oncokb_sv_type`) and `oncokb_source`
cells going from `fallback-2019-01` to empty. Nothing else (spec section 11, measured). Paste both outputs into the
commit message.

- [ ] **Step 6: Run every gate**

Run: `python -m pytest tests -q --junitxml=report.xml && python scripts/test_budget.py --junit report.xml`
Expected: all pass; test functions 41.
Run: `IANNOTATESV_TEST_DATA=full python -m pytest tests/test_golden.py -q`
Expected: 4 passed.
Run: `python scripts/docs_sync.py --write && python scripts/docs_sync.py --check && ruff check .`, under Python
3.11 as `scripts/docs_sync.py` asks (argparse help text differs between Python versions).
Expected: `docs/reference/cli.md` shows the new `-a` and `--profile` help; both commands are clean.

- [ ] **Step 7: CHANGES lines**

Under `## Unreleased`:

`RS:Profiles are manifests on a reference set, read at run start. Two new ones are opt-in: --profile legacy (the 2015 tables, no transcript list, no MSK wording: what --profile none gives) and --profile msk-legacy (--profile msk with sv_annotator's list, profiles/msk/canonical_transcripts.tsv: sv_annotator parity). A run without --profile, --profile msk and --profile none give the same output as before; none is now another name for legacy. The 2015 tables form the reference set refseq-2015 and stay where they are.`

`RS:-a now does something: it drops the profile's transcript list, so --profile msk-legacy -a gives the default run's output. -c wins over -a, with one warning.`

`RS:At run start the log names the profile, the reference set and every file read from them, each with its sha256; a shipped file whose sha256 differs from its manifest gets one warning. A fit check compares the transcript lists and the MSK wording's gene lists with the table: a misfit in a list passed with -c, or against a table passed with -rf, gets one warning per kind, with counts and up to 10 names; the known misfits of the shipped files are logged once, as counts at INFO, with the names at DEBUG. A misfit never stops the run.`

- [ ] **Step 8: Commit**

```bash
git add -- iAnnotateSV/iAnnotateSV.py iAnnotateSV/AnnotateFactsAndProfile.py iAnnotateSV/MskReport.py scripts/regen_golden.sh tests/test_golden.py tests/fixtures/golden/hg19_legacy_functional.tsv tests/fixtures/golden/hg19_legacy_annotated.tsv docs/reference/cli.md CHANGES.md
git commit -m "feat: --profile legacy and msk-legacy, -a drops the list, hg19_legacy golden" -m "<golden_diff output>" -m "Decisions: <IDs>"
```

### Task 5: Release gate and packaging (R59, R60)

**Files:**
- Modify: `scripts/check_data.py` (`check_manifests`, called by `tree` and `dist`; the module docstring)
- Modify: `pyproject.toml` (`include`)
- Modify: `iAnnotateSV/data/README.md` (the manifests; `docs/reference/data.md` includes it through
  `pymdownx.snippets`, so that page needs no edit)
- Test: `tests/test_check_data.py::test_check_data_dist` (rows)

**Interfaces:**
- Produces: `check_manifests(names, read) -> list[str]`. `names` are the data files present, as paths relative to
  `iAnnotateSV/data/`; `read(rel)` returns the bytes of one of them, or None. It finds the manifests among `names`
  (`profiles/*/profile.json` and `reference_sets/*/set.json`). A problem is reported for: a
  profile whose `reference_set` has no `set.json`, a named file that `read` lacks, and a file whose sha256 differs
  from its manifest's. `tree` reads from the working tree; `dist` reads each archive's members, matched by their
  path after `iAnnotateSV/data/`.

- [ ] **Step 1: Add the failing rows**

The table's `member,content` columns become one `members` column, a dict of member path to bytes, and the loop
writes each with `z.writestr`. The three rows become `{'iAnnotateSV/data/references/hg19.sv.table.txt': POINTER}`
and so on, with their other values unchanged. New rows, each with `90_000_000` and `ok=False`:

```python
    pytest.param({'iAnnotateSV/data/profiles/legacy/profile.json':
                  b'{"format": 1, "name": "legacy", "description": "", "reference_set": "refseq-2015", '
                  b'"transcript_list": null, "wording": null}'}, 90_000_000, False, id='set-missing'),
    pytest.param({'iAnnotateSV/data/reference_sets/s/set.json':
                  b'{"format": 1, "name": "s", "description": "", "builds": {"hg19": {"table": "t.txt", '
                  b'"kinase_fallback_list": "t.txt", "cosmic_census": "t.txt", "cosmic_fusion_counts": "t.txt", '
                  b'"sha256": {"table": "00", "kinase_fallback_list": "00", "cosmic_census": "00", '
                  b'"cosmic_fusion_counts": "00"}, "sources": []}}}',
                  'iAnnotateSV/data/t.txt': b'x\n'}, 90_000_000, False, id='sha256-differs'),
```

And one passing row, the same set with `"00"` replaced by the real sha256 of `b'x\n'`,
`73cb3858a687a8494ca3323053016282f3dad39d42cf62ca4e79dda2aac7d9ac`, in all four places: `ok=True`,
`id='manifest-ok'`. Without it, a check that always reports a problem would pass both new rows.

The test has no docstring yet; give it one: "Catches an archive with an LFS pointer, a file over the size cap, or a
manifest naming a set, or a file, that the archive lacks or holds with other bytes (R60)."

- [ ] **Step 2: Run it and see it fail**

Run: `python -m pytest tests/test_check_data.py -q`
Expected: the two new rows FAIL (exit 0).

- [ ] **Step 3: Implement `check_manifests`, and add `"iAnnotateSV/data/reference_sets/**"` to `include` after `profiles/**`**

Poetry's `include` without a `format` applies to the sdist only (Poetry docs, checked with Context7 on
2026-12-30). The wheel takes the folder through `packages`, so this entry makes the sdist match the wheel (R59).

- [ ] **Step 4: Run the rows and the real tree**

Run: `python -m pytest tests/test_check_data.py -q && python scripts/check_data.py tree`
Expected: all pass. With the LFS data present, `tree` reports 0 problems.
Run: `poetry build && python scripts/check_data.py dist dist/*`
Expected: 0 problems. Both archives hold `iAnnotateSV/data/reference_sets/refseq-2015/set.json` and the three
`profile.json` files (`unzip -l dist/*.whl | grep json`, `tar tzf dist/*.tar.gz | grep json`).

- [ ] **Step 5: Data README**

Add a "Manifests" paragraph to `iAnnotateSV/data/README.md`:
- `reference_sets/refseq-2015/set.json` names the 2015 tables, the kinase fallback list and the COSMIC files of each
  build, with their sha256.
- `profiles/<name>/profile.json` names a profile's set, list and wording files.
- `check_data.py` checks both.

- [ ] **Step 6: Commit**

```bash
git add -- scripts/check_data.py pyproject.toml iAnnotateSV/data/README.md tests/test_check_data.py
git commit -m "build: ship and check the profile and reference-set manifests" -m "Decisions: <IDs>"
```

### Task 6: Docs, rules and the spec's decisions

**Files:**
- Create: `docs/guides/profiles.md`, `docs/reference/reference-sets.md`
- Modify: `mkdocs.yml` (nav: `Profiles: guides/profiles.md` after `Transcripts`; `Reference sets:
  reference/reference-sets.md` after `Data files`), `docs/reference/api.md` (`::: ReferenceSet` after `::: Profile`)
- Modify: `docs/guides/msk-profile.md`, `docs/guides/transcripts.md` (line 107 says "`-a` has no effect"),
  `docs/guides/builds.md`, `docs/guides/rna.md`, `docs/guides/dna.md`, `docs/concepts/run-flow.md`,
  `docs/reference/output.md`, `docs/reference/glossary.md`
- Modify: `iAnnotateSV/OutputColumns.py` (module docstring only)
- Modify, **in the main session only**: `AGENTS.md`, `.agents/rules/architecture.md`,
  `.agents/rules/output-contract.md`, `.agents/rules/data-and-lfs.md`, `.agents/rules/validation-gates.md`,
  `.agents/rules/docs.md`. Auto mode refuses a subagent's edits to `AGENTS.md`
  and `.agents/*` even with a relayed approval, so with subagent-driven execution Step 2 goes to the controller.
- Modify: `docs/superpowers/specs/2026-12-23-reference-sets-and-profiles.md` (Step 3: R7, R16, R17 and R69 only)

- [ ] **Step 1: User pages**

Each page states only what 1.8.0 does. The facts come from the manifests and the CLI help (`docs.md`: one source
per fact).
- `profiles.md`: choosing a profile; the three profiles and `none`, as the table in Task 2 Step 1; the flags that
  override them (R16's table, with `-a`); the two column sets (section 6, without `default`); how to get 1.6.0's
  runs (`msk` = the default; `msk-legacy -a` = the default; `legacy` = `--profile none`; `msk-legacy` =
  `--profile msk -c profiles/msk/canonical_transcripts.tsv`).
- `reference-sets.md`: the folder layout as it stands in 1.8.0; the manifest fields that 1.8.0 reads; the
  provenance and fit-check lines, as in Task 2 Step 4 and Task 3.
- `msk-profile.md` ("Choose the profile", "Match sv_annotator"): `--profile msk-legacy`.
- `transcripts.md:107`: what `-a` does now.
- `builds.md`: the default table is the `refseq-2015` set's for `-r`.
- `rna.md`: RNA runs on the Ensembl table pass `--profile legacy`, or `--profile msk-legacy -a` for 1.6.0's wording
  (R51).
- `dna.md`: the `--profile` row at line 39 names the three profiles and `none`; the example at lines 77-81 becomes
  `--profile msk-legacy`.
- `output.md`: where presence depends on `-c` (lines 18, 23, 26, 28, 73), the text says "with a list (the
  profile's or `-c`)"; line 26 adds that a "With" cell's `-c only` means that. "`--profile none`" (lines 26, 57-60,
  73) becomes "`--profile legacy` (or `none`)". The table cells stay as they are: `docs_sync` reads only the
  `always` rows and checks them against the goldens.
- `glossary.md` ("MSK profile", lines 57-60): the three profiles, and a "reference set" entry.
- `run-flow.md`: step 1 resolves the profile.
- `OutputColumns.py` docstring: "unless `--profile none`" becomes "with a profile that has the MSK wording".
- `docs/includes/abbreviations.md` (MANE, R54) waits for 1.9.0, which brings MANE.

- [ ] **Step 2: Rules**

- `AGENTS.md` layout: add `ReferenceSet.py` (reference sets, run-start resolution, fit check, provenance) after
  `Profile.py`, and `data/reference_sets/` and the `profile.json` files under `data/`.
- `architecture.md`: run-flow step 1, and step 7 (line 59): "unless `--profile none`" becomes "for a profile with
  the MSK wording".
- `output-contract.md` (R44): "13 columns without `-c`, 15 with `-c`" becomes "without a list, or with a list
  (the profile's or `-c`)". "unless `--profile none`" becomes "with `--profile msk` or `msk-legacy`".
- `data-and-lfs.md`: the manifests are plain git, `check_data.py` checks their sha256, and a manifest changes in
  the same commit as a file it names.
- `validation-gates.md`: add `hg19_legacy` to the golden list.
- `docs.md`: the manifests are the source of profile facts.

Then run the rules check in `.agents/evals/rules-qa.md`, as it instructs.

- [ ] **Step 3: The four decisions, in the spec**

Record these four decisions in the spec, beside the items they change or accept, with the owner's words and dates.
DEC-033 keeps the spec's 1.8.0-2.0.0 decisions in the spec until it is deleted, and only then makes each one that
still binds its own entry; R54's bullet for `.agents/decisions.md` entries waits for that. So this step adds no entry
to `.agents/decisions.md`. A **Proposed** marker the owner accepted becomes "**Accepted** (the owner's go on the 1.8.0
plan, relayed 2026-12-30: "Yes start")"; the owner's go on this plan accepts items 3 and 4.
1. **Fit-check scope** (owner, 2026-12-29, "B"): owner answer 1 above, and that it changes spec R17.
2. **The 2015 tables move into `reference_sets/refseq-2015/` in 2.0.0** (owner, 2026-12-29 "B" and 2026-12-30
   "A"). It changes R7 at 2.0.0. The move must carry all of the following:
   - `.gitattributes` line 1 (the hg19 LFS path), in the same commit as the move;
   - `data-and-lfs.md` rule 2, the hg18/hg38 plain-git exception named by path;
   - a two-path exception in `.githooks/pre-commit`, which blocks any staged non-LFS file of 1 MB or more, or else
     hg18 and hg38 moved into LFS;
   - `scripts/data_from_image.sh`, which needs an old-path fallback until an image of 1.8.0 or later is pinned;
   - the defaults in `iAnnotateSV.py` and `MskReport.py`, through `set.json`;
   - the slices layout (`scripts/make_test_slices.py`);
   - `test_index.py`, `test_data_path.py`, `test_check_data.py`, `test_hg38_facts.py`;
   - `kinase_to_cds.py`, `make_benchmark_svs.py`;
   - the `explain-sv` and `qa-check` skills, and `AGENTS.md`'s `git lfs pull` include list;
   - seven docs pages (`development/docs.md`, `first-run.md`, `install.md`, `builds.md`, `dna.md`,
     `msk-profile.md`, `cli.md`);
   - a CHANGES line for users who pass the old path to `-rf`.

   Why 2.0.0: the move breaks documented `-rf` paths, and no bridge keeps every reader of the old path working.
3. **`-a` drops the profile's list** (spec line 227 and R16, Proposed): `-c` wins over it with one warning; with no
   list it does nothing.
4. **One list loader, trimmed, first row kept** (R69, Proposed; D22), for the pick and the kinase step.

- [ ] **Step 4: Build the docs**

Run: `python scripts/docs_sync.py --check && .venv-docs/bin/zensical build --strict`
Expected: exit 0, with no warning.

- [ ] **Step 5: Commit**

```bash
git add -- docs/guides/profiles.md docs/reference/reference-sets.md mkdocs.yml docs/reference/api.md docs/guides/msk-profile.md docs/guides/transcripts.md docs/guides/builds.md docs/guides/rna.md docs/guides/dna.md docs/concepts/run-flow.md docs/reference/output.md docs/reference/glossary.md iAnnotateSV/OutputColumns.py AGENTS.md .agents/rules/architecture.md .agents/rules/output-contract.md .agents/rules/data-and-lfs.md .agents/rules/validation-gates.md .agents/rules/docs.md docs/superpowers/specs/2026-12-23-reference-sets-and-profiles.md
git commit -m "docs: profiles and reference sets; decisions on the fit check and the 2.0.0 table move" -m "Decisions: <IDs>"
```

### Task 7: Verify, and delete this plan

**Files:**
- Delete: `docs/superpowers/plans/2026-12-29-profiles-plumbing.md`. The spec stays, because steps 3-6 still argue
  from it (`docs.md`, "Specs and plans").

- [ ] **Step 1: Every gate (AGENTS.md, "Verifying your work")**

Run, and paste each output:
`python -m pytest tests -q --junitxml=report.xml`; `python scripts/test_budget.py --junit report.xml`;
`bash scripts/regen_golden.sh && git status --porcelain tests/fixtures/golden`; `ruff check .`;
`python scripts/docs_sync.py --check`; `.venv-docs/bin/zensical build --strict`.
Expected: all pass. The golden status prints nothing. The budget shows 41 test functions and no more than 32
duplicated lines.

- [ ] **Step 2: Delete the plan and fix the pointers**

Run: `git rm -- docs/superpowers/plans/2026-12-29-profiles-plumbing.md && git grep -n "2026-12-29-profiles-plumbing"`
Expected: no line still sends a reader to the file for instructions. Reword any that does.

- [ ] **Step 3: Commit**

```bash
git commit -m "docs: delete the finished profiles-plumbing plan" -m "Decisions: <IDs>" -- docs/superpowers/plans/2026-12-29-profiles-plumbing.md
```
