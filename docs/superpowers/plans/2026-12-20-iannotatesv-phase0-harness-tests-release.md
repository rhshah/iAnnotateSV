# iAnnotateSV phase 0: agent rules, lean tests, LFS-aware CI and a release that ships its data — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Before any defect fix, iAnnotateSV gets the rules and guards agents need, a small test suite with a golden baseline of today's output, CI that does not download Git LFS on ordinary runs, and one release workflow whose wheel and GHCR image contain the real data, released as 1.3.1.

**Architecture:** `AGENTS.md` and `.agents/` carry the rules; a git hook and CI enforce them. Tests run on small slices of the hg19 data, committed as plain git files and picked up through one lookup, `helper.DataPath`, which honours `IANNOTATESV_DATA_DIR`. A separate full-assets workflow checks the slices and goldens against the LFS data, and runs only when data changes. The release workflow checks out LFS once, verifies every data file against its LFS pointer, builds the wheel, checks its size and contents, publishes it, and builds the image from that wheel.

**Tech Stack:** Python ≥ 3.10, pandas 2.2.2, numpy 2.1.0, pytest, ruff, gitleaks, GitHub Actions (`actions/checkout` with `lfs`, `pypa/gh-action-pypi-publish`, `docker/build-push-action`), Docker.

**Spec:** `docs/superpowers/specs/2026-12-03-sv-annotation-findings-and-strategy.md` (§1 CI and data rows, D12, §4 "Data"). **Comes before:** plan 1 (`2026-12-03-iannotatesv-breakpoint-fixes.md`, whose old Task 1 is Task 3 here), plan 2 and the roadmap.

## Defaults (all four confirmed by the owner on 2026-12-20)

| Decision | Taken | Not taken |
|---|---|---|
| A test-budget cap is exceeded | CI fails | `--report-only`: CI prints the numbers, a reviewer decides |
| Shared plugin for `qa-check`, review rounds, HPC rules | Later, as its own job across repos; skills live in this repo for now | Now |
| phiward config | At phase V, when clinical SV calls are first read | Now |
| Release 1.3.1 at the end of phase 0 | Yes: it fixes 1.3.0, which shipped LFS pointer files instead of data, and tests the release cycle on a release whose output must not change | Wait for 1.4.0 |

## Global Constraints

- No annotation output changes. The goldens captured in Task 3 from unmodified `develop` code stay byte-identical through Tasks 3–6, on full data and on slices.
- The data stays in the repo under Git LFS, and the wheel and the GHCR image both ship it (decided 2026-12-19). It moves to per-build data packages only when the size check fails (decided 2026-12-20); that does not happen in phase 0.
- Every file in `dist/` is at most 90,000,000 bytes (PyPI's default limit is 100 MB per file).
- Only data files of 1 MB or more go in LFS, listed by path in `.gitattributes`. Ordinary CI jobs and agents never run a full `git lfs pull`; they use `git lfs pull --include <path>`.
- Testing rules (`.agents/rules/testing.md`, Task 1): a new case is a row in a table; only four kinds of test (goldens, case tables, the sv_annotator oracle with its known-differences list, at most 5 failure-mode tests per plan), plus network-boundary tests; a new test function states the bug only it catches; test files are named by module or behaviour; mocks only at the network boundary; fixtures hold only what the cases use; deleting covered tests is part of the work.
- Test budget (`scripts/test_budget.py`, Task 4): fast suite ≤ 60 s; non-blank test code lines ≤ non-blank source lines in `iAnnotateSV/**/*.py`; ≤ 40 test functions; no test file name matching `(?i)(v\d|task|round|review|plan)`. Duplicated lines in `iAnnotateSV/**/*.py` (pylint's `symilar`, blocks of 4 or more lines, comments, docstrings, imports and signatures ignored) ≤ the baseline Task 4 measures after Task 3b (owner, 2026-12-20: cap at baseline; later plans lower it as they rewrite duplicated code). Raising a cap needs a record in `.agents/memory/decisions/`.
- No patient identifiers anywhere in the repo. Placeholders: `P-0000000`, `C-000000-L000`.
- Operator-specific HPC values (accounts, folders, hosts) never enter the repo. `.agents/rules/security.md` holds only the general HPC rules.
- Code hygiene (`.agents/rules/code-hygiene.md`, Task 1; owner, 2026-12-20): no duplicated logic block, no unused code (imports, variables, functions, parameters), no commented-out code, logging through a module logger configured only at the entry point, comments and log messages updated in the same commit as the code they describe. ruff enforces what a tool can see (Task 3b); `REVIEW.md` covers the rest.
- Python `^3.10`; pandas `2.2.2`; numpy `2.1.0`. New dev dependencies `pytest` and `pylint` (for `symilar` only; owner, 2026-12-20); no new runtime dependency.
- Branch `chore/phase0-harness` off `develop`; PR to `develop`. Agents never push to `master` or `develop` and never create tags; the owner tags releases.
- `feature/index_fix_py3` is not merged (plan 1 used to merge it first). Its new `isinstance(transcriptIdx, int)` check rejects the `numpy.int64` that pandas returns, so every kinase-domain lookup would return nothing; its other changes alter no behaviour.

## Review Focus

1. A data file a test needs is still an LFS pointer (no LFS checkout, file not in the slices) → the run stops with an error that names the file and the `git lfs pull --include` command; it never annotates with pointer text. Test in Task 3.
2. The slices lack a row the run needs (a new test SV, changed data) → the tier-1 golden test fails, and `make_test_slices.py --check` in the full-assets tier names the file that differs. Tests in Task 3 and Task 4.
3. After the slim DGV file ships, a user passes a full 22-column UCSC DGV file with `--dgvFile` → the same DGV columns as before. Test in Task 5.
4. A dist file over 90 MB, or one containing an LFS pointer → the release stops before anything is uploaded. Test in Task 6.
5. A clone where `core.hooksPath` was never set → the pre-commit hook never runs; CI's secrets scan catches the same patterns. Checked in Task 4.
6. A user imports `iAnnotateSV` as a library → its logging setup is untouched (no handler added, no level changed). Test in Task 3b.

---

### Task 1: Agent rules, decision records and skills

**Files:**
- Create: `AGENTS.md` (at most 90 lines), `CLAUDE.md` (`@AGENTS.md` plus Claude-only notes)
- Create: `.agents/rules/architecture.md`, `coordinates-and-sites.md`, `output-contract.md`, `validation-gates.md`, `data-and-lfs.md`, `testing.md`, `security.md`
- Create: `.agents/memory/README.md` (what belongs here: dated decisions not stated in a rule, test or doc), `.agents/memory/decisions/*.md` (table below)
- Create: `.agents/skills/qa-check/SKILL.md`, `.agents/skills/golden-diff/SKILL.md`, `.agents/skills/explain-sv/SKILL.md`; `.claude/skills` as a symlink to `../.agents/skills`
- Create: `.claude/settings.json`

**Content.** Every rule cites the defect (spec §2) or decision it comes from, and nothing goes in that the spec or plans have not decided.
- `AGENTS.md`: one paragraph on what the tool is; the module layout; the load-bearing invariants: (1) the output rule (spec §4); (2) input positions are 1-based and genePred `txStart`, `cdsStart`, `exonStarts` are 0-based until plan 1's `helper.ToOneBased` (D3, D9); (3) read strands `str1`/`str2`, 0 = plus (`docs/iAnnotateSV.rst`); (4) where canonical lists disagree, cv6 wins until spec §6 is decided; (5) MSK wording is copied exactly from sv_annotator `de479f1`; (6) goldens change only through `scripts/regen_golden.sh`, and the commit lists every changed row with its defect ID (`scripts/golden_diff.py`); (7) no patient identifiers, and the OncoKB token is never logged; (8) never a full `git lfs pull`, files ≥ 1 MB go in LFS, data never moves out of the repo (decided 2026-12-19). Then the commands (install, tests, budget, goldens, `git config core.hooksPath .githooks`) and a pointer to each rule file.
- `architecture.md`: the run flow (`main` → `processSV` → `AnnotateEachBreakpoint` / `FindTranscript` / `PredictFunction` → `AnnotationForKinaseDomain.run` with `-c` → `AddExternalAnnotations`) and the files each step writes.
- `coordinates-and-sites.md`: the site grammar, zones, strand and frame rules, and the intergenic rule (spec §3).
- `output-contract.md`: `_functional.txt` has 15 columns with `-c` and 13 without; `_Annotated.txt` has those plus 10 external columns (25 / 23), each listed by name. New columns go after all of them, in both files.
- `validation-gates.md`: the order (ruff, fast tests, budget, goldens with `golden_diff.py`, full-assets tier, `check_data.py`) and what each gate cannot see.
- `data-and-lfs.md`: every data file with source, LFS status and how it is built; the slices and `DataPath`; the release checks; the 90 MB rule and the per-build split trigger.
- `testing.md`: the testing rules and budget from Global Constraints, with the reason for each.
- `security.md`: no identifiers, gitleaks, the token rule, and an "HPC" section with the general rules only: work runs as SLURM jobs whose names start with `auto-`; nothing runs on login nodes; ask before reading clinical files; only aggregates and sanitized logs come back; never delete on HPC; operator values live in the operator's local settings.

| Decision record | Decision |
|---|---|
| `2026-12-19-order-of-work.md` | Fix → merge sv_annotator → library and speed → new annotations → API → cohort check; Genome Nexus later |
| `2026-12-19-msk-profile-default-on.md` | MSK profile on by default, `--profile none` turns it off |
| `2026-12-19-oncokb-live-call.md` | OncoKB is a live call with the host's token; 2019 list only as fallback for wording |
| `2026-12-19-output-rule.md` | Existing columns unchanged except listed fixes; new columns appended |
| `2026-12-19-borrowed-annotations.md` | All four borrowed ideas adopted; HGVS and population SV first |
| `2026-12-19-cosmic-2014-files-kept.md` | COSMIC files stay, versions recorded |
| `2026-12-19-data-in-repo-lfs.md` | Data in repo LFS; wheel and GHCR image ship it; release assets and Zenodo rejected |
| `2026-12-20-hg38-parity-split-per-build.md` | hg38 gets repeat, DGV and UniProt data; split into per-build data packages only when the size check fails |
| `2026-12-20-test-rules-and-budget.md` | The testing rules, the caps, and the four defaults at the top of this plan |

- Skills: `qa-check` runs the gates in `validation-gates.md` as commands, each with its pass condition. `golden-diff` regenerates the goldens, runs `golden_diff.py`, and stops if any changed cell has no defect ID in the commit. `explain-sv` traces one SV: a one-row SV file run with `-v`, how to read the log, and `support.annotate` for one breakpoint.
- `.claude/settings.json`: deny `git push` to `master` or `develop` (all spellings phiward-kit's settings cover), `--tags`, `--follow-tags`, `--mirror`, `refs/tags/*`, and `git tag -a|-s|-d`.

- [ ] **Step 1: Branch** — `git switch -c chore/phase0-harness develop`
- [ ] **Step 2: Write the files.**
- [ ] **Step 3: Check them** — Run: `wc -l AGENTS.md; ls -l .claude/skills; grep -rnE '/data1/|/scratch/|islogin' AGENTS.md CLAUDE.md .agents` — Expected: ≤ 90 lines; `.claude/skills -> ../.agents/skills`; grep prints nothing.
- [ ] **Step 4: Fresh-agent check.** Give a new subagent only: "Read AGENTS.md and the rules it points to. Here, is genePred `txStart` 0- or 1-based? Where may a new output column go? What must a commit that changes a golden contain?" Expected: 0-based until `ToOneBased`; after all existing columns, in both output files; every changed row with its defect ID. Edit the docs until it answers all three.
- [ ] **Step 5: Commit** — `git add AGENTS.md CLAUDE.md .agents .claude && git commit -m "docs: agent rules, decision records and skills"`

---

### Task 2: Commit guards and LFS hygiene

**Files:**
- Create: `.githooks/pre-commit`, `.gitleaks.toml`
- Modify: `.gitattributes`, `.gitignore` (add `.DS_Store`), `pyproject.toml` (drop `"iAnnotateSV/test/*"` from `include`)
- Delete: `iAnnotateSV/test/` (nose tests CI never ran), `iAnnotateSV/data/test/.DS_Store`
- Re-add as plain git files (out of LFS): `iAnnotateSV/data/canonicalInfo/canonical_transcripts.txt`, `canonical_transcripts_cv5.txt`, `canonical_transcripts_cv6.txt`, `iAnnotateSV/data/cosmic/CosmicConsensus_transFeb2014.tsv`, `cancer_gene_census.tsv`, `cosmic_fusion_counts.tsv` (all under 1 MB; tier-1 tests read them)

**Interfaces:**
- `.gitattributes` becomes exactly:

```
iAnnotateSV/data/references/hg19.sv.table.txt filter=lfs diff=lfs merge=lfs -text
iAnnotateSV/data/repeat_region/** filter=lfs diff=lfs merge=lfs -text
iAnnotateSV/data/database_of_genomic_variants/** filter=lfs diff=lfs merge=lfs -text
iAnnotateSV/data/UcscUniprotdomainInfo/** filter=lfs diff=lfs merge=lfs -text
```

- `.githooks/pre-commit` checks the staged diff only, as krewlyzer's does, and blocks on: (1) a staged file of 1 MB or more whose `git check-attr filter` is not `lfs`; (2) a staged file matching `\.(tsv|tsv\.gz|txt\.gz|csv|bam|bai|cram|vcf|vcf\.gz|xlsx|maf|bed|bed\.gz)$` outside `iAnnotateSV/data/`, `tests/fixtures/` and `tests/cases/`; (3) gitleaks findings in the staged diff, using `.gitleaks.toml`, and a missing gitleaks binary counts as a finding; (4) `ruff check --select E9,F63,F7,F82` errors on staged `.py` files.
- `.gitleaks.toml` extends the default rules with `P-[0-9]{7}`, `\bC-[A-Z0-9]{6}-[LNT][0-9]{3}`, MRN, date-of-birth and SSN patterns, and allowlists the two placeholders.

- [ ] **Step 1: Write the hook and config** — then `git config core.hooksPath .githooks`
- [ ] **Step 2: Check the hook** — Stage `tests/fixtures/scratch.tsv` containing `P-1234567` → `pre-commit BLOCKED`; replace it with `P-0000000` → passes; stage `scratch.tsv` at the repo root → `BLOCKED` (location). Unstage and delete the scratch files.
- [ ] **Step 3: Narrow LFS** — write `.gitattributes`; `git rm --cached` the six small files; `git add` them again.
  Run: `git lfs ls-files; git show :iAnnotateSV/data/cosmic/cancer_gene_census.tsv | head -1`
  Expected: exactly four LFS files (hg19 table, repeat, DGV, UniProt); a real header line, not `version https://git-lfs…`.
- [ ] **Step 4: Remove dead files** — `git rm -r iAnnotateSV/test iAnnotateSV/data/test/.DS_Store`; edit `pyproject.toml` and `.gitignore`.
- [ ] **Step 5: Commit** — `git commit -m "chore: commit guards; only large data in LFS; drop dead nose tests"`

---

### Task 3: Test harness, data slices and golden baseline

(Was plan 1 Task 1.)

**Files:**
- Create: `tests/conftest.py`, `tests/support.py`, `tests/test_golden.py`, `tests/test_data_path.py`
- Create: `tests/fixtures/ensembl_hg38_mini.sv.table.txt`, `tests/fixtures/golden/hg19_cv6_functional.tsv`, `hg19_cv6_annotated.tsv`, `hg19_auto_functional.tsv`, `hg19_auto_annotated.tsv`
- Create: `tests/fixtures/slices/hg19/` holding the four LFS-backed files, at their package-relative paths
- Create: `scripts/regen_golden.sh`, `scripts/make_test_slices.py`, `scripts/golden_diff.py`
- Modify: `iAnnotateSV/helper.py` (add `DataPath`), `iAnnotateSV/iAnnotateSV.py` (every default data path goes through `DataPath`), `pyproject.toml` (`pytest = "*"` in dev dependencies; `[tool.pytest.ini_options]` declares the marker `full`), `poetry.lock`

**Interfaces:**
- Produces `helper.DataPath(rel: str) -> str`. `rel` is relative to the package data folder (e.g. `references/hg19.sv.table.txt`). If `IANNOTATESV_DATA_DIR` is set and `<dir>/<rel>` exists, it returns that path; otherwise it returns `<package>/data/<rel>`. If the chosen file begins with `version https://git-lfs.github.com/spec/v1`, it raises `RuntimeError` naming the path and `git lfs pull --include "iAnnotateSV/data/<rel>"`. `main` uses it for every default (reference table, repeat, DGV, both COSMIC files, UniProt, the all-canonical list); paths given on the command line are used as given.
- Produces `scripts/make_test_slices.py --build hg19 --svs FILE... --out DIR [--check]`. It reads `chr1 pos1 chr2 pos2` by header name from each SV file, reads the full LFS files and writes the four files. All chromosome comparisons strip `chr`.
  - `references/hg19.sv.table.txt`: header plus every row that (a) overlaps `[pos − 100000, pos + 100000]` of any breakpoint on its chromosome, or (b) is among the 3 rows on that chromosome with the smallest `|txStart − pos|` or the 3 with the smallest `|pos − txEnd|`. Add every row sharing `name2` with a kept row. Keep file order.
  - `repeat_region/hg19_repeatRegion.tsv`: the original first line (the reader skips it; see spec D13), then every row with `start ≤ pos ≤ end` for some breakpoint.
  - `database_of_genomic_variants/hg19_DGv_Annotation.tsv`: header, then every row containing a breakpoint.
  - `UcscUniprotdomainInfo/hg19.uniprot.spAnnot.table.txt`: header, then every row overlapping a kept transcript's `[txStart, txEnd]`.
  - `--check`: regenerate into a temp dir, compare byte for byte with `DIR`, print the paths that differ, exit 1 on any difference.
- Produces `scripts/regen_golden.sh`. It needs the four LFS files (`DataPath` stops it otherwise). It runs the CLI on `iAnnotateSV/data/test/testData.txt` with `-c iAnnotateSV/data/canonicalInfo/canonical_transcripts_cv6.txt -ofp cv6`, and on `bigTestData.txt` without `-c` (`-ofp auto`), into a temp dir. It copies `cv6_functional.txt`, `cv6_Annotated.txt`, `auto_functional.txt` and `auto_Annotated.txt` to the four golden paths unchanged.
- Produces `scripts/golden_diff.py OLD NEW` → one TSV line per changed cell (`chr1:pos1>chr2:pos2  column  old  new`), one line per added or removed row, and one line per added or removed column (`added column  NAME`); cells of added columns are not listed. Plan 1 and 2 commits paste its output.
- Produces `tests/support.py`: `REPO`, `SLICES`, `GOLDEN`, `MINI_TABLE`, `CV6`, `TEST_DATA`, `BIG_TEST_DATA`; `RNA_V1`, `RNA_IDS`, `RNA_IDS_TX` (paths whose files plan 1 creates); `annotate(ref, chrom, pos, auto=True, **kw) -> tuple` (calls `AnnotateEachBreakpoint(chrom, pos, 0, ref, auto, **kw)`); `site(...) -> str` (element 2); `fusion(ref, chrom1, pos1, str1, chrom2, pos2, str2, **kw) -> str` (builds both Series as `processSV` does in auto mode, calls `PredictFunction.PredictFunctionForSV`); `run_cli(args: str) -> None`; `read_tsv(path) -> pd.DataFrame` (`dtype=str, keep_default_na=False`); `use_test_data(monkeypatch)` sets `IANNOTATESV_DATA_DIR=SLICES` unless `IANNOTATESV_TEST_DATA=full`.
- Produces fixture `ref_mini` in `tests/conftest.py`: `hp.ExtendPromoterRegion(hp.ReadFile(MINI_TABLE), 3000)`.

- [ ] **Step 1: Pull the four LFS files** — `git lfs pull --include "iAnnotateSV/data/references/hg19.sv.table.txt,iAnnotateSV/data/repeat_region/*,iAnnotateSV/data/database_of_genomic_variants/*,iAnnotateSV/data/UcscUniprotdomainInfo/*"`
- [ ] **Step 2: Capture the baseline on unmodified code** — write `regen_golden.sh`, then run `bash scripts/regen_golden.sh && wc -l tests/fixtures/golden/*.tsv`.
  Expected: 30 lines for both cv6 files and 133 for both auto files. If `develop` fails here on pandas 2.2.2, stop and record the traceback: fixing it becomes a task before Step 3.
- [ ] **Step 3: Build the mini Ensembl table** (EML4 `ENST00000318522` +, ALK `ENST00000389048` −, DDX11L17 `ENST00000624431` + non-coding):

```bash
git show origin/msk-target:iAnnotateSV/data/references/ensembl_hg38.sv.table.txt.gz | gzip -dc \
 | awk -F'\t' 'NR==1 || $1=="ENST00000318522" || $1=="ENST00000389048" || $1=="ENST00000624431"' \
 > tests/fixtures/ensembl_hg38_mini.sv.table.txt
wc -l tests/fixtures/ensembl_hg38_mini.sv.table.txt   # Expected: 4
```

- [ ] **Step 4: Write the failing tests**:

```python
@pytest.mark.parametrize('name,svs,canonical', [
    ('hg19_cv6', TEST_DATA, CV6), ('hg19_auto', BIG_TEST_DATA, None)])
def test_golden(name, svs, canonical, tmp_path, monkeypatch):
    use_test_data(monkeypatch)
    c = f' -c {canonical}' if canonical else ''
    run_cli(f'-r hg19 -i {svs}{c} -ofp t -o {tmp_path}')
    for kind, out in [('functional', 't_functional.txt'), ('annotated', 't_Annotated.txt')]:
        pd.testing.assert_frame_equal(read_tsv(tmp_path / out), read_tsv(GOLDEN / f'{name}_{kind}.tsv'))

def test_lfs_pointer_is_refused(tmp_path, monkeypatch):
    p = tmp_path / 'references' / 'hg19.sv.table.txt'
    p.parent.mkdir()
    p.write_text('version https://git-lfs.github.com/spec/v1\noid sha256:00\nsize 1\n')
    monkeypatch.setenv('IANNOTATESV_DATA_DIR', str(tmp_path))
    with pytest.raises(RuntimeError, match='git lfs pull --include'):
        hp.DataPath('references/hg19.sv.table.txt')
```

- [ ] **Step 5: Run them** — Run: `python -m pytest tests -q` — Expected: both fail (`DataPath` missing).
- [ ] **Step 6: Implement `DataPath`, route `main`'s defaults through it, write `make_test_slices.py` and generate the slices.**
- [ ] **Step 7: Verify on both data sets, and that `DataPath` changed nothing.**
  Run: `python -m pytest tests -q && IANNOTATESV_TEST_DATA=full python -m pytest tests/test_golden.py -q && bash scripts/regen_golden.sh && git status --porcelain tests/fixtures/golden && du -sh tests/fixtures/slices`
  Expected: 3 passed; 2 passed; no golden changes; slices well under 5 MB. If a slice is short of a row, the golden test names the column: widen the rule, regenerate, repeat.
- [ ] **Step 8: Check `golden_diff.py`** — copy a golden, change one cell, run `python scripts/golden_diff.py tests/fixtures/golden/hg19_cv6_functional.tsv /tmp/edited.tsv`. Expected: exactly one line naming that row, column, old and new value.
- [ ] **Step 9: Commit** — `git add tests scripts iAnnotateSV/helper.py iAnnotateSV/iAnnotateSV.py pyproject.toml poetry.lock && git commit -m "test: golden baseline of develop, hg19 data slices, DataPath with LFS pointer guard"`

---

### Task 3b: Code hygiene baseline

(Added 2026-12-20 at the owner's request. It comes after Task 3 so the goldens prove the output did not change, and before Task 4 so CI enforces the full rule set from its first run.)

**Files:**
- Modify: `pyproject.toml` (`[tool.ruff.lint]`), `.githooks/pre-commit` (ruff reads its rules from `pyproject.toml`), every `.py` file with a finding (`iAnnotateSV/*.py`, `setup.py`), `iAnnotateSV/iAnnotateSV.py` and `iAnnotateSV/AddExternalAnnotations.py` (the two entry points)
- Modify: `.claude/settings.json` (a PostToolUse hook that lints each edited `.py` file)
- Create: `tests/test_logging.py`

**Interfaces:**
- `pyproject.toml`: `[tool.ruff.lint] select = ["E9", "F63", "F7", "F82", "F401", "F811", "F841", "B007", "ERA001", "T201"]` and `per-file-ignores = {"docs/conf.py" = ["ERA001"]}` (Sphinx's template keeps its options as comments). The hook and CI run `ruff check` with no `--select`, so `pyproject.toml` holds the one list.
- Every module that logs: `logger = logging.getLogger(__name__)`; `logging.info`, `logging.warn` and `logging.critical` calls become `logger.info`, `logger.warning` and `logger.critical`. Logging is configured (`logging.basicConfig`, `coloredlogs.install`) only inside `iAnnotateSV.main` and `AddExternalAnnotations.main`, never at import. Importing any module adds no handler and changes no level.
- `.claude/settings.json` gains a `PostToolUse` hook for `Edit|Write` that runs `ruff check` on the edited file when it ends in `.py` and hands any finding back to Claude (exit code 2, findings on stderr), so lint drift is fixed in the edit that caused it (SDLC playbook, "hooks as build-time guardrails"). Read Claude Code's hooks documentation before writing it.
- Measured before this task (ruff 0.6.3): 54 findings outside `docs/conf.py`: 17 ERA001, 16 F841, 11 F401, 9 B007, 1 T201; 8 import-time `coloredlogs.install` calls; 6 `logging.warn`.

- [ ] **Step 1: Write the failing test**:

```python
def test_import_leaves_logging_alone():
    code = ('import logging, importlib, pkgutil, iAnnotateSV\n'
            'for m in pkgutil.iter_modules(iAnnotateSV.__path__):\n'
            '    importlib.import_module("iAnnotateSV." + m.name)\n'
            'root = logging.getLogger()\n'
            'print(len(root.handlers), root.level)')
    out = subprocess.run([sys.executable, '-c', code], capture_output=True, text=True, check=True).stdout.split()
    assert out == ['0', str(logging.WARNING)]
```

- [ ] **Step 2: Run** — Run: `python -m pytest tests/test_logging.py -q` — Expected: FAIL (an import-time `coloredlogs.install` adds a handler).
- [ ] **Step 3: Fix every finding by hand, and move logging setup to the entry points.** An unused variable whose right side has an effect keeps the call; commented-out code is deleted (git keeps it); an unused loop variable becomes `_`; the `print` becomes a logger call. Never `--unsafe-fixes`. A comment or log message that the code no longer matches is fixed; a doubtful one is listed in the report, not guessed at.
- [ ] **Step 4: Verify** — Run: `ruff check . && python -m pytest tests -q && IANNOTATESV_TEST_DATA=full python -m pytest tests/test_golden.py -q && bash scripts/regen_golden.sh && git status --porcelain tests/fixtures/golden` — Expected: ruff clean; 4 passed; 2 passed; no golden changes. Then pipe a sample `PostToolUse` JSON for a scratch `.py` file with an unused import into the hook command: expected exit 2 naming F401; for a clean file, exit 0. Delete the scratch file.
- [ ] **Step 5: Commit** — `git add pyproject.toml .githooks/pre-commit .claude/settings.json setup.py iAnnotateSV tests/test_logging.py && git commit -m "refactor: code hygiene baseline; logging configured only at entry points"`

---

### Task 4: Test budget and CI tiers

**Files:**
- Create: `scripts/test_budget.py`, `scripts/check_data.py` (mode `tree`), `.github/workflows/ci.yml`, `.github/workflows/full-assets.yml`
- Modify: `pyproject.toml` and `poetry.lock` (`pylint = "*"` in dev dependencies), `.agents/memory/decisions/2026-12-20-code-hygiene.md` (the measured duplicate baseline)
- Delete: `.github/workflows/python-package.yml` (it pulls all LFS data on every push and PR to `master`, and runs no tests)

**Interfaces:**
- Produces `scripts/test_budget.py [--junit FILE] [--report-only]`. It prints each measure next to its cap and exits 1 when one is exceeded (always 0 with `--report-only`). Measures: test functions = module-level and class-level `def test_*` in `tests/**/*.py`, found with `ast`; test lines and source lines = non-blank lines of `tests/**/*.py` and `iAnnotateSV/**/*.py`; fast-suite seconds = the `time` attribute of the junit file; file names checked against the banned pattern; duplicated lines = the `duplicates=` value of `symilar -d 4 --ignore-comments --ignore-docstrings --ignore-imports --ignore-signatures` over `iAnnotateSV/**/*.py`, capped by `MAX_DUPLICATE_LINES`, set to the count measured in Step 2 and recorded in the code-hygiene decision record.
- Produces `scripts/check_data.py tree`: for each `oid  path` in `git lfs ls-files -l`, the working file's sha256 must equal the oid. Exits 1 listing each mismatch or pointer.
- `ci.yml`: on push to `develop`/`master` and on pull requests to them.
  - Job `test`: matrix Python 3.10, 3.11, 3.12; `actions/checkout` with `lfs: false`; `pip install poetry && poetry install`; `poetry run ruff check .` (rules from `pyproject.toml`, Task 3b); `poetry run python -m pytest tests -q -m "not full" --junitxml=report.xml`; `poetry run python scripts/test_budget.py --junit report.xml`.
  - Job `secrets-scan`: gitleaks over the commits of the push or PR, with `.gitleaks.toml`. Read gitleaks' current docs before choosing between its action and its binary.
- `full-assets.yml`: on `workflow_dispatch`, and on push and pull request with `paths` `iAnnotateSV/data/**`, `tests/fixtures/slices/**`, `tests/fixtures/golden/**`, `scripts/make_test_slices.py`, `scripts/regen_golden.sh`. One job: `actions/checkout` with `lfs: true`; `python scripts/check_data.py tree`; `make_test_slices.py --build hg19 --svs iAnnotateSV/data/test/testData.txt iAnnotateSV/data/test/bigTestData.txt --out tests/fixtures/slices/hg19 --check`; `IANNOTATESV_TEST_DATA=full python -m pytest tests/test_golden.py -q`. It is not a required check; each run downloads about 220 MB of LFS after Task 5 (GitHub Free includes 10 GiB a month).

- [ ] **Step 1: Write the scripts and both workflows.**
- [ ] **Step 2: Run the budget locally** — Run: `python -m pytest tests -q --junitxml=/tmp/r.xml && python scripts/test_budget.py --junit /tmp/r.xml` — Expected: 3 test functions, test lines well under source lines, time under 60 s, duplicated lines equal to the recorded cap, exit 0.
- [ ] **Step 3: Check the secrets scan** — run the CI's gitleaks command locally on a scratch commit containing `P-1234567` (Review Focus 5). Expected: a finding. Drop the scratch commit.
- [ ] **Step 4: Commit, push the branch, open a draft PR to `develop`.** Expected: `test` and `secrets-scan` pass; `full-assets` runs (Task 3 added slices and goldens) and passes. The owner makes `test` and `secrets-scan` required checks.
- [ ] Commit message: `ci: test, secrets scan and full-assets tiers; LFS only when data changes`

---

### Task 5: Slim DGV file with a header-based reader

**Files:**
- Create: `scripts/slim_dgv.py`, `tests/fixtures/dgv_ucsc_format.tsv` (the UCSC header and 3 public rows of today's file), `tests/test_dgv.py`
- Create: `iAnnotateSV/data/README.md` (every data file: path, source, version or date if known, else "unknown", LFS or not, how it was built)
- Modify: `iAnnotateSV/AnnotateForDGv.py`, `iAnnotateSV/AddExternalAnnotations.py` (read DGV with `afd.ReadDGvFile`, not `afr.ReadRepeatFile`)
- Replace (still in LFS): `iAnnotateSV/data/database_of_genomic_variants/hg19_DGv_Annotation.tsv` with its slim form; regenerate its slice

**Interfaces:**
- Produces `AnnotateForDGv.ReadDGvFile(filename: str, verbose: bool) -> dict[str, list[tuple[int, int, str, str]]]`: chromosome with `chr` removed → `(chromStart, chromEnd, name, varType)` in file order. Columns are found by header name; the chromosome is column 0. A header without those names → columns 1, 2, 3 and 9 (today's positions) and one warning.
- `AnnotateDGv(verbose, count, sv, dgvDict)` keeps its signature, its match rule (`chromStart <= pos <= chromEnd`) and its output (`name-varType` strings).
- Produces `scripts/slim_dgv.py IN OUT`: header `chrom chromStart chromEnd name varType`, those five fields per row, input order.

- [ ] **Step 1: Write the failing test**:

```python
def test_dgv_formats_agree(tmp_path):
    slim = tmp_path / 'slim.tsv'
    subprocess.run([sys.executable, REPO / 'scripts/slim_dgv.py', DGV_UCSC, slim], check=True)
    full, small = afd.ReadDGvFile(str(DGV_UCSC), False), afd.ReadDGvFile(str(slim), False)
    assert full == small
    sv = pd.Series({'chr1': '1', 'pos1': 201285800, 'chr2': '1', 'pos2': 1})
    assert afd.AnnotateDGv(False, 0, sv, full)[0] == ['nsv467961-Gain']
```

(`DGV_UCSC` in `tests/support.py`; `nsv467961` at `1:201285711-201503732`, type `Gain`, is the first data row of today's file and goes in the fixture.)
- [ ] **Step 2: Run** — Run: `python -m pytest tests/test_dgv.py -q` — Expected: FAIL (`slim_dgv.py` missing, and `AnnotateDGv` cannot read the new dict).
- [ ] **Step 3: Implement the reader and `slim_dgv.py`; convert the LFS file; regenerate the slice; write the data README.**
  Run: `python scripts/slim_dgv.py iAnnotateSV/data/database_of_genomic_variants/hg19_DGv_Annotation.tsv /tmp/dgv.tsv && mv /tmp/dgv.tsv iAnnotateSV/data/database_of_genomic_variants/hg19_DGv_Annotation.tsv && du -h iAnnotateSV/data/database_of_genomic_variants/hg19_DGv_Annotation.tsv`. Expected: about 7.7 MB (from 74 MB).
- [ ] **Step 4: Verify the output did not change** — Run: `python -m pytest tests -q && IANNOTATESV_TEST_DATA=full python -m pytest tests/test_golden.py -q && bash scripts/regen_golden.sh && git status --porcelain tests/fixtures/golden` — Expected: all pass; no golden changes.
- [ ] **Step 5: Commit** — `git commit -m "data: slim DGV to the five columns read; header-based DGV reader"` (the message notes that `--dgvFile` still accepts full UCSC files).

---

### Task 6: Release workflow, image from the wheel, release 1.3.1

**Files:**
- Create: `.github/workflows/release.yml`, `.dockerignore`, `tests/test_check_data.py`
- Modify: `scripts/check_data.py` (add mode `dist`), `Dockerfile`, `pyproject.toml` and `iAnnotateSV/__init__.py` (`1.3.0` → `1.3.1`), `CHANGES.rst`
- Delete: `.github/workflows/python-publish.yml`, `.github/workflows/docker-publish.yml` (both check out without LFS, so 1.3.0 shipped pointer files; spec D12)

**Interfaces:**
- Produces `scripts/check_data.py dist FILE... [--max-bytes 90000000] [--lfs-list FILE]`. Each wheel (zip) or sdist (tar.gz) must be at most `--max-bytes`. No member under `iAnnotateSV/data/` may begin with the LFS pointer line. Members whose path is an LFS file (from `git lfs ls-files -l`, or `--lfs-list` in tests) must have sha256 equal to its oid. Exits 1 listing every problem.
- `release.yml`: on push of tags `*.*.*`, and `workflow_dispatch` with a boolean input `publish` (default false). Steps:
  1. `actions/checkout` with `lfs: true`; `python scripts/check_data.py tree`.
  2. Fail unless the tag equals `poetry version -s`.
  3. `pip install poetry && poetry build`; `python scripts/check_data.py dist dist/*`.
  4. Build the image with `load: true`, then smoke-test it: run the installed `iAnnotateSV.py` on `testData.txt` with cv6 into a mounted folder, and `cmp` the `_Annotated.txt` with `tests/fixtures/golden/hg19_cv6_annotated.tsv`.
  5. Only when publishing: `pypa/gh-action-pypi-publish@release/v1` with `password: ${{ secrets.PYPI_API_TOKEN }}`, then push the image to `ghcr.io/rhshah/iannotatesv:<version>` and `:latest` (login with `secrets.RS_PAT`, as today).
- `Dockerfile`, two stages:
  - stage `build`: `FROM python:3.10`, installs `gcc g++ zlib1g-dev`, `COPY dist/*.whl /dist/`, `pip wheel --wheel-dir /wheels /dist/*.whl`;
  - final stage: `FROM python:3.10-slim`, `COPY --from=build /wheels /wheels`, `pip install --no-index --find-links /wheels iAnnotateSV && rm -rf /wheels`, today's labels.
  
  `.dockerignore` excludes everything except `dist/*.whl`, so `.git` and `.git/lfs` never enter the build context and the data is in the image once.

- [ ] **Step 1: Write the failing test**:

```python
POINTER = b'version https://git-lfs.github.com/spec/v1\noid sha256:' + b'0' * 64 + b'\nsize 9\n'

@pytest.mark.parametrize('member,content,max_bytes,ok', [
    ('iAnnotateSV/data/references/hg19.sv.table.txt', POINTER, 90_000_000, False),
    ('iAnnotateSV/data/references/hg19.sv.table.txt', b'#name\ttxStart\n', 100, False),
    ('iAnnotateSV/data/references/hg19.sv.table.txt', b'#name\ttxStart\n', 90_000_000, True),
])
def test_check_data_dist(member, content, max_bytes, ok, tmp_path):
    whl = tmp_path / 'x-1.0-py3-none-any.whl'
    with zipfile.ZipFile(whl, 'w') as z:
        z.writestr(member, content)
    (tmp_path / 'lfs.txt').write_text('')
    r = subprocess.run([sys.executable, REPO / 'scripts/check_data.py', 'dist', whl,
                        '--max-bytes', str(max_bytes), '--lfs-list', tmp_path / 'lfs.txt'])
    assert (r.returncode == 0) == ok
```

- [ ] **Step 2: Run** — Expected: FAIL (no `dist` mode).
- [ ] **Step 3: Implement `dist` mode, `release.yml`, the Dockerfile and `.dockerignore`.**
- [ ] **Step 4: Dry run locally, with the full LFS data present.**
  Run: `poetry build && python scripts/check_data.py dist dist/* && ls -l dist && docker build -t iannotatesv:dryrun . && docker run --rm -v "$PWD":/repo -w /repo iannotatesv:dryrun sh -c 'python "$(python -c "import os,iAnnotateSV;print(os.path.dirname(iAnnotateSV.__file__))")/iAnnotateSV.py" -r hg19 -i iAnnotateSV/data/test/testData.txt -c iAnnotateSV/data/canonicalInfo/canonical_transcripts_cv6.txt -ofp cv6 -o /repo/out && cmp out/cv6_Annotated.txt tests/fixtures/golden/hg19_cv6_annotated.tsv'`
  Expected: check passes; the wheel is about 77 MB (estimate: 92 MB measured before Task 5, less 15.5 MB from DGV); `cmp` prints nothing. Delete `out/`.
- [ ] **Step 5: Bump to 1.3.1.** The `CHANGES.rst` entry says: the wheel and image now contain the reference data (1.3.0 shipped LFS pointer files); the DGV file holds only the five columns read; importing the package no longer configures logging; annotation output is unchanged.
- [ ] **Step 6: Run** — Run: `python -m pytest tests -q && python scripts/test_budget.py` — Expected: 8 passed (5 functions), exit 0.
- [ ] **Step 7: Commit and mark the PR ready** — stage each changed and deleted path by name (AGENTS.md: never `commit -a`), then `git commit -m "release: 1.3.1 ships its data; one release workflow; image built from the wheel"`.

After merge: `release/1.3.1` → `master`, then the owner pushes the tag `1.3.1`. With the owner's approval to download it, run `pip download iAnnotateSV==1.3.1 --no-deps` and check that the first line of `iAnnotateSV/data/references/hg19.sv.table.txt` inside the wheel is the `#name` header.
