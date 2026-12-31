# iAnnotateSV: rules for agents

iAnnotateSV is a Python CLI that annotates structural variants (SVs) from a table of two breakpoints
(`chr1 pos1 str1 chr2 pos2 str2`). For each breakpoint it names the gene, transcript and site (exon, intron, UTR,
promoter, intergenic), predicts the effect of the pair (fusion, deletion, duplication, inversion, frame), and adds
repeat, DGV, COSMIC and kinase-domain annotations. The plan behind these rules is
`docs/superpowers/specs/2026-12-03-sv-annotation-findings-and-strategy.md` (the "spec"; its section 2 table lists the defect IDs).

## Before and after a change

1. Before any design, plan or edit (the task-start step, in the header of `.agents/decisions.md`): name the files the
   change will touch, run `python3 scripts/decisions.py applies PATH...`, and give each entry it prints a stance:
   `follows` (listed, nothing asked) or `changes` (asked of the owner before work starts, one entry at a time). Write
   the list down; the pull request body lists every applicable ID with its stance.
2. A commit that touches a path an active entry governs carries `Decisions: DEC-nnn, ...`, naming each entry.
3. From review round 1 on, every commit also carries `Review-round: N` and `Severity:`
   (`.agents/rules/corrections.md`).

`.githooks/commit-msg` checks each commit's trailers; CI's `test` job checks the record and a pull request's commits.

## Layout (`iAnnotateSV/`, flat imports such as `import helper as hp`)

`iAnnotateSV.py` (CLI, `main`, `processSV`) | `AnnotateEachBreakpoint.py` (zone per transcript) |
`FindTranscript.py` (pick transcript) | `SiteDescription.py` (site text, intron number and frame) |
`FindCanonicalTranscript.py` (pick from a transcript list: `-c` or the profile's) |
`PredictFunction.py` (fusion text) | `AnnotationForKinaseDomain.py` (with a transcript list only) |
`Profile.py` (profile manifests and the MSK wording files) | `ReferenceSet.py` (reference sets: which files a run reads,
the fit check) | `AddExternalAnnotations.py` with
`AnnotateForRepeatRegion.py`, `AnnotateForDGv.py`, `AnnotateForCosmic.py` | `AnnotateFactsAndProfile.py` (appended
columns, named in `OutputColumns.py`) with `SiteFacts.py` (c. position, exon/intron, SV type), `Cytoband.py`,
`OncoKB.py` (the only network call), `MskReport.py` (MSK wording) | `helper.py` |
`IntervalIndex.py` (sorted interval lookups) | `models.py` | `data/` (reference tables, see
`.agents/rules/data-and-lfs.md`). Tests, scripts and goldens: `tests/`, `scripts/`.

## Invariants (each one has a rule file below)

1. **Output rule (spec section 4).** Existing columns keep name, order and value, except where a listed defect fix
   applies. New columns go after all existing ones, in both `_functional.txt` and `_Annotated.txt`.
   Details: `output-contract.md`.
2. **Coordinates.** Input positions are 1-based. genePred `txStart`, `cdsStart` and every `exonStarts` value are
   **0-based in the file** (`txEnd`, `cdsEnd`, `exonEnds` are 1-based); `main` converts the starts with
   `helper.ToOneBased` at load (D3, fixed in 1.4.0). Repeat (`-rr`) and DGV (`-dgv`) starts are 0-based too;
   `ReadRepeatFile` and `ReadDGvFile` add 1 (D20, D21, fixed in 1.6.2). So in code every interval is 1-based closed.
   Never convert again by hand.
   Details: `coordinates-and-sites.md`.
3. **Read strands.** `str1`/`str2` are read directions: 0 = top/plus/reference, 1 = bottom/minus
   (`docs/concepts/strands.md`). A transcript strand is `+` or `-`; do not mix the two.
4. **Canonical lists.** Where cv6 and sv_annotator's list disagree, cv6 wins until spec section 6 is decided.
5. **MSK wording** (the sv_annotator merge, 1.6.0) is copied exactly from sv_annotator `de479f1`, including its odd spacing.
6. **Goldens** change only through `scripts/regen_golden.sh`. The commit pastes `scripts/golden_diff.py` output and
   lists every changed row with its defect ID or the DEC ID of the decision it follows (DEC-041). A changed row with
   neither is a bug, not a regeneration.
   Details: `validation-gates.md`.
7. **Security.** No patient identifiers anywhere (placeholders `P-0000000`, `C-000000-L000`). The OncoKB token is
   never logged. Details: `security.md`.
8. **Data.** Never run a full `git lfs pull`; use `git lfs pull --include <path>`. Only files of 1 MB or more go in
   LFS, listed by path in `.gitattributes`. Data never moves out of the repo (decided 2026-12-19). Every file in
   `dist/` is at most 90,000,000 bytes. Details: `data-and-lfs.md`.
9. **Tests are lean.** One test per behavior, not per input, each proved by a break only it catches; rows in tables,
   four kinds of test, caps (incl. duplicated lines) in `scripts/test_budget.py`. Details: `testing.md`.
10. **Git (git flow).** Branch off `develop`; PR to `develop`. Releases go `release/X.Y.Z` → `master`, hotfixes
    `hotfix/X.Y.Z` → `master`; then `master` merges back into `develop`. Never push to `master`/`develop`; never
    create tags (the owner tags releases). Stage files by name; never `git add -A` or `commit -a`. One change per
    pull request; agent files and product code apart. Details: `git-flow.md`.
11. **Code hygiene.** No duplicated or unused code; logging configured only at entry points; comments and messages
    kept current. Details: `code-hygiene.md`.
12. **Decisions and corrections.** One record, `.agents/decisions.md`, holds every project decision; a conflict
    between two goes to the owner. Every finding is labelled (`leak`, `user`, `rule`, `rare`) before work on it, and a
    change gets three review rounds. Details: `corrections.md`.

## Commands (phase 0 end state; run from the repo root)

```
pip install poetry && poetry install                      # install (Python 3.11-3.14)
git config core.hooksPath .githooks                       # once per clone: pre-commit, commit-msg + git-lfs hook shims
python3 scripts/decisions.py applies PATH...              # task start: the decisions that govern the paths
python3 scripts/decisions.py check                        # record and waiting list well formed (CI runs it)
ruff check .                                              # lint gate (rules in pyproject.toml)
python -m pytest tests -q -m "not full"                   # fast suite, data slices, no LFS
python -m pytest tests -q --junitxml=report.xml && python scripts/test_budget.py --junit report.xml
git lfs pull --include "iAnnotateSV/data/references/hg19.sv.table.txt,iAnnotateSV/data/repeat_region/*,iAnnotateSV/data/database_of_genomic_variants/*,iAnnotateSV/data/UcscUniprotdomainInfo/*"
IANNOTATESV_TEST_DATA=full python -m pytest tests/test_golden.py -q    # needs the four LFS files
bash scripts/regen_golden.sh && git diff --stat tests/fixtures/golden  # regenerate goldens
python scripts/golden_diff.py OLD.tsv NEW.tsv             # one line per changed cell
python scripts/check_data.py tree                         # LFS files match their pointers
python scripts/docs_sync.py --write                       # after a CLI or column change
python scripts/docs_sync.py --check                       # docs sync gate (CI runs it)
python3.11 -m venv .venv-docs && .venv-docs/bin/pip install -r requirements-docs.txt   # docs env; any Python >= 3.11
.venv-docs/bin/zensical serve                             # preview the site
.venv-docs/bin/zensical build --strict                    # docs gate
```

`core.hooksPath` replaces `.git/hooks`, so `.githooks/` holds the pre-commit and commit-msg hooks and git-lfs's four
shims (post-checkout, post-commit, post-merge, pre-push). If it is not set, CI's secrets scan still catches secrets
and, on this repository's pull requests, `decisions.py range` the trailers; no CI step repeats the pre-commit hook's
size and data-file checks.

## Verifying your work (run before reporting any task done; paste the output)

- `python -m pytest tests -q --junitxml=report.xml`: prints "N passed", nothing failed.
- `python scripts/test_budget.py --junit report.xml`: exits 0.
- `bash scripts/regen_golden.sh && git status --porcelain tests/fixtures/golden`: prints nothing, unless the commit
  fixes a listed defect or follows a decision (DEC-041).
- `ruff check .`: clean.
- `python3 scripts/decisions.py check`: exits 0.
- `python scripts/docs_sync.py --check`: exits 0. After a CLI or column change, run `--write` first.
- `.venv-docs/bin/zensical build --strict`: exits 0 with no warning, when `docs/`, `mkdocs.yml` or a docstring
  changed.

If a test or golden fails, fix the code, never the test or the golden.

## Things agents get wrong (a mistake seen twice gets added here)

- genePred starts are 0-based in the file; `helper.ToOneBased` converts them once at load (a second conversion
  shifts every start again).
- `isinstance(x, int)` rejects the `numpy.int64` that pandas returns; that is why `index_fix_py3` is not merged
  (DEC-001).
- The hg19 repeat file has no header line: its first line is a repeat. The reader skips the first line only when
  `FirstLineIsHeader` says it is a header (D13, fixed in 1.6.2).
- The repeat columns are named `repName-repClass-repFamily` but hold `repName-score-strand` (spec section 2, "kept as is").
- An LFS pointer file gets annotated as if it were data (D12); `DataPath` refuses it.
- Never run a full `git lfs pull`.

## Rule files (read the one for your change)

- `.agents/rules/architecture.md`: run flow and what each step writes
- `.agents/rules/coordinates-and-sites.md`: 0/1-based starts, zones, site text, strand and frame, intergenic
- `.agents/rules/output-contract.md`: every output column by name, where new columns go
- `.agents/rules/validation-gates.md`: gate order and what each gate cannot see
- `.agents/rules/data-and-lfs.md`: data files, LFS, slices, `DataPath`, release checks
- `.agents/rules/git-flow.md`: branches, release and hotfix steps, CHANGES, the merge back into `develop`, Dependabot
- `.agents/rules/docs.md`: the docs site, one source per fact, diagrams, docs commands, when specs and plans are deleted
- `.agents/rules/corrections.md`: labels, the waiting list, review rounds, commit trailers
- `.agents/rules/testing.md`, `security.md` (identifiers, secrets, HPC), `code-hygiene.md`
- `.agents/decisions.md`: every project decision (DEC IDs); `.agents/waiting.md`: rare findings that wait;
  `.agents/skills/`: `qa-check`, `golden-diff`, `explain-sv`
