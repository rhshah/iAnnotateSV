# iAnnotateSV: rules for agents

The plan behind these rules is `docs/superpowers/specs/2026-12-03-sv-annotation-findings-and-strategy.md` (the
"spec"; its section 2 table lists the defect IDs).

## Before and after a change

1. Before any design, plan or edit (the task-start step, in the header of `.agents/decisions.md`): name the files the
   change will touch, run `python3 scripts/decisions.py applies PATH...`, and give each entry it prints a stance:
   `follows` (listed, nothing asked) or `changes` (asked of the owner before work starts, one entry at a time). Write
   the list down; the pull request body lists every applicable ID with its stance.
2. From review round 1 on, every commit also carries `Review-round: N` and `Severity:`
   (`.agents/rules/corrections.md`).

## Invariants

1. **Output rule (spec section 4).** Existing columns keep name, order and value, except where a listed defect fix
   applies. New columns go after all existing ones, in both `_functional.txt` and `_Annotated.txt`.
   Details: `output-contract.md`.
2. **Coordinates.** Input positions are 1-based. genePred `txStart`, `cdsStart` and every `exonStarts` value are
   **0-based in the file** (`txEnd`, `cdsEnd`, `exonEnds` are 1-based); `main` converts the starts with
   `helper.ToOneBased` at load (D3, fixed in 1.4.0). Repeat (`-rr`) and DGV (`-dgv`) starts are 0-based too;
   `ReadRepeatFile` and `ReadDGvFile` add 1 (D20, D21, fixed in 1.6.2). So in code every interval is 1-based closed.
   Never convert again by hand.
3. **Goldens** change only through `scripts/regen_golden.sh`. `decisions.py` fails a commit that changes one unless
   its message names every changed row with its defect ID or DEC ID (DEC-048). After a merge that brings golden
   changes from both sides, rerun it on the merged code, even with no conflict; never settle a golden conflict by
   picking a side.
4. **Security.** No patient identifiers anywhere (placeholders `P-0000000`, `C-000000-L000`). The OncoKB token is
   never logged. Details: `security.md`.
5. **Data.** Never run a full `git lfs pull`; use `git lfs pull --include <path>`. Only files of 1 MB or more go in
   LFS, listed by path in `.gitattributes`. Data never moves out of the repo (decided 2026-12-19). Every file in
   `dist/` is at most 90,000,000 bytes. Details: `data-and-lfs.md`.
6. **Tests are lean.** One test per behavior, not per input, each proved by a break only it catches; rows in tables,
   four kinds of test (DEC-031), caps (incl. duplicated lines) in `scripts/test_budget.py`. Details: `testing.md`.
7. **Git (git flow).** Branch off `develop`; PR to `develop`. Releases go `release/X.Y.Z` → `master`, hotfixes
   `hotfix/X.Y.Z` → `master`; then `master` merges back into `develop`. Never push to `master`/`develop`; never
   create tags (the owner tags releases). Stage files by name; never `git add -A` or `commit -a`. One change per
   pull request; agent files and product code apart (DEC-047). Details: `git-flow.md`.
8. **Code hygiene.** No duplicated or unused code; logging configured only at entry points; comments and messages
   kept current. Details: `code-hygiene.md`.
9. **Decisions and corrections.** One record, `.agents/decisions.md`, holds every project decision; a conflict
   between two goes to the owner. Every finding is labelled (`leak`, `user`, `rule`, `rare`) before work on it,
   except a finding that the change bends an active decision, which goes to the owner instead (DEC-042). A change
   gets three review rounds. Details: `corrections.md`.

## Commands (run from the repo root)

```
git config core.hooksPath .githooks                       # once per clone: pre-commit, commit-msg + git-lfs hook shims
python3 scripts/decisions.py applies PATH...              # task start: the decisions that govern the paths
git lfs pull --include "iAnnotateSV/data/references/hg19.sv.table.txt,iAnnotateSV/data/repeat_region/*,iAnnotateSV/data/database_of_genomic_variants/*,iAnnotateSV/data/UcscUniprotdomainInfo/*,iAnnotateSV/data/reference_sets/refseq-2026-12/hg19.sv.table.txt.gz"
python scripts/golden_diff.py OLD.tsv NEW.tsv             # one line per changed cell
python3.11 -m venv .venv-docs && .venv-docs/bin/pip install -r requirements-docs.txt   # docs env; any Python >= 3.11
```

## Verifying your work (run before reporting any task done; paste the output)

- `python -m pytest tests -q --junitxml=report.xml`: prints "N passed", nothing failed.
- `python scripts/test_budget.py --junit report.xml`: exits 0.
- `bash scripts/regen_golden.sh && git status --porcelain tests/fixtures/golden`: prints nothing, unless the commit
  fixes a listed defect or follows a decision (DEC-048).
- `ruff check .`: clean.
- `python3 scripts/decisions.py check`: exits 0.
- `python scripts/docs_sync.py --check`: exits 0. After a CLI or column change, run `--write` first.
- `.venv-docs/bin/zensical build --strict`: exits 0 with no warning, when `docs/`, `mkdocs.yml` or a docstring
  changed.

If a test or golden fails, fix the code, never the test or the golden.

## Things agents get wrong (a mistake seen twice gets added here)

- `isinstance(x, int)` rejects the `numpy.int64` that pandas returns; that is why `index_fix_py3` is not merged
  (DEC-001).
- The hg19 repeat file has no header line: its first line is a repeat. The reader skips the first line only when
  `FirstLineIsHeader` says it is a header (D13, fixed in 1.6.2).
- The repeat columns are named `repName-repClass-repFamily` but hold `repName-score-strand` (spec section 2, "kept as is").
- An LFS pointer file gets annotated as if it were data (D12); `DataPath` refuses it.
- Describe an open defect as a defect, never as intended behaviour.

## Other rule files

- `.agents/rules/docs.md`: diagrams and figures, example rows, when specs and plans are deleted
- `.agents/skills/`: `qa-check` before reporting done, `golden-diff` after a change that moves output
