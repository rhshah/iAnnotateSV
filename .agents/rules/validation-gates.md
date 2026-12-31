# Validation gates

Order matters: each gate is cheaper than the next, and a later gate assumes the earlier ones passed. CI runs gates
1-3 (job `test`, Python 3.11-3.14) and the secrets scan on every push and pull request to `develop`/`master`,
gate 7 in the same job on Python 3.11, and gate 8 on every such pull request (`docs.yml`); gate 5 runs only when data
changes. On Python 3.11 the `test` job also runs `decisions.py check` on every push and pull request, and
`decisions.py range` on a pull request from this repository (a fork's pull request gets the record check only).
Sources: phase 0 plan Tasks 2-4, spec section 3 decision 6, section 4 "Data".

Set the hooks path once per clone: `git config core.hooksPath .githooks`. `.githooks/` holds the pre-commit and
commit-msg hooks **and** git-lfs's four shims (post-checkout, post-commit, post-merge, pre-push), because
`core.hooksPath` replaces `.git/hooks`. If the path was never set, the hooks never run; CI's `secrets-scan` catches the
same patterns, and `decisions.py range` the same trailers.

| # | Gate | Command | Pass condition | What it cannot see |
|---|---|---|---|---|
| 0 | hooks: pre-commit (staged diff) and commit-msg (message trailers) | runs on `git commit` | no staged file of 1 MB or more outside LFS; no data-type file (`tsv`, `bam`, `vcf`, ...) outside `iAnnotateSV/data/`, `tests/fixtures/`, `tests/cases/`; no gitleaks finding (a missing gitleaks binary is a finding); no ruff error; the message carries the trailers `corrections.md` asks for | files that are already committed; anything when `core.hooksPath` is unset; the order of review rounds across commits and a reword-only `git commit --amend` (CI's `decisions.py range` checks both) |
| 1 | ruff | `ruff check .` (rules in `pyproject.toml`; list in `code-hygiene.md`) | no output | logic and duplication; comment and message accuracy |
| 2 | fast tests | `python -m pytest tests -q -m "not full" --junitxml=report.xml` | all pass, no LFS download | a row the slices lack; wrong values that no golden or case row covers |
| 3 | test budget | `python scripts/test_budget.py --junit report.xml` | exit 0: fast suite <= 60 s, test lines <= source lines, <= 40 test functions, duplicated lines <= baseline, no banned file name | whether the tests are any good |
| 4 | goldens | `bash scripts/regen_golden.sh`, then `python scripts/golden_diff.py OLD NEW` | no change; or only `added column` lines, for columns `output-contract.md` lists in the same commit; or every changed cell has a defect ID or a DEC ID in the commit; no `moved column`, `removed column` or `is not at the end` line, since the output rule fixes column order | whether a change is right: it only shows that output moved; SVs not in `testData.txt` (30 lines) and `bigTestData.txt` (133 lines) |
| 5 | full-assets tier | `IANNOTATESV_TEST_DATA=full python -m pytest tests/test_golden.py -q`; `python scripts/make_test_slices.py --build hg19 --svs ... --out tests/fixtures/slices/hg19 --check` | goldens identical on full data; slices byte-identical to a fresh build | anything outside hg19 data and the slicer's `--svs` files (`testData.txt`, `bigTestData.txt`, `tests/fixtures/sv_annotator/oracle.tsv`); it is not a required check |
| 6 | data checks | `python scripts/check_data.py tree` (and `dist dist/*` at release) | every LFS file equals its pointer; every dist file <= 90,000,000 bytes, no pointer text, hashes match | whether data content is correct |
| 7 | docs sync | `python scripts/docs_sync.py --check` | exit 0 | wording that is wrong but present |
| 8 | docs build | `.venv-docs/bin/zensical build --strict` | exit 0 and no warning | a page that renders but reads wrong; a figure with wrong geometry |

Rules around the gates:

- A golden is regenerated only by `scripts/regen_golden.sh`, after unmodified code produced the old one. Never edit
  a golden by hand.
- After a merge that brings golden changes from both sides, rerun `scripts/regen_golden.sh` on the merged code,
  whether or not git reported a conflict: a clean merge can still differ from what the merged code writes. Never settle
  a conflict in `tests/fixtures/golden/` by picking a side. Then `golden_diff.py` the base branch's goldens
  (`git show <base>:<path>`; during a merge `HEAD` is this branch's side) against the result; every changed row still
  names its ID.
- A commit that changes a golden contains: the regenerated golden files, the `golden_diff.py` output pasted in the
  message, and for **every changed row its defect ID** (from the spec's section 2 table) or the DEC ID of the
  decision it follows (DEC-041). A cell with no ID means the change is a bug; fix the code, not the golden. A change
  in a functional golden repeats in the matching annotated golden; external columns change only in rows whose `gene1`
  or `gene2` changed. Added columns (only
  `added column` lines) need no defect ID: the commit lists them in `output-contract.md`. `regen_golden.sh` unsets
  `ONCOKB_TOKEN`, so the OncoKB columns of a golden are empty and its MSK wording uses the fallback list.
- Phase 0 itself must leave all four goldens byte-identical (Global Constraint: no output changes).
- Reproduce the failing gate locally before you fix it; do not skip a gate because CI is green on another one.
- The gates do not replace reading the diff. Every gate above can pass on a wrong change.
- After any change to `AGENTS.md` or `.agents/rules/`, rerun the rules check in `.agents/evals/rules-qa.md`.
