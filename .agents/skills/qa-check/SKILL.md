---
name: qa-check
description: Run every validation gate for iAnnotateSV in order (ruff, fast tests, test budget, goldens, full-assets tier, data checks, docs sync, docs build, decision record) and report each with its pass condition. Use before reporting any change as done.
---

# qa-check

Runs the gates in `.agents/rules/validation-gates.md`. Run from the repo root, in this order. Stop at the first
failure, reproduce it, fix the cause, and start again from that gate. Report one line per gate: command, pass or
fail, and the key number.

| # | Command | Pass condition |
|---|---|---|
| 1 | `ruff check .` | no output, exit 0 |
| 2 | `python -m pytest tests -q -m "not full" --junitxml=report.xml` | all pass; no LFS needed |
| 3 | `python scripts/test_budget.py --junit report.xml` | exit 0; prints each measure next to its cap (60 s, test lines <= source lines, 40 functions, duplicated lines <= baseline, no banned file name) |
| 4 | `bash scripts/regen_golden.sh && git status --porcelain tests/fixtures/golden` | no output: goldens unchanged. If rows changed, use the `golden-diff` skill |
| 5 | `IANNOTATESV_TEST_DATA=full python -m pytest tests/test_golden.py -q` | all pass |
| 6 | `python scripts/make_test_slices.py --build hg19 --svs iAnnotateSV/data/test/testData.txt iAnnotateSV/data/test/bigTestData.txt tests/fixtures/sv_annotator/oracle.tsv --out tests/fixtures/slices/hg19 --check` | exit 0, no path printed |
| 7 | `python scripts/check_data.py tree` | exit 0: every LFS file equals its pointer |
| 8 | `python scripts/docs_sync.py --check` | exit 0 |
| 9 | `.venv-docs/bin/zensical build --strict` | exit 0 and no warning |
| 10 | `python3 scripts/decisions.py check` | exit 0: the record and the waiting list are well formed; no LFS needed |

Gates 4-7 need the four hg19 LFS files. Fetch only those, never everything:

```
git lfs pull --include "iAnnotateSV/data/references/hg19.sv.table.txt,iAnnotateSV/data/repeat_region/*,iAnnotateSV/data/database_of_genomic_variants/*,iAnnotateSV/data/UcscUniprotdomainInfo/*"
```

If you cannot pull LFS (no network, no approval), run gates 1-3 and 8-10, say that gates 4-7 were not run, and say
why. Do not report a pass for a gate you did not run. Remove `report.xml` afterwards; do not commit it.

A pass means the gates found nothing; read the diff too (what each gate cannot see is in `validation-gates.md`).

If `AGENTS.md` or `.agents/rules/` changed, also run the rules check in `.agents/evals/rules-qa.md`.

## Hygiene pass (before review round 1)

Before a change's first review round (`.agents/rules/corrections.md`):

1. List every name the diff renames, moves or removes, and `git grep` each, so that no comment, docstring, log
   message, doc or rule file still names the old one.
2. Read the diff for duplicated blocks and unused code (`code-hygiene.md`).
3. Gates 1 and 3 pass: ruff, and the test budget's duplication cap.

After round 1, `python3 scripts/decisions.py range origin/develop HEAD` passes before the next review.
