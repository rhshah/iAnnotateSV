# Code hygiene and staging rule

- **Date:** 2026-12-20 (owner)
- **Decision:** The rules in `.agents/rules/code-hygiene.md`: no duplicated logic; no unused or commented-out code;
  module loggers configured only in `iAnnotateSV.main` and `AddExternalAnnotations.main`, never at import; comments
  and log messages updated with the code they describe; new and changed code meets the rules and a changed function
  is brought up to them; no unrelated reformatting (Task 3b is the one baseline sweep).
- **Enforcement split:** ruff catches what a tool can see (Task 3b `[tool.ruff.lint]`, run in the hook and in CI);
  review (`REVIEW.md`, Hygiene pass) covers new copies under the cap and the accuracy of comments and messages.
- **Duplication cap (owner, 2026-12-20: "cap at baseline", rather than removing all duplicates now or review only):**
  `pylint` becomes a dev dependency; its `symilar` script runs only the duplicate-code check. `scripts/test_budget.py`
  (Task 4) measures duplicated lines in `iAnnotateSV/**/*.py` with `symilar -d 4 --ignore-comments --ignore-docstrings --ignore-imports --ignore-signatures <files>`; the count is the `duplicates=` value on the
  TOTAL line. The cap is the count Task 4 measures after Task 3b's cleanup: **`MAX_DUPLICATE_LINES` = 72** (measured 2026-12-20 with pylint 4.1.5 with the flags above over
  `iAnnotateSV/**/*.py`: `TOTAL lines=2086 duplicates=72 percent=3.45`). CI fails
  if the count rises above the cap. Lowering the cap is free and later plans lower it as they rewrite duplicated code
  (plan 1 rewrites the breakpoint code); raising it needs a decision record, like every other budget cap.
  **Lowered 2026-12-20 (phase 0, final review) to 61**: Task 5's slim DGV removed 11 duplicated lines, and the owner's
  rule is "cap at baseline", so the cap follows the baseline down (`TOTAL lines=2086` is now measured as `duplicates=61`).
  Not taken: removing every duplicate now (it would refactor core code that plan 1 rewrites again); review only.
- **Staging rule:** stage files by name; never `git add -A` or `commit -a`. Reason: it keeps `.venv`, scratch files,
  LFS clean-filter artifacts and data out of commits.
- **Source:** phase 0 plan Global Constraints "Code hygiene" and Task 3b.
