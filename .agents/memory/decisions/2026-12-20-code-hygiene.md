# Code hygiene and staging rule

- **Date:** 2026-12-20 (owner)
- **Decision:** The rules in `.agents/rules/code-hygiene.md`: no duplicated logic; no unused or commented-out code;
  module loggers configured only in `iAnnotateSV.main` and `AddExternalAnnotations.main`, never at import; comments
  and log messages updated with the code they describe; new and changed code meets the rules and a changed function
  is brought up to them; no unrelated reformatting (Task 3b is the one baseline sweep).
- **Enforcement split:** ruff catches what a tool can see (Task 3b `[tool.ruff.lint]`, run in the hook and in CI);
  review (`REVIEW.md`, Hygiene pass) covers duplication and the accuracy of comments and messages. Duplication stays
  review-only until the owner decides on a tool, because a tool would be a new dev dependency.
- **Staging rule:** stage files by name; never `git add -A` or `commit -a`. Reason: it keeps `.venv`, scratch files,
  LFS clean-filter artifacts and data out of commits.
- **Source:** phase 0 plan Global Constraints "Code hygiene" and Task 3b.
