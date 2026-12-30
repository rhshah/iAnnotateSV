# Code hygiene

Source: owner, 2026-12-20 (phase 0 plan, Global Constraints "Code hygiene" and Task 3b); the logging rule also
serves spec D11 (importable package). Decisions: DEC-009; DEC-044 for the checks that cannot fail.

## Rules (each with its reason)

1. **No duplicated logic.** Before writing a block, look for a helper that already does it. A second copy of a logic
   block becomes one function in the module that owns the concept (`helper.py` if it is shared). Reason (owner,
   2026-12-20): two copies drift apart, and a fix lands in only one.
2. **No unused code**: imports, variables, functions, parameters, files. Delete code rather than commenting it out;
   git keeps it. Reason (owner, 2026-12-20): dead code misleads readers and hides what is live.
3. **Logging.** Reason for the whole group: importing the package must leave the caller's logging alone (D11,
   importable package; owner, 2026-12-20).
   - Each module uses `logger = logging.getLogger(__name__)`.
   - `logging.basicConfig` and `coloredlogs.install` run only in the entry points `iAnnotateSV.main` and
     `AddExternalAnnotations.main`, never at import.
   - Use `logger.warning`, never `warn`; no `print` in package code.
   - A message names what it acted on (file, SV as `chr1:pos1>chr2:pos2`, gene) and what happened.
   - A message changes in the same commit as the behaviour it describes.
   - Never log identifiers or the OncoKB token (`security.md`).
4. **Comments and docstrings say why, or state the contract**; they do not restate the next line. They change in the
   same commit as the code they describe. A comment that contradicts the code is a bug. A TODO carries a defect ID
   or a plan task. Reason (owner, 2026-12-20): a stale comment is worse than none.
5. **Scope.** New and changed code meets these rules, and a function you change is brought up to them. Do not
   reformat untouched code in an unrelated commit; Task 3b is the one baseline sweep. Reason (owner, 2026-12-20):
   unrelated reformatting buries the real change in review and in the golden evidence.

## Enforcement

| Check | By | Code and meaning |
|---|---|---|
| ruff `[tool.ruff.lint]` in `pyproject.toml` (Task 3b), run as `ruff check .` in the hook and CI | tool | `E9` syntax errors; `F63` invalid comparisons; `F7` syntax errors in statements; `F82` undefined names; `F401` unused import; `F811` redefinition of unused name; `F841` unused local variable; `B007` unused loop variable; `ERA001` commented-out code; `T201` `print`; and checks that cannot fail (`testing.md` rule 1): `B015` a comparison whose result is unused (a missing `assert`); `B017` `pytest.raises(Exception)`; `PLR0124` a name compared with itself (not a call such as `f() == f()`); `PLR0133` two constants compared; `PLW0129` an assert on a string literal; `PT011` `pytest.raises` of a broad exception (`ValueError`, `OSError` and its aliases, `Exception`, `BaseException`) with no `match`, though not `SystemExit`; `PT017` an assert on the caught exception inside `except`, which never runs when nothing is raised |
| duplicated lines in `iAnnotateSV/**/*.py` | `scripts/test_budget.py` (symilar), capped at baseline | count of `duplicates=` on the TOTAL line of `symilar -d 4 --ignore-comments --ignore-docstrings --ignore-imports --ignore-signatures <files>`; CI fails if it rises above the cap |
| new copies under the cap, accuracy of comments and log messages, message names its subject | review (`REVIEW.md`, Hygiene pass) | no tool sees these |

- Baseline: 54 findings before Task 3b (ruff 0.6.3); `ruff check .` is clean after it.
- Duplication cap: `pylint` is a dev dependency (its `symilar` script runs only the duplicate-code check). The cap (`MAX_DUPLICATE_LINES`) is the
  measured count: 72 after Task 3b's cleanup, then 61 (phase 0 ruling R47); plan 1 (1.4.0) left it at 61; removing
  plotting in 1.5.0 lowered it to 32. Lowering
  it is free whenever a change removes duplicates; raising it needs a new entry in `.agents/decisions.md`.
