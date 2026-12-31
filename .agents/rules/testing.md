# Testing rules and budget

Sources: phase 0 plan Global Constraints, Defaults and Task 4; DEC-031, DEC-037 and DEC-044.
The budget is enforced by `scripts/test_budget.py` in CI (job `test`). The previous suite was nose tests that CI
never ran (spec section 1), so the rules below keep a small suite that runs on every change.

## Rules (each with its reason)

1. **One test per behavior, not per input.** A behavior gets one input, as a row in a table, not a new function. A
   second input for a behavior already checked is a duplicate however different its data looks, and so is running a
   table again over a variant of its inputs (with and without a header, every row twice). Prove each row: break the
   code it guards on purpose, and the row must fail where no other row does. A row no break needs is deleted; a
   behavior no row catches gets one. A row that no break can fail is a tautology; the usual forms are an expected
   value worked out by the code under test, an assert on what a mock returns, and a raise check that any error
   passes (check its message). ruff catches only the plainest: a comparison with no `assert`, a name compared with
   itself, an assert on a string, a broad raise check with no `match` (`code-hygiene.md`, DEC-044). When one
   behavior needs two inputs because the code has two paths for it, make the code one path. A pull request that adds
   or changes rows lists each behavior, its input and the break it catches. Reason: a row costs one line and cannot
   drift into its own helper code, and a second input for the same behavior adds upkeep and no protection.
2. **Only four kinds of test:** goldens; case tables; the sv_annotator oracle with its known-differences list; at most
   5 failure-mode tests per plan. Network-boundary tests are allowed in addition. Reason: each kind catches a class of
   regression the others cannot, and nothing else earns its upkeep.
3. **A new test function states, in its docstring or name, the bug only it catches.** Reason: if a row or an existing
   function catches it, the function is redundant.
4. **Test files are named by module or behaviour** (`test_golden.py`, `test_data_path.py`), never by version, task,
   round, review or plan. Banned: `(?i)(v\d|task|round|review|plan)`. Reason: a task name is dead the day the task
   merges.
5. **Mocks only at the network boundary** (for example OncoKB). Reason: a mocked internal call tests the mock.
6. **Fixtures hold only what the cases use.** Reason: unused fixture rows hide which row a case depends on and bloat
   the repo.
7. **Deleting covered tests is part of the work.** When a new test or table covers an old one, delete the old one in
   the same change. Reason: the caps below are fixed and every plan must fit.

## Budget (`python scripts/test_budget.py [--junit FILE]`; exit 1 when a cap is exceeded)

| Measure | Cap |
|---|---|
| fast suite (`-m "not full"`, junit `time`) | 60 s |
| non-blank lines in `tests/**/*.py` | no more than non-blank lines in `iAnnotateSV/**/*.py` |
| test functions (`def test_*` at module or class level) | 40 |
| duplicated lines in `iAnnotateSV/**/*.py` (`symilar`, see `code-hygiene.md`) | `MAX_DUPLICATE_LINES`, the baseline count kept by DEC-009; lowering is free |
| test file name matching the banned pattern | none |

- Raising a cap needs a new entry in `.agents/decisions.md` in the same change. When a cap is exceeded CI
  fails. `test_budget.py --report-only` prints the numbers and exits 0; CI never passes it, and it is for measuring only.
- The suite never needs LFS: the fast tier reads the slices. Tests that need the full data carry the marker `full`
  and run only in the full-assets tier (`validation-gates.md`).
- Goldens (`tests/fixtures/golden/`) are regenerated only by `scripts/regen_golden.sh`; never edit one by hand.
- A fixture or case file may hold no patient identifier (`security.md`).
