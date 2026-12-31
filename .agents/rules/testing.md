# Testing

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

## Budget (`python scripts/test_budget.py [--junit FILE]`; exit 1 when a cap is exceeded)

| Measure | Cap |
|---|---|
| fast suite (`-m "not full"`, junit `time`) | 60 s |
| non-blank lines in `tests/**/*.py` | no more than non-blank lines in `iAnnotateSV/**/*.py` |
| test functions (`def test_*` at module or class level) | 41 |
| duplicated lines in `iAnnotateSV/**/*.py` (`symilar`, see `code-hygiene.md`) | `MAX_DUPLICATE_LINES`, the baseline count kept by DEC-009; lowering is free |
| test file name matching the banned pattern | none |
