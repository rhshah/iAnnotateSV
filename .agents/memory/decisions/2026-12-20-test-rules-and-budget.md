# Test rules, budget and the four phase 0 defaults

- **Date:** 2026-12-20 (owner confirmed the four defaults)
- **Rules:** a new case is a row in a table; four kinds of test (goldens, case tables, the sv_annotator oracle with
  its known-differences list, at most 5 failure-mode tests per plan) plus network-boundary tests; a new test function
  states the bug only it catches; test files are named by module or behaviour; mocks only at the network boundary;
  fixtures hold only what the cases use; deleting covered tests is part of the work.
- **Caps** (`scripts/test_budget.py`): fast suite 60 s; non-blank test lines no more than non-blank source lines in
  `iAnnotateSV/**/*.py`; 40 test functions; no test file name matching `(?i)(v\d|task|round|review|plan)`. Raising a
  cap needs a record in this folder.
- **Defaults:**
  1. A cap exceeded: CI fails (not taken: `--report-only`, CI prints and a reviewer decides).
  2. Shared plugin for `qa-check`, review rounds and HPC rules: later, as its own job across repos; the skills live
     in this repo for now.
  3. phiward config: at phase V, when clinical SV calls are first read.
  4. Release 1.3.1 at the end of phase 0: yes. It fixes 1.3.0 (pointer files, D12) and tests the release cycle on a
     release whose output must not change.
- **Source:** phase 0 plan, "Defaults" and Global Constraints; `.agents/rules/testing.md`.
