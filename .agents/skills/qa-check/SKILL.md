---
name: qa-check
description: Check a change before reporting it done, and run the hygiene pass before its first review round. Use before reporting any change as done.
---

# qa-check

Run the commands in `AGENTS.md`, "Verifying your work", and paste their output.

## Hygiene pass (before review round 1)

Before a change's first review round (`.agents/rules/corrections.md`):

1. List every name the diff renames, moves or removes, and `git grep` each, so that no comment, docstring, log
   message, doc or rule file still names the old one.
2. Read the diff for duplicated blocks and unused code (`code-hygiene.md`).
3. `ruff check .` and `python scripts/test_budget.py --junit report.xml` pass (the budget holds the duplication cap).
