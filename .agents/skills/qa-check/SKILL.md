---
name: qa-check
description: Check a change before reporting it done, and run the hygiene pass before its first review round. Use before reporting any change as done.
---

# qa-check

Run the commands in `AGENTS.md`, "Verifying your work", and paste their output. After a change to `AGENTS.md` or
`.agents/rules/`, give a fresh agent only `AGENTS.md` and the files it points to, have it answer
`.agents/evals/rules-qa.md`, and paste its answers (DEC-015).

## Hygiene pass (before review round 1)

Before a change's first review round (`.agents/rules/corrections.md`):

1. List every name the diff renames, moves or removes, and `git grep` each, so that no comment, docstring, log
   message, doc or rule file still names the old one.
2. Read the diff for duplicated blocks and unused code (`code-hygiene.md`).
3. `ruff check .` and `python scripts/test_budget.py --junit report.xml` pass (the budget holds the duplication cap).
