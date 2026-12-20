# Memory

This folder holds dated decisions that are **not** already stated in a rule (`.agents/rules/`), a test, or a doc
(`docs/`). One decision per file in `decisions/`, named `YYYY-MM-DD-topic.md`, with: the decision, why, what was not
taken, and where it came from (spec section, plan, owner message).

Put a decision here when a future agent could otherwise undo it: a rejected option, a default the owner confirmed, a
cap that was raised. Do not put here: how the code works (architecture rule), anything a test already proves,
operator-specific HPC values (accounts, folders, hosts: they stay in the operator's local settings), patient
identifiers, or secrets.

Raising a test-budget cap requires a new record here (`.agents/rules/testing.md`). A changed decision gets a new
record that names the one it replaces; the old file stays.
