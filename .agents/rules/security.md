# Security

Sources: phase 0 plan Global Constraints; spec section 4 "OncoKB"; roadmap Global Constraints.

## Identifiers and secrets

- **No patient identifiers anywhere in the repo**: code, tests, fixtures, goldens, docs, commit messages, logs.
  Use the placeholders `P-0000000` (patient) and `C-000000-L000` (sample/case). Real-looking ids, MRNs, dates of birth
  and SSNs are blocked by the pre-commit hook and by CI's `secrets-scan` (gitleaks with `.gitleaks.toml`, which
  allowlists only the two placeholders).
- **The OncoKB token is never logged**, never put in a URL that is logged, never committed, never echoed in an error.
  It comes from the host's environment (`ONCOKB_TOKEN`) or an explicit option. OncoKB receives only gene names and
  the SV type. With no token or no network the columns stay empty with one warning (spec section 4).
- Agents never push to `master` or `develop` and never create or delete tags. `.claude/settings.json` denies these.
  The owner tags releases.

## HPC (general rules only)

Operator-specific values (accounts, folders, hosts, partitions) live in the operator's local settings, never in this
repo. The general rules:

- Work runs as SLURM jobs whose names start with `auto-`.
- Nothing runs on a login node. The login node is for submitting jobs and reading their logs.
- Ask the operator before reading clinical files.
- Only aggregates and sanitized logs come back from HPC.
- Never delete on HPC; the operator deletes.
