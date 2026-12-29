# Security

Sources: phase 0 plan Global Constraints; spec section 4 "OncoKB"; roadmap Global Constraints.

## Identifiers and secrets

- **No patient identifiers anywhere in the repo**: code, tests, fixtures, goldens, docs, commit messages, logs.
  Use the placeholders `P-0000000` (patient) and `C-000000-L000` (sample/case). Real-looking ids, MRNs, dates of birth
  and SSNs are blocked by the pre-commit hook and by CI's `secrets-scan` (gitleaks with `.gitleaks.toml`, which
  allowlists only the two placeholders).
- **The OncoKB token is never logged**, never put in a URL that is logged, never committed, never echoed in an error.
  It comes from the host's environment (`ONCOKB_TOKEN`) or an explicit option, and goes only to an `https://`
  endpoint (`--oncokb-url` refuses any other). Each OncoKB query holds only the two gene names, the SV type, whether
  iAnnotateSV calls the SV a functional fusion, and the query's index in its batch (`id`, 0-99); never a position,
  a sample or patient identifier. With no token or no network the columns stay empty with one warning (spec
  section 4).
- Agents never push to `master` or `develop`, never create or delete tags, and never push a tag: a tag push publishes
  to PyPI and GHCR. `.claude/settings.json` denies these, though a bare `git push origin <tag>` is not matched. The
  owner tags releases. GitHub rulesets back this up. `develop` takes changes only through a pull request with
  `test (3.11)` to `test (3.14)` and `secrets-scan` passing, and `master` the same from 1.7.0's release pull request;
  no login can bypass that. The `release tags` ruleset lets only repository admins create, move or delete `*.*.*`
  tags; an agent works with the owner's admin login, so for tags the deny list and this rule are the control.

## HPC (general rules only)

Operator-specific values (accounts, folders, hosts, partitions) live in the operator's local settings, never in this
repo. The general rules:

- Work runs as SLURM jobs whose names start with `auto-`.
- Nothing runs on a login node. The login node is for submitting jobs and reading their logs.
- Ask the operator before reading clinical files.
- Only aggregates and sanitized logs come back from HPC.
- Never delete on HPC; the operator deletes.
