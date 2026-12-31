# Security

## Branches and tags

- Agents never push to `master` or `develop`, never create or delete tags, and never push a tag: a tag push publishes
  to PyPI and GHCR. `.claude/settings.json` denies these, though a bare `git push origin <tag>` is not matched. The
  owner tags releases. GitHub rulesets back this up. `develop` takes changes only through a pull request with
  `test (3.11)` to `test (3.14)` and `secrets-scan` passing, and `master` the same from 1.7.0's release pull request;
  no login can bypass that. The `release tags` ruleset lets only repository admins create, move or delete `*.*.*`
  tags; an agent works with the owner's admin login, so for tags the deny list and this rule are the control.

## HPC (general rules only)

- Work runs as SLURM jobs whose names start with `auto-`.
- Nothing runs on a login node. The login node is for submitting jobs and reading their logs.
- Ask the operator before reading clinical files.
- Only aggregates and sanitized logs come back from HPC.
- Never delete on HPC; the operator deletes.
