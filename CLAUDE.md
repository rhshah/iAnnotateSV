@AGENTS.md

## Claude Code notes

- Use the `qa-check` skill before you report work done, and `golden-diff` after any change that moves output.
- `.claude/settings.json` denies `git push * master`, `git push * master *`, `git push *:master*`,
  `git push *refs/heads/master*`, `git push *+master*` and the same five for `develop`; `git push *--tags*`,
  `git push *--follow-tags*`, `git push *--mirror*`, `git push *refs/tags/*`, `git push * tag *`, `git -C * push*`,
  `git tag *` and `gh release create*`; and `Edit(/tests/fixtures/golden/**)`. A tag push publishes a release. Do not
  work around it; ask the owner.
- Operator-specific HPC values (accounts, folders, hosts) live in the operator's local settings
  (`~/.claude/`), never in this repo.
