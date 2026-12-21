@AGENTS.md

## Claude Code notes

- Skills are in `.agents/skills/`; `.claude/skills` is a symlink to that folder. Use `qa-check` before you report
  work done, `golden-diff` after any change that moves output, `explain-sv` to trace one SV.
- `.claude/settings.json` denies pushes to `master` and `develop`, tag creation (`git tag`, `gh release create`) and
  tag pushes written with `--tags`, `--follow-tags`, `refs/tags/` or `tag`. A tag push publishes a release. Do not
  work around it; ask the owner.
- `git status` may show `iAnnotateSV/data/test/testData.txt` and `bigTestData.txt` as modified before the LFS
  narrowing lands. It is an LFS clean-filter artifact. Do not stage them.
- Operator-specific HPC values (accounts, folders, hosts) live in the operator's local settings
  (`~/.claude/`), never in this repo.
