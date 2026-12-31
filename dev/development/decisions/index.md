# Decisions and reviews

Where the project's decisions are kept, what a commit message carries, and how many review rounds a change gets.

## The record and the waiting list

- [`.agents/decisions.md`](<https://github.com/rhshah/iAnnotateSV/blob/develop/.agents/decisions.md>) holds every project decision, one entry each, with a `DEC-` ID and the paths it governs. Read the entries for your files before you change them.
- [`.agents/waiting.md`](<https://github.com/rhshah/iAnnotateSV/blob/develop/.agents/waiting.md>) holds the findings labelled `rare` that wait for a fix, one `W-` entry each.

## Commit trailers

Trailers are `Key: value` lines in the last paragraph of a commit message.

| Trailer | What it says |
| --- | --- |
| `Decisions: DEC-001, ...` | the decisions that govern the changed paths, and the entries the commit adds, replaces or removes |
| `Review-round: N` | the review round a commit answers, from round 1 on |
| `Severity: ...` | the label of a fix (`leak`, `user`, `rule`, `rare`), or `request` for a new request from the owner |
| `Waiting: W-001` | the waiting entry the commit adds or removes |
| `Amends: <sha>` | on a later empty commit (`git commit --allow-empty`), adds the trailers that a pushed commit lacks |

A change gets three review rounds. After that, only some fixes are accepted. The rule [`corrections.md`](<https://github.com/rhshah/iAnnotateSV/blob/develop/.agents/rules/corrections.md>) has the labels, the round cap and what the checks cannot see.

## Commands

```bash
python3 scripts/decisions.py applies PATH...    # the decisions that govern the paths
python3 scripts/decisions.py check              # the record and the waiting list are well formed
```

The commit hook in `.githooks/` and CI check the trailers. CI does not check the trailers of a pull request from a fork. On a pull request from this repository, CI also fails when the base branch (usually `develop`) gained a decision after the branch forked that governs a file the branch changes; merging the base branch in clears it.
