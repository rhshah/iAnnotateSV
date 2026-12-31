Decisions: DEC-039, DEC-040, DEC-042, DEC-043.

# Corrections, the waiting list and review rounds

How a finding (a review finding, a CI failure, an owner or user report) is handled, and what a commit message carries.
The record itself, `.agents/decisions.md`, gives its own rules in its header, with the task-start step.

## Labels

Every finding gets a label by its effect before work on it starts.

| Label | The finding | When it is fixed |
|---|---|---|
| `leak` | protected data is exposed or about to be: a patient identifier, the OncoKB token, an operator's HPC values (`security.md`). The finding never quotes the value | first, before any other work |
| `user` | a real user hits it: wrong output, a crash on valid input, a documented use that fails, a broken install or release | in the change at hand |
| `rule` | the change's own new or changed code breaks a written rule but harms no user: a duplicated block, an unused function, a comment that contradicts the code (`code-hygiene.md`, the Important list in `REVIEW.md`) | in the change, at any round; it never waits |
| `rare` | everything else: input no real file has, a module run on its own, wording, hygiene of code the change did not touch | later; it waits on the list |

The reviewer gives each finding a label (`REVIEW.md`); the agent re-grades it by effect before work.

A finding that the change bends an active decision is not labelled. It goes to the owner as a conflict, at any round,
and the change waits for the answer.

## The waiting list

- Only `rare` findings wait in `.agents/waiting.md`, one `W-nnn` entry each. The file's header gives the entry form.
- The commit that parks a finding carries `Severity: rare` and `Waiting: W-nnn` and adds the entry. The commit that
  fixes it carries the same two trailers and removes the entry.
- W-001 to W-043 came with the list's first commit, before review round 1, without `Severity:` or `Waiting:`. Every
  later entry follows the parking rule.
- The owner picks which entries to fix.
- A `leak` or `user` finding is never parked. If the change at hand does not fix it, its own change does, next.

## Decisions in commits

- A commit carries `Decisions: DEC-nnn, ...` when an active entry governs one of its paths, or when it adds, replaces
  or removes an entry. The trailer names every such entry. It means: checked against these.
- `python3 scripts/decisions.py applies PATH...` prints the entries that govern the paths. When an ID is missing, the
  commit check prints the `Decisions:` line to add.
- Trailers go in the last paragraph of the message, after the subject's paragraph, and every line of that paragraph is
  `Key: value`. Otherwise the check reads no trailer.

## Review rounds

- A round is one review pass over the finished change (a pull request): a fresh-context reviewer the agent starts, or
  the owner's review. The reviews of a design and of a plan do not count. The per-task gates of a subagent-driven plan
  run are part of building; the final whole-branch review is round 1.
- All planned work is done before round 1. After it, a commit is a labelled fix or a new request from the owner.
- Before round 1 the change passes the hygiene pass of the `qa-check` skill.
- From round 1 on, every commit carries `Review-round: N` (N counts the rounds on this pull request) and
  `Severity: leak|user|rule|rare|request`.
- `request` is the owner's new request. The commit body quotes the owner, and the commit does not count toward the
  cap.
- The cap is three rounds. From round 4 a commit is refused unless its Severity is `leak`, `user`, `rule` or
  `request`, or it only parks a `rare` finding: it carries `Severity: rare` and `Waiting: W-nnn`, adds that entry and
  changes no file but `.agents/waiting.md`.
- From round 4 a reviewer reads only the diff since the previous round.
- A fix for a required check that the change broke (ruff, the test budget, docs sync, a test) carries the label of the
  fix that broke it.

## What is checked, and where

- The commit hook (`.githooks/commit-msg`) checks one message: the `Decisions:` trailer; that a `Review-round:` comes
  with a `Severity:` and is a whole number of 1 or more; the Severity value; the `Waiting:` entries; and the cap from
  round 4. It skips merge commits.
- CI's `test` job runs `decisions.py range` on a pull request and applies the same checks to each non-merge commit the
  pull request brings that is not already on `develop`. Only `range` sees several commits: once a commit carries a
  round, every later commit carries one, and never a lower one.
- `range` also fails when the base branch gained an active decision after the branch forked that governs a file the
  branch changes. Merge the base branch in, run `applies` again and give that decision a stance in the pull request.
- Not checked: Dependabot's commits, commits older than the pull request's base, and a fork's commits (its record is
  still checked).

## A pushed commit that fails the check

Never rewrite pushed history. Add an empty commit (`git commit --allow-empty`) whose trailers are `Amends: <sha>` (7
characters or more) and the trailers the named commit lacks. It changes no files, and CI judges the named commit with
those trailers. It needs no `Review-round` or `Severity` of its own, even after round 1: any it carries belong to the
named commit and replace that commit's, and `range` leaves the Amends commit itself out of the round order.

## What the checks cannot see

- A review with no commit after it.
- A commit after round 1 that carries no `Review-round`, when no earlier commit carries one.
- A `request` the owner did not make.
- A file changed through a shell command: there is no edit-time note. The commit check still sees the change.
- A file edited in a nested worktree (`.claude/worktrees/<name>/`) while the session's folder is the main checkout:
  its path matches no glob, so there is no edit-time note. The commit hook, run in the worktree, still checks it.
- An active entry's text rewritten in place: no check compares it with the base branch's, and the commit hook does
  not ask for its ID.
- A waiting entry added or removed by a commit with no `Waiting:` trailer.
- A wrong `Severity`, or a `Review-round` lower than the real round but not lower than an earlier commit's.
- A reword-only `git commit --amend` of a commit that touches governed paths: the commit hook sees only an amend's
  newly staged changes, so it passes, and CI's `range` catches it.
- A decision the base branch gains after a pull request's last CI run: the rulesets do not require an up-to-date
  branch, so nothing reruns `range` before the merge. A local `range` sees the base branch as of the last fetch.
- Whether the task-start step named the right files, gave the right stances or asked the owner.

## Commands

```bash
python3 scripts/decisions.py applies PATH...               # the decisions that govern the paths
python3 scripts/decisions.py check                         # the record and the waiting list are well formed
python3 scripts/decisions.py range origin/develop HEAD     # this branch's commits, as CI checks them
```
