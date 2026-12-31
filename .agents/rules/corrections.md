# Corrections and review rounds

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

A `leak` or `user` finding is never parked. If the change at hand does not fix it, its own change does, next.

## Review rounds

- A round is one review pass over the finished change (a pull request): a fresh-context reviewer the agent starts, or
  the owner's review. The reviews of a design and of a plan do not count. The per-task gates of a subagent-driven plan
  run are part of building; the final whole-branch review is round 1.
- All planned work is done before round 1. After it, a commit is a labelled fix or a new request from the owner.
- Before round 1 the change passes the hygiene pass of the `qa-check` skill.
- `request` is the owner's new request. The commit body quotes the owner, and the commit does not count toward the
  cap.
- A fix for a required check that the change broke (ruff, the test budget, docs sync, a test) carries the label of the
  fix that broke it.

## Commit trailers

The trailers are the last paragraph of the commit message, one `Key: value` per line. `Decisions:` names every
active entry that governs a changed path and every entry whose text the commit changes (DEC-040). From round 1 on,
`Review-round: N` and `Severity:` (DEC-043). A commit that parks or fixes a waiting entry carries `Severity: rare`
and `Waiting: W-nnn` (DEC-042). The commit-msg hook checks them, and CI checks every commit of a pull request.

## A pushed commit that fails the check

Never rewrite pushed history. Add an empty commit (`git commit --allow-empty`) whose trailers are `Amends: <sha>` (7
characters or more) and the trailers the named commit lacks. It changes no files, and CI judges the named commit with
those trailers. It needs no `Review-round` or `Severity` of its own, even after round 1: any it carries belong to the
named commit and replace that commit's, and `range` leaves the Amends commit itself out of the round order.
