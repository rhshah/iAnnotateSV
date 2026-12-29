# One decision record, labelled corrections and a review-round cap

- **Date:** 2026-12-29
- **Status:** design, for the owner's approval
- **Scope:** iAnnotateSV only (owner: "iAnnotateSV first"). A shared harness for the owner's other projects is later,
  its own job.

## 1. Intent

The owner's note (2026-12-29) sets two groups of rules.

For corrections that pile up:

1. Label each finding before work starts: a leak of protected data, a problem a real user hits, or a rare case. Rare
   cases wait.
2. Hold to three review rounds on a change, our own and the outside reviewer's together. After that, only serious
   problems get fixed. The note's evidence: another tool had a limit of three in writing that covered only its own
   passes and that nothing counted; 11 of its last 50 changes went past three rounds. So a machine checks the limit.
3. One test for each kind of fault, with the other cases as rows in a table.

For decisions:

1. Keep one decision record in the project.
2. Add a set way to settle a conflict between two decisions, and to add or update one.
3. Have the harness make the agent read the record before the work and check against it after.

The why: corrections and review rounds grow without end unless something stops them, and decisions spread over many
files get missed or undone. A rule that is only written down is not kept; a check that fails is.

## 2. Where the project is today (bf8628c, `develop` after 1.7.0)

- **Tests (rule 3):** already in place. `.agents/rules/testing.md` rule 1, "one test per behavior, not per input"
  (owner, 2026-12-28): one input per behavior as a table row, each row proved by a deliberate break. CI enforces the
  caps (`scripts/test_budget.py`; 37 of 40 test functions used). Nothing to build.
- **Labels (rule 1):** none. Reviews grade findings Critical, Important or Minor (the superpowers skills); deferred
  minors are kept in the agent's private notes outside the repo, so no other agent or machine sees them.
- **Review rounds (rule 2):** no outside reviewer reviews pull requests here (#85 to #95 have no GitHub reviews).
  Every review is a fresh-context reviewer the agent starts, counted only in a git-ignored ledger that is deleted when
  the plan ends. Nothing a machine can count is left behind.
- **Decisions:** spread over 17 files in `.agents/memory/decisions/` (41,600 bytes; one file holds rulings R1-R50),
  the findings spec's sections 3 and 4, the reference-sets spec's sections 2, 16 and 17 (P, Q and R numbers; its R
  numbers reuse the phase 0 R numbers), the rule files, and the agent's private notes. AGENTS.md names the folder only
  in its last lines, and no hook reads it.
- **An unsettled conflict:** for a changed golden row, AGENTS.md invariant 6 requires a defect ID, while
  `.agents/rules/validation-gates.md` also accepts "or the decision it follows". Both came in the same commit (9cfeed2,
  2026-12-20), so neither is newer. Flagged twice; no way to settle it.
- **Hooks today:** `.claude/settings.json` runs ruff after each Edit or Write; `.githooks/pre-commit` checks LFS,
  file places, identifiers and secrets, and lint. There is no `commit-msg` hook. CI's `test` job runs on pushes and pull
  requests to `develop` and `master` and checks out only the latest commit; only the `secrets-scan` job fetches the
  full history (`fetch-depth: 0`).

## 3. Goals, non-goals, anti-goals

**Goals**

- One file, `.agents/decisions.md`, holds every project decision, with a fixed form a script can read.
- A written order for adding, updating and settling decisions, and a check that the record stays well formed.
- Before work: before any design, plan or edit, the agent lists the decisions that govern the files the change will
  touch, gives each a stance, and asks the owner about any the change would alter. It is also shown the list of active
  decisions at session start, and the full text of a decision when it edits a path that decision governs.
- After work: a commit that touches a governed path names the decisions it was checked against, or it is refused (by
  the commit hook, and again by CI).
- Every correction carries a label (`leak`, `user`, `rule`, `rare`); rare ones wait on a list in the repo.
- A commit in a fourth or later review round is refused unless its label is `leak` or `user`, or it is the owner's
  new request.

**Non-goals**

- A shared harness or plugin for the owner's other projects (later).
- Counting reviews by an outside reviewer: none exists here. When one is added, its reviews join the count (a new
  decision then).
- Changing the test rules (already done) or the code under `iAnnotateSV/`.
- Moving the agent's private working preferences (how it asks, Auto-fix) into the repo.

**Anti-goals** (failure even if it works)

- A check so noisy that commits routinely say "none" without looking: the trailer must name real IDs when governed
  paths are touched.
- Copying a decision's text into two places (one source per fact, `.agents/rules/docs.md`).
- A leaked value written into the waiting list, a commit or a decision while describing the leak.
- Blocking Dependabot pull requests or historical commits that predate the check.

## 4. Constraints

- Every rule in AGENTS.md and `.agents/rules/` still holds: git flow, no pushes to `develop`/`master`, files staged by
  name, no patient identifiers, the test budget, code hygiene, one source per fact, the docs gates.
- The checking script uses the Python standard library only and runs on Python 3.9 or newer: the commit hook runs
  with whatever `python3` the clone has (the owner's machine has 3.9.6).
- No new required status check: a new check name would need a ruleset change on both branches. The new CI step goes
  in the existing `test` job (on one Python leg, as the docs-sync step does).
- Test budget: at most 3 new test functions (37 of 40 used); test files named by module (`test_budget.py` bans
  `review`, `round`, `plan` and `task` in a test file name).
- Claude Code hooks: a `SessionStart` hook's output is added to the agent's context at session start and again after a
  compaction; a `PreToolUse` hook may return `additionalContext`, shown next to the tool result (Claude Code hooks
  documentation, read 2026-12-29). Other agents read AGENTS.md.

## 4a. Decisions that apply (the task-start step of 6.3, run on this change)

The files this change touches: `.agents/`, AGENTS.md, CLAUDE.md, REVIEW.md, `.claude/settings.json`, `.githooks/`,
`.github/workflows/ci.yml`, `scripts/`, `tests/`, `docs/development/`. `decisions.py applies` does not exist yet, so
this list was made by reading the 17 records.

| Decision | Stance | Why |
|---|---|---|
| `2026-12-20-test-rules-and-budget` | follows | at most 2 new test functions; no cap raised |
| `2026-12-28-one-test-per-behavior` | follows | case tables, each row proved by a break (6.7) |
| `2026-12-20-code-hygiene` | follows | new and changed code meets the hygiene rules at every round: no duplicated or unused code, and every comment, docstring, log message and doc the change makes stale is updated (the `rule` label never waits; owner, 2026-12-29). The new script meets them too: one matcher shared by `applies`, `show` and `commit-msg` |
| `2026-12-25-delete-finished-specs-and-plans` | follows | this design and its plan are deleted in the pull request that finishes them |
| `2026-12-24-ci-data-from-release-image` | follows | the new CI step needs no LFS data |
| `2026-12-20-phase0-rulings`: spec and plans first | follows | the design and the plan are committed before any code |
| `2026-12-20-phase0-rulings` R4 | follows | the new `commit-msg` hook sits in `.githooks/` beside the git-lfs shims |
| `2026-12-20-phase0-rulings` R17, R21 | follows | the new Claude Code hooks, like the ruff hook, exit 0 with no output when they cannot run; the commit hook and CI still gate |
| `2026-12-20-phase0-rulings` R45 | follows | changes to `.claude/settings.json` and CLAUDE.md that set what agents may do go to the owner; this design is that |
| `.agents/memory/README.md`: one file per decision | changes | the owner chose one file (2026-12-29) |
| AGENTS.md invariant 6 vs `validation-gates.md` | changes | the owner settled it (2026-12-29; 6.2) |

## 5. Approaches

**The record's form** (owner chose A, "One file", 2026-12-29)

- **A. One file, `.agents/decisions.md`.** Every decision is an entry with fixed fields; one script reads it for the
  session-start list, the edit-time note and the commit check. The 17 files fold in; their history stays in git.
- B. One file per decision plus a generated index file. Least churn, but two things to read, an index CI must keep
  current, and "one record" becomes a folder.
- C. A YAML data file plus a generated readable page. Easiest for scripts; hardest to read and edit by hand; the only
  rule file not in Markdown.

**Counting review rounds** (agent's call)

- **Commit trailers** (`Review-round: N`, `Severity: ...`), checked by a new `commit-msg` hook and by CI over the pull
  request's commits. In git; no GitHub posts.
- Not taken: PR labels per round. Each label is a GitHub change the owner would be asked about, and CI would trust
  whatever label is set.

**Where rare cases wait** (agent's call)

- **A file in the repo, `.agents/waiting.md`.** CI can read it.
- Not taken: one GitHub issue per case. Each is a post the owner approves, and CI would need the API to read them.

## 6. Design

### 6.1 The record

`.agents/decisions.md` opens with a short header: what belongs in it (a decision a future agent could otherwise undo:
a rejected option, a default the owner confirmed, a raised cap, a ruling that outlives its pull request), what does
not (how the code works, anything a test proves, operator HPC values, identifiers, secrets), and the rules of 6.2.
Then one entry per decision, oldest first:

```markdown
## DEC-012 One test per behavior, not per input

- **Status:** active
- **Date:** 2026-12-28 (owner)
- **Governs:** `tests/**`, `scripts/test_budget.py`, `.agents/rules/testing.md`
- **Decision:** ...
- **Why:** ...
- **Not taken:** ...
- **Source:** ...
```

- `DEC-` plus three digits, numbered in order, never reused. `DEC` avoids the letters already in use (D defects, P,
  Q and R in the reference-sets spec, R in the phase 0 rulings).
- **Status** is `active` or `replaced by DEC-nnn`. An entry that replaces others also has
  `- **Replaces:** DEC-aaa, DEC-bbb`.
- **Date** says who decided: `(owner)` for the owner's decision, `(ruling)` for an agent's ruling, which the owner may
  overturn.
- **Governs** lists repo path globs in backticks. A glob for a path that does not exist yet ends with `(planned)`.
- **Decision**, **Why** and **Source** are required; **Not taken** is required when an option was rejected.
- An entry holds one decision. A list of rulings becomes one entry per ruling that still binds future work, each with
  its own narrow Governs; rulings that only steered a finished task stay in git history and are not copied in.

### 6.2 Adding, updating, settling

- **Add:** a new entry with the next ID, in the same commit as the change it decides. Its Source names the owner's
  message (quoted) or the ruling's plan and reason.
- **Update:** an active entry's Decision is never rewritten. Write a new entry with `Replaces:`, and set the old
  entry's Status to `replaced by DEC-nnn` in the same commit. Only a typo or a broken link may be fixed in place, and
  a Governs glob may be changed in place only to follow a file that moved or was deleted; narrowing what a decision
  governs takes a new entry.
  Entries are never deleted.
- **Settle a conflict between two decisions:** the agent stops the work that depends on it (other work goes on) and
  asks the owner, quoting both entries and what each would do to the change at hand. The answer becomes a new entry
  that replaces the losing one (or both). The agent never picks a winner between two decisions.
- **A rule file, spec, plan or doc that disagrees with an active decision** is stale: the decision holds and the other
  text is fixed in the same change, citing the DEC ID. If that text is a dated owner decision newer than the entry, it
  is a conflict between two decisions and goes to the owner as above.
- **First use:** the golden-row conflict (section 2). The owner settled it on 2026-12-29: a changed golden row names
  its defect ID or the DEC ID of the decision it follows. AGENTS.md invariant 6 and `validation-gates.md` both say
  that, and the answer is an `(owner)` entry.

### 6.3 Before the work

- **Task start** (owner, 2026-12-29). The cheapest time to find a decision a change would bend is before any design
  or plan exists, so this comes first:
  1. The agent names the files the change will touch and runs `python3 scripts/decisions.py applies <path>...`, which
     prints the full text of every active entry that governs them.
  2. Each entry gets a stance. `follows`: the change keeps it; it is listed and nothing is asked. `changes`: the
     change would alter or contradict it; it goes to the owner before work starts, one at a time, quoting the entry
     and what the change would do to it. The answer becomes a new entry (6.2). Work that depends on it waits; other
     work goes on.
  3. The list is written down. A design and a plan each have a "Decisions that apply" section (ID, title, stance, one
     line on why). A change with no design names them in its first message to the owner, and only when an entry would
     change. The pull request body lists every applicable ID with its stance.
  4. No machine checks which files the agent named, whether a stance is right, or whether it asked. The edit-time note
     below and the commit check (6.4) are the backstops; the rule file says so.
- **Session start:** a `SessionStart` hook in `.claude/settings.json` runs `python3 scripts/decisions.py index` and
  prints one line per active entry: ID, title, governed globs. About 30 lines today. The text is written as plain
  statements ("Active decisions in .agents/decisions.md: ..."), not commands.
- **Edit time:** a `PreToolUse` hook on `Edit|Write|NotebookEdit` runs `python3 scripts/decisions.py show <path>`.
  When the file being edited is governed by active entries not yet shown in this session, it returns their full text as
  `additionalContext` and allows the edit. "Shown" is remembered per `session_id` and `agent_id` (a subagent has its
  own) in a small file in the system temp folder, so each entry is shown once per agent. The session-start hook clears
  that memory when it runs after a compaction, so entries are shown again once the earlier ones may be gone from
  context.
- **When a hook cannot run:** the two Claude Code hooks exit 0 with no output when `python3` or the record is
  missing, as the ruff hook does (phase 0 ruling R21); they inform, they do not gate. The `commit-msg` hook gates: like
  the pre-commit hook with a missing `ruff` or `gitleaks`, it refuses the commit when `python3` is missing.
- **Other agents:** AGENTS.md's first lines give the task-start step and say to check the change against
  `.agents/decisions.md` before committing.

### 6.4 After the work

- **Commit hook:** a new `.githooks/commit-msg` runs `python3 scripts/decisions.py commit-msg <file>`. For the staged
  paths it finds every active entry whose globs match. If any match, the message must carry a trailer naming each of
  them: `Decisions: DEC-007, DEC-012` (it means "checked against these; they still hold"). A commit that adds or
  replaces an entry also names the new and replaced IDs. It also applies the review-round rules of 6.6 to the message.
  It skips merge commits.
- **CI:** in the `test` job on Python 3.11, on pull requests only, `python scripts/decisions.py range <base> <head>`
  runs the same message checks on every non-merge commit the pull request brings that is not already on `develop`
  (`git rev-list --no-merges <head> ^origin/<base> ^origin/develop`). So a feature PR checks its own commits, a
  release or hotfix PR to `master` checks only its release or hotfix commits (the feature commits were checked in their
  own PRs), and a back-merge checks only `master`'s release commit. Each commit is judged against the record in its own
  tree, as the commit hook judged it. The `test` job's checkout gets `fetch-depth: 0` for this. CI also checks:
  - the record is well formed: IDs unique and in order with no gaps, required fields present, Status and Replaces
    agree both ways, each glob matches a tracked file unless marked `(planned)`. CI runs on the pull request merged
    into its base, so two branches that took the same new ID are caught when the second one's CI runs; it renumbers;
  - no ID present on the base branch is missing on the head (no deletions), and a Governs glob removed in place
    matches no tracked file on the head (it followed a moved or deleted file);
  - the waiting list (6.5) has no `leak` entry.
  On pushes it runs only the record checks (`python scripts/decisions.py check`).
- **Not checked:** commits by `dependabot[bot]` (Dependabot pull requests go to `master` and are replaced, never
  merged, per `git-flow.md`); commits older than the pull request's base; and the commits of a pull request from a
  fork (the head repository is not this one), which the owner and the agent review as usual (owner, 2026-12-29). A
  fork's pull request still gets the record checks.
- **Fixing a pushed commit that fails the check** (for example one made on GitHub, or in a clone without
  `core.hooksPath`): pushed history is never rewritten. A later commit carries `Amends: <sha>` and the trailers the
  named commit lacked (it may be empty, `git commit --allow-empty`); CI judges the named commit with them. Commits
  that Auto-fix pushes from this session pass through the commit hook like any other.

### 6.5 Labelling corrections

- **Labels**, given to every finding (a review finding, a CI failure, an owner or user report) before work on it
  starts:
  - `leak`: protected data exposed or about to be: a patient identifier, the OncoKB token, an operator's HPC values
    (`security.md`). Fixed first, before any other work. The finding never quotes the value.
  - `user`: a problem a real user hits: wrong output, a crash on valid input, a documented use that fails, a broken
    install or release. Fixed in the change at hand.
  - `rule` (owner, 2026-12-29): the change's own new or changed code breaks a written rule but harms no user, for
    example a duplicated block, an unused function or a comment that contradicts the code (`code-hygiene.md`, the
    Important list in REVIEW.md). Fixed in the change at any round; it never waits (owner, 2026-12-29: hygiene is
    part of the change).
  - `rare`: everything else, for example input no real file has, a module run on its own, wording, hygiene of code the
    change did not touch. Waits.
- **Not a label:** a finding that the change bends an active decision goes to the owner as a conflict (6.2), at any
  round. The change does not merge until the owner answers.
- **Where labels live:** the reviewer gives each finding a label (REVIEW.md says how, beside its passes) and the agent
  re-grades it by effect before work. A fix commit carries the label in its `Severity:` trailer (6.6).
- **The waiting list,** `.agents/waiting.md`: one entry per waiting (`rare`) finding: `W-` plus three digits, label,
  what happens, where, how found, date. The commit that puts a finding on the list carries its `Severity:` label and
  `Waiting: W-nnn` and adds the entry. An entry leaves the list only in the commit that fixes it, which carries the
  same two trailers and removes the entry. The owner picks which waiting entries to fix. The first entries are the
  open code findings now in the agent's private tracker, labelled, for the owner to check in the pull request.
- A `leak` or `user` finding that is not fixed in the change at hand is not put on the waiting list; it is fixed in
  its own change next.

### 6.6 The review-round cap

- A **review round** is one review pass over the finished change (a pull request): a fresh-context reviewer the
  agent starts, or the owner's review. The review of a design and the review of a plan do not count (owner,
  2026-12-29); each is already one round by its own process. The per-task gates inside a subagent-driven plan run are
  part of building and keep the skill's own loop limit; the final whole-branch review is round 1.
- All planned work is done before round 1. After it, a commit is a labelled fix or a new request from the owner
  (owner, 2026-12-29).
- **Hygiene before round 1.** The change is clean before the first review: ruff and the duplication cap pass, and the
  `qa-check` skill's hygiene pass over the diff finds no duplicated block and no unused code, and finds every comment,
  docstring, log message, doc and rule file that names something the change renamed, moved or removed (`git grep` for
  each such name) already updated. Most `rule` findings are then caught before a reviewer sees them.
- **From round 4 a reviewer reads only what changed since the previous round.** A `rule` finding then concerns only
  the latest fixes, so fixing hygiene cannot reopen the whole change.
- Every commit after round 1 carries `Review-round: N` (N counts rounds on this pull request) and
  `Severity: leak|user|rule|rare|request`. `request` is the owner's new request; its commit body quotes the owner's
  words, and it does not count toward the cap.
- Checked on each commit, by the hook and CI:
  - `Review-round` without `Severity` is refused;
  - `Review-round: 4` or more is refused unless `Severity` is `leak`, `user`, `rule` or `request`, or the commit only
    parks a `rare` finding (it carries `Waiting: W-nnn` and adds that entry);
  - `Severity: rare` without `Waiting: W-nnn` is refused, and in CI the named entry must be added to or removed from
    `.agents/waiting.md` in that commit. `Severity: rule` needs no waiting entry.
- A commit that fixes a required check the change itself broke (ruff, the test budget, docs sync, a test) carries the
  label of the fix that broke it, so a round-4 `leak` or `user` fix can always be made green.
- Checked across the pull request in CI: once one commit carries `Review-round`, every later non-merge commit carries
  one with N no lower than the one before. This stops a round being left unmarked after the first.
- What the checks cannot see, said in the rule file: a review the agent ran but recorded no commit for; a commit
  labelled `request` that the owner did not ask for; a file changed through a shell command rather than the Edit or
  Write tools, which skips the edit-time note (the commit check still sees it).

### 6.7 Tests and budget

- `tests/test_decisions.py`: case tables, one row per behavior, each row proved by a break (`testing.md` rule 1).
  At most two test functions: the record checks, and the commit-message checks (governed paths, review trailers,
  waiting entries). The path matching that `applies`, `show` and `commit-msg` share is tested once, as rows of the
  commit-message table. Fixtures are small inline records and messages.
- The rule file `testing.md` keeps rule 1 as it is; the owner's note adds no new test rule.

### 6.8 Migration

- The 17 files in `.agents/memory/decisions/` become entries in date order, each with Governs globs; the phase 0
  rulings become one entry per ruling that still binds (6.1). Then the folder and `.agents/memory/README.md` are
  deleted (its rules move to the record's header).
- The findings spec's section 4 decisions are already records (the 2026-12-19 files cite "spec section 4"), so they
  are not copied again: section 4 gets one line pointing to their DEC IDs. Of section 3, only item 7 (do not merge
  `feature/index_fix_py3`) still binds and becomes an entry; items 1-6 are history or describe the code and stay in the
  spec. References to "spec section 3, decision 7" become the DEC ID. The spec stays (it holds the defect table).
- The reference-sets spec is still being built (1.8.0 to 2.0.0). Its decision sections stay in it for now and the
  record gets one active entry pointing to them, with the globs those decisions govern. When the spec is deleted, its
  decisions become entries (the rule in `.agents/rules/docs.md` already says so).
- New entries for this work: the record and its rules (6.1, 6.2), the labels and waiting list (6.5), the round cap
  (6.6), each `(owner)`, quoting the note.
- Every file that cites the folder or a record by file name points to the DEC ID instead, found by `git grep` for
  the folder and for each record's file name. Today: AGENTS.md, REVIEW.md, `scripts/test_budget.py`, the rule files
  `architecture.md`, `code-hygiene.md`, `data-and-lfs.md`, `docs.md`, `output-contract.md` and `testing.md`,
  `docs/development/testing.md`, the roadmap plan, the reference-sets spec, and records citing each other.
- New rule file `.agents/rules/corrections.md` (labels, waiting list, round cap, what the checks cannot see);
  `validation-gates.md` gains the decisions check; the `qa-check` skill runs `python3 scripts/decisions.py check` and
  the hygiene pass (6.6);
  `docs/development/` gets a short page for contributors that links to the rule files instead of repeating them;
  CLAUDE.md names the two hooks. The record's header and AGENTS.md give the task-start step (6.3), and
  `git-flow.md` says the pull request body lists the applicable decisions with their stances.
- REVIEW.md, the review policy every reviewer reads: each finding carries its label (`leak`, `user`, `rule`,
  `rare`) beside its pass; the reviewer is told the round number and, from round 4, reads only the code changed since
  the previous round and reports only `leak`, `user` and `rule` findings; "anything
  that changes annotation output without a defect ID" becomes "without a defect ID or a DEC ID"; a finding that an
  active decision settles is not reported, and a change that bends a decision is a Compliance finding.
- `git config core.hooksPath .githooks` already covers the new `commit-msg` hook; CI catches a clone without it.

## 7. Calls made in this design (the owner may overturn any)

1. Trailers, not PR labels, count review rounds.
2. The waiting list is a file in the repo, not GitHub issues.
3. A review round is a pass over the whole pull request; per-task gates in a subagent run do not count.
4. A rare fix must name a waiting entry, so a rare finding always waits on the list before it is fixed, even when the
   owner asks for it in the same pull request.
5. The agent never picks between two conflicting decisions; work that depends on the conflict waits for the owner.
6. The reference-sets spec keeps its decisions until it is deleted; the record points to them meanwhile.
7. The CI check runs inside the existing `test` job, so no ruleset change is needed.
8. Dependabot commits are not checked.
9. CI checks only the commits a pull request brings that are not already on `develop`, so a release, hotfix or
   back-merge pull request does not check feature commits again (builder check).
10. Each commit is judged against the record in its own tree (builder check).
11. Parking a rare finding is a commit that adds its waiting entry; fixing one removes it (builder check).
12. A fix for a required check the change broke carries the label of the fix that broke it (builder check).
13. At task start the owner is asked only about decisions a change would alter (`changes`); the ones it keeps are
    listed without a question. A change with no design names them only when one would change.
14. A finding that a change bends an active decision is not labelled; it goes to the owner at any round (second
    builder check).
15. A pushed commit that fails the check is fixed by a later `Amends:` commit, never by rewriting pushed history
    (second builder check).
16. Only rulings that still bind become entries, one each; rulings that steered a finished task stay in git history
    (second builder check).
17. A Governs glob may follow a moved or deleted file in place; narrowing a decision's reach takes a new entry
    (second builder check).
18. The findings spec's section 4 decisions are already records and are not copied again; of its section 3, only
    item 7 becomes an entry (second builder check).
19. So that `rule` findings cannot keep a change open, the change passes a hygiene check before round 1, and from
    round 4 a reviewer reads only what changed since the previous round.

## 7a. The owner's answers to the builder checks (2026-12-29)

1. After the first review round a pull request takes labelled fixes and the owner's new requests
   (`Severity: request`, not counted toward the cap); planned work is done before round 1 (6.6).
2. Design and plan reviews do not count toward the three rounds (6.6).
3. Pull requests from forks skip the commit checks; the record checks still run (6.4).
4. A changed golden row names its defect ID or the DEC ID of the decision it follows (6.2).
5. Before work, the agent lists the decisions that apply, with a stance for each, and discusses with the owner any the
   change would alter (6.3, "Task start").
6. A finding on the change's own code that breaks a written rule but harms no user (duplicated or unused code, a
   stale comment, docstring, log message or doc) is labelled `rule` and fixed at any round; it never waits (6.5). The
   owner first chose that it waits from round 4, then asked that hygiene always hold.

## 8. Left to the builder

- The exact parser and messages of `scripts/decisions.py` (subcommands `index`, `applies`, `show`, `commit-msg`,
  `check`, `range`), within the Python 3.9 standard library.
- The Governs globs of each migrated entry, kept as narrow as the decision's reach.
- The wording of the record's header, the rule file and the contributor page, in the project's plain style.
- Where in the session's temp folder the edit-time hook remembers what it showed.
