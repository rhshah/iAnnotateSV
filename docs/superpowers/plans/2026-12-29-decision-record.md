# Decision record, labelled corrections and review-round cap: implementation plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development or
> superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** One decision record that agents read before a change and that every commit is checked against, labelled
corrections with a waiting list for rare ones, and a cap of three review rounds that a machine checks.

**Architecture:** One standard-library script, `scripts/decisions.py`, reads `.agents/decisions.md` and
`.agents/waiting.md` and serves six subcommands: `index` and `show` for two Claude Code hooks, `applies` for the
task-start step, `commit-msg` for a new git hook, and `check` and `range` for CI. Every subcommand goes through one
entry parser, one path matcher and one commit checker, so the hook and CI judge a commit the same way. The 17 files in
`.agents/memory/decisions/` become entries; a rule file, REVIEW.md, AGENTS.md, CLAUDE.md, the `qa-check` skill and a
contributor page describe the process.

**Tech Stack:** Python 3.9+ standard library; pytest; bash (git hook); GitHub Actions; Claude Code hooks
(`SessionStart`, `PreToolUse`).

**Spec:** `docs/superpowers/specs/2026-12-29-decision-record-and-review-cap-design.md` (the "design"; section numbers
below are its own).

## Global Constraints

- Every rule in AGENTS.md and `.agents/rules/` holds: work on `feature/decision-record` and open the pull request to
  `develop`; never push to `develop` or `master`; never create or push a tag; stage files by name (never `git add -A`
  or `commit -a`); never `--no-verify`; no patient identifiers (placeholders `P-0000000`, `C-000000-L000`); the OncoKB
  token is never logged; no operator HPC values, machine-specific paths or private notes in a committed file.
- `scripts/decisions.py` uses the standard library only and runs on Python 3.9: `from __future__ import annotations`;
  no `match`, `zip(strict=...)`, `dataclass(slots=...)` or `itertools.pairwise`.
- No new required status check: the CI steps go in the existing `test` job with
  `if: matrix.python-version == '3.11'`.
- Tests: exactly two new test functions, both in `tests/test_decisions.py` (37 of 40 used before, 39 after); case
  tables, one row per behavior, each row proved by a break that only it catches (`.agents/rules/testing.md` rule 1).
- Hygiene: no duplicated logic and no unused code. One entry parser (`parse_entries`), one path matcher
  (`glob_match`), one commit checker (`commit_errors`) and one git reader (`git_text`) serve every subcommand.
  Comments, docstrings and messages describe the code as it is.
- The two Claude Code hooks inform and never gate: they exit 0 with no output when `python3` or the record is missing
  (phase 0 ruling R21); they never print a `permissionDecision` (left out, the normal permission flow applies); their
  text is plain statements, not commands.
- The `commit-msg` hook gates: it refuses the commit when `python3` is missing.
- Names, exactly: record `.agents/decisions.md`; waiting list `.agents/waiting.md`; rule file
  `.agents/rules/corrections.md`; trailers `Decisions:`, `Review-round:`, `Severity:`, `Waiting:`, `Amends:`; labels
  `leak`, `user`, `rule`, `rare`, and the Severity value `request` for the owner's new request; IDs `DEC-` and `W-`
  plus three digits.
- Entry form, exactly (design 6.1): heading `## DEC-nnn Title`; field lines `- **Status:**`, `- **Replaces:**`,
  `- **Date:**`, `- **Governs:**`, `- **Decision:**`, `- **Why:**`, `- **Not taken:**`, `- **Source:**`.
- `.claude/settings.json` gains exactly the two hooks of Task 3 and `CLAUDE.md` exactly the lines of Task 5. The deny
  list is not touched (phase 0 rulings R45, R49). If a tool refuses one of these edits, stop and ask the owner to
  apply it.
- No Git LFS download (the account's LFS bandwidth is used up until 2027-01-01). Nothing here needs more than the LFS
  files already checked out.

## Review Focus

Inputs the design implies that the test tables do not cover, most likely first. Each has its check in the task named.

1. A message written in an editor holds `#` comment lines, and `git commit -v` adds a scissors line and the diff. The
   trailers above them must still be read. Pinned by the `editor message` row (Task 2).
2. A staged rename or deletion of a governed file: the old path counts as touched, so `git mv docs/a.md b.md` needs
   the decisions that govern `docs/**`. Checked in Task 3's throwaway repository (paths are read with
   `--no-renames`).
3. The commit that first adds the record or the waiting list: the parent has neither file, so every entry is new and
   the commit names them all. Pinned by the `record created` row (Task 2) and met for real in Task 4.
4. A clone whose `python3` is 3.9, or that has no `python3`, or no record yet: the Claude hooks stay silent, the commit
   hook runs on 3.9 and refuses without `python3`. Checked in Task 3.
5. Pull request shapes: a release or back-merge pull request to `master` brings commits already on `develop` (not
   checked again); a Dependabot pull request (not checked; `dependabot` row, Task 2); a fork's pull request (record
   check only; the CI condition, Task 3).

## Decisions that apply

The task-start step (design 6.3), run on this change before the record existed (design 4a). The IDs are the ones
Task 4 gives.

| Decision (ID after Task 4) | Stance | Why |
|---|---|---|
| Test rules and budget (DEC-031) | follows | two new test functions; no cap raised |
| One test per behavior (DEC-037) | follows | both tests are case tables, each row proved by a break |
| Code hygiene (DEC-009) | follows | new code meets the rules at every round; one parser, matcher, checker and git reader |
| Delete finished specs and plans (DEC-035) | follows | Task 6 deletes the design and this plan |
| CI data from the release image (DEC-034) | follows | the new CI steps need no LFS data |
| Design and plan first (DEC-011) | follows | both were committed before any code |
| `.githooks/` holds the LFS shims, R4 (DEC-012) | follows | `commit-msg` goes beside them |
| Hooks exit 0 when they cannot run, R17 and R21 (DEC-016, DEC-019) | follows | the two new Claude hooks do too; the commit hook and CI gate |
| Guard changes go to the owner, R45 (DEC-027) | follows | the settings and CLAUDE.md changes are the approved design's |
| Deny entries, R49 (DEC-029) | follows | the deny list is not touched |
| Agent playbook pieces, R15 (DEC-015) | follows | REVIEW.md and the rules check grow; nothing is removed |
| Goldens only through `regen_golden.sh`, R20 (DEC-018) | follows | no golden changes |
| `.agents/memory/README.md`: one file per decision | changes | the owner chose one file (2026-12-29); DEC-039 |
| AGENTS.md invariant 6 against `validation-gates.md` | changes | the owner settled it (2026-12-29); DEC-041 |

## Files

| Path | Task | Role |
|---|---|---|
| `scripts/decisions.py` | 1, 2 | parser, checks, command line |
| `tests/test_decisions.py` | 1, 2 | `test_record_checks`, `test_commit_checks` |
| `.githooks/commit-msg`, `.claude/settings.json`, `.github/workflows/ci.yml` | 3 | the hooks and the CI steps |
| `.agents/decisions.md`, `.agents/waiting.md` | 4 | the record and the waiting list |
| `.agents/memory/` | 4 | deleted |
| the files that cite the old records (Task 4, step 5) | 4 | point to DEC IDs |
| `.agents/rules/corrections.md` | 5 | new rule file |
| AGENTS.md, CLAUDE.md, REVIEW.md, `validation-gates.md`, `git-flow.md`, the `qa-check` skill, `rules-qa.md`, `docs/development/decisions.md`, `mkdocs.yml` | 5 | the process in words |
| the design and this plan | 6 | deleted |

---

### Task 1: Read and check the record (`check`, `index`)

**Files:**
- Create: `scripts/decisions.py`
- Create: `tests/test_decisions.py`

**Interfaces:**
- Produces:
  - `ROOT` (the repository root, from the script's own path), `RECORD = '.agents/decisions.md'`,
    `WAITING = '.agents/waiting.md'`.
  - `Entry`, a frozen dataclass: `id: str` (`'DEC-012'`), `title: str`, `fields: dict[str, str]` (field name to
    value, continuation lines joined with one space), `text: str` (the entry's Markdown from its heading to the line
    before the next `## ` line, trailing blank lines removed).
  - `parse_entries(text: str, prefix: str) -> tuple[list[Entry], list[str]]`: `prefix` is `'DEC'` or `'W'`; returns
    the entries in file order and the format errors.
  - `governs(entry: Entry) -> list[tuple[str, bool]]`: the Governs globs as `(pattern, planned)`.
  - `glob_match(pattern: str, path: str) -> bool`.
  - `is_active(entry: Entry) -> bool`.
  - `record_errors(record: str, waiting: str, tracked: list[str], base_record: str = '') -> list[str]`.
  - `index_lines(record: str) -> list[str]`.
  - `git_text(*args: str) -> str`: the stdout of `git <args>` run in `ROOT`, or `''` when git exits non-zero.
  - `main(argv: list[str] | None = None) -> int`, with the subcommands `check` and `index`.

- [ ] **Step 1: Write the failing test.** Create `tests/test_decisions.py` in the style of
  `tests/test_golden_diff.py` (`sys.path.insert(0, str(REPO / 'scripts'))`, then `import decisions  # noqa: E402`).
  Three helpers, used by both tables:
  - `entry(n, *, status='active', replaces='', date='2026-12-29 (owner)', governs=('docs/a.md',), drop=(), extra='')`
    returns the Markdown of `## DEC-{n:03d} Title {n}` with `Status`, `Date`, `Governs`, `Decision`, `Why` and
    `Source` (one word each where free text), `Replaces` only when given, the fields named in `drop` left out, and
    `extra` appended as a line. `governs` items are written in backticks and joined with `, `; an item ending in
    ` (planned)` keeps that suffix outside the backticks; `governs=()` writes the field with no value.
  - `waiting_entry(n, *, label='rare', drop=())` returns `## W-{n:03d} Finding {n}` with `Label`, `What happens`,
    `Where`, `Found` and `Date`.
  - `doc(*entries)` returns `'# Header\n\nText.\n\n' + '\n'.join(entries)`.

  ```python
  @pytest.mark.parametrize('record, waiting, tracked, base, expected', [c[1:] for c in RECORD_CASES],
                           ids=[c[0] for c in RECORD_CASES])
  def test_record_checks(record, waiting, tracked, base, expected):
      errors = decisions.record_errors(record, waiting, tracked, base)
      assert (errors == []) if not expected else (len(errors) == 1 and expected in errors[0]), errors
  ```

  `RECORD_CASES`, one tuple per row: name, record, waiting, tracked, base, expected (`''` means no error). Unless the
  row says otherwise, waiting is `doc(waiting_entry(1))`, tracked is `['docs/a.md']` and base is `''`. The last
  column is the break that only this row catches; Step 4 applies it.

  | Name | Record and other inputs | Expected | Break |
  |---|---|---|---|
  | `well formed` | `doc(entry(1, status='replaced by DEC-002'), entry(2, replaces='DEC-001', governs=('docs/a.md', 'docs/new.md (planned)')))` | `''` | a `(planned)` glob must match a tracked file |
  | `repeated id` | `doc(entry(1), entry(1))` | `expected DEC-002` | drop the ID sequence check |
  | `missing field` | `doc(entry(1, drop=('Why',)))` | `DEC-001: missing Why` | drop the required-field check |
  | `unknown field` | `doc(entry(1, extra='- **Govern:** x'))` | `unknown field Govern` | accept any `**Name:**` field |
  | `bad status` | `doc(entry(1, status='done'))` | `Status must be active or replaced by DEC-nnn` | accept any Status text |
  | `status without replaces` | `doc(entry(1, status='replaced by DEC-002'), entry(2))` | `DEC-002 does not list DEC-001 in Replaces` | drop the Status-to-Replaces direction |
  | `replaces without status` | `doc(entry(1), entry(2, replaces='DEC-001'))` | `DEC-001 is not marked replaced by DEC-002` | drop the Replaces-to-Status direction |
  | `bad date` | `doc(entry(1, date='2026-12-29'))` | `Date must be YYYY-MM-DD (owner) or (ruling)` | accept a date without who decided |
  | `untracked glob` | `doc(entry(1, governs=('docs/gone.md',)))` | `docs/gone.md matches no tracked file` | drop the tracked-file check |
  | `no glob` | `doc(entry(1, governs=()))` | `Governs names no path` | accept a Governs field with no glob |
  | `stray heading` | `doc(entry(1)) + '\n## Notes\n'` | `## Notes is not an entry heading` | ignore `## ` lines that are not entries |
  | `deleted entry` | `doc(entry(1))`; base `doc(entry(1), entry(2))` | `DEC-002 is on the base branch but missing here` | drop the base-ID check |
  | `narrowed in place` | `doc(entry(1))`; base `doc(entry(1, governs=('docs/a.md', 'docs/b.md')))`; tracked `['docs/a.md', 'docs/b.md']` | `DEC-001 no longer governs docs/b.md, which still exists` | drop the removed-glob check |
  | `followed a deleted file` | as `narrowed in place`, tracked `['docs/a.md']` | `''` | flag every removed glob |
  | `parked user finding` | `doc(entry(1))`; waiting `doc(waiting_entry(1, label='user'))` | `W-001: Label must be rare` | drop the waiting label check |
  | `waiting field` | `doc(entry(1))`; waiting `doc(waiting_entry(1, drop=('Where',)))` | `W-001: missing Where` | use the DEC field list for W entries |
  | `waiting order` | `doc(entry(1))`; waiting `doc(waiting_entry(2), waiting_entry(1))` | `W-001 after W-002` | drop the W order check |

- [ ] **Step 2: Run it to see it fail.**
  Run: `python -m pytest tests/test_decisions.py -q`
  Expected: an error while collecting, `ModuleNotFoundError: No module named 'decisions'`.

- [ ] **Step 3: Write `scripts/decisions.py` with the interfaces above and the `check` and `index` subcommands.** The
  module docstring says what the record is, lists the six subcommands and says it needs only the Python 3.9
  standard library.
  - `parse_entries`: an entry heading is `^## (DEC|W)-(\d{3}) (.+)$` for the given prefix; any other line starting
    with `## ` is an error naming it. In an entry, a field line is `^- \*\*(Name):\*\* ?(.*)$`; a line starting with
    two spaces continues the field above it; other lines go into `text` only. DEC fields: `Status`, `Replaces`,
    `Date`, `Governs`, `Decision`, `Why`, `Not taken`, `Source`; all but `Replaces` and `Not taken` are required.
    W fields, all required: `Label`, `What happens`, `Where`, `Found`, `Date`.
  - `governs`: the value is a list of `` `glob` `` items separated by `, `, each optionally followed by ` (planned)`.
  - `glob_match`: matches the whole repository-relative POSIX path. A `**` path segment matches zero or more whole
    directories (so `**/` may match nothing), `*` matches any run of characters except `/`, `?` matches one character
    except `/`, and every other character is literal. One regular expression per pattern.
  - `record_errors` checks, each error starting with the ID it concerns and holding the Expected text of the row that
    tests it (the ID-sequence error reads `DEC-001: expected DEC-002`): the DEC entries' format; IDs run `DEC-001`,
    `DEC-002`, ... in file order with no gap or repeat; Status is `active` or `replaced by DEC-nnn`; Status and
    Replaces agree both ways; Date is `YYYY-MM-DD (owner)` or `YYYY-MM-DD (ruling)`; Governs names at least one glob;
    each glob not marked `(planned)` matches a path in `tracked`; the W entries' format, IDs in increasing order,
    Label `rare`. With a `base_record`: every ID in it is still present, and a glob removed in place from an entry
    present in both matches no path in `tracked`.
  - `index_lines`: an empty list when the record has no entry; otherwise the line `Active decisions in
    .agents/decisions.md, by ID, title and governed paths (python3 scripts/decisions.py applies PATH... prints the
    full text):`, then one line per active entry, for example
    `DEC-037 One test per behavior, not per input: tests/**, .agents/rules/testing.md`.
  - `check` runs `record_errors` on the working tree's record and waiting list (a missing file reads as `''`), with
    `git ls-files` as `tracked`. It prints each error to stderr as `decisions: <error>` and returns 1, or prints
    `decisions: the record and the waiting list are well formed` and returns 0.
  - `index` prints `index_lines`.

- [ ] **Step 4: Run the tests and prove each row.**
  Run: `python -m pytest tests/test_decisions.py -q`
  Expected: `17 passed`.
  Then, one row at a time, apply the row's break to `scripts/decisions.py`, rerun, see that row fail, and undo the
  break. A row that no break of its own fails is rewritten or dropped (`testing.md` rule 1).

- [ ] **Step 5: Run the two subcommands where no record exists yet.**
  Run: `python3 scripts/decisions.py check; echo $?`
  Expected: `decisions: the record and the waiting list are well formed` and `0`.
  Run: `python3 scripts/decisions.py index; echo $?`
  Expected: no output and `0`.

- [ ] **Step 6: Lint and run the suite.**
  Run: `ruff check . && python -m pytest tests -q -m "not full" --junitxml=report.xml && python scripts/test_budget.py --junit report.xml`
  Expected: ruff prints nothing; every test passes; the budget exits 0 with 38 test functions.

- [ ] **Step 7: Commit.**

  ```bash
  git add -- scripts/decisions.py tests/test_decisions.py
  git commit -m "feat: decisions.py reads and checks the decision record" -- scripts/decisions.py tests/test_decisions.py
  ```

### Task 2: Check commits (`applies`, `show`, `commit-msg`, `range`)

**Files:**
- Modify: `scripts/decisions.py`
- Modify: `tests/test_decisions.py`

**Interfaces:**
- Consumes: Task 1's `ROOT`, `RECORD`, `WAITING`, `Entry`, `parse_entries`, `governs`, `glob_match`, `is_active`,
  `record_errors`, `git_text`.
- Produces:
  - `Commit`, a frozen dataclass: `sha: str`, `author: str`, `message: str`, `paths: tuple[str, ...]`,
    `record_before: str`, `record_after: str`, `waiting_before: str`, `waiting_after: str`.
  - `parse_trailers(message: str) -> dict[str, list[str]]`: drops every line starting with `#` and everything from the
    scissors line `# ------------------------ >8 ------------------------` on; the trailers are the last paragraph,
    when it is not the first one and every line in it is `Key: value`; the values of `Decisions` and `Waiting` are
    split on commas.
  - `governing(entries: list[Entry], paths: Iterable[str]) -> list[Entry]`: the active entries with a glob,
    `(planned)` ones included, that matches one of the paths.
  - `commit_errors(commit: Commit, trailers: dict[str, list[str]] | None = None) -> list[str]`; `trailers` defaults to
    `parse_trailers(commit.message)`.
  - `range_errors(commits: list[Commit]) -> list[str]`, commits oldest first; each error starts with the commit's
    first seven sha characters.
  - Subcommands `applies PATH...`, `show`, `commit-msg FILE`, `range BASE HEAD`, and the `--hook` flag of `index`.

- [ ] **Step 1: Write the failing test.** Add to `tests/test_decisions.py`:
  - `REC = doc(entry(1, governs=('docs/**',)), entry(2, governs=('*.py',)))`.
  - `commit(message='Subject', *, paths=('docs/a.md',), before=REC, after=REC, waiting_before='', waiting_after='',
    author='A', sha='1' * 40)` returns a `decisions.Commit`.
  - `M(trailers)` returns `'Subject\n\n' + trailers`.

  ```python
  @pytest.mark.parametrize('commits, expected', [c[1:] for c in COMMIT_CASES], ids=[c[0] for c in COMMIT_CASES])
  def test_commit_checks(commits, expected):
      errors = decisions.range_errors(commits)
      assert (errors == []) if not expected else (len(errors) == 1 and expected in errors[0]), errors
  ```

  `COMMIT_CASES` rows: name, list of commits, expected. In the table `D` stands for `'Decisions: DEC-001\n'`, a row
  shows one commit unless it shows a list, and `w1`, `w2` stand for `waiting_entry(1)`, `waiting_entry(2)`.

  | Name | Commits | Expected | Break |
  |---|---|---|---|
  | `named` | `commit(M('Decisions: DEC-001'))` | `''` | require every active entry, governing or not |
  | `not named` | `commit()` | `add this trailer: Decisions: DEC-001` | drop the Decisions check |
  | `nested directories` | `commit(paths=('docs/x/y/z.md',))` | `Decisions: DEC-001` | `**` matches one directory at most |
  | `no directory` | `commit(paths=('a.md',), before=R, after=R)` with `R = doc(entry(1, governs=('**/*.md',)))` | `Decisions: DEC-001` | `**/` needs at least one directory |
  | `star stops at slash` | `commit(paths=('scripts/x.py',))` | `''` | `*` also matches `/` |
  | `literal path` | `commit(paths=('docs/a.md.orig',), before=R, after=R)` with `R = doc(entry(1))` | `''` | a glob matches a prefix of the path |
  | `replaced entry` | `commit(before=R, after=R)` with `R = doc(entry(1, status='replaced by DEC-002', governs=('docs/**',)), entry(2, replaces='DEC-001', governs=('src/**',)))` | `''` | replaced entries still govern |
  | `record created` | `commit(M('Decisions: DEC-001'), before='', after=doc(entry(1, governs=('docs/**',)), entry(2, governs=('tests/**',))))` | `DEC-002` | new IDs need not be named |
  | `entry replaced` | `commit(M('Decisions: DEC-003'), after=doc(entry(1, status='replaced by DEC-003', governs=('docs/**',)), entry(2, governs=('*.py',)), entry(3, replaces='DEC-001', governs=('docs/**',))))` | `DEC-001` | replaced IDs need not be named |
  | `unknown id` | `commit(M('Decisions: DEC-001, DEC-009'))` | `DEC-009 is not in .agents/decisions.md` | accept IDs the record lacks |
  | `editor message` | `commit('Subject\n\nDecisions: DEC-001\n# Please enter the commit message.\n#\n# ------------------------ >8 ------------------------\ndiff --git a/docs/a.md b/docs/a.md\n')` | `''` | keep `#` lines, or keep the text after the scissors line |
  | `round without severity` | `commit(M(D + 'Review-round: 2'))` | `Review-round needs a Severity` | drop the check |
  | `round not a number` | `commit(M(D + 'Review-round: two\nSeverity: user'))` | `Review-round must be a whole number` | read the round without checking it |
  | `unknown severity` | `commit(M(D + 'Review-round: 2\nSeverity: minor'))` | `Severity minor is not one of leak, user, rule, rare, request` | accept any Severity |
  | `twice` | `commit(M(D + 'Review-round: 2\nSeverity: user\nSeverity: rule'))` | `Severity appears 2 times` | take the last of two values |
  | `rare without waiting` | `commit(M(D + 'Review-round: 2\nSeverity: rare'))` | `Severity: rare needs a Waiting trailer` | drop the check |
  | `waiting entry untouched` | `commit(M(D + 'Review-round: 2\nSeverity: rare\nWaiting: W-001'), waiting_before=doc(w1), waiting_after=doc(w1))` | `W-001 is not added to or removed from .agents/waiting.md` | accept an entry the commit leaves alone |
  | `round 3 rare fix` | `commit(M(D + 'Review-round: 3\nSeverity: rare\nWaiting: W-001'), paths=('docs/a.md', '.agents/waiting.md'), waiting_before=doc(w1), waiting_after='')` | `''` | start the cap at round 3 |
  | `round 4 rare fix` | as `round 3 rare fix` with `Review-round: 4` | `round 4 takes only leak, user, rule or request fixes, or a commit that only parks a rare finding` | drop the cap |
  | `round 4 rule` | `commit(M(D + 'Review-round: 4\nSeverity: rule'))` | `''` | leave `rule` out of the labels allowed past the cap |
  | `round 4 parks` | `commit(M('Review-round: 4\nSeverity: rare\nWaiting: W-002'), paths=('.agents/waiting.md',), waiting_before=doc(w1), waiting_after=doc(w1, w2))` | `''` | drop the parking exception |
  | `round 4 parks with code` | as `round 4 parks` with `M(D + ...)` and `paths=('.agents/waiting.md', 'docs/a.md')` | `round 4 takes only` | let a parking commit change other files |
  | `amends with changes` | `[commit(M('Decisions: DEC-001')), commit(M(D + 'Amends: 1111111'), sha='2' * 40)]` | `an Amends commit changes no files` | let an Amends commit change files |
  | `amends supplies trailer` | `[commit(), commit(M('Amends: 1111111\nDecisions: DEC-001'), sha='2' * 40, paths=())]` | `''` | judge a commit without the trailers its Amends commit adds |
  | `amends outside` | `[commit(M('Amends: 9999999\nDecisions: DEC-001'), paths=())]` | `Amends 9999999 names no commit of this range` | accept an Amends for a commit outside the range |
  | `round dropped` | `[commit(M(D + 'Review-round: 2\nSeverity: user')), commit(M('Decisions: DEC-001'), sha='2' * 40)]` | `carries no Review-round after a commit at round 2` | accept a later commit with no round |
  | `round went down` | `[commit(M(D + 'Review-round: 3\nSeverity: user')), commit(M(D + 'Review-round: 2\nSeverity: user'), sha='2' * 40)]` | `Review-round 2 after round 3` | accept a lower round |
  | `dependabot` | `commit(author='dependabot[bot]')` | `''` | check Dependabot's commits |

- [ ] **Step 2: Run it to see it fail.**
  Run: `python -m pytest tests/test_decisions.py -q`
  Expected: an error while collecting, `AttributeError: module 'decisions' has no attribute 'Commit'` (the commit
  table is built when the module loads).

- [ ] **Step 3: Implement the interfaces and the four subcommands in `scripts/decisions.py`.**
  - `commit_errors`, in this order:
    1. An `Amends` trailer: return `['an Amends commit changes no files']` when `paths` is not empty, else `[]`.
    2. `Review-round`, `Severity` and `Amends` take one value each: `<Name> appears N times`. The checks below skip a
       trailer reported here.
    3. Required IDs: the entries `governing` the paths in `record_after`, the IDs in `record_after` that are not in
       `record_before`, and the IDs active in `record_before` that are no longer active in `record_after`. A named ID
       missing from `record_after` is the error `DEC-nnn is not in .agents/decisions.md`. When a required ID is not
       named, one error: `the paths and record changes of this commit need these decisions; add this trailer:
       Decisions: <every required and validly named ID, sorted, comma-separated>`.
    4. `Review-round` must be a whole number of 1 or more; `Review-round` without `Severity` is refused; `Severity` is
       one of `leak`, `user`, `rule`, `rare`, `request`.
    5. `Severity: rare` needs a `Waiting` trailer, and each W ID it names is added to or removed from the waiting
       list between `waiting_before` and `waiting_after`.
    6. From `Review-round: 4`, `Severity` must be `leak`, `user`, `rule` or `request`, unless `Severity` is `rare`,
       every `Waiting` ID is added by this commit, and `paths` is exactly `('.agents/waiting.md',)`.
  - `range_errors`: leaves out commits whose author is `dependabot[bot]`. An `Amends` value names a commit of the
    range by a sha prefix of 7 or more characters; if none matches, `Amends <value> names no commit of this range`.
    The named commit is judged with its own trailers plus the Amends commit's (list values joined; a one-value
    trailer from the Amends commit replaces the named commit's). Every commit gets `commit_errors`. Over the commits
    that carry no `Amends`, in order: once one carries a `Review-round`, each later one carries one, no lower.
  - `applies PATH...`: makes each path repository-relative (an absolute path relative to `ROOT`), prints the `text`
    of each active entry that governs one of them, separated by a blank line, or `No active decision in
    .agents/decisions.md governs these paths.` Returns 0.
  - `show`: reads the hook's JSON from stdin: `session_id`, `agent_id` (absent for the main agent), and
    `tool_input.file_path` or `tool_input.notebook_path`. When the file is inside `ROOT` and governed by active
    entries not yet shown to this agent, it prints
    `{"hookSpecificOutput": {"hookEventName": "PreToolUse", "additionalContext": "<path> is governed by these active decisions in .agents/decisions.md:\n\n<entry texts>"}}`
    and adds their IDs to the memory file
    `<tempfile.gettempdir()>/iannotatesv-decisions/<h(session_id)>-<h(agent_id or 'main')>.json`, where `h` is the
    first 16 hex characters of the string's sha256. Otherwise it prints nothing. It returns 0 and never prints a
    `permissionDecision`.
  - `index --hook`: first reads the hook's JSON from stdin; when `source` is `compact` or `clear`, it deletes
    `<h(session_id)>-*.json` in that folder, then prints as `index` does. Bad or missing JSON is ignored.
  - `commit-msg FILE`: returns 0 at once when `git rev-parse -q --verify MERGE_HEAD` succeeds (a merge commit).
    Otherwise it builds one `Commit` from the index: the message from FILE; paths from
    `git diff --cached --name-only --no-renames -z`; `record_after` and `waiting_after` from `git show :<path>`;
    `record_before` and `waiting_before` from `git show HEAD:<path>`. It prints each error of `commit_errors` to
    stderr as `decisions: <error>`, then `See .agents/rules/corrections.md.`, and returns 1; or returns 0 silently.
  - `range BASE HEAD`: the commits are
    `git rev-list --reverse --topo-order --no-merges HEAD_ARG ^BASE ^origin/develop`, where HEAD_ARG is the second
    argument. For each sha: the author from `git log -1 --format=%an`, the message from `--format=%B`, the paths from
    `git diff-tree --root --no-commit-id -r --name-only --no-renames -z <sha>`, the files from `git show <sha>:<path>`
    and `git show <sha>^:<path>`. The errors are `range_errors(commits)` plus `record_errors` on the HEAD_ARG's
    record and waiting list, with `git ls-tree -r --name-only HEAD_ARG` as tracked and BASE's record as
    `base_record`. It prints the errors (exit 1) or `decisions: checked N commits` (exit 0).

- [ ] **Step 4: Run the tests and prove each new row.**
  Run: `python -m pytest tests/test_decisions.py -q`
  Expected: `45 passed`.
  Apply each new row's break, see that row fail, and undo it. The four matcher rows (`nested directories`,
  `no directory`, `star stops at slash`, `literal path`) pass at once, because Task 1 wrote `glob_match`; their break
  is their proof.

- [ ] **Step 5: Run the subcommands by hand (still no record).**
  Run: `python3 scripts/decisions.py applies tests/test_decisions.py`
  Expected: `No active decision in .agents/decisions.md governs these paths.`
  Run: `printf '{"session_id":"s1","tool_input":{"file_path":"%s/AGENTS.md"}}' "$PWD" | python3 scripts/decisions.py show; echo $?`
  Expected: no output and `0`.
  Run: `python3 scripts/decisions.py range origin/develop HEAD`
  Expected: `decisions: checked N commits`, where N is the count from `git rev-list --count --no-merges HEAD ^origin/develop`.

- [ ] **Step 6: Lint and run the suite.**
  Run: `ruff check . && python -m pytest tests -q -m "not full" --junitxml=report.xml && python scripts/test_budget.py --junit report.xml`
  Expected: ruff prints nothing; every test passes; the budget exits 0 with 39 test functions.

- [ ] **Step 7: Commit.**

  ```bash
  git add -- scripts/decisions.py tests/test_decisions.py
  git commit -m "feat: decisions.py checks commit messages against the record and the review rounds" -- scripts/decisions.py tests/test_decisions.py
  ```

### Task 3: The hooks and the CI steps

**Files:**
- Create: `.githooks/commit-msg`
- Modify: `.claude/settings.json`
- Modify: `.github/workflows/ci.yml`

**Interfaces:**
- Consumes: the subcommands `index --hook`, `show`, `commit-msg FILE`, `check`, `range BASE HEAD` (Tasks 1, 2).

- [ ] **Step 1: Create `.githooks/commit-msg` with exactly this text, then `chmod +x .githooks/commit-msg`.**

  ```bash
  #!/usr/bin/env bash
  # Checks the commit message against .agents/decisions.md (the Decisions trailer) and the review-round rules
  # (.agents/rules/corrections.md). CI runs the same checks over a pull request with decisions.py range.
  set -euo pipefail
  if ! command -v python3 >/dev/null; then
    echo "commit-msg: python3 is needed to check the message (.agents/rules/corrections.md)" >&2
    exit 1
  fi
  exec python3 "$(git rev-parse --show-toplevel)/scripts/decisions.py" commit-msg "$1"
  ```

- [ ] **Step 2: Add the two hooks to `.claude/settings.json`, beside the existing `PostToolUse` entry.**

  ```json
  "SessionStart": [
    {
      "hooks": [
        {
          "type": "command",
          "command": "[ -f \"$CLAUDE_PROJECT_DIR/.agents/decisions.md\" ] && command -v python3 >/dev/null && python3 \"$CLAUDE_PROJECT_DIR/scripts/decisions.py\" index --hook; exit 0"
        }
      ]
    }
  ],
  "PreToolUse": [
    {
      "matcher": "Edit|Write|NotebookEdit",
      "hooks": [
        {
          "type": "command",
          "command": "[ -f \"$CLAUDE_PROJECT_DIR/.agents/decisions.md\" ] && command -v python3 >/dev/null && python3 \"$CLAUDE_PROJECT_DIR/scripts/decisions.py\" show; exit 0"
        }
      ]
    }
  ]
  ```

  Run: `python3 -m json.tool .claude/settings.json >/dev/null && echo valid`
  Expected: `valid`.

- [ ] **Step 3: Edit `.github/workflows/ci.yml`, job `test`.** The checkout gets `fetch-depth: 0` with the comment
  `# Full history: decisions.py range reads every commit the pull request brings.` After `actions/setup-python`, add:

  ```yaml
      - name: Decision record and waiting list
        if: matrix.python-version == '3.11'
        run: python scripts/decisions.py check
      - name: Commit messages (decisions and review rounds)
        # A fork's pull request skips it; the record check above still runs.
        if: >-
          matrix.python-version == '3.11' && github.event_name == 'pull_request' &&
          github.event.pull_request.head.repo.full_name == github.repository
        env:
          BASE_REF: ${{ github.base_ref }}
          HEAD_SHA: ${{ github.event.pull_request.head.sha }}
        run: python scripts/decisions.py range "origin/$BASE_REF" "$HEAD_SHA"
  ```

  Run: `.venv-docs/bin/python -c "import yaml; yaml.safe_load(open('.github/workflows/ci.yml')); print('valid')"`
  Expected: `valid`.

- [ ] **Step 4: Check the commit hook in a throwaway repository.** Copy `scripts/decisions.py` and
  `.githooks/commit-msg` into a new repository from `mktemp -d`, set `core.hooksPath .githooks`, and write a record
  with one entry, `DEC-001`, that governs `docs/**`. Then:

  | Action | Expected |
  |---|---|
  | add `docs/a.md` and the record; commit with `-m init -m "Decisions: DEC-001"` | accepted |
  | change `docs/a.md`; commit with `-m change` | refused: the error ends with `Decisions: DEC-001` and the line `See .agents/rules/corrections.md.` |
  | `git mv docs/a.md b.md`; commit with `-m move` | refused, naming `DEC-001` (the old path is governed) |
  | the same with `-m move -m "Decisions: DEC-001"` | accepted |
  | merge, with `--no-ff` and `-m merge`, a side branch whose one commit changed `docs/c.md` (with the trailer) | accepted: the merge commit names no decision, and the hook skips a merge |
  | `git commit --allow-empty -m e` with PATH set to a folder holding only links to `git` and `bash` | refused: `commit-msg: python3 is needed ...` |
  | the first row again, in a second throwaway repository, with `PATH=/usr/bin:$PATH` (`/usr/bin/python3` is Python 3.9 on the owner's Mac) | accepted; if this machine has no Python 3.9, write that in the ledger |

- [ ] **Step 5: Check the Claude hook commands while no record exists.** Run each `command` from Step 2 with
  `CLAUDE_PROJECT_DIR="$PWD" bash -c '<command>'`, feeding `{"session_id":"s1","source":"startup"}` and
  `{"session_id":"s1","tool_input":{"file_path":"<repo>/AGENTS.md"}}`.
  Expected: no output and exit status 0 for both. (Task 4 checks them with the record.)

- [ ] **Step 6: Lint and run the suite** as in Task 2, Step 6. Expected: the same.

- [ ] **Step 7: Commit.** From here the new hook checks every commit (this worktree sets `core.hooksPath`); with no
  record yet it applies only the review-round rules.

  ```bash
  git add -- .githooks/commit-msg .claude/settings.json .github/workflows/ci.yml
  git commit -m "feat: commit-msg hook, decision hooks for Claude Code and CI decision checks" -- .githooks/commit-msg .claude/settings.json .github/workflows/ci.yml
  ```

### Task 4: The record, the waiting list and the move of the 17 files

**Files:**
- Create: `.agents/decisions.md`, `.agents/waiting.md`
- Delete: `.agents/memory/README.md`, `.agents/memory/decisions/` (17 files)
- Modify: the files listed in Step 5, and the findings spec (Step 6)

**Interfaces:**
- Consumes: `python3 scripts/decisions.py check`, `index`, `applies`, `show`, `range` (Tasks 1-3).
- Produces: the DEC IDs below. Tasks 5 and 6 and every later commit cite them.

- [ ] **Step 1: Write the record's header.** It uses no `## ` line (every `## ` line is an entry heading). It says,
  in the project's plain style:
  - what the record is: every project decision, one entry each, `DEC-` plus three digits in order, never reused;
  - what belongs (a decision a future agent could otherwise undo: a rejected option, a default the owner confirmed, a
    raised test-budget cap, a ruling that outlives its pull request) and what does not (how the code works, anything a
    test proves, operator HPC values, identifiers, secrets);
  - the entry form (design 6.1): the fields, Status values, `(owner)` or `(ruling)` after the date, Governs globs with
    `**`, `*` and `(planned)`;
  - the rules of design 6.2: add in the same commit as the change; update by a new entry with Replaces and the old
    entry's Status set in the same commit; only a typo, a broken link, or a glob that follows a moved or deleted file
    is fixed in place; an entry not yet on `develop` may still be edited in its own pull request; entries are never
    deleted; a conflict between two decisions goes to the owner with both entries quoted, the dependent work waits, and
    the answer becomes a new entry (the agent never picks); a rule file, spec, plan or doc that disagrees with an
    active entry is fixed in the same change, citing the ID; raising a test-budget cap takes a new entry;
  - the task-start step (design 6.3, steps 1-3) and the commands `python3 scripts/decisions.py applies PATH...` and
    `check`, with a pointer to `.agents/rules/corrections.md` for the trailers.

- [ ] **Step 2: Write the entries, oldest first, with these IDs, dates and globs.** For a migrated entry, take the
  Decision, the Why (or Reason) and the Not taken text from the source, trimmed to what still binds; turn every
  mention of another record into its DEC ID; replace numbers that a file holds (for example the duplication cap,
  which is `MAX_DUPLICATE_LINES` in `scripts/test_budget.py`) with a pointer to that file. Source names the old file
  (`.agents/memory/decisions/<file>`, in git history) and the source it cited. A ruling's Decision is the ruling, its
  Why the ruling's reason, and its Source `phase 0 ruling Rnn (2026-12-20-phase0-rulings.md, in git history)`.

  | ID | Title | Date | Governs | Source |
  |---|---|---|---|---|
  | DEC-001 | Do not merge `feature/index_fix_py3` | 2026-12-03 (owner) | `iAnnotateSV/AnnotationForKinaseDomain.py` | findings spec section 3, item 7, and section 1 |
  | DEC-002 | Annotations borrowed from other annotators | 2026-12-19 (owner) | `iAnnotateSV/AnnotateForDGv.py`, roadmap plan | `2026-12-19-borrowed-annotations.md` |
  | DEC-003 | COSMIC 2014 files kept | 2026-12-19 (owner) | `iAnnotateSV/data/cosmic/**`, `iAnnotateSV/AnnotateForCosmic.py` | `2026-12-19-cosmic-2014-files-kept.md` |
  | DEC-004 | Data stays in the repository, in Git LFS | 2026-12-19 (owner) | `.gitattributes`, `iAnnotateSV/data/**`, `Dockerfile`, `scripts/check_data.py` | `2026-12-19-data-in-repo-lfs.md` |
  | DEC-005 | MSK profile on by default | 2026-12-19 (owner) | `iAnnotateSV/Profile.py`, `iAnnotateSV/MskReport.py`, `iAnnotateSV/data/profiles/**` | `2026-12-19-msk-profile-default-on.md` |
  | DEC-006 | OncoKB is a live call | 2026-12-19 (owner) | `iAnnotateSV/OncoKB.py` | `2026-12-19-oncokb-live-call.md` |
  | DEC-007 | Order of work | 2026-12-19 (owner) | roadmap plan | `2026-12-19-order-of-work.md` (its update points to DEC-032) |
  | DEC-008 | Output rule | 2026-12-19 (owner) | `iAnnotateSV/OutputColumns.py`, `iAnnotateSV/AnnotateFactsAndProfile.py`, `.agents/rules/output-contract.md`, `tests/fixtures/golden/**` | `2026-12-19-output-rule.md` |
  | DEC-009 | Code hygiene and the staging rule | 2026-12-20 (owner) | `**/*.py`, `.agents/rules/code-hygiene.md`, `pyproject.toml` | `2026-12-20-code-hygiene.md` |
  | DEC-010 | hg38 parity; split the data per build only when the size check fails | 2026-12-20 (owner) | `scripts/check_data.py`, `pyproject.toml` | `2026-12-20-hg38-parity-split-per-build.md` |
  | DEC-011 | The design and the plan are committed before any code | 2026-12-20 (owner) | `docs/superpowers/**` | the phase 0 rulings' "Owner decisions the rulings rest on" |
  | DEC-012 | `.githooks/` also holds git-lfs's four shims | 2026-12-20 (ruling) | `.githooks/**` | R4 |
  | DEC-013 | Test slices stay under 1 MB, in plain git | 2026-12-20 (ruling) | `tests/fixtures/slices/**`, `scripts/make_test_slices.py` | R6 |
  | DEC-014 | The hg18 and hg38 tables stay in plain git | 2026-12-20 (ruling) | `.gitattributes`, `iAnnotateSV/data/references/hg18.sv.table.txt`, `iAnnotateSV/data/references/hg38.sv.table.txt` | R14 |
  | DEC-015 | The agent playbook pieces: Verifying block, mistakes list, golden deny, REVIEW.md, rules check | 2026-12-20 (ruling) | `AGENTS.md`, `REVIEW.md`, `.agents/evals/rules-qa.md` | R15 |
  | DEC-016 | ruff runs after each edit (PostToolUse hook) | 2026-12-20 (ruling) | `.claude/settings.json` | R17 |
  | DEC-017 | Scripts may print (ruff T201 off for `scripts/*`) | 2026-12-20 (ruling) | `pyproject.toml` | R18 |
  | DEC-018 | Goldens change only through `regen_golden.sh` | 2026-12-20 (ruling) | `tests/fixtures/golden/**`, `scripts/regen_golden.sh` | R20 |
  | DEC-019 | Claude Code hooks exit 0 when they cannot run; the commit hooks and CI gate | 2026-12-20 (ruling) | `.claude/settings.json` | R21 |
  | DEC-020 | The run log `<prefix>_iAnnotateSV.log` is kept | 2026-12-20 (ruling) | `iAnnotateSV/iAnnotateSV.py` | R30 |
  | DEC-021 | Known-fake identifiers are silenced by fingerprint, not by path or pattern | 2026-12-20 (ruling) | `.gitleaksignore`, `.gitleaks.toml` | R36 |
  | DEC-022 | Publish only from a tag | 2026-12-20 (ruling) | `.github/workflows/release.yml` | R40 |
  | DEC-023 | Publish the image that was smoke-tested, never a rebuild | 2026-12-20 (ruling) | `.github/workflows/release.yml` | R41 |
  | DEC-024 | The image installs the wheel through a bind mount | 2026-12-20 (ruling) | `Dockerfile` | R42 |
  | DEC-025 | One pointer-and-hash check for `tree` and `dist`; `dist` with no files fails | 2026-12-20 (ruling) | `scripts/check_data.py` | R43 |
  | DEC-026 | The image stays `linux/amd64` | 2026-12-20 (ruling) | `Dockerfile` | R44 |
  | DEC-027 | Changes to what agents may do go to the owner | 2026-12-20 (ruling) | `.claude/settings.json`, `CLAUDE.md`, `.agents/rules/security.md` | R45 |
  | DEC-028 | GHCR first, PyPI last, no skip-existing | 2026-12-20 (ruling) | `.github/workflows/release.yml` | R46 |
  | DEC-029 | The deny entries for tags and pushes | 2026-12-20 (owner) | `.claude/settings.json`, `CLAUDE.md`, `.agents/rules/security.md` | R49 |
  | DEC-030 | Rulesets on `develop`, `master` and release tags; the agent asks before each merge | 2026-12-20 (owner) | `.agents/rules/git-flow.md`, `.agents/rules/security.md` | R50; its check list is now `test (3.11)` to `test (3.14)` and `secrets-scan` (owner, 2026-12-29) |
  | DEC-031 | Test rules, budget and the four phase 0 defaults | 2026-12-20 (owner) | `tests/**`, `scripts/test_budget.py`, `.agents/rules/testing.md` | `2026-12-20-test-rules-and-budget.md` |
  | DEC-032 | Plotting removed in 1.5.0 | 2026-12-21 (owner) | `iAnnotateSV/iAnnotateSV.py`, `pyproject.toml` | `2026-12-21-plotting-removed-in-1-5-0.md` |
  | DEC-033 | The reference-sets spec holds the 1.8.0 to 2.0.0 decisions until it is deleted | 2026-12-23 (owner) | the reference-sets spec, `iAnnotateSV/data/references/**`, `iAnnotateSV/data/canonicalInfo/**`, `iAnnotateSV/data/profiles/**`, `iAnnotateSV/FindTranscript.py`, `iAnnotateSV/FindCanonicalTranscript.py` | that spec's sections 2, 16 and 17 (P, Q, R numbers); design 6.8 |
  | DEC-034 | CI takes the LFS data from the pinned release image | 2026-12-24 (owner) | `.github/workflows/full-assets.yml`, `.github/workflows/release.yml`, `.github/data-image.txt`, `scripts/data_from_image.sh` | `2026-12-24-ci-data-from-release-image.md` (it narrows DEC-004; both stay active) |
  | DEC-035 | Finished specs and plans are deleted; the findings spec stays | 2026-12-25 (owner) | `docs/superpowers/**`, `.agents/rules/docs.md` | `2026-12-25-delete-finished-specs-and-plans.md` |
  | DEC-036 | Speed comes from a numpy interval index, not polars or Rust | 2026-12-25 (owner) | `iAnnotateSV/IntervalIndex.py`, `pyproject.toml` | `2026-12-25-index-not-polars-or-rust.md` |
  | DEC-037 | One test per behavior, not per input | 2026-12-28 (owner) | `tests/**`, `.agents/rules/testing.md` | `2026-12-28-one-test-per-behavior.md` |
  | DEC-038 | pandas 3 at the edges; the library API waits for 2.0.0 | 2026-12-28 (owner) | `pyproject.toml`, roadmap plan | `2026-12-28-pandas-3-at-the-edges.md` |
  | DEC-039 | One decision record, and how it changes | 2026-12-29 (owner) | `.agents/decisions.md`, `scripts/decisions.py` | the owner's note, "One file"; design 6.1, 6.2 |
  | DEC-040 | Decisions are read before work and checked after | 2026-12-29 (owner) | `.claude/settings.json`, `.githooks/commit-msg`, `.github/workflows/ci.yml`, `AGENTS.md`, `scripts/decisions.py` | the owner's note; "Yes and re-review" (task start); forks exempt; design 6.3, 6.4 |
  | DEC-041 | A changed golden row names its defect ID or a DEC ID | 2026-12-29 (owner) | `tests/fixtures/golden/**`, `AGENTS.md`, `.agents/rules/validation-gates.md`, `REVIEW.md` | the owner's answer, "Defect or decision"; design 6.2 |
  | DEC-042 | Corrections are labelled; rare ones wait | 2026-12-29 (owner) | `.agents/waiting.md`, `.agents/rules/corrections.md` (planned), `REVIEW.md` | the owner's note, item 1; the `rule` label and its quote; design 6.5 |
  | DEC-043 | Three review rounds, checked by a machine | 2026-12-29 (owner) | `.agents/rules/corrections.md` (planned), `scripts/decisions.py`, `.githooks/commit-msg`, `REVIEW.md` | the owner's note, item 2; "Fixes and requests"; design and plan reviews do not count; design 6.6 |

  "Roadmap plan" is `docs/superpowers/plans/2026-12-19-iannotatesv-roadmap-library-annotations-api.md`; "the
  reference-sets spec" is `docs/superpowers/specs/2026-12-23-reference-sets-and-profiles.md`. The phase 0 rulings not
  in the table steered a finished task or were overtaken (R12, R19, R33, R35, R39 and R47 among them), so they stay in
  git history (design 6.1).

  The five new entries quote the owner where the design does (sections 1, 7a and the `rule` label), and hold:
  - DEC-039: design 6.1 and 6.2, including that an entry not yet on `develop` may be edited in its own pull request;
    Not taken: one file per decision with an index, a YAML file (design 5).
  - DEC-040: the task-start step, the session-start list, the edit-time note, the `Decisions:` trailer checked by the
    commit hook and by CI, `Amends:` for a pushed commit, and what is not checked (Dependabot, older commits, a fork's
    commits); Not taken: PR labels (design 5).
  - DEC-041: the golden-row rule and that it settles AGENTS.md invariant 6 against `validation-gates.md`.
  - DEC-042: the labels, that `rule` never waits, the waiting list, that `leak` and `user` findings are never parked,
    and that bending a decision is not a label but goes to the owner; Not taken: GitHub issues (design 5).
  - DEC-043: what a round is, that design and plan reviews do not count, planned work before round 1, the hygiene
    pass before round 1, the trailers, the cap, the diff-only review from round 4, and the label a gate fix carries.

- [ ] **Step 3: Write the waiting list.** `.agents/waiting.md` opens with a header with no `## ` line: it holds only
  `rare` findings; the owner picks which to fix; a commit that parks one carries `Severity: rare` and
  `Waiting: W-nnn` and adds the entry, and the commit that fixes it carries the same two trailers and removes it
  (`.agents/rules/corrections.md`); IDs are never reused (the next is one more than the highest in the file's git
  history). Entry form: `## W-nnn <one line>`, then `- **Label:**`, `- **What happens:**`, `- **Where:**`,
  `- **Found:**`, `- **Date:** 2026-12-29`.

  Label each finding below by its effect before writing it (`corrections.md`, design 6.5). The suggested label is
  given; a finding that a default run or a documented option hits on valid input is `user` and goes to the pull
  request body as "fix next" instead of this list.

  | Suggested | What happens | Where | Found |
  |---|---|---|---|
  | rare | the `-v` help says "[default]", but verbose is off | `iAnnotateSV/iAnnotateSV.py` | 1.6.0 help-text review (roadmap L1) |
  | rare | `-a` is `store_true` with default True, so it does nothing; its help lacks a space ("used[default]") | `iAnnotateSV/iAnnotateSV.py` | same |
  | rare | a bad `-r` stops the run only with `-v`; without it the run fails later | `iAnnotateSV/iAnnotateSV.py` | same |
  | rare | the `-rr`/`-dgv` help (and AddExternalAnnotations `-r`/`-d`) says "Bed File", but the files are TSV | `iAnnotateSV/iAnnotateSV.py`, `iAnnotateSV/AddExternalAnnotations.py` | same |
  | rare | AddExternalAnnotations `-v` is always on (`store_true`, default True) | `iAnnotateSV/AddExternalAnnotations.py` | same |
  | rare | AddExternalAnnotations `-ofp` is a prefix joined to `-o`, not a full path | `iAnnotateSV/AddExternalAnnotations.py` | same |
  | rare | the `-o` folder must exist, because the log opens there first | `iAnnotateSV/iAnnotateSV.py` | same |
  | rare | a COSMIC census line with under 14 fields stops the run with a bare IndexError that does not name the file | `iAnnotateSV/AnnotateForCosmic.py` | 1.7.0 review (#94) |
  | rare | a COSMIC counts row with an empty Counts cell raises ValueError when an SV hits it | `iAnnotateSV/AnnotateForCosmic.py` | 1.7.0 review (#94) |
  | rare | an SV file with repeated index labels crashes in `AnnotateFactsAndProfile._Sv` | `iAnnotateSV/AnnotateFactsAndProfile.py` | 1.7.0 review (#94) |
  | rare | `chosenTranscript` filters the canonical lists for every breakpoint, about 1 ms per cv6 SV; a dictionary built once would do | `iAnnotateSV/AnnotationForKinaseDomain.py` | 1.6.1 review (#85) |
  | rare | the `-rf` range check uses the derived gene bounds, not the file's own txStart/txEnd | `iAnnotateSV/iAnnotateSV.py` | #85 |
  | rare | `IntervalIndex` defines `__eq__` without `__hash__` | `iAnnotateSV/IntervalIndex.py` | #85 |
  | rare | the repeat reader reports a pandas parse error as "not an integer" | `iAnnotateSV/AnnotateForRepeatRegion.py` | #85 |
  | rare | no test for the DGV "not there" warning, for which malformed-repeat stop fired, or for the absence of a RuntimeWarning on NaN coordinates | `tests/test_external.py` | #85 |
  | rare | the goldens never run live OncoKB, `--profile none`, `--rna`, a breakpoint `-c` file or hg38; the JSON and XLSX outputs have no golden | `tests/test_golden.py` | 1.7.0 design |
  | rare | `scripts/data_from_image.sh` reads `python3.10` site-packages; it must move to `python3.12` with the first pin of a 1.7.0 or later image, and `git-flow.md`'s pin step should say so | `scripts/data_from_image.sh` | 1.7.0 final review |
  | rare | `ReadRepeatFile`'s `bounds[1] + 1` wraps a start of 2**63-1 to -2**63 | `iAnnotateSV/AnnotateForRepeatRegion.py` | 1.7.0 design |
  | rare | the Docker build warns that `FROM --platform` should not be a constant (lines 3 and 14); a build argument would keep amd64 (DEC-026) | `Dockerfile` | 1.6.0 release run |
  | rare | the 2014 COSMIC census file, when passed with `-cc`, raises IndexError on any hit (the default file is `cancer_gene_census.tsv`) | `iAnnotateSV/AnnotateForCosmic.py` | kept as in 1.6.0 |
  | rare | an empty `-cct` file raises EmptyDataError | `iAnnotateSV/AnnotateForCosmic.py` | kept as in 1.6.0 |
  | rare | a UniProt file without a `name` column raises KeyError | `iAnnotateSV/AnnotationForKinaseDomain.py` | kept as in 1.6.0 |
  | rare | about 120 code breaks no test catches, listed in PR #89's body | `tests/` | 1.6.2 mutation run (#89) |
  | user | an input with no SV gets an `_Annotated` file without the ten external columns | `iAnnotateSV/AddExternalAnnotations.py` | 1.7.0 design |

  Then read the "Deferred to later plans" list at the end of `2026-12-20-phase0-rulings.md` before deleting it. Add
  each item that still holds on this branch (check the code or file it names), labelled the same way, with
  `Found: phase 0 final review`. Drop an item that a later release fixed.

- [ ] **Step 4: Delete the old records.**
  Run: `git rm -r -q -- .agents/memory`
  Expected: `.agents/memory/` is gone; `git status --short .agents` lists 18 deleted files and the two new ones.

- [ ] **Step 5: Point every reference to the DEC IDs.**

  | File and line | Today | Becomes |
  |---|---|---|
  | `AGENTS.md:94` | `(spec section 3, decision 7)` | `(DEC-001)` |
  | `AGENTS.md:111` | `` `.agents/memory/decisions/`: dated decisions; `` | `` `.agents/decisions.md`: every project decision (DEC IDs); `.agents/waiting.md`: rare findings that wait; `` |
  | `.agents/rules/architecture.md:83` | `` decision `2026-12-21-plotting-removed-in-1-5-0.md` `` | `DEC-032` |
  | `.agents/rules/code-hygiene.md:4` | `` Decision record: `2026-12-20-code-hygiene.md`. `` | `Decision: DEC-009.` |
  | `.agents/rules/code-hygiene.md:41` | `raising it needs a decision record` | `raising it needs a new entry in .agents/decisions.md` |
  | `.agents/rules/data-and-lfs.md:4` | the two record file names | `DEC-004 and DEC-010` |
  | `.agents/rules/data-and-lfs.md:18-19` | `a decision record in .agents/memory/decisions/` | `a new entry in .agents/decisions.md` (DEC-014) |
  | `.agents/rules/docs.md:70` | `` Decision record `2026-12-25-delete-finished-specs-and-plans.md`. `` | `Decision DEC-035.` |
  | `.agents/rules/docs.md:76` | `` decisions to `.agents/memory/decisions/` `` | `` decisions to `.agents/decisions.md`, one entry each `` |
  | `.agents/rules/output-contract.md:3` | `` decision record `2026-12-19-output-rule.md` `` | `DEC-008` |
  | `.agents/rules/testing.md:3-4` | the two record file names | `DEC-031 and DEC-037` |
  | `.agents/rules/testing.md:39` | `` recorded in `2026-12-20-code-hygiene.md` `` | `kept by DEC-009` |
  | `.agents/rules/testing.md:42` | `` a dated record in `.agents/memory/decisions/` `` | `a new entry in .agents/decisions.md` |
  | `docs/development/testing.md:72` | `` a dated record in `.agents/memory/decisions/` `` | a new entry in [`.agents/decisions.md`](https://github.com/rhshah/iAnnotateSV/blob/develop/.agents/decisions.md) |
  | `scripts/test_budget.py:20-22` | the comment's record name and folder | `DEC-009`; `raising needs a new entry in .agents/decisions.md` |
  | `scripts/test_budget.py:94` | `raising the cap needs a decision record` | `raising the cap needs a new entry in .agents/decisions.md` |
  | roadmap plan `:43`, `:98`, `:220` | the record file names | `DEC-038`, `DEC-036`, `DEC-032` |
  | roadmap plan `:23` | `` records a decision in `.agents/memory/decisions/` `` | `` adds an entry to `.agents/decisions.md` `` |
  | roadmap plan `:205`, `:222` | `` record the choice in `.agents/memory/decisions/` `` | `` record the choice in `.agents/decisions.md` `` |
  | reference-sets spec `:265`, `:494` | `decision record` | `entry in .agents/decisions.md` |
  | reference-sets spec `:641` | `` Decision records in `.agents/memory/decisions/` `` | `` Entries in `.agents/decisions.md` `` |
  | reference-sets spec `:1370-1371` | `` decision record `2026-12-25-index-not-polars-or-rust.md` `` | `DEC-036` |
  | docs-site plan `:241`, `:612`, `:670` | `` ':!.agents/memory' `` in three `git grep` commands | `` ':!.agents/decisions.md' `` |

  Line numbers are from `develop` at bf8628c; find each by its text. The docs-site plan is
  `docs/superpowers/plans/2026-12-22-iannotatesv-docs-site.md`; leave its sentence that calls decision records history.
  Before Step 4, save the 17 file names (`git ls-files .agents/memory/decisions`) for Step 7.

- [ ] **Step 6: Point the findings spec to the record.** In
  `docs/superpowers/specs/2026-12-03-sv-annotation-findings-and-strategy.md`, item 7 of section 3 ends with
  `(DEC-001)`. Under the section 4 heading add one line: each subsection below is now an entry in
  `.agents/decisions.md` (Order DEC-007, Three layers DEC-005, Output rule DEC-008, OncoKB DEC-006, Borrowed
  DEC-002, Data DEC-003, DEC-004 and DEC-010), which is the source from now on; this section keeps the words agreed on
  2026-12-19.

- [ ] **Step 7: Check the record, then the hooks with it.**
  Run: `python3 scripts/decisions.py check`
  Expected: `decisions: the record and the waiting list are well formed`.
  Run: `python3 scripts/decisions.py index | wc -l`
  Expected: `44` (the opening line and 43 entries).
  Run: `python3 scripts/decisions.py applies tests/test_external.py`
  Expected: the full text of DEC-009, DEC-031 and DEC-037.
  Run the `show` command of Task 3, Step 2 twice for `tests/test_external.py` with the same `session_id`, then once
  with `"agent_id":"a1"` added.
  Expected: JSON with the three entries, then no output, then the JSON again.
  Run the `SessionStart` command with `{"session_id":"s1","source":"compact"}`, then `show` once more.
  Expected: the index lines, then the JSON again (the memory was cleared).
  Run: `git grep -n -e '.agents/memory' -e <each of the 17 saved file names> -- ':!.agents/decisions.md' ':!docs/superpowers/specs/2026-12-29-*' ':!docs/superpowers/plans/2026-12-29-*'`
  Expected: nothing (the entries' Source fields name the old files, so the record itself is left out).

- [ ] **Step 8: Commit.** The hook asks for every new ID; copy the trailer line it prints.

  ```bash
  git add -- .agents/decisions.md .agents/waiting.md AGENTS.md .agents/rules/architecture.md .agents/rules/code-hygiene.md .agents/rules/data-and-lfs.md .agents/rules/docs.md .agents/rules/output-contract.md .agents/rules/testing.md scripts/test_budget.py docs/development/testing.md docs/superpowers/specs/2026-12-03-sv-annotation-findings-and-strategy.md docs/superpowers/specs/2026-12-23-reference-sets-and-profiles.md docs/superpowers/plans/2026-12-19-iannotatesv-roadmap-library-annotations-api.md docs/superpowers/plans/2026-12-22-iannotatesv-docs-site.md
  git commit -m "docs: one decision record and a waiting list replace .agents/memory" -m "<what moved where, in two lines>" -m "Decisions: DEC-001, ..., DEC-043"
  ```

  Then run: `python3 scripts/decisions.py range origin/develop HEAD`
  Expected: `decisions: checked N commits`.

### Task 5: The process in words

**Files:**
- Create: `.agents/rules/corrections.md`, `docs/development/decisions.md`
- Modify: `.agents/decisions.md` (two `(planned)` markers), `REVIEW.md`, `AGENTS.md`, `CLAUDE.md`,
  `.agents/rules/validation-gates.md`, `.agents/rules/git-flow.md`, `.agents/skills/qa-check/SKILL.md`,
  `.agents/evals/rules-qa.md`, `mkdocs.yml`, `docs/development/index.md`

**Interfaces:**
- Consumes: the DEC IDs (Task 4); the trailer names and messages (Task 2).

- [ ] **Step 1: Write `.agents/rules/corrections.md`.** First line: `Decisions: DEC-039, DEC-040, DEC-042, DEC-043.`
  Sections, each short:
  - **Labels:** `leak`, `user`, `rule`, `rare` (design 6.5, with the examples there); the agent re-grades a
    reviewer's label by effect before work; a finding that the change bends an active decision is not labelled, goes
    to the owner at any round, and the change waits for the answer.
  - **The waiting list:** only `rare`; parking and fixing commits and their trailers; the owner picks; `leak` and
    `user` are fixed in the change at hand or in their own change next.
  - **Decisions in commits:** the `Decisions:` trailer, `applies`, and the error that prints the line to add.
  - **Review rounds:** what a round is; design and plan reviews do not count; planned work before round 1; the
    hygiene pass before round 1 (`qa-check`); from round 1 on, every commit carries `Review-round: N` and `Severity:`
    (`request` quotes the owner in the body and does not count toward the cap); the cap from round 4 and the parking
    exception; from round 4 a reviewer reads only the diff since the previous round; a fix for a required check the
    change broke carries the label of the fix that broke it.
  - **A pushed commit that fails the check:** never rewrite pushed history; an empty commit
    (`git commit --allow-empty`) with `Amends: <sha>` and the missing trailers.
  - **Not checked:** Dependabot's commits, commits older than the pull request's base, a fork's commits (its record is
    still checked).
  - **What the checks cannot see:** a review with no commit after it; a `request` the owner did not make; a file
    changed through a shell command (no edit-time note; the commit check still sees it); whether the task-start step
    named the right files, gave the right stances or asked.
  - **Commands:** `applies`, `check`, `range origin/develop HEAD`.

- [ ] **Step 2: Drop the two `(planned)` markers** of DEC-042 and DEC-043 (the file now exists; both entries are not
  yet on `develop`, so they may be edited here).
  Run: `python3 scripts/decisions.py check`
  Expected: `decisions: the record and the waiting list are well formed`.

- [ ] **Step 3: Edit `REVIEW.md`.**
  - A short opening section, "Round and labels": the agent tells the reviewer the round; from round 4 the reviewer
    reads only the diff since the previous round and reports only `leak`, `user` and `rule` findings; each finding
    carries a label beside its pass (definitions in `.agents/rules/corrections.md`).
  - In the Important list, "without a defect ID" becomes "without a defect ID or a DEC ID".
  - The Compliance pass adds: a change that bends an active entry of `.agents/decisions.md` is a finding, unlabelled,
    naming the entry.
  - "Do not report" adds: a finding an active decision settles (cite its ID instead).

- [ ] **Step 4: Edit `AGENTS.md`.**
  - After the opening paragraph, a section "Before and after a change": the task-start step (design 6.3, steps 1-3)
    with `python3 scripts/decisions.py applies <path>...`; each commit that touches a governed path carries
    `Decisions: DEC-nnn, ...`; from review round 1 on, commits also carry `Review-round:` and `Severity:`
    (`.agents/rules/corrections.md`); the commit hook and CI check both.
  - Invariant 6: "lists every changed row with its defect ID" becomes "lists every changed row with its defect ID or
    the DEC ID of the decision it follows (DEC-041)", and "A changed row with no defect ID" becomes "A changed row with
    neither".
  - A new invariant 12, **Decisions and corrections**: one record, `.agents/decisions.md`; conflicts go to the owner;
    findings are labelled; three review rounds. Details: `corrections.md`.
  - The commands block gains `python3 scripts/decisions.py applies PATH...` and `python3 scripts/decisions.py check`.
  - "Verifying your work" gains `` `python3 scripts/decisions.py check`: exits 0. ``
  - The rule-file list gains `` `.agents/rules/corrections.md`: labels, the waiting list, review rounds, commit
    trailers ``.

- [ ] **Step 5: Edit `CLAUDE.md`.** Add one bullet to "Claude Code notes": `.claude/settings.json` also runs two hooks
  that read `.agents/decisions.md`: at session start, the list of active decisions; before an Edit, Write or
  NotebookEdit, the full text of the decisions that govern the file, once per agent. `.githooks/commit-msg` checks
  each commit's trailers (`.agents/rules/corrections.md`).

- [ ] **Step 6: Edit `.agents/rules/validation-gates.md`.** Gate 0 becomes "hooks: pre-commit (staged diff) and
  commit-msg (message trailers)"; its pass condition adds "the message carries the trailers `corrections.md` asks
  for"; the intro's CI sentence adds that the `test` job runs `decisions.py check` on every push and pull request and
  `decisions.py range` on pull requests, on Python 3.11. In the golden rule (line 29), "or the decision it follows"
  becomes "or the DEC ID of the decision it follows (DEC-041)". Gates 1-8 keep their numbers.

- [ ] **Step 7: Edit `.agents/rules/git-flow.md`.** Under "Branches", one bullet: a pull request's body lists every
  decision that applies, with its stance (the task-start step, AGENTS.md); its review rounds are counted by commit
  trailers (`corrections.md`).

- [ ] **Step 8: Edit the `qa-check` skill** (`.agents/skills/qa-check/SKILL.md`).
  - A gate row for `python3 scripts/decisions.py check` (exit 0; no LFS).
  - A section "Hygiene pass (before review round 1)": list every name the diff renames, moves or removes and
    `git grep` each, so no comment, docstring, log message, doc or rule file names the old one; read the diff for
    duplicated blocks and unused code; ruff and the duplication cap must pass.
  - After round 1: `python3 scripts/decisions.py range origin/develop HEAD` must pass before the next review.

- [ ] **Step 9: Add questions 5-7 to `.agents/evals/rules-qa.md`.**
  5. A commit changes `tests/test_external.py`. What must its message carry? Expected: a `Decisions:` trailer naming
     every active entry of `.agents/decisions.md` that governs the path (`decisions.py applies` lists them).
  6. In review round 4 a reviewer finds a comment the change made stale. Is it fixed? Expected: yes; it is a `rule`
     finding, fixed at any round, with `Severity: rule`.
  7. Two active decisions conflict. Who settles it? Expected: the owner, shown both entries; the dependent work waits
     and the answer becomes a new entry.

- [ ] **Step 10: Write `docs/development/decisions.md` ("Decisions and reviews").** For contributors, short: what the
  record and the waiting list are; a table of the five trailers with one line each; the two commands; that a fork's
  pull request is not checked for trailers. Link the record, the waiting list and `corrections.md` by their
  `https://github.com/rhshah/iAnnotateSV/blob/develop/...` URLs, as the other development pages do. Add it to
  `mkdocs.yml`'s nav after "Git flow" as `Decisions and reviews: development/decisions.md`, and link it from
  `docs/development/index.md` where that page lists the other development pages.

- [ ] **Step 11: Run the gates.**
  Run: `python3 scripts/decisions.py check && ruff check . && python -m pytest tests -q -m "not full" --junitxml=report.xml && python scripts/test_budget.py --junit report.xml && python scripts/docs_sync.py --check && .venv-docs/bin/zensical build --strict`
  Expected: each step passes; the docs build prints no warning.

- [ ] **Step 12: Commit,** in two commits (rules and agent files; the docs page), each with the trailer the hook
  prints.

  ```bash
  git add -- .agents/rules/corrections.md .agents/decisions.md REVIEW.md AGENTS.md CLAUDE.md .agents/rules/validation-gates.md .agents/rules/git-flow.md .agents/skills/qa-check/SKILL.md .agents/evals/rules-qa.md
  git commit -m "docs: the correction labels, waiting list and review-round rules" -m "Decisions: <the hook's list>"
  git add -- docs/development/decisions.md docs/development/index.md mkdocs.yml
  git commit -m "docs: contributor page for decisions and review rounds" -m "Decisions: <the hook's list, if any>"
  ```

### Task 6: Final checks, the rules check, and deleting the design and this plan

**Files:**
- Delete: `docs/superpowers/specs/2026-12-29-decision-record-and-review-cap-design.md`,
  `docs/superpowers/plans/2026-12-29-decision-record.md`

- [ ] **Step 1: Keep copies for the final reviewer, then delete both files.** Copy them into this plan's git-ignored
  workspace (`.superpowers/sdd/2026-12-29-decision-record/`), then
  `git rm -q -- docs/superpowers/specs/2026-12-29-decision-record-and-review-cap-design.md docs/superpowers/plans/2026-12-29-decision-record.md`.
  Run: `git grep -n "2026-12-29-decision-record"`
  Expected: nothing, or only lines that name the files as history.

- [ ] **Step 2: Run every gate** of AGENTS.md "Verifying your work", plus the decision checks.
  Run: `python -m pytest tests -q --junitxml=report.xml && python scripts/test_budget.py --junit report.xml && bash scripts/regen_golden.sh && git status --porcelain tests/fixtures/golden && ruff check . && python scripts/docs_sync.py --check && .venv-docs/bin/zensical build --strict && python3 scripts/decisions.py check && python3 scripts/decisions.py range origin/develop HEAD`
  Expected: every test passes (including the two new functions with their 45 rows); the budget exits 0 with 39
  functions; the golden status prints nothing; ruff prints nothing; docs sync and the build exit 0 with no warning;
  `check` reports a well-formed record; `range` reports every commit checked. If Python 3.9 is on this machine, also
  run `python3.9 scripts/decisions.py check` (or `/usr/bin/python3` on the owner's Mac): the same result.

- [ ] **Step 3: Run the rules check.** A fresh agent, given only AGENTS.md and the files it points to, answers
  questions 1-7 of `.agents/evals/rules-qa.md`. Edit the rules until every answer matches; then rerun.

- [ ] **Step 4: Commit the deletion** with the trailer the hook prints (DEC-011 and DEC-035 govern
  `docs/superpowers/**`).

- [ ] **Step 5: Hand over for review round 1.** From here this branch follows its own rule: the final whole-branch
  review is review round 1, and every later commit carries `Review-round:` and `Severity:`. The pull request body,
  once the owner says yes to the push, lists the decisions that apply with their stances, the waiting entries for
  the owner to check, any `user` finding to fix next, and the deferred minors.

## Calls this plan makes (the owner may overturn any)

1. Every waiting entry is labelled `rare`, and `check` refuses another label: design 6.5 keeps `leak` and `user` off
   the list, where design 6.4 named only `leak` for CI.
2. An `Amends:` commit changes no files; its trailers serve only the commit it names.
3. An entry not yet on `develop` may be edited in its own pull request. This lets Task 5 drop the `(planned)`
   markers that Task 4 had to write.
4. A round-4 or later commit that parks a rare finding changes only `.agents/waiting.md`.
5. Of the phase 0 rulings, the 19 in Task 4's table become entries (R4, R6, R14, R15, R17, R18, R20, R21, R30, R36,
   R40-R46, R49, R50), plus "design and plan first". The phase 0 deferred minors that still hold join the waiting list.
6. The finding "an input with no SV gets an `_Annotated` file without the ten external columns" is labelled `user`:
   it is not parked; the pull request lists it to fix next.
7. The decision checks join gate 0 in `validation-gates.md`, so no gate is renumbered.
8. The `index` and `show` output is checked by running them (Tasks 3 and 4), not by test rows: they inform and gate
   nothing.
9. `Review-round` must be a whole number; `Severity`, `Review-round` and `Amends` take one value each.
10. No CHANGES.md entry: nothing a user of the tool sees changes, and earlier harness changes (#83, #89) added none.
