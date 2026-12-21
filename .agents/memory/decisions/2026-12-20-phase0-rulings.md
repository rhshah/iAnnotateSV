# Phase 0 rulings (R1-R50)

- **Date:** 2026-12-20 (rulings made while the phase 0 plan ran, in order; R15 asked for this record at the end)
- **Form:** each ruling gives what was decided, why, and its cost if wrong. The first thirteen come from the plan's
  pre-flight check of its own steps against each other and against the repo.
- **Owner decisions the rulings rest on:** all four plan defaults confirmed (`2026-12-20-test-rules-and-budget.md`); spec
  and plans go in the branch's first commit; the local environment may be built from PyPI; the Docker dry run in Task 6
  is approved; the branch is pushed and a draft PR to `develop` is opened after Task 4; duplicated lines are capped at
  the baseline (`2026-12-20-code-hygiene.md`).

## Pre-flight rulings (R1-R13)

- **R1:** Skip Task 1 step 1; the branch already exists on `develop` plus the setup commit. Cost: none.
- **R2:** The controller runs Task 1's fresh-agent check after the implementer reports, because implementers may not
  spawn subagents; failures go back through the fix loop. Cost: none.
- **R3:** Task 1 writes the rules and skills for the phase 0 end state, so they cite scripts that Tasks 3-6 create; the
  final review checks that every cited command exists. Cost: a stale command line, caught at the final review.
- **R4:** `.githooks/` also carries git-lfs's four shims (post-checkout, post-commit, post-merge, pre-push), and
  AGENTS.md says so. Why: `core.hooksPath` replaces `.git/hooks`, and without the shims the pre-push upload of a new LFS
  object (the slim DGV) would not happen. In the working tree used for this branch the path is set per worktree, so a
  shared config does not change the owner's main checkout. Cost if wrong: four small files.
- **R5:** Task 2's `.gitignore` adds `.claude/worktrees/`, `.claude/settings.local.json` and `.venv/`; `.DS_Store` was
  already there. Why: Task 1 makes `.claude/` tracked, so files local to a machine must be ignored. Cost: three lines.
- **R6:** Every test slice must be under 1 MB. If one is not, Task 3 reports DONE_WITH_CONCERNS; no LFS for slices, no
  hook bypass. Why: hook rule 1 would block a slice of 1 MB or more. Cost if wrong: a ruling round.
- **R7:** Skip Task 3 step 1; verify instead that the four LFS files hold real content (no pointer line). Why: the
  objects were already local and checked out. Cost: none.
- **R8:** Task 3's red evidence needs only `test_lfs_pointer_is_refused` failing. Why: `test_golden` is a
  characterization test, and old code reads the full data, so it passes before `DataPath` exists. Cost: none.
- **R9:** Ask the owner before Task 3 for the locked virtual environment and before Task 6 for the Docker dry run,
  because both download from PyPI and Docker Hub. Goldens are captured only in the locked environment (pandas 2.2.2,
  numpy 2.1.0).
- **R10:** Task 4 step 3 runs the CI gitleaks command in a scratch repository, never on the branch. Why: the plan's
  scratch commit would need a reset on the branch. Cost: none.
- **R11:** Push and draft PR happen only after the owner says yes in chat; Tasks 5-6 proceed locally meanwhile.
- **R12:** Without `--junit`, `test_budget.py` prints the time as "not measured" and does not fail on it. Cost: none.
- **R13:** On `workflow_dispatch`, `release.yml` skips the tag-equals-version check, and `publish` stays false by
  default. Why: a manual run has no tag. Cost: none.

## Rulings made during the run (R14-R48)

- **R14:** `hg18.sv.table.txt` and `hg38.sv.table.txt` stay in plain git, never LFS objects. Why: history already holds
  them; moving them costs LFS bandwidth and would push hg38 tests onto slices. The rule "1 MB or more goes in LFS"
  governs files added or changed; `data-and-lfs.md` names these two as the only exceptions; changing either needs a
  decision record. The spec's section 1 "Bundled data" row is wrong on this point (see the dated note under it).
  Cost if wrong: one `.gitattributes` line later.
- **R15:** Adopt, at low cost and inside Task 1's files, what the "AI-native SDLC playbook" suggests: a "Verifying your
  work" block in AGENTS.md (commands, healthy output, run before reporting done, paste the output, fix the code and never
  the test or golden); a "Things agents get wrong" list from spec facts; a deny on editing `tests/fixtures/golden/**`
  (regeneration through `regen_golden.sh` is unaffected); `REVIEW.md` (passes for bugs, security and PHI, compliance with
  the spec, plan and rules; what Important means; at most five nits; a do-not-report list); `.agents/evals/rules-qa.md`
  with the fresh-agent questions and expected answers, rerun whenever AGENTS.md or the rules change. Deferred to later
  proposals: agent evals in CI (needs an API key and budget), `.claude/agents` definitions, managed code review, an
  intent file flow, monitoring bands. At the end, commit these rulings as a decision record (this file).
- **R16:** Code hygiene is part of phase 0 (owner request). (a) Task 1 adds `code-hygiene.md`, a hygiene pass in
  `REVIEW.md`, the decision record `2026-12-20-code-hygiene.md` and a rules-qa question on where logging is
  configured. (b) A new Task 3b, after the goldens and before CI, puts the ruff rules in `pyproject.toml`, fixes every
  finding by hand, uses module loggers, configures logging only in the two entry points, and adds a failure-mode test
  that importing leaves logging alone; the hook and CI run plain `ruff check`. (c) Duplication was review-only until the
  owner chose "cap at baseline". Why: the measured findings were 54 real ones (commented-out code, unused locals and
  imports, an unused loop variable, a print) and import-time logging setup in eight modules. Cost if wrong: Task 3b's diff.
- **Ruling on the first review's minor about staging:** keep "stage files by name". Why: it keeps the virtual
  environment, scratch files, LFS clean-filter artifacts and data out of commits. Recorded in the code-hygiene record;
  Task 6 uses named paths. The deny list also gets the `+master` and `+develop` force-refspec spellings.
- **R17:** A Claude Code PostToolUse hook in `.claude/settings.json` runs `ruff check` on an edited `.py` file and
  feeds findings back (playbook: guardrails at build time). Cost: one hook entry.
- **R18:** `scripts/` are command-line tools whose output is their job, so ruff's per-file ignores exempt `scripts/*`
  from T201 (print); tests keep T201. Why: `code-hygiene.md` bans print only in package code but ruff runs repo-wide.
  Cost if wrong: one config line.
- **R19:** Add `pytest = "*"` by hand under the existing `[tool.poetry.dev-dependencies]` and re-lock, rather than
  `poetry add`, which would open a second dev group. The lock diff must add only pytest and its dependencies.
  Cost if wrong: lock churn visible in review.
- **R20:** Goldens are written only by `regen_golden.sh`; the deny on `tests/fixtures/golden/**` blocks Edit and Write
  there by design, so a scratch copy for the check goes in a temporary directory. Cost: none.
- **R21:** The PostToolUse hook exits 0 without output when ruff is not on PATH or the path is not a `.py` file inside
  the repo; the pre-commit hook and CI still gate. Why: a hook that blocks an edit on a machine without ruff helps
  nobody. Cost if wrong: a silent skip on a machine without ruff.
- **R22:** The cv6 goldens have 31 lines, not the plan's 30. `testData.txt` is a header plus 30 SVs with no final
  newline, and the outputs are a header plus 30 rows; the plan's count is off by one and the goldens are right. Cost: none.
- **R23:** Keep the fix of `main`'s `hp.ReadFile(refFile)` to `hp.ReadFile(args.refFile)`. Why: on `develop`, `-rf` left
  `refFile` unbound and raised NameError; no output of a run that worked changes. CHANGES.rst mentions it. Cost if
  wrong: one line to revert.
- **R24:** `poetry.lock` is now written by Poetry 2.5.3 (lock version 2.1, was 1.8.3 and 2.0); only pytest, pluggy,
  iniconfig, exceptiongroup and typing-extensions were added, and no version moved. Accepted because CI and AGENTS.md
  install current Poetry through pip. Poetry 1.8's behaviour on a 2.1 lock was not verified (expected: a warning).
  Cost if wrong: a contributor on Poetry 1.x must upgrade.
- **R25:** `annotate` gains an optional `strand=0` (the existing call shape is unchanged) and `fusion` passes `str1` and
  `str2`, as `processSV` does. Why: the brief says both "annotate with 0" and "fusion builds both Series as processSV
  does"; fidelity to `processSV` follows the spec. No effect on output today, since `AnnotateEachBreakpoint` never reads
  its strand parameter. Cost if wrong: one fix round.
- **R26:** The implementer of Task 4 commits only; the controller pushes the branch and opens the draft PR after the
  review is clean, so the pushed commit is the reviewed one, and red CI enters the fix loop. Cost: one extra handoff.
- **R27:** Task 4 expects 3 test functions (Task 3's two plus Task 3b's logging test) and 4 tests, a scratch junit file in
  a temporary directory, and GitHub Actions pinned at their current major versions checked in their documentation.
- **R28:** `test_logging`'s subprocess gets `PYTHONPATH=<package folder>` and the repo as working directory, because
  the package's flat imports fail under `import iAnnotateSV.<module>`. The assertion is unchanged. Importing submodules
  as `iAnnotateSV.X` without that path is an existing library-use defect, left to plan 1. Cost if wrong: library import
  stays broken until plan 1.
- **R29:** Remove `docs/conf.py`'s two unused imports (outside the brief's file list) so `ruff check .` is clean, and
  remove `setup.py`'s dead `read()`, `io`, `os` and `here` with the commented-out code that used them. Both follow the
  hygiene rule and change no output. Cost if wrong: two lines in a Sphinx config.
- **R30:** Keep the run log. After Task 3b the file `<prefix>_iAnnotateSV.log` is written, because `main`'s
  `basicConfig` is no longer a no-op (import-time handlers used to make it one). A real run on the slices wrote the log
  beside the four outputs and exited 0. It is what `basicConfig` always meant to do and what the owner asked for; no
  annotation output changes. A missing output folder now fails at `basicConfig` instead of at the first `to_csv`.
  Reversible by dropping `filename=` from `basicConfig`. CHANGES.rst states it. Cost if wrong: one line.
- **R31:** Three reviewer minors belong to Task 3b's own requirement (no unused functions, no comment that contradicts
  the code), so they went in its fix round: delete `VisualizeSV.makePlainImage` (dead before the commit), fix the
  "repeat annotation" and "comic annotations" comments, re-indent a continuation line. A scan then found
  `VisualizeSV.get_concat_v_resize` unreferenced and it was removed too. Cost: one small round.
- **R32:** A re-review finding that is report text only (no code diff) is closed by the controller grepping the report,
  not by a reviewer seat. Cost: none to code.
- **R33:** Keep the CI matrix 3.10-3.12 although reportlab 3.6.13 has wheels only up to cp311, so the 3.12 leg builds it
  from source. If that build fails, fix it in CI; no runtime dependency bump in phase 0 (plan 1 or roadmap work).
  Follow-up: no apt step was added until the 3.12 leg showed the need. Cost if wrong: one red leg and a fix round.
- **R34:** `full-assets.yml` uses setup-python, `poetry install` and `poetry run python`, because a bare `python` on a
  runner has no pandas. Same commands, runnable. Cost: none.
- **R35:** The lock resolves pylint 4.1.5 or 4.2.0 by Python marker, so `symilar`'s count could differ per matrix leg.
  Accepted for now; if the legs differ, the duplicate measure runs on the 3.10 leg only. The first CI runs showed 61 on
  every leg. Cost if wrong: a red leg and a fix round.
- **R36:** Silence the two gitleaks findings on the documented fake identifier in an early plan commit with a
  fingerprint ignore (`.gitleaksignore`), not a path or regex allowlist. Why: the finding is in history that a later
  edit cannot remove; the rule stays fully active for every other line and commit. Cost if wrong: two known-fake
  findings hidden.
- **R37:** The Task 6 implementer commits only; the controller pushes. Marking PR #63 ready waits for the final
  whole-branch review and the owner's yes (the owner approved a draft PR, not ready for review).
- **R38:** Task 6 step 4's Docker run mounts a temporary output folder as `/out`. The image pulls and the PyPI
  downloads inside `pip wheel` are the owner-approved dry run. CHANGES.rst 1.3.1 also lists the run log (R30), the `-rf`
  fix (R23) and the header-based DGV reader (`--dgvFile` still takes full UCSC files).
- **R39:** Try `CFLAGS=-std=gnu17` on the 3.12 install step. Why: the runner's newer GCC treats `bool` as a C23
  keyword and breaks reportlab's C code. If it failed, drop 3.12 from the matrix with a record and a roadmap item to bump
  reportlab. It worked in CI. Finding for the owner: a user on Python 3.12 cannot `pip install iAnnotateSV` (1.3.0 or
  1.3.1) without a C toolchain, FreeType headers and an older C standard; roadmap or plan 1 should bump reportlab.
- **R40:** Publish only for a tag push, or a manual run with `publish` true on a tag ref:
  `if: github.event_name == 'push' || (inputs.publish && github.ref_type == 'tag')`. Why: the owner tags releases, and a
  publish from an untagged branch bypasses that. Cost if wrong: a manual publish needs the owner's tag first, which a
  release has anyway.
- **R41:** The publish job pushes the image the build job smoke-tested (save, artifact, load, tag, push; no rebuild),
  and both jobs print the image ID. Why: tested must equal shipped. `packages: write` stays in the publish job only.
  Cost if wrong: an artifact of about 0.4 GB per release run.
- **R42:** Install the wheel in the Dockerfile with `RUN --mount=type=bind,from=build,source=/wheels,target=/wheels pip
  install ...`, not `COPY` then `rm`. Why: `COPY` leaves the 77 MB of data in a layer, so "data in the image once" would
  fail. Needs BuildKit. Cost if wrong: BuildKit becomes a requirement for building the image.
- **R43:** One helper for the pointer-then-sha256 check shared by `check_data.py tree` and `dist`, and `dist` with no
  files exits 1. Why: no duplicated code, and a check that checked nothing must not pass a release. Cost: small.
- **R44:** Keep `FROM --platform=linux/amd64` (the brief said plain `FROM`). Why: the published image stays amd64, like
  1.3.0. Cost if wrong: slow emulated local runs on arm64.
- **R45:** The tag-guard changes found by the final review (`.claude/settings.json`, `CLAUDE.md`, the tag sentence in
  `security.md`) go to the owner, not the fix wave. Why: they set what agents here may do, and a review agent asked for
  them. The finding: lightweight `git tag`, `git push origin 1.3.1` and `gh release create` are not denied, and a tag
  push now publishes. Cost if wrong: the docs overclaim the tag guard until the owner answers.
- **R46:** Reorder the publish job only (GHCR login and push first, PyPI last), with no skip-existing option. Why: PyPI
  refuses a second upload of one version, so a re-run then retries only what failed. Cost: none known.
- **R47:** Lower `MAX_DUPLICATE_LINES` from 72 to 61. Why: the owner chose "cap at baseline" and Task 5 lowered the
  baseline. Cost if wrong: 11 lines less headroom.
- **R48:** Fold the cheap fixes the final review listed into one fix wave: the blank-line skip in `ReadDGvFile` (a
  change from 1.3.0 for user files), the end-of-file newline, the doc and command mismatches, the stale 1.3.0 download
  URL, this record, and a dated note under the spec's section 1 row. Cost if wrong: a slightly larger fix diff.

- **R49 (owner decision on R45):** The owner said yes to the four new deny entries in `.claude/settings.json`:
  `git tag *` (which replaces the `-a`, `-s` and `-d` entries), `git push * tag *`, `gh release create*` and
  `git -C * push*`. `git push *.*.*` was left out because it would also block branches such as `release/1.3.1`.
  `CLAUDE.md` and `.agents/rules/security.md` now say exactly what is denied. A bare `git push origin <tag>` is still
  not matched, and the tag ruleset does not stop an agent (see R50). Cost if wrong: an agent cannot list tags with
  `git tag -l` and uses `git show-ref --tags` instead.
- **R50 (owner decision):** The agent applies the GitHub settings with the owner's login:
  - required checks `test (3.10)`, `test (3.11)`, `test (3.12)` and `secrets-scan`, from GitHub Actions, on `develop`
    and `master`;
  - a `master` ruleset like `develop`'s: no deletion, no force push, pull request required;
  - a `release tags` ruleset on `refs/tags/*.*.*`: only repository admins create, move or delete those tags.

  `develop` and `master` have no bypass. The only bypass entry `develop` had (organization admin) matched nobody in a
  personal repository, and GitHub would not save the ruleset with it, so it was removed; nothing changed in practice.
  Those two rulesets bind every login, the owner's included, and so bind agents. The tag ruleset lets the owner's admin
  login through, and an agent works with that login, so for tags the deny list and `security.md` are the control; the
  first version of R49 said the tag ruleset could not be bypassed, which was wrong. The agent asks the owner before
  each of these, one at a time: merging PR 63 into `develop`, merging `release/1.3.1` into `master`, and running
  `release.yml` by hand. The owner pushes the tag. Cost if wrong: nobody can push straight to `develop` or `master`; a
  fix lands through a pull request, or an admin turns the ruleset off for it.

## Deferred to later plans

Minor items the reviews marked "can wait" (none blocks the merge):

- `validation-gates.md` gate 1 "cannot see" column lists duplication, which gate 3 now measures.
- `.gitleaks.toml` `P-[0-9]{7}` has no word boundary and its allowlist for `P-0000000` also covers `P-00000001`; the
  allowlist is not path-scoped and the SSN pattern may hit future data.
- The pre-commit hook keeps gitleaks' colour codes; add `--no-color`.
- `scripts/make_test_slices.py`: the `split(b"\t", 3)[:3]` unpack crashes on a blank or short line, and `full_path` pops
  `IANNOTATESV_DATA_DIR` from `os.environ` without saying so.
- `run_cli` configures root logging in-process, so the FileHandler stays on the first test's temporary folder.
- `tests/test_golden.py` ends with a blank line (W391; W is not in the ruff select list).
- `ref_mini` and the `RNA_*` constants have no consumer until plan 1.
- `iAnnotateSV.main`: the two `logger.critical` plus `sys.exit()` sit inside `if args.verbose`, so a non-verbose run
  exits silently or continues.
- The PostToolUse hook lints any absolute `.py` path if `CLAUDE_PROJECT_DIR` is unset.
- `scripts/test_budget.py`: `check=True` hides symilar's stderr on a crash; the junit time leaves out interpreter start
  and collection.
- `scripts/regen_golden.sh` calls bare `python`, so the environment must be first on PATH.
- No test for the header-less DGV fallback warning, nor for the oid-mismatch and sdist-prefix paths of `check_data.py`.
- `check_data.py dist` does not flag an LFS file missing from the wheel or sdist (the smoke run reads the four hg19 files,
  so a missing one fails there).
- The old docker-publish workflow set OCI labels (title, description, version); the release workflow does not.
- Pushing an older `X.Y.Z` tag moves `:latest` back.
- The two release jobs print image IDs but do not assert them equal.
- The artifact hand-off and the publish path stay unrun on GitHub until the first tag push.
- `RUN --mount` needs BuildKit (default from Docker 23; older needs `DOCKER_BUILDKIT=1`).
- A `load_module()` DeprecationWarning from an import path (removal slated for Python 3.15) shows in the test run.
- `AnnotateForDGv.ReadDGvFile` parses every row at read time, so a malformed row in a user `--dgvFile` on an unqueried
  chromosome now raises where 1.3.0 ignored it (blank lines are skipped since the final fix wave).
- **Source:** the phase 0 ledger, kept out of git; the final whole-branch review.
