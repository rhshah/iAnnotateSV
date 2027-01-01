# Waiting list

An ID is `W-` plus three digits and is never reused: the next is one more than the highest in this file's git
history. The entry form: a heading line, `## W-nnn` and one line on what is wrong, then `- **Label:** rare`,
`- **What happens:**`, `- **Where:**`, `- **Found:**` and `- **Date:**`.

## W-001 The `-v` help says "[default]", but verbose is off

- **Label:** rare
- **What happens:** `iAnnotateSV.py -h` shows `-v` as "make lots of noise [default]", but `-v` is `store_true` with no
  default, so a run is quiet unless `-v` is given.
- **Where:** `iAnnotateSV/iAnnotateSV.py`
- **Found:** 1.6.0 help-text review (roadmap L1)
- **Date:** 2026-12-29

## W-004 AddExternalAnnotations `-v` is always on

- **Label:** rare
- **What happens:** `AddExternalAnnotations.py -v` is `store_true` with default True, so verbose output cannot be
  turned off.
- **Where:** `iAnnotateSV/AddExternalAnnotations.py`
- **Found:** 1.6.0 help-text review (roadmap L1)
- **Date:** 2026-12-29

## W-005 AddExternalAnnotations `-ofp` is a prefix joined to `-o`, not a full path

- **Label:** rare
- **What happens:** the `-ofp` help says "Full path with prefix name for the output file", but the outputs are
  written to `<-o>/<-ofp>.txt` (and `.json`, `.xlsx`), so `-ofp` is a prefix inside the `-o` folder.
- **Where:** `iAnnotateSV/AddExternalAnnotations.py`
- **Found:** 1.6.0 help-text review (roadmap L1)
- **Date:** 2026-12-29

## W-006 The `-o` folder must exist

- **Label:** rare
- **What happens:** a run whose `-o` folder does not exist stops at once, because the run log opens there first
  (DEC-020); the help does not say the folder must exist.
- **Where:** `iAnnotateSV/iAnnotateSV.py`
- **Found:** 1.6.0 help-text review (roadmap L1)
- **Date:** 2026-12-29

## W-007 A short COSMIC census line stops the run with a bare IndexError

- **Label:** rare
- **What happens:** a COSMIC census line with fewer than 14 fields stops the run with a bare IndexError, which does
  not name the file, when an SV hits its gene.
- **Where:** `iAnnotateSV/AnnotateForCosmic.py`
- **Found:** 1.7.0 review (#94)
- **Date:** 2026-12-29

## W-008 An empty Counts cell in the COSMIC counts file raises ValueError

- **Label:** rare
- **What happens:** a COSMIC counts row with an empty Counts cell raises ValueError when an SV hits it.
- **Where:** `iAnnotateSV/AnnotateForCosmic.py`
- **Found:** 1.7.0 review (#94)
- **Date:** 2026-12-29

## W-009 Repeated index labels crash `AnnotateFactsAndProfile._Sv`

- **Label:** rare
- **What happens:** an SV table with repeated index labels crashes in `AnnotateFactsAndProfile._Sv`.
- **Where:** `iAnnotateSV/AnnotateFactsAndProfile.py`
- **Found:** 1.7.0 review (#94)
- **Date:** 2026-12-29

## W-011 The `-rf` range check uses the derived gene bounds

- **Label:** rare
- **What happens:** the `-rf` range check uses the derived gene bounds (`geneStart`, `geneEnd`), not the file's own
  `txStart` and `txEnd`.
- **Where:** `iAnnotateSV/iAnnotateSV.py`
- **Found:** 1.6.1 review (#85)
- **Date:** 2026-12-29

## W-012 `IntervalIndex` defines `__eq__` without `__hash__`

- **Label:** rare
- **What happens:** `IntervalIndex` defines `__eq__` without `__hash__`, so an index cannot be hashed.
- **Where:** `iAnnotateSV/IntervalIndex.py`
- **Found:** 1.6.1 review (#85)
- **Date:** 2026-12-29

## W-013 The repeat reader reports any pandas parse error as a coordinate error

- **Label:** rare
- **What happens:** any pandas parse error in a repeat file is reported as start and end columns that "could not be
  read as int64", with pandas' own message after it.
- **Where:** `iAnnotateSV/AnnotateForRepeatRegion.py`
- **Found:** 1.6.1 review (#85)
- **Date:** 2026-12-29

## W-014 No test for three warnings and stops of the external step

- **Label:** rare
- **What happens:** no test checks the DGV "not there" warning, which malformed-repeat stop fired, or that NaN
  coordinates give no RuntimeWarning.
- **Where:** `tests/test_external.py`
- **Found:** 1.6.1 review (#85)
- **Date:** 2026-12-29

## W-015 The goldens leave out several options and outputs

- **Label:** rare
- **What happens:** the goldens never run live OncoKB, `--rna`, a breakpoint `-c` file or hg38; the JSON and XLSX
  outputs have no golden. (`--profile none` has one since 1.8.0: `hg19_legacy` runs `--profile legacy`, its alias.)
- **Where:** `tests/test_golden.py`
- **Found:** 1.7.0 design
- **Date:** 2026-12-29

## W-016 `scripts/data_from_image.sh` reads `python3.10` site-packages

- **Label:** rare
- **What happens:** the script reads `python3.10` site-packages; it must move to `python3.12` with the first pin of a
  1.7.0 or later image, and the pin step of `.agents/rules/git-flow.md` should say so.
- **Where:** `scripts/data_from_image.sh`
- **Found:** 1.7.0 final review
- **Date:** 2026-12-29

## W-018 The Docker build warns that `FROM --platform` is a constant

- **Label:** rare
- **What happens:** the Docker build warns that `FROM --platform` should not be a constant (lines 3 and 14); a build
  argument would keep amd64 (DEC-026).
- **Where:** `Dockerfile`
- **Found:** 1.6.0 release run
- **Date:** 2026-12-29

## W-019 The 2014 COSMIC census file raises IndexError when passed with `-cc`

- **Label:** rare
- **What happens:** the 2014 COSMIC census file, `CosmicConsensus_transFeb2014.tsv`, when passed with `-cc`, raises
  IndexError on any hit; the default file is `cancer_gene_census.tsv`.
- **Where:** `iAnnotateSV/AnnotateForCosmic.py`
- **Found:** kept as in 1.6.0
- **Date:** 2026-12-29

## W-020 An empty `-cct` file raises EmptyDataError

- **Label:** rare
- **What happens:** an empty COSMIC counts file (`-cct`) raises pandas' EmptyDataError.
- **Where:** `iAnnotateSV/AnnotateForCosmic.py`
- **Found:** kept as in 1.6.0
- **Date:** 2026-12-29

## W-021 A UniProt file without a `name` column raises KeyError

- **Label:** rare
- **What happens:** a UniProt file (`-u`) without a `name` column raises KeyError.
- **Where:** `iAnnotateSV/AnnotationForKinaseDomain.py`
- **Found:** kept as in 1.6.0
- **Date:** 2026-12-29

## W-022 About 120 code breaks that no test catches

- **Label:** rare
- **What happens:** about 120 code breaks (mutations) that no test catches, listed in PR #89's body.
- **Where:** `tests/`
- **Found:** 1.6.2 mutation run (#89)
- **Date:** 2026-12-29

## W-024 The patient-identifier scan rules are loose

- **Label:** rare
- **What happens:** the `P-[0-9]{7}` rule has no word boundary, and its allowlist entry for `P-0000000` also covers
  `P-00000001`; the allowlist is not scoped to paths; the SSN pattern may hit future data.
- **Where:** `.gitleaks.toml`
- **Found:** phase 0 final review
- **Date:** 2026-12-29

## W-025 The pre-commit hook keeps gitleaks' colour codes

- **Label:** rare
- **What happens:** the pre-commit hook prints gitleaks' report with its colour codes; `--no-color` would drop them.
- **Where:** `.githooks/pre-commit`
- **Found:** phase 0 final review
- **Date:** 2026-12-29

## W-026 `make_test_slices.py` crashes on a short line and clears the data-folder override

- **Label:** rare
- **What happens:** the `split(b"\t", 3)[:3]` unpack in `slice_by_points` crashes on a blank or short line, and
  `full_path` pops `IANNOTATESV_DATA_DIR` from `os.environ` without saying so.
- **Where:** `scripts/make_test_slices.py`
- **Found:** phase 0 final review
- **Date:** 2026-12-29

## W-027 `run_cli` leaves the log file on the first test's folder

- **Label:** rare
- **What happens:** `run_cli` runs `main` in the test process, where `logging.basicConfig` configures root logging
  only once, so the FileHandler stays on the first test's temporary folder.
- **Where:** `tests/support.py`
- **Found:** phase 0 final review
- **Date:** 2026-12-29

## W-028 `tests/test_golden.py` ends with a blank line

- **Label:** rare
- **What happens:** `tests/test_golden.py` ends with a blank line (W391; W is not in the ruff select list).
- **Where:** `tests/test_golden.py`
- **Found:** phase 0 final review
- **Date:** 2026-12-29

## W-029 The ruff hook lints any absolute `.py` path when `CLAUDE_PROJECT_DIR` is unset

- **Label:** rare
- **What happens:** the PostToolUse hook matches `"$CLAUDE_PROJECT_DIR"/*.py`, so with the variable unset it lints any
  absolute `.py` path.
- **Where:** `.claude/settings.json`
- **Found:** phase 0 final review
- **Date:** 2026-12-29

## W-030 `test_budget.py` hides symilar's stderr, and its suite time leaves out start-up

- **Label:** rare
- **What happens:** the `symilar` run uses `check=True` with captured output, which hides symilar's stderr when it
  crashes; the junit time leaves out interpreter start and test collection.
- **Where:** `scripts/test_budget.py`
- **Found:** phase 0 final review
- **Date:** 2026-12-29

## W-031 `regen_golden.sh` calls a bare `python`

- **Label:** rare
- **What happens:** `scripts/regen_golden.sh` calls a bare `python`, so the project's environment must be first on
  PATH.
- **Where:** `scripts/regen_golden.sh`
- **Found:** phase 0 final review
- **Date:** 2026-12-29

## W-032 No test for the header-less DGV fallback or two `check_data.py` paths

- **Label:** rare
- **What happens:** no test checks the warning when a DGV header does not name its columns (the UCSC positions are
  used then), nor the oid-mismatch and sdist-prefix paths of `check_data.py`.
- **Where:** `tests/test_intervals.py`, `tests/test_check_data.py`
- **Found:** phase 0 final review
- **Date:** 2026-12-29

## W-033 `check_data.py dist` does not flag an LFS file missing from the wheel or sdist

- **Label:** rare
- **What happens:** `check_data.py dist` checks the LFS files a wheel or sdist holds but not that each is there; the
  release smoke run reads the four hg19 files, so a missing one of those fails there.
- **Where:** `scripts/check_data.py`
- **Found:** phase 0 final review
- **Date:** 2026-12-29

## W-034 The image's version, created and vcs-ref labels are empty

- **Label:** rare
- **What happens:** `release.yml` passes only `iAnnotateSV_VERSION` as a build argument, so the Dockerfile's
  `org.opencontainers.image.version`, `created` and `vcs-ref` labels are empty, and the image has no `title` label.
  The old docker-publish workflow set the title, description and version.
- **Where:** `.github/workflows/release.yml`, `Dockerfile`
- **Found:** phase 0 final review
- **Date:** 2026-12-29

## W-035 Publishing an older `X.Y.Z` tag moves `:latest` back

- **Label:** rare
- **What happens:** the publish job tags every image it pushes as `:latest`, so a release of an older version moves
  `:latest` back to it.
- **Where:** `.github/workflows/release.yml`
- **Found:** phase 0 final review
- **Date:** 2026-12-29

## W-036 The release jobs print the image IDs but do not compare them

- **Label:** rare
- **What happens:** the build and publish jobs each print the image ID (DEC-023), but nothing asserts that the two
  are equal.
- **Where:** `.github/workflows/release.yml`
- **Found:** phase 0 final review
- **Date:** 2026-12-29

## W-037 Building the image needs BuildKit, and nothing says so

- **Label:** rare
- **What happens:** the Dockerfile's `RUN --mount` (DEC-024) needs BuildKit, the default from Docker 23; older Docker
  needs `DOCKER_BUILDKIT=1`. No user doc or Dockerfile comment says so.
- **Where:** `Dockerfile`
- **Found:** phase 0 final review
- **Date:** 2026-12-29

## W-038 A malformed row in a user `--dgvFile` stops the run, even on a chromosome no SV touches

- **Label:** rare
- **What happens:** `ReadDGvFile` parses every row at read time, so a malformed row (too few fields, or a start or end
  that is not an integer) stops the run with a bare IndexError or ValueError that does not name the file, even when
  no SV is on that row's chromosome; 1.3.0 ignored such a row.
- **Where:** `iAnnotateSV/AnnotateForDGv.py`
- **Found:** phase 0 final review
- **Date:** 2026-12-29

## W-039 A field repeated within one entry is not reported

- **Label:** rare
- **What happens:** a field repeated within one entry of `.agents/decisions.md` or `.agents/waiting.md` is not
  reported; the last value wins.
- **Where:** `scripts/decisions.py`
- **Found:** decision-record branch, task reviews
- **Date:** 2026-12-29

## W-040 An entry may list itself in Status and Replaces

- **Label:** rare
- **What happens:** an entry that lists itself in Status and Replaces (`replaced by DEC-001` and
  `Replaces: DEC-001` on DEC-001) passes both checks.
- **Where:** `scripts/decisions.py`
- **Found:** decision-record branch, task reviews
- **Date:** 2026-12-29

## W-041 A reword-only `git commit --amend` passes the commit hook

- **Label:** rare
- **What happens:** the commit hook sees `git commit --amend` only as its newly staged changes, so a reword-only amend
  of a commit that touches governed paths passes the hook; CI's `range` catches it.
- **Where:** `.githooks/commit-msg`, `scripts/decisions.py`
- **Found:** decision-record branch, task reviews
- **Date:** 2026-12-29

## W-042 Deleting an active entry gives errors that never say entries are replaced

- **Label:** rare
- **What happens:** a commit that deletes an active entry is told to add its ID to `Decisions:`, then that the ID is
  not in the record; the message never says that entries are replaced, not deleted.
- **Where:** `scripts/decisions.py`
- **Found:** decision-record branch, task reviews
- **Date:** 2026-12-29

## W-043 A trailer failure in CI hides that run's lint and test results

- **Label:** rare
- **What happens:** the two decision steps in CI's `test` job run before lint and tests, so a trailer failure on
  Python 3.11 hides that run's lint and test results.
- **Where:** `.github/workflows/ci.yml`
- **Found:** decision-record branch, task reviews
- **Date:** 2026-12-29

## W-044 The edit-time note is skipped for a file in a nested worktree

- **Label:** rare
- **What happens:** when the session's folder is the main checkout and the edited file is under
  `.claude/worktrees/<name>/`, `show` matches the path relative to the main checkout, so no glob matches and no
  decision text is shown. The commit hook, run in the worktree, still checks the commit.
- **Where:** `scripts/decisions.py`
- **Found:** decision-record branch, review round 1
- **Date:** 2026-12-30

## W-045 A back-merge that brings two landed pull requests can fail the round order

- **Label:** rare
- **What happens:** if a release whose fix commits carry `Review-round` and then a hotfix without rounds both land on
  `master` before the back-merge, `range origin/develop master` sees rounded commits followed by unrounded ones and
  reports "carries no Review-round after a commit at round N", though each pull request passed on its own. Until it
  is fixed, back-merge from a branch at the first merge commit, then the second; a fix could reset the round at each
  first-parent merge.
- **Where:** `scripts/decisions.py`
- **Found:** decision-record branch, review round 1
- **Date:** 2026-12-30

## W-046 A Decisions line outside the last paragraph gets a misleading message

- **Label:** rare
- **What happens:** with `Decisions:` in one paragraph and another trailer, such as `Co-Authored-By:`, in a later one,
  the check reads only the last paragraph and asks for the `Decisions:` line that is already there. It fails closed,
  and `.agents/rules/corrections.md` states the rule; only the message misleads.
- **Where:** `scripts/decisions.py`
- **Found:** decision-record branch, review round 1
- **Date:** 2026-12-30

## W-047 DEC-007 states an order that later decisions changed

- **Label:** rare
- **What happens:** DEC-007 gives an order of work that DEC-033 changed, with no pointer to DEC-033, and its "Phase 0
  and plans 1 and 2 are done" is status, not a decision. Once the entry is on `develop`, a fix takes a new entry that
  replaces it.
- **Where:** `.agents/decisions.md`
- **Found:** decision-record branch, task reviews
- **Date:** 2026-12-30

## W-048 DEC-011 and DEC-027 read one-off rulings as standing rules without saying where

- **Label:** rare
- **What happens:** both entries generalize a phase 0 ruling. Their Source fields should add "read as a standing rule
  in the design, section 4a", and DEC-011's sentence "The task-start step (DEC-040) relies on it" has no source. Once
  the entries are on `develop`, a fix takes new entries.
- **Where:** `.agents/decisions.md`
- **Found:** decision-record branch, task reviews
- **Date:** 2026-12-30

## W-049 Some Source fields use the deleted plan's shorthand

- **Label:** rare
- **What happens:** the Sources of DEC-040, DEC-041 and DEC-043 cite the owner's answers by the deleted plan's names
  ("Yes and re-review", "forks exempt", "Defect or decision", "Fixes and requests", "design and plan reviews do not
  count"). "The design, section 7a, answer N" reads without the plan. Once the entries are on `develop`, a fix takes
  new entries.
- **Where:** `.agents/decisions.md`
- **Found:** decision-record branch, task reviews
- **Date:** 2026-12-30

## W-050 DEC-021 copies the allowlist of .gitleaks.toml

- **Label:** rare
- **What happens:** DEC-021 lists the entries of the `.gitleaks.toml` allowlist, so it goes stale when that file
  changes; a pointer to the file is enough.
- **Where:** `.agents/decisions.md`
- **Found:** decision-record branch, task reviews
- **Date:** 2026-12-30

## W-053 applies on a folder misses a decision that governs only a planned file in it

- **Label:** rare
- **What happens:** `decisions.py applies <folder>` reads the folder as its tracked files, so an entry whose only glob
  in that folder is a planned file (` (planned)`, not yet tracked) is not printed. Naming the planned file works.
- **Where:** `scripts/decisions.py`
- **Found:** decision-record branch, review round 1 fix
- **Date:** 2026-12-30

## W-054 The git-level range test reads the developer's global git ignore file

- **Label:** rare
- **What happens:** `test_gained_decisions` turns off global and system git config, but git still reads its default
  global ignore file (`$XDG_CONFIG_HOME/git/ignore`, else `~/.config/git/ignore`). If that file matches `a.py`,
  `README.md`, `docs/` or `.agents/`, `git add` fails and all four rows fail with a `CalledProcessError`. It fails
  loudly and never passes wrongly. Fix: `-c core.excludesFile=` set to `os.devnull` in the test's `git()` helper.
- **Where:** `tests/test_decisions.py`
- **Found:** decision-record branch, review round 4
- **Date:** 2026-12-30

## W-055 The run-start log says breakpoint mode reads the kinase fallback list

- **Label:** rare
- **What happens:** with a transcript list, `ReferenceSet.resolve` logs the provenance line for the set's
  `kinase_fallback_list`, but a `-c` breakpoint file (transcripts by SV id) puts the kinase step in breakpoint mode,
  which reads neither gene list, so the log names a file the run never reads. The output is right.
- **Where:** `iAnnotateSV/ReferenceSet.py`
- **Found:** 1.8.0 final review (minor 4)
- **Date:** 2026-12-31

## W-056 `check_data.py dist` holds each archive's package data in memory

- **Label:** rare
- **What happens:** `dist` reads every member under `iAnnotateSV/data/` of one archive into a dict before it checks
  the manifests, so a check holds that archive's whole unpacked package data in memory (the hg19 table included). It
  runs on a release machine, never in a user's run.
- **Where:** `scripts/check_data.py`
- **Found:** 1.8.0 final review (minor 8)
- **Date:** 2026-12-31

## W-057 A flag that names a package file skips the manifest compare

- **Label:** rare
- **What happens:** `ReferenceSet.resolve` compares a package file's sha256 with its manifest (R19) only when the run
  reads the file from the profile or the set. A flag's file is logged without a sha256 and never compared, so `-rf`,
  `-cc` or `-cct` that names the package's own file gets no warning when that file differs from its manifest. The
  run reads the same bytes either way.
- **Where:** `iAnnotateSV/ReferenceSet.py`
- **Found:** 1.8.0 pull request, CodeRabbit's review (round 2)
- **Date:** 2026-12-31

## W-058 A breakpoint `-c` run stops when the kinase fallback list is missing

- **Label:** rare
- **What happens:** with a transcript list, `ReferenceSet.resolve` reads the set's `kinase_fallback_list` through
  `helper.ManifestFile`, which stops the run when the file does not exist. A `-c` breakpoint file puts the kinase step
  in breakpoint mode, which reads neither gene list, so that run stops for a file it never reads; 1.7.0 did not open
  it. Only a broken install lacks the file, which ships in the package and is not in LFS. W-055 has the same cause.
- **Where:** `iAnnotateSV/ReferenceSet.py`
- **Found:** 1.8.0 pull request, CodeRabbit's review (round 2)
- **Date:** 2026-12-31

## W-059 `check_data.py` skips a named file that has no checksum entry

- **Label:** rare
- **What happens:** `check_manifests` finds a set's build files and a profile's wording files through their `sha256`
  keys, so a file field with no `sha256` entry is never checked (R60 asks for every named file) and the check reports
  0 problems. The run stops on such a manifest (`helper.CheckFileKeys`), and the tests resolve every shipped profile,
  so a shipped manifest with that gap fails the test suite.
- **Where:** `scripts/check_data.py`
- **Found:** 1.8.0 pull request, CodeRabbit's review (round 2)
- **Date:** 2026-12-31

## W-060 A set manifest whose `builds` is not an object raises a Python error

- **Label:** rare
- **What happens:** `ReferenceSet.read_set` calls `.items()` on `builds` before it checks that `builds` is an object,
  so `"builds": null` raises an `AttributeError` that names neither the manifest nor `builds` (R21 asks for a message
  that names the manifest).
- **Where:** `iAnnotateSV/ReferenceSet.py`
- **Found:** 1.8.0 pull request, CodeRabbit's review (round 2)
- **Date:** 2026-12-31

## W-061 A manifest path that is not a string raises a Python error

- **Label:** rare
- **What happens:** `helper.ManifestFile` passes a manifest's path value to `DataPath` unchecked, so `null` (for
  example `wording.hotspots`, or a set's file field) raises a `TypeError` from `os.path.join` that names neither the
  manifest nor the field (R21 asks for a message that names the manifest).
- **Where:** `iAnnotateSV/helper.py`
- **Found:** 1.8.0 pull request, CodeRabbit's review (round 2)
- **Date:** 2026-12-31

## W-063 DEC-047 does not say what product code covers

- **Label:** rare
- **What happens:** DEC-047 lists the agent files but never says what product code is, so it is unclear which side
  `docs/`, `scripts/decisions.py`, `.githooks/`, `.claude/settings.json` and the CI workflows fall on.
- **Where:** `.agents/rules/git-flow.md`, `.agents/decisions.md` (DEC-047)
- **Found:** one-change-per-pull-request pull request, review round 1
- **Date:** 2026-12-31

## W-064 "Based on develop" is stated two ways

- **Label:** rare
- **What happens:** `git-flow.md` says a dependent slice is based on `develop` after the one before has merged;
  DEC-047 says only "based on `develop`". "Based on" can mean the pull request's target or the branch it was cut from,
  so a branch cut from slice 1 with its pull request aimed at `develop` passes one reading.
- **Where:** `.agents/decisions.md` (DEC-047), `.agents/rules/git-flow.md`
- **Found:** one-change-per-pull-request pull request, review round 1
- **Date:** 2026-12-31

## W-065 DEC-047 does not say where an owner's new request during review goes

- **Label:** rare
- **What happens:** An owner's request during review (`Severity: request`, DEC-043) can be a second change, as DEC-044
  was added to #98; DEC-047 does not say whether it joins the pull request or gets its own.
- **Where:** `.agents/rules/git-flow.md`, `.agents/decisions.md` (DEC-047)
- **Found:** one-change-per-pull-request pull request, review round 1
- **Date:** 2026-12-31

## W-066 DEC-047's forced lines name only rule and contract lines

- **Label:** rare
- **What happens:** The exception names "a rule or contract line it makes stale", but a code change can also make an
  `AGENTS.md` Layout or Commands line, or a skill step, stale; whether those may ride with the code is unclear.
- **Where:** `.agents/decisions.md` (DEC-047), `.agents/rules/git-flow.md`
- **Found:** one-change-per-pull-request pull request, review round 1
- **Date:** 2026-12-31

## W-067 DEC-040 says range checks the commits not on develop

- **Label:** rare
- **What happens:** DEC-040 says CI checks each commit a pull request brings that is not already on `develop`, but
  `ci.yml` runs `decisions.py range "origin/$BASE_REF"`, so a release pull request is checked against `master`.
- **Where:** `.agents/decisions.md` (DEC-040)
- **Found:** harness prune audit
- **Date:** 2026-12-31

## W-068 decisions.py leaves Dependabot's commits out in two places

- **Label:** rare
- **What happens:** `gained_errors` and `range_errors` each filter out `dependabot[bot]` commits, so one behavior has
  two code paths and two `dependabot` test rows (DEC-037: make the code one path).
- **Where:** `scripts/decisions.py`, `tests/test_decisions.py`
- **Found:** harness prune audit
- **Date:** 2026-12-31

## W-069 No test row catches an Amends commit judged with its own trailers

- **Label:** rare
- **What happens:** `commit_errors` keeps only `Amends` from an Amends commit's trailers; replacing that line with
  `pass` fails no row of `tests/test_decisions.py`.
- **Where:** `scripts/decisions.py`, `tests/test_decisions.py`
- **Found:** harness prune audit
- **Date:** 2026-12-31

## W-070 git-flow.md gives step 5 to the owner and to an agent

- **Label:** rare
- **What happens:** the release steps say the owner does steps 4 and 5, but step 5 has the agent ask the owner and
  then run the Docs workflow.
- **Where:** `.agents/rules/git-flow.md`
- **Found:** harness prune audit
- **Date:** 2026-12-31

## W-071 The git flow decision has no entry

- **Label:** rare
- **What happens:** the owner's 2026-12-21 decision to follow git flow is stated in `git-flow.md` and AGENTS.md, but
  the record has no entry for it, though DEC-039 puts every project decision there.
- **Where:** `.agents/decisions.md`, `.agents/rules/git-flow.md`
- **Found:** harness prune audit
- **Date:** 2026-12-31

## W-072 The golden check accepts an ID that no entry or defect has

- **Label:** rare
- **What happens:** `_golden_errors` accepts any `Dnn` or `DEC-nnn` beside a changed row, so `D999` or `DEC-999`
  passes, while the `Decisions:` trailer is checked against the record.
- **Where:** `scripts/decisions.py`
- **Found:** harness prune, review round 1
- **Date:** 2026-12-31

## W-073 DEC-048 does not govern the files that state its rule

- **Label:** rare
- **What happens:** DEC-048's Governs leaves out `AGENTS.md` and `.agents/skills/golden-diff/SKILL.md`, which state
  and cite its rule, so `decisions.py applies` on them does not print it. DEC-041, which it replaced, governed them.
- **Where:** `.agents/decisions.md` (DEC-048)
- **Found:** harness prune, review round 1
- **Date:** 2026-12-31

## W-074 TID251 misses unusual spellings of sys.path

- **Label:** rare
- **What happens:** ruff's `TID251` does not flag `from sys import *` followed by `path.append(...)`,
  `getattr(sys, "path")`, `sys.__dict__["path"]` or `importlib.import_module("sys").path`, so DEC-049's ban holds
  only for the plain forms; review covers the rest.
- **Where:** `pyproject.toml`, `.agents/decisions.md` (DEC-049)
- **Found:** TID251 pull request, review round 1
- **Date:** 2026-12-31

## W-076 Bad input to the `.npz` reader and the converter gives unclear messages

- **Label:** rare
- **What happens:** a text file named `.npz` stops the run with numpy's message, which advises loading the file
  unsafely with `allow_pickle`, an option iAnnotateSV does not have. `ResourceIntervals.py to-npz` with a missing
  input file, or with a DGV value past int64, ends in a Python traceback instead of a message that names the file;
  `to-text` exits cleanly.
- **Where:** `iAnnotateSV/ResourceIntervals.py` (`NpzColumns`, `main`)
- **Found:** 1.9.0 compact repeat file, review round 1
- **Date:** 2027-01-01

## W-077 Test and slice-script polish left by the compact repeat file

- **Label:** rare
- **What happens:** the `format2.npz` row of `tests/test_external.py` passes on any stop that names the file, so it
  passed before the `.npz` check existed (its break still fails it); no row catches a bridge widened to other file
  names; two docstring lines of `tests/test_external.py` run to about 150 characters; `scripts/make_test_slices.py`
  does not say why it keeps the repeat file's first row (the D13 repeat the tests use) and writes its `mkdir` pair
  twice.
- **Where:** `tests/test_external.py`, `scripts/make_test_slices.py`
- **Found:** 1.9.0 compact repeat file, task reviews and review round 1
- **Date:** 2027-01-01

## W-078 A `.npz` interval file does not record whether it holds repeat or DGV rows

- **Label:** rare
- **What happens:** `ResourceIntervals.Read` takes any `.npz` with the expected arrays, so a DGV `.npz` passed to
  `-rr` (or a repeat `.npz` to `-dgv`) gives wrong labels with no message, and `to-text dgv` on a repeat `.npz`
  writes six columns under a five-name header. It needs a swapped path; R82 fixes the format.
- **Where:** `iAnnotateSV/ResourceIntervals.py` (`NpzColumns`, `main`)
- **Found:** 1.9.0 compact repeat file, review round 3
- **Date:** 2027-01-01

## W-079 A coordinate written with leading zeros does not round-trip through `.npz`

- **Label:** rare
- **What happens:** the spec (R82) says a repeat file in R81's format, or a slim DGV file, comes back byte for byte
  from `to-npz` and `to-text`; a start or end written as `001` comes back as `1`, because the parsers read coordinates
  as integers. No UCSC or slim file writes one.
- **Where:** `docs/superpowers/specs/2026-12-23-reference-sets-and-profiles.md` (R82), `iAnnotateSV/ResourceIntervals.py`
- **Found:** 1.9.0 compact repeat file, review round 4 (CodeRabbit)
- **Date:** 2027-01-01

## W-080 Read strands are never checked to be 0 or 1

- **Label:** rare
- **What happens:** `str1` and `str2` are used as given. `strandmatch` is true only for `+` with 0 and `-` with 1,
  so any other value is a mismatch on every transcript. The fusion prediction (`PredictFunctionForSV`) reads it that
  way in every run; with `--rna` the D23 step does too, and can then narrow the other breakpoint by it. The `--rna`
  junction rule does not read the strand. This predates D23.
- **Where:** `iAnnotateSV/PredictFunction.py` (`strandmatch`, `PredictFunctionForSV`), `iAnnotateSV/iAnnotateSV.py`
  (`pairByStrand`)
- **Found:** 1.9.0 D23 (issue #62), review round 1
- **Date:** 2027-01-01

## W-081 A false "does not cover" warning after the `--rna` step

- **Label:** rare
- **What happens:** in an `--rna` run with a gene list, where one gene name has body rows on both strands at a
  breakpoint and the read strands keep only the unlisted one, `FindCanonicalTranscript` logs that the listed
  transcript "does not cover the coordinates; using the lowest zone". It does cover them: the D23 step left it out.
  The pick follows the D23 rule; only the message is wrong.
- **Where:** `iAnnotateSV/FindCanonicalTranscript.py` (the warning when `ListedIndex` finds no listed transcript)
- **Found:** 1.9.0 D23 (issue #62), review round 2
- **Date:** 2027-01-01

## W-084 `build` takes a source's dates from `fetch.json` without checking its sha256

- **Label:** rare
- **What happens:** `build` copies each pinned source's `last_modified` and `downloaded` from the cache's
  `fetch.json` by file name, without checking that the record's sha256 is the pin's. A maintainer who puts a newer
  file in the cache by hand, under the same name, without rerunning `fetch`, gets the old file's dates in `set.json`
  `sources`; `fetch` itself refreshes a record whose sha256 differs.
- **Where:** `scripts/build_reference_set.py` (`pinned`, in `build`)
- **Found:** 1.9.0 refseq-2026-12 (PR 3), review round 2
- **Date:** 2027-01-01

## W-085 "Byte for byte" for the rebuilt tables needs the same zlib

- **Label:** rare
- **What happens:** the reference-sets page says the same inputs give the same tables, lists and COSMIC files byte
  for byte. The tables are gzip, and deflate output can differ between zlib builds, so a rebuild elsewhere can
  change the `.gz` bytes and their sha256 in `set.json` while the decompressed tables stay the same.
- **Where:** `docs/reference/reference-sets.md` (how to rebuild a set)
- **Found:** 1.9.0 refseq-2026-12 (PR 3), review round 2
- **Date:** 2027-01-01
