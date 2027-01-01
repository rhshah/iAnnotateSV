# Decisions

What does not belong here: operator HPC values (accounts, folders and hosts stay in the operator's local
settings), patient identifiers, secrets.

In the entries, "the findings spec" is `docs/superpowers/specs/2026-12-03-sv-annotation-findings-and-strategy.md`,
"the roadmap" is `docs/superpowers/plans/2026-12-19-iannotatesv-roadmap-library-annotations-api.md`, "the
reference-sets spec" is `docs/superpowers/specs/2026-12-23-reference-sets-and-profiles.md`, and "the design" is
`docs/superpowers/specs/2026-12-29-decision-record-and-review-cap-design.md`, which git history keeps once its pull
request deletes it.

The entry form. A heading line, `## DEC-nnn Title`, then one line per field, `- **Name:** value`; a line that starts
with two spaces continues the field above it.

- **Status** is `active` or `replaced by DEC-nnn`. An entry that replaces others also has
  `- **Replaces:** DEC-aaa, DEC-bbb`.
- **Date** says who decided: `YYYY-MM-DD (owner)` for the owner's decision, `YYYY-MM-DD (ruling)` for an agent's
  ruling, which the owner may overturn.
- **Governs** lists repository path globs in backticks, separated by commas: `**` spans whole directories, `*` and `?`
  stay within one path segment. A glob for a path that does not exist yet ends with ` (planned)`; every other glob
  matches a tracked file.
- **Decision**, **Why** and **Source** are required; **Not taken** is required when an option was rejected. Source
  names the owner's message (quoted) or the ruling's plan and reason. An entry holds one decision.

Before a change (the task-start step), before any design, plan or edit:

1. Name the files the change will touch and run `python3 scripts/decisions.py applies PATH...`.
2. Give each entry it prints a stance. `follows`: the change keeps it; it is listed and nothing is asked. `changes`:
   the change would alter or contradict it; it goes to the owner before work starts, one entry at a time, quoting the
   entry and what the change would do to it. The answer becomes a new entry. Work that depends on it waits; other
   work goes on.
3. Write the list down. A design and a plan each have a "Decisions that apply" section (ID, title, stance, one line
   on why). A change with no design names them in its first message to the owner, and only when an entry would
   change. The pull request body lists every applicable ID with its stance.

## DEC-001 Do not merge `feature/index_fix_py3`

- **Status:** active
- **Date:** 2026-12-03 (owner)
- **Governs:** `iAnnotateSV/AnnotationForKinaseDomain.py`
- **Decision:** The branch `feature/index_fix_py3` is not merged.
- **Why:** Its new `isinstance(transcriptIdx, int)` check rejects the `numpy.int64` that pandas returns for an index
  (checked with pandas 2.3.3 and numpy 2.0.0), so every kinase-domain lookup would return nothing. Its other changes
  alter no behaviour.
- **Source:** the findings spec, section 3, item 7, and section 1 (the `feature/index_fix_py2`,
  `feature/index_fix_py3` row).

## DEC-002 Annotations borrowed from other annotators

- **Status:** active
- **Date:** 2026-12-19 (owner)
- **Governs:** `iAnnotateSV/AnnotateForDGv.py`,
  `docs/superpowers/plans/2026-12-19-iannotatesv-roadmap-library-annotations-api.md`
- **Decision:** Adopted from the findings spec's table: population SV overlap (AnnotSV, gnomAD-SV; roadmap N2), HGVS
  (N1), genes spanned by deletions, duplications and inversions (N3), protein domains kept by each partner and RNA
  read-through and paralog flags (N4), Sequence Ontology terms and VCF in and out (N5, A). HGVS and population SV
  overlap come first. The DGV column stays as it is. The table's MANE Select row (the transcript set when the MSK
  profile is off on GRCh38) is replaced by the reference-sets spec (DEC-033).
- **Why:** Each item is learned from an annotator that has it (the table's "Learned from" column: AnnotSV, gnomAD-SV,
  VEP, Mutalyzer and VariantValidator, GATK SVAnnotate, Arriba, AGFusion, STAR-Fusion, SnpEff). The record gives no
  other reason.
- **Not taken:** germline ACMG CNV scoring, dozens of annotation sources, running as a VEP plugin.
- **Source:** `.agents/memory/decisions/2026-12-19-borrowed-annotations.md` (in git history), which cites the findings
  spec's section 4, "Borrowed from other annotators", and roadmap phase N.

## DEC-003 COSMIC 2014 files kept

- **Status:** active
- **Date:** 2026-12-19 (owner)
- **Governs:** `iAnnotateSV/data/cosmic/**`, `iAnnotateSV/AnnotateForCosmic.py`
- **Decision:** `CosmicConsensus_transFeb2014.tsv`, `cancer_gene_census.tsv` and `cosmic_fusion_counts.tsv` stay in
  the repository. Their versions are recorded in `iAnnotateSV/data/README.md`.
- **Why:** They are from 2014-era releases, when COSMIC was free for academic research.
- **Source:** `.agents/memory/decisions/2026-12-19-cosmic-2014-files-kept.md` (in git history), which cites the
  findings spec's section 1, "Bundled data", and section 4, "Data".

## DEC-004 Data stays in the repository, in Git LFS

- **Status:** active
- **Date:** 2026-12-19 (owner)
- **Governs:** `.gitattributes`, `iAnnotateSV/data/**`, `Dockerfile`, `scripts/check_data.py`
- **Decision:** Data files stay in this repository under Git LFS. The PyPI wheel and the GHCR image are both built
  from the repository and both carry the data; nothing is downloaded at run time. Only files of 1 MB or more are in
  LFS (narrowed on 2026-12-20). Ordinary CI runs on plain-git slices and downloads no LFS; how the full-assets check
  and the release get the LFS data is DEC-034.
- **Why:** The 1.3.0 wheel and image shipped LFS pointer files instead of data (D12), so an installed iAnnotateSV
  could not read its own reference files.
- **Not taken:** release assets and Zenodo.
- **Source:** `.agents/memory/decisions/2026-12-19-data-in-repo-lfs.md` (in git history), which cites the findings
  spec's section 4, "Data", and D12, and the phase 0 plan's Global Constraints.

## DEC-005 MSK profile on by default

- **Status:** active
- **Date:** 2026-12-19 (owner)
- **Governs:** `iAnnotateSV/Profile.py`, `iAnnotateSV/MskReport.py`, `iAnnotateSV/data/profiles/**`
- **Decision:** The MSK profile is on by default; `--profile none` turns it off. Panel gating only leaves the profile
  columns empty; fact columns are always written.
- **Why:** Facts are computed on the transcript iAnnotateSV chose for each site (this removes S1); the profile carries
  the canonical transcript list, the panel, the hotspot and tumour-suppressor lists, the kinase-domain ranges, the
  fallback OncoKB list and sv_annotator's wording rules.
- **Source:** `.agents/memory/decisions/2026-12-19-msk-profile-default-on.md` (in git history), which cites the
  findings spec's section 4, "Three layers in one tool", and plan 2's Global Constraints.

## DEC-006 OncoKB is a live call

- **Status:** active
- **Date:** 2026-12-19 (owner)
- **Governs:** `iAnnotateSV/OncoKB.py`
- **Decision:** OncoKB is a live call with the host's own token (`ONCOKB_TOKEN`). Only gene names and the SV type are
  sent. With no token or no network the OncoKB columns stay empty with one warning, and only the MSK wording's
  "fusion" or "rearrangement" choice falls back to the bundled January 2019 list. The token is never logged.
- **Why:** The record gives one reason, in the Decision: with the fallback, the profile columns stay stable on HPC,
  whose compute nodes may not reach the internet (the findings spec's section 6, an open question).
- **Not taken:** using the 2019 list as the source of OncoKB status.
- **Source:** `.agents/memory/decisions/2026-12-19-oncokb-live-call.md` (in git history), which cites the findings
  spec's section 4, "OncoKB", and the open question in section 6.

## DEC-007 Order of work

- **Status:** active
- **Date:** 2026-12-19 (owner)
- **Governs:** `docs/superpowers/plans/2026-12-19-iannotatesv-roadmap-library-annotations-api.md`
- **Decision:** Phase 0 (agent rules, tests, golden baseline, LFS-aware CI, release 1.3.1), then fix iAnnotateSV and
  fold in RNA mode (plan 1, 1.4.0), then merge sv_annotator (plan 2, 1.6.0: DEC-032 moved it from 1.5.0), then
  library and speed, then new annotations, then the hostable API, then the cohort check on HPC. Genome Nexus comes
  last and is optional. Phase 0 and plans 1 and 2 are done; DEC-036 and DEC-038 decide the speed work and when the
  library API comes.
- **Why:** Every later change is measured against a golden baseline. New annotations come after the speed work so
  they are written once, on the final engine, and population overlap gets the interval index it needs.
- **Source:** `.agents/memory/decisions/2026-12-19-order-of-work.md` (in git history; phase 0 added 2026-12-20, its
  update of 2026-12-21 points to DEC-032), which cites the findings spec's section 4, "Order", and section 5.

## DEC-008 Output rule

- **Status:** active
- **Date:** 2026-12-19 (owner)
- **Governs:** `iAnnotateSV/OutputColumns.py`, `iAnnotateSV/AnnotateFactsAndProfile.py`,
  `.agents/rules/output-contract.md`, `tests/fixtures/golden/**`
- **Decision:** With today's input format, the 1.3.0 columns of `_functional.txt` and `_Annotated.txt` (listed in
  `.agents/rules/output-contract.md`) keep their names, order and values, except where a listed defect fix applies.
  New results go in new columns after all of them, in both files. New inputs have their own outputs: VCF in gives
  annotated VCF out; the API returns JSON. What a changed golden row must name is DEC-041.
- **Why:** The record and the findings spec's section 4 state the rule without a reason; the spec's section 3, item
  6 (every behaviour change is visible) is why each changed golden row names its cause.
- **Source:** `.agents/memory/decisions/2026-12-19-output-rule.md` (in git history), which cites the findings spec's
  section 4, "Output rule", and `.agents/rules/output-contract.md` for the columns.

## DEC-009 Code hygiene and the staging rule

- **Status:** active
- **Date:** 2026-12-20 (owner)
- **Governs:** `**/*.py`, `.agents/rules/code-hygiene.md`, `pyproject.toml`
- **Decision:** The rules in `.agents/rules/code-hygiene.md`: no duplicated logic; no unused or commented-out code;
  module loggers configured only in `iAnnotateSV.main` and `AddExternalAnnotations.main`, never at import; comments
  and log messages updated with the code they describe; new and changed code meets the rules, and a changed function
  is brought up to them; no unrelated reformatting. ruff catches what a tool can see (`[tool.ruff.lint]` in
  `pyproject.toml`, run in the hook and in CI); review (`REVIEW.md`, the Hygiene pass) covers new copies under the cap
  and the accuracy of comments and messages.
  Duplication is capped at the baseline: `scripts/test_budget.py` counts duplicated lines in `iAnnotateSV/**/*.py`
  with pylint's `symilar` (its flags in `SYMILAR_ARGS`), and CI fails when the count rises above
  `MAX_DUPLICATE_LINES` in that file. Lowering the cap is free and it follows the baseline down; raising it needs a
  new entry.
  Files are staged by name; never `git add -A` or `commit -a`.
- **Why:** The owner asked for code hygiene in phase 0 (ruling R16: 54 ruff findings and import-time logging setup
  in eight modules were measured), and chose "cap at baseline" for duplication. Staging by name keeps the virtual
  environment, scratch files, LFS clean-filter artifacts and data out of commits.
- **Not taken:** removing every duplicate at once (in phase 0 it would have refactored core code that plan 1 then
  rewrote); review only.
- **Source:** `.agents/memory/decisions/2026-12-20-code-hygiene.md` (in git history), which cites the phase 0 plan's
  Global Constraints, "Code hygiene", and Task 3b; phase 0 rulings R16, R47 and the staging ruling
  (2026-12-20-phase0-rulings.md, in git history).

## DEC-010 hg38 parity; split the data per build only when the size check fails

- **Status:** active
- **Date:** 2026-12-20 (owner)
- **Governs:** `scripts/check_data.py`, `pyproject.toml`
- **Decision:** hg38 gets the same repeat, DGV and UniProt annotations as hg19 (roadmap L4). The large per-build
  files move into `iannotatesv-data-hg19` and `iannotatesv-data-hg38` PyPI packages, built from the same repository
  and required by the code package, only when the size check fails (a file in `dist/` over the limit of
  `scripts/check_data.py dist`). Adding the hg38 data is expected to trip it. Until roadmap L4, an hg38 run writes the
  repeat, DGV and UniProt columns empty, with one warning naming each missing file.
- **Why:** PyPI limits the size of each file (the findings spec's section 4, "Data"). Room was made before then
  without changing output: DGV slimmed to the five columns read (phase 0) and the repeat file in compact form
  (roadmap L3).
- **Source:** `.agents/memory/decisions/2026-12-20-hg38-parity-split-per-build.md` (in git history), which cites the
  findings spec's section 4, "Data", and the roadmap's Global Constraints and Task L4.

## DEC-011 The design and the plan are committed before any code

- **Status:** active
- **Date:** 2026-12-20 (owner)
- **Governs:** `docs/superpowers/**`
- **Decision:** A change's design (spec) and plan are committed on its branch before any code; in phase 0 they went in
  the branch's first commit.
- **Why:** The rulings record it as the owner's decision without a reason. The task-start step (DEC-040) relies on it:
  each design and plan lists the decisions that apply before the code exists.
- **Source:** the phase 0 rulings' "Owner decisions the rulings rest on" (2026-12-20-phase0-rulings.md, in git
  history).

## DEC-012 `.githooks/` also holds git-lfs's four shims

- **Status:** active
- **Date:** 2026-12-20 (ruling)
- **Governs:** `.githooks/**`
- **Decision:** `.githooks/` carries git-lfs's four shims (post-checkout, post-commit, post-merge, pre-push) beside
  the project's own hooks, and AGENTS.md says so.
- **Why:** `core.hooksPath` replaces `.git/hooks`; without the shims the pre-push upload of a new LFS object would not
  happen.
- **Source:** phase 0 ruling R4 (2026-12-20-phase0-rulings.md, in git history).

## DEC-013 Test slices stay under 1 MB, in plain git

- **Status:** active
- **Date:** 2026-12-20 (ruling)
- **Governs:** `tests/fixtures/slices/**`, `scripts/make_test_slices.py`
- **Decision:** Every test slice is under 1 MB and in plain git: no LFS for slices and no hook bypass.
- **Why:** The pre-commit hook blocks a staged file of 1 MB or more that is not in LFS.
- **Not taken:** LFS for a slice; a hook bypass.
- **Source:** phase 0 ruling R6 (2026-12-20-phase0-rulings.md, in git history).

## DEC-014 The hg18 and hg38 tables stay in plain git

- **Status:** active
- **Date:** 2026-12-20 (ruling)
- **Governs:** `.gitattributes`, `iAnnotateSV/data/references/hg18.sv.table.txt`,
  `iAnnotateSV/data/references/hg38.sv.table.txt`
- **Decision:** `references/hg18.sv.table.txt` and `references/hg38.sv.table.txt` stay in plain git, never LFS
  objects. They are the only exceptions to "1 MB or more goes in LFS", a rule that governs files added or changed
  (`.agents/rules/data-and-lfs.md`, rule 2). Changing either table needs a new entry.
- **Why:** Git history already holds them; moving them costs LFS bandwidth and would push hg38 tests onto slices.
- **Not taken:** moving them into LFS.
- **Source:** phase 0 ruling R14 (2026-12-20-phase0-rulings.md, in git history).

## DEC-015 The agent playbook pieces: Verifying block, mistakes list, golden deny, REVIEW.md, rules check

- **Status:** active
- **Date:** 2026-12-20 (ruling)
- **Governs:** `AGENTS.md`, `REVIEW.md`, `.agents/evals/rules-qa.md`
- **Decision:** AGENTS.md has a "Verifying your work" block (the commands and their healthy output, run before
  reporting done, the output pasted, the code fixed and never the test or the golden) and a "Things agents get wrong"
  list. Editing `tests/fixtures/golden/**` is denied (regeneration through `regen_golden.sh` is not affected).
  `REVIEW.md` holds the review passes (bugs, security and PHI, compliance with the spec, plan and rules), what
  Important means, at most five nits and a do-not-report list. `.agents/evals/rules-qa.md` holds the fresh-agent
  questions and their expected answers, rerun whenever AGENTS.md or the rules change.
- **Why:** These are the parts of the "AI-native SDLC playbook" that cost little and fit the phase 0 files.
- **Not taken:** for now, agent evals in CI (they need an API key and a budget), `.claude/agents` definitions,
  managed code review, an intent file flow and monitoring bands.
- **Source:** phase 0 ruling R15 (2026-12-20-phase0-rulings.md, in git history).

## DEC-016 ruff runs after each edit (PostToolUse hook)

- **Status:** active
- **Date:** 2026-12-20 (ruling)
- **Governs:** `.claude/settings.json`
- **Decision:** A Claude Code PostToolUse hook in `.claude/settings.json` runs `ruff check` on an edited `.py` file
  and feeds the findings back.
- **Why:** Guardrails at build time, as the playbook of DEC-015 suggests.
- **Source:** phase 0 ruling R17 (2026-12-20-phase0-rulings.md, in git history).

## DEC-017 Scripts may print (ruff T201 off for `scripts/*`)

- **Status:** active
- **Date:** 2026-12-20 (ruling)
- **Governs:** `pyproject.toml`
- **Decision:** ruff's per-file ignores exempt `scripts/*` from T201 (print); tests keep T201.
- **Why:** The scripts are command-line tools whose output is their job. `.agents/rules/code-hygiene.md` bans print
  only in package code, but ruff runs on the whole repository.
- **Source:** phase 0 ruling R18 (2026-12-20-phase0-rulings.md, in git history).

## DEC-018 Goldens change only through `regen_golden.sh`

- **Status:** active
- **Date:** 2026-12-20 (ruling)
- **Governs:** `tests/fixtures/golden/**`, `scripts/regen_golden.sh`
- **Decision:** Goldens are written only by `scripts/regen_golden.sh`. The deny on `tests/fixtures/golden/**` blocks
  Edit and Write there by design, so a scratch copy for a check goes in a temporary directory.
- **Why:** DEC-015's rule is to fix the code, never the test or the golden; the deny on the folder enforces it.
- **Source:** phase 0 ruling R20 (2026-12-20-phase0-rulings.md, in git history).

## DEC-019 Claude Code hooks exit 0 when they cannot run; the commit hooks and CI gate

- **Status:** active
- **Date:** 2026-12-20 (ruling)
- **Governs:** `.claude/settings.json`
- **Decision:** The PostToolUse hook exits 0 without output when ruff is not on PATH or the path is not a `.py` file
  inside the repository; the pre-commit hook and CI still gate.
- **Why:** A hook that blocks an edit on a machine without ruff helps nobody.
- **Source:** phase 0 ruling R21 (2026-12-20-phase0-rulings.md, in git history).

## DEC-020 The run log `<prefix>_iAnnotateSV.log` is kept

- **Status:** active
- **Date:** 2026-12-20 (ruling)
- **Governs:** `iAnnotateSV/iAnnotateSV.py`
- **Decision:** A run writes `<prefix>_iAnnotateSV.log` beside its outputs: `main`'s `logging.basicConfig` has
  `filename=`. So a missing output folder stops the run at `basicConfig`, before the first output is written.
- **Why:** It is what `basicConfig` always meant to do (import-time handlers used to make it a no-op) and what the
  owner asked for; no annotation output changes. It is undone by dropping `filename=` from `basicConfig`.
- **Source:** phase 0 ruling R30 (2026-12-20-phase0-rulings.md, in git history).

## DEC-021 Known-fake identifiers are silenced by fingerprint, not by path or pattern

- **Status:** active
- **Date:** 2026-12-20 (ruling)
- **Governs:** `.gitleaksignore`, `.gitleaks.toml`
- **Decision:** A gitleaks finding on a known-fake identifier in git history is silenced by its fingerprint in
  `.gitleaksignore`, not by a path or regex allowlist. (The two documented placeholders, `P-0000000` and
  `C-000000-L000`, are the only allowlist entries in `.gitleaks.toml`.)
- **Why:** The finding is in history that a later edit cannot remove; a fingerprint keeps the rule fully active for
  every other line and commit.
- **Not taken:** a path or regex allowlist.
- **Source:** phase 0 ruling R36 (2026-12-20-phase0-rulings.md, in git history).

## DEC-022 Publish only from a tag

- **Status:** active
- **Date:** 2026-12-20 (ruling)
- **Governs:** `.github/workflows/release.yml`
- **Decision:** The release workflow publishes only for a tag push, or for a manual run with `publish` true on a tag
  ref: `if: github.event_name == 'push' || (inputs.publish && github.ref_type == 'tag')`.
- **Why:** The owner tags releases, and a publish from an untagged branch would bypass that.
- **Source:** phase 0 ruling R40 (2026-12-20-phase0-rulings.md, in git history).

## DEC-023 Publish the image that was smoke-tested, never a rebuild

- **Status:** active
- **Date:** 2026-12-20 (ruling)
- **Governs:** `.github/workflows/release.yml`
- **Decision:** The publish job pushes the image the build job smoke-tested (save, artifact, load, tag, push; no
  rebuild), and both jobs print the image ID. `packages: write` stays in the publish job only.
- **Why:** What was tested must be what ships.
- **Not taken:** building the image again in the publish job.
- **Source:** phase 0 ruling R41 (2026-12-20-phase0-rulings.md, in git history).

## DEC-024 The image installs the wheel through a bind mount

- **Status:** active
- **Date:** 2026-12-20 (ruling)
- **Governs:** `Dockerfile`
- **Decision:** The Dockerfile installs the wheel with
  `RUN --mount=type=bind,from=build,source=/wheels,target=/wheels pip install ...`. Building the image needs
  BuildKit.
- **Why:** `COPY` leaves the data in a layer, so the image would carry the data twice.
- **Not taken:** `COPY` then `rm`.
- **Source:** phase 0 ruling R42 (2026-12-20-phase0-rulings.md, in git history).

## DEC-025 One pointer-and-hash check for `tree` and `dist`; `dist` with no files fails

- **Status:** active
- **Date:** 2026-12-20 (ruling)
- **Governs:** `scripts/check_data.py`
- **Decision:** `check_data.py tree` and `dist` share one helper for the pointer-then-sha256 check, and `dist` with
  no files exits 1.
- **Why:** No duplicated code, and a check that checked nothing must not pass a release.
- **Source:** phase 0 ruling R43 (2026-12-20-phase0-rulings.md, in git history).

## DEC-026 The image stays `linux/amd64`

- **Status:** active
- **Date:** 2026-12-20 (ruling)
- **Governs:** `Dockerfile`
- **Decision:** The Dockerfile keeps `FROM --platform=linux/amd64`, so the published image is `linux/amd64`.
- **Why:** The published image stays amd64, like 1.3.0. The cost: local runs on arm64 are emulated and slow.
- **Not taken:** a plain `FROM`.
- **Source:** phase 0 ruling R44 (2026-12-20-phase0-rulings.md, in git history).

## DEC-027 Changes to what agents may do go to the owner

- **Status:** active
- **Date:** 2026-12-20 (ruling)
- **Governs:** `.claude/settings.json`, `CLAUDE.md`, `.agents/rules/security.md`
- **Decision:** A change to `.claude/settings.json`, `CLAUDE.md` or `.agents/rules/security.md` that sets what agents
  here may do goes to the owner, not into a fix wave, even when a review agent asks for it.
- **Why:** These files set what agents here may do, and in R45's case a review agent asked for the change.
- **Source:** phase 0 ruling R45 (2026-12-20-phase0-rulings.md, in git history), on the tag-guard changes the phase 0
  final review found.

## DEC-028 GHCR first, PyPI last, no skip-existing

- **Status:** active
- **Date:** 2026-12-20 (ruling)
- **Governs:** `.github/workflows/release.yml`
- **Decision:** The publish job logs in and pushes to GHCR first and uploads to PyPI last, with no skip-existing
  option.
- **Why:** PyPI refuses a second upload of one version, so a re-run then retries only what failed.
- **Not taken:** a skip-existing option.
- **Source:** phase 0 ruling R46 (2026-12-20-phase0-rulings.md, in git history).

## DEC-029 The deny entries for tags and pushes

- **Status:** active
- **Date:** 2026-12-20 (owner)
- **Governs:** `.claude/settings.json`, `CLAUDE.md`, `.agents/rules/security.md`
- **Decision:** `.claude/settings.json` denies `git tag *` (it replaced the `-a`, `-s` and `-d` entries),
  `git push * tag *`, `gh release create*` and `git -C * push*`, beside the deny entries for pushes to `develop` and
  `master`. `CLAUDE.md` and `.agents/rules/security.md` say exactly what is denied. A bare `git push origin <tag>` is
  still not matched, and the tag ruleset does not stop an agent (DEC-030). An agent lists tags with
  `git show-ref --tags`, since `git tag -l` is denied.
- **Why:** The owner said yes to these entries after the phase 0 final review found that a lightweight `git tag`,
  `git push origin 1.3.1` and `gh release create` were not denied, while a tag push publishes (DEC-022).
- **Not taken:** `git push *.*.*`, which would also block branches such as `release/1.3.1`.
- **Source:** phase 0 ruling R49, the owner's decision on R45 (2026-12-20-phase0-rulings.md, in git history).

## DEC-030 Rulesets on `develop`, `master` and release tags; the agent asks before each merge

- **Status:** active
- **Date:** 2026-12-20 (owner)
- **Governs:** `.agents/rules/git-flow.md`, `.agents/rules/security.md`
- **Decision:** The agent applies the GitHub settings with the owner's login:
  - required checks on `develop` and `master`, from GitHub Actions: `test (3.11)`, `test (3.12)`, `test (3.13)`,
    `test (3.14)` and `secrets-scan`;
  - `develop` and `master` rulesets: no deletion, no force push, pull request required, no bypass;
  - a `release tags` ruleset on `refs/tags/*.*.*`: only repository admins create, move or delete those tags.
  The agent asks the owner before each merge into `develop` or `master` and before each manual run of `release.yml`,
  one at a time. The owner pushes the tag.
- **Why:** Rulesets that bind every login, the owner's included, bind agents too, so a change reaches `develop` or
  `master` only through a pull request with green checks. The tag ruleset lets the owner's admin login through, and an
  agent works with that login, so for tags the deny list and `.agents/rules/security.md` are the control (DEC-029).
- **Source:** phase 0 ruling R50 (2026-12-20-phase0-rulings.md, in git history); its check list is now
  `test (3.11)` to `test (3.14)` and `secrets-scan` (owner, 2026-12-29).

## DEC-031 Test rules, budget and the four phase 0 defaults

- **Status:** active
- **Date:** 2026-12-20 (owner)
- **Governs:** `tests/**`, `scripts/test_budget.py`, `.agents/rules/testing.md`
- **Decision:** Rules: a new case is a row in a table (DEC-037 says when a case is new); four kinds of test (goldens,
  case tables, the sv_annotator oracle with its known-differences list, at most five failure-mode tests per plan)
  plus network-boundary tests; a new test function states the bug only it catches; test files are named by module or
  behaviour; mocks only at the network boundary; fixtures hold only what the cases use; deleting covered tests is part
  of the work.
  Caps: the constants of `scripts/test_budget.py` (the fast-suite time, test lines against source lines, the number
  of test functions, banned test file names; `.agents/rules/testing.md` lists them). Raising a cap needs a new entry.
  Defaults: a cap exceeded fails CI; a shared plugin for `qa-check`, review rounds and the HPC rules comes later, as
  its own job across repositories, and the skills live in this repository until then; the phiward configuration
  comes at roadmap phase V, when clinical SV calls are first read; release 1.3.1 ended phase 0 (done).
- **Why:** The earlier nose suite never ran in CI (the findings spec's section 1), so the rules keep a small suite that
  runs on every change. The owner confirmed the four defaults on 2026-12-20.
- **Not taken:** `--report-only` in CI, with CI printing the numbers and a reviewer deciding.
- **Source:** `.agents/memory/decisions/2026-12-20-test-rules-and-budget.md` (in git history), which cites the phase 0
  plan's "Defaults" and Global Constraints and `.agents/rules/testing.md`.

## DEC-032 Plotting removed in 1.5.0

- **Status:** active
- **Date:** 2026-12-21 (owner)
- **Governs:** `iAnnotateSV/iAnnotateSV.py`, `pyproject.toml`
- **Decision:** Release 1.5.0 removed plotting: `-p/--plotSV`, `VisualizeSV.py`, `iAnnotateSV.plotSV`, the example
  plot in the docs, and the three dependencies only plotting used (biopython, reportlab, Pillow). A run that passes
  `-p` stops before it writes anything, with a message saying plotting was removed. There was no 1.4.1 hotfix, and the
  sv_annotator merge (plan 2), planned as 1.5.0, became 1.6.0. The UniProt domain file (`UcscUniprotdomainInfo/`,
  `-u`) stays, as the kinase-domain columns read it; no output column changed. Roadmap Task L1's planned `plot` extra
  is dropped. Read-based confidence for manual review is roadmap Task X3, not planned.
- **Why:** The owner, 2026-12-21: the plots were meant to help manual review, "so we can skip it for now"; and "why
  not just go to 1.5.0 directly if these are going to go away?". `-p` was opt-in and no test, script, CI job or image
  smoke test ran it. The three packages were imported only by `VisualizeSV.py` and carried every open Dependabot
  advisory of the runtime dependencies at the time (55; some fixed only in a Pillow that needs a newer Python, one
  with no fix), and reportlab had no wheel for Python 3.12. Cost accepted: a breaking change with no warning release;
  1.4.0 stays installable for anyone who needs the plots, with its advisories.
- **Not taken:** a 1.4.1 that would only have patched Pillow, which 1.5.0 removes.
- **Source:** `.agents/memory/decisions/2026-12-21-plotting-removed-in-1-5-0.md` (in git history).

## DEC-033 The reference-sets spec holds the 1.8.0 to 2.0.0 decisions until it is deleted

- **Status:** replaced by DEC-050
- **Date:** 2026-12-23 (owner)
- **Governs:** `docs/superpowers/specs/2026-12-23-reference-sets-and-profiles.md`, `iAnnotateSV/data/references/**`,
  `iAnnotateSV/data/canonicalInfo/**`, `iAnnotateSV/data/profiles/**`, `iAnnotateSV/FindTranscript.py`,
  `iAnnotateSV/FindCanonicalTranscript.py`
- **Decision:** The owner's decisions P1-P26 in the reference-sets spec's section 2, the items of its section 16 the
  owner accepts, and the answers to its section 17 questions bind the 1.8.0 to 2.0.0 work: reference sets, profiles,
  the table builder, the switch of the default and the separators inside cells. They stay in that spec while it is
  being built, and its P, Q and R numbers keep their meaning there (its R numbers are not the phase 0 rulings'). When
  the spec is deleted, each of its decisions that still binds becomes its own entry (`.agents/rules/docs.md`).
- **Why:** The spec is still being built; copying its decisions now would hold each fact in two places (one source
  per fact, `.agents/rules/docs.md`).
- **Not taken:** copying the spec's decisions into this record now.
- **Source:** the reference-sets spec's sections 2, 16 and 17 (P, Q, R numbers); the design, section 6.8.

## DEC-034 CI takes the LFS data from the pinned release image

- **Status:** active
- **Date:** 2026-12-24 (owner)
- **Governs:** `.github/workflows/full-assets.yml`, `.github/workflows/release.yml`, `.github/data-image.txt`,
  `scripts/data_from_image.sh`
- **Decision:** No workflow checks out with `lfs: true`. `full-assets.yml` and `release.yml` check out without LFS and
  run `scripts/data_from_image.sh`: it takes each LFS file from the release image pinned by digest in
  `.github/data-image.txt`, keeps it only when its sha256 equals its pointer's oid, and downloads from Git LFS only the
  files that fail that test (new or changed after that release). `check_data.py tree` then checks the whole tree.
  `full-assets.yml` runs on pull requests and by hand only, not on the push that merges a change or on a tag. After a
  release that changes an LFS file, the pin moves to that release's image (`.agents/rules/git-flow.md`, step 5).
  Agents working locally use the LFS files already in the main checkout's `.git/lfs/objects`.
- **Why:** The owner, 2026-12-24, after GitHub's notice that 9.02 GB of the account's 10.0 GB of monthly LFS bandwidth
  was used: "Yes do both and use local copy of the data if needed", and "We did something similarly to krewlyzer
  should we check that?". Every full-assets and release run downloaded every LFS file, and one data change ran
  full-assets up to five times. GitHub Packages is free for public packages and a GHCR pull does not count against
  LFS; the image already carries the data. krewlyzer moved to the same pattern when it hit its LFS budget.
- **Not taken:** an Actions cache of `.git/lfs`. Its caches are per branch and dropped after 7 days without use, so
  quiet weeks and new pull requests would download the data again, and a checkout with `lfs: true` downloads before
  any step can cache.
- **Source:** `.agents/memory/decisions/2026-12-24-ci-data-from-release-image.md` (in git history); it narrows
  DEC-004, and both stay active.

## DEC-035 Finished specs and plans are deleted; the findings spec stays

- **Status:** active
- **Date:** 2026-12-25 (owner)
- **Governs:** `docs/superpowers/**`, `.agents/rules/docs.md`
- **Decision:** A spec or plan under `docs/superpowers/` is deleted in the pull request that finishes its work. The
  findings spec is kept, because many files cite its sections: its defect register, output rule and open questions
  are still in use. The rule and the steps before a deletion are in `.agents/rules/docs.md`, "Specs and plans".
  Deleting keeps the tree tidy but does not unpublish: git history keeps every deleted file.
- **Why:** The owner, 2026-12-25, after asking why specs are committed to the public repository: "when we finish one
  specs implementation we should also delete it if we are keeping in the repo", then "Keep findings spec, delete the
  rest when done".
- **Not taken:** moving specs and plans out of the public repository (agents and contributors would lose the files the
  rules cite); trimming them; deleting the findings spec after moving its parts elsewhere.
- **Source:** `.agents/memory/decisions/2026-12-25-delete-finished-specs-and-plans.md` (in git history).

## DEC-036 Speed comes from a numpy interval index, not polars or Rust

- **Status:** active
- **Date:** 2026-12-25 (owner)
- **Governs:** `iAnnotateSV/IntervalIndex.py`, `pyproject.toml`
- **Decision:** The per-breakpoint lookups (transcripts, repeats, DGV, kinase domains) use a sorted numpy interval
  index built once per run, and the COSMIC files are read once per run. pandas stays; polars and a Rust core are not
  used. It shipped as the patch 1.6.1: it fixed how the code scales and changed no output, option or dependency.
  Reopen when the benchmark (`docs/benchmarks.md`) shows that the Python logic left after the index dominates at 100k
  SVs and that a run of that size matters (the hosted API, cohort runs).
- **Why:** Measured on 2026-12-24 (hg19, the 1.6.0 code): 92 to 95% of a run's time went to whole-table scans per
  breakpoint, and 1,000 SVs took about 10 minutes. A lookup took about 0.25 s (transcripts) and 0.1 s (repeats); 5 to
  18 µs with a numpy index; with polars `join_where`, 4 to 17 µs at 100k breakpoints but 312 to 1,500 µs at 1k. numpy
  and polars gave the same matches in the same order. The owner:
  "I am leaning just towards index as it does not make sense to port to polars or rust for couple of seconds", then,
  on the version, "1.6.1 patch".
- **Not taken:** polars (roadmap L5): no lookup gain over the index, a new dependency, and every module rewritten
  with output that must stay byte-identical across two dataframe libraries. A Rust core (PyO3 and maturin, as in
  krewlyzer and gbcms): about 10 ms of Python logic per SV is left after the index (an estimate), and Rust would need
  one wheel per platform, each carrying the data until roadmap L4 splits it, a Rust toolchain for contributors, and
  the site, frame, fusion and MSK wording rewritten byte-identical. 1.7.0 as the version: a minor adds opt-in
  features, and the index adds none.
- **Source:** `.agents/memory/decisions/2026-12-25-index-not-polars-or-rust.md` (in git history); it amends the
  reference-sets spec's R52 and roadmap L5.

## DEC-037 One test per behavior, not per input

- **Status:** active
- **Date:** 2026-12-28 (owner)
- **Governs:** `tests/**`, `.agents/rules/testing.md`
- **Decision:** A behavior gets one input. A second input for a behavior already checked, or a table run again over a
  variant of its inputs, is a duplicate. Each row is proved by a break (a mutation of the code it guards) that it
  alone catches; a row no break needs is deleted, and a behavior no row catches gets one. Where one behavior has two
  code paths and so needs two inputs, the code is made one path. Pull requests that add or change rows list behavior,
  input and break. The rule is `.agents/rules/testing.md`, rule 1; it sharpens DEC-031's "a new case is a row in a
  table", which said where a case goes but not when a case is new.
- **Why:** The owner, 2026-12-28: "as we move forward make sure to optimize testing so it does not get too many test
  and all test are there for a reason", then "One test per behavior, not per input". Its first use, the D13 fix (PR
  #88, 1.6.2), showed why every row is proved by a break: dropping a shared header line silently left the minimum and
  maximum width tracking untested until a mutation run caught it.
- **Not taken:** a mutation-testing tool in CI. The breaks are chosen by hand for the code a change touches; a tool
  would add a dependency and minutes to every run for a suite this size.
- **Source:** `.agents/memory/decisions/2026-12-28-one-test-per-behavior.md` (in git history).

## DEC-038 pandas 3 at the edges; the library API waits for 2.0.0

- **Status:** active
- **Date:** 2026-12-28 (owner)
- **Governs:** `pyproject.toml`, `docs/superpowers/plans/2026-12-19-iannotatesv-roadmap-library-annotations-api.md`
- **Decision:** 1.7.0 moved to pandas 3 and a newer numpy on Python 3.11 or newer (the pins are in
  `pyproject.toml`), with output unchanged: TSV byte for byte, JSON and XLSX the same values and types. The code
  changed only where pandas 3 breaks or where a cell is written into a typed column: the external step builds one
  list per column and assigns it once (`Cosmic_Fusion_Counts` as `object`, so a count stays a number), the appended
  fact columns are built from one list per row, the SV file is read once and the three outputs are written by one
  function, every read passes `keep_default_na` as a bool, and the repeat labels keep the file's text. Roadmap L1 (an
  importable package with `annotate()`) waits until 2.0.0 has shipped, then starts from the pieces the roadmap lists.
- **Why:** pandas 3 refuses `keep_default_na='True'`, and with its string dtype a COSMIC count written cell by cell
  into a text column raises `TypeError`; writing the count as text would change the JSON. Lists built first and
  assigned once write no cell into a typed column, put each column's value in one place (where 2.0.0's separators
  change), and give per-SV values the shape a later `annotate()` returns. An independent review narrowed the work: no
  fixed types on the SV reads, no change to the transcript pick, no reference-load rework. The owner: "Yes lets do it
  meticulously and make sure to keep code hygiene".
- **Not taken:** patching the break where it is (the count as text changes the JSON; an `object` column alone keeps
  the cell-by-cell writes that 2.0.0's separators would rework anyway). Roadmap L1 now: profile and settings
  resolution change in 1.8.0 and the defaults and separators in 2.0.0, so an API published in 1.7.0 would break
  twice, and L1's in-memory pipeline carries output risk that should not ship with a dependency move.
- **Source:** `.agents/memory/decisions/2026-12-28-pandas-3-at-the-edges.md` (in git history).

## DEC-039 One decision record, and how it changes

- **Status:** active
- **Date:** 2026-12-29 (owner)
- **Governs:** `.agents/decisions.md`, `scripts/decisions.py`
- **Decision:** Every project decision is one entry in `.agents/decisions.md`, in the form its header gives, oldest
  first, with IDs never reused; `scripts/decisions.py check` keeps it well formed, and CI runs it. A decision is added
  as a new entry in the same commit as the change it decides. An active entry's Decision is never rewritten: a change
  is a new entry with `Replaces:`, and the old entry's Status becomes `replaced by DEC-nnn` in the same commit. Only a
  typo, a broken link, or a Governs glob that follows a file that moved or was deleted is fixed in place; an entry not
  yet on `develop` may still be edited in its own pull request. Entries are never deleted. A conflict between two
  decisions goes to the owner, quoting both entries and what each would do to the change at hand; the dependent work
  waits and the answer becomes a new entry. The agent never picks a winner. A rule file, spec, plan or doc that
  disagrees with an active entry is fixed in the same change, citing the ID. The record replaced the 17 files of
  `.agents/memory/decisions/` and that folder's README.
- **Why:** The owner's note (2026-12-29): keep one decision record in the project, and add a set way to settle a
  conflict between two decisions and to add or update one. Decisions spread over many files get missed or undone
  (the design, section 1).
- **Not taken:** one file per decision with a generated index (two things to read, an index CI must keep current, and
  "one record" becomes a folder); a YAML data file with a generated page (hardest to read and edit by hand, and the
  only rule file not in Markdown). Both are in the design, section 5.
- **Source:** the owner's note, "One file"; the design, sections 6.1 and 6.2.

## DEC-040 Decisions are read before work and checked after

- **Status:** active
- **Date:** 2026-12-29 (owner)
- **Governs:** `.claude/settings.json`, `.githooks/commit-msg`, `.github/workflows/ci.yml`, `AGENTS.md`,
  `scripts/decisions.py`
- **Decision:** Before work, the task-start step of this record's header: the agent runs
  `python3 scripts/decisions.py applies PATH...` on the files the change will touch, gives each entry a stance, and
  asks the owner about every entry the change would alter. At session start, a `SessionStart` hook in
  `.claude/settings.json` lists the active entries (`decisions.py index --hook`). At edit time, a `PreToolUse` hook on
  Edit, Write and NotebookEdit gives the full text of the active entries that govern the file, once per session and
  agent (`decisions.py show`). Both hooks inform and never block (DEC-019): they exit 0 with no output when `python3`
  or the record is missing.
  After work, a commit whose paths an active entry governs, or that adds, replaces or removes an entry, carries
  `Decisions: DEC-nnn, ...` naming each. `.githooks/commit-msg` refuses a commit that lacks it, and refuses the commit
  when `python3` is missing. CI's `test` job, on Python 3.11, runs `decisions.py check` on every push and pull request,
  and `decisions.py range` on a pull request's commits that are not already on `develop`, each against the record in
  its own tree. `range` also fails when an active entry that the base branch gained after the pull request's branch
  forked governs a path those commits change; merging the base branch in clears it, and the pull request gives that
  entry a stance. A pushed commit that fails the check is never rewritten: a later empty commit
  (`git commit --allow-empty`) carries `Amends: <sha>` and the trailers the named commit lacked.
  Not checked: commits by `dependabot[bot]`, commits older than the pull request's base, and the commits of a pull
  request from a fork (its record is still checked).
- **Why:** The owner's note (2026-12-29): have the harness make the agent read the record before the work and check
  against it after. A rule that is only written down is not kept; a check that fails is (the design, section 1). The
  task-start step was the owner's answer, "Yes and re-review"; forks were exempted by the owner (the design, section
  7a, answer 3). A decision another pull request lands while this one is open never reaches this one's commits, which
  are checked against their own record; the owner chose a check for it (2026-12-30).
- **Not taken:** PR labels in place of commit trailers: each label is a GitHub change the owner would be asked about,
  and CI would trust whatever label is set (the design, section 5). A written rule alone to rerun `applies` before a
  merge: it holds only while every agent remembers it.
- **Source:** the owner's note; "Yes and re-review" (task start); forks exempt; the design, sections 6.3 and 6.4;
  "Yes add" (2026-12-30), for the decisions a base branch gains.

## DEC-041 A changed golden row names its defect ID or a DEC ID

- **Status:** replaced by DEC-048
- **Date:** 2026-12-29 (owner)
- **Governs:** `tests/fixtures/golden/**`, `AGENTS.md`, `REVIEW.md`,
  `.agents/rules/output-contract.md`, `.agents/skills/golden-diff/SKILL.md`
- **Decision:** A commit that changes a golden names, for every changed row, its defect ID (the findings spec's
  section 2) or the DEC ID of the decision it follows. A changed row with neither is a bug: the code is fixed, not the
  golden. This settles AGENTS.md invariant 6, which asked for a defect ID only, against
  `.agents/rules/validation-gates.md`, which also accepted "the decision it follows"; both came in one commit
  (9cfeed2, 2026-12-20), so neither was newer. AGENTS.md, `.agents/rules/validation-gates.md` and `REVIEW.md` give
  this rule.
- **Why:** The owner's answer (2026-12-29), the first use of the way to settle a conflict between two rules (the
  design, section 6.2).
- **Not taken:** a defect ID only, as AGENTS.md invariant 6 asked.
- **Source:** the owner's answer, "Defect or decision"; the design, section 6.2.

## DEC-042 Corrections are labelled; rare ones wait

- **Status:** active
- **Date:** 2026-12-29 (owner)
- **Governs:** `.agents/waiting.md`, `.agents/rules/corrections.md`, `REVIEW.md`
- **Decision:** Every finding (a review finding, a CI failure, an owner or user report) gets a label by its effect
  before work on it starts:
  - `leak`: protected data exposed or about to be (a patient identifier, the OncoKB token, an operator's HPC values).
    Fixed first, before any other work; the finding never quotes the value.
  - `user`: a problem a real user hits (wrong output, a crash on valid input, a documented use that fails, a broken
    install or release). Fixed in the change at hand.
  - `rule`: the change's own new or changed code breaks a written rule but harms no user (a duplicated block, an
    unused function, a comment that contradicts the code). Fixed in the change, at any round; it never waits.
  - `rare`: everything else (input no real file has, a module run on its own, wording, hygiene of code the change did
    not touch). It waits.
  The reviewer gives each finding a label (`REVIEW.md`); the agent re-grades it by effect before work, and a fix
  commit carries the label in its `Severity:` trailer. A `rare` finding waits in `.agents/waiting.md`, one `W-nnn`
  entry each: the commit that parks it carries `Severity: rare` and `Waiting: W-nnn` and adds the entry (except
  W-001 to W-043, which came with the list's first commit, before review round 1), and the commit that fixes it
  carries the same two trailers and removes it. The owner picks which entries to fix. A `leak` or `user` finding is
  never parked: if the change at hand does not fix it, its own change does, next. A finding that a change bends an
  active decision is not labelled: it goes to the owner as a conflict (DEC-039), at any round, and the change does not
  merge until the owner answers.
- **Why:** The owner's note (2026-12-29), item 1: label each finding before work starts: a leak of protected data, a
  problem a real user hits, or a rare case; rare cases wait. The `rule` label is the owner's (2026-12-29: hygiene is
  part of the change); the owner first chose that it waits from round 4, then asked that hygiene always hold (the
  design, section 7a, answer 6).
- **Not taken:** one GitHub issue per waiting finding: each is a post the owner approves, and CI would need the API to
  read them (the design, section 5).
- **Source:** the owner's note, item 1; the `rule` label and its quote; the design, section 6.5.

## DEC-043 Three review rounds, checked by a machine

- **Status:** active
- **Date:** 2026-12-29 (owner)
- **Governs:** `.agents/rules/corrections.md`, `scripts/decisions.py`, `.githooks/commit-msg`, `REVIEW.md`,
  `.agents/skills/qa-check/SKILL.md`
- **Decision:** A review round is one review pass over the finished change (a pull request): a fresh-context reviewer
  the agent starts, or the owner's review. The reviews of a design and of a plan do not count; the per-task gates of a
  subagent-driven plan run are part of building, and the final whole-branch review is round 1. All planned work is
  done before round 1; after it, a commit is a labelled fix or a new request from the owner. Before round 1 the change
  passes a hygiene check: ruff and the duplication cap pass, and the `qa-check` skill's hygiene pass over the diff
  finds no duplicated block, no unused code, and no comment, docstring, log message, doc or rule file that still names
  something the change renamed, moved or removed.
  Every commit after round 1 carries `Review-round: N` (N counts the rounds on this pull request) and
  `Severity: leak|user|rule|rare|request`; `request` is the owner's new request, its commit body quotes the owner, and
  it does not count toward the cap. `Review-round` without `Severity` is refused. From round 4 a commit is refused
  unless its Severity is `leak`, `user`, `rule` or `request`, or it only parks a `rare` finding, and a reviewer reads
  only what changed since the previous round. A commit that fixes a required check the change itself broke carries
  the label of the fix that broke it. Once one commit of a pull request carries `Review-round`, every later commit
  carries one, no lower. The commit hook checks each message; only CI's `decisions.py range` checks the order of
  rounds across commits.
- **Why:** The owner's note (2026-12-29), item 2: hold to three review rounds on a change, our own and the outside
  reviewer's together; after that, only serious problems get fixed. Its evidence: another tool had a limit of three
  in writing that covered only its own passes and that nothing counted, and 11 of its last 50 changes went past three
  rounds; so a machine checks the limit. The hygiene check before round 1 and the diff-only review from round 4 keep
  `rule` findings from holding a change open (the design, section 7, call 19).
- **Not taken:** PR labels per round: each label is a GitHub change the owner would be asked about, and CI would
  trust whatever label is set (the design, section 5).
- **Source:** the owner's note, item 2; "Fixes and requests"; design and plan reviews do not count; the design,
  section 6.6.

## DEC-044 Checks that cannot fail

- **Status:** active
- **Date:** 2026-12-30 (owner)
- **Governs:** `tests/**`, `pyproject.toml`, `.agents/rules/testing.md`, `.agents/rules/code-hygiene.md`
- **Decision:** ruff flags the plainest checks that cannot fail: `B015`, `B017`, `PLR0124`, `PLR0133`, `PLW0129`,
  `PT011` and `PT017` in `[tool.ruff.lint]`, each described in `code-hygiene.md`; dropping one needs a new entry. A
  raise check of a broad error (`ValueError`, `OSError`, `Exception`, `SystemExit`) also checks its message or exit
  code, so another error of that type cannot pass it. Rule 1 of `testing.md` names the usual tautological rows (an expected value
  worked out by the code under test, an assert on what a mock returns, a raise check that any error passes); DEC-037's
  breaks find them, and a row no break can fail is deleted.
- **Why:** The owner, 2026-12-30: "should we add for the tests to not have any tautological test and every test should
  be able to fail?", then "How about we reveiw the plan and just do it here in the same PR". DEC-037's breaks are made
  by hand, and nothing flagged the plainest forms. Four raise checks passed on any error of their type (three
  `ValueError`, one `SystemExit`), though each failed when its own raise was removed.
- **Not taken:** a mutation-testing run, in CI (DEC-037) or before each release (offered, not asked for). `PT015`,
  which flags asserts that always fail, the opposite problem.
- **Source:** the owner's two messages of 2026-12-30 quoted above.

## DEC-045 The test-function cap is 41, for the 1.8.0 fit check

- **Status:** replaced by DEC-051
- **Date:** 2026-12-30 (owner)
- **Governs:** `scripts/test_budget.py`, `.agents/rules/testing.md`
- **Decision:** `MAX_TEST_FUNCTIONS` in `scripts/test_budget.py` is 41, up from 40, so the 1.8.0 fit check
  (`test_fit_check`, the reference-sets spec's R17 as the owner changed it) keeps a test function of its own. The
  other caps do not change.
- **Why:** After the decision record merged, `develop` had 40 of 40 test functions, and the 1.8.0 plan adds one. The
  fit check is a behavior of its own, so DEC-037 gives it its own function. The owner, 2026-12-30, chose "Raise to 41
  (Recommended)", whose text read: "A new decision entry raises the limit to 41. The fit check is a behavior of its
  own, so it keeps its own test function, as the one-test-per-behavior rule wants."
- **Not taken:** the fit check as rows of an existing table, which would put a second behavior in that table.
- **Source:** the owner's answer of 2026-12-30, quoted above, relayed by the main session; the 1.8.0 plan
  (`docs/superpowers/plans/2026-12-29-profiles-plumbing.md`, deleted by the pull request that finished it; git history
  keeps it), Task 0.

## DEC-046 An input with no SV never fails the run

- **Status:** active
- **Date:** 2026-12-31 (owner)
- **Governs:** `iAnnotateSV/AddExternalAnnotations.py`, `.agents/rules/output-contract.md`
- **Decision:** An input with a header and no SV ends with exit status 0 and one warning ("does not have any
  structural variants to annotate"), and writes every output a run with SVs writes: `_functional.txt` and, unless
  `--no-external`, `_Annotated.txt`, `.json` and `.xlsx`, each with the same columns in the same order as a run with
  SVs and no row. The external step reads no data file for such an input, so a data file cannot fail it either.
- **Why:** The owner, 2026-12-31: "there is a reason no SV files are passed as it is and that has to do with the not
  having the larger workflow fail just because no sv were reported". Until then the external step copied the
  header-only file as it was, so `_Annotated.txt` had 26 columns where a run with SVs has 36, and a later step that
  reads an external column by name failed on that sample. The owner then answered "Yes, write the full header and
  record the decision".
- **Not taken:** stopping the run with an error for an input with no SV; keeping the header-only copy without the ten
  external columns.
- **Source:** the owner's two messages of 2026-12-31 quoted above.

## DEC-047 One change per pull request

- **Status:** active
- **Date:** 2026-12-31 (owner)
- **Governs:** `.agents/rules/git-flow.md`, `REVIEW.md`
- **Decision:** A pull request holds one change: one defect fix (one D-ID, or a pair the owner bundles), one decision,
  one opt-in feature slice that works end to end (never a layer that nothing calls yet), or one other change a
  reviewer can take or refuse whole (a fix with no D-ID, a waiting-list fix, a docs change, a CI or dependency
  update). Agent files and product code never share a pull request, except the agent-file lines the code change
  forces: the decision entry it adds (DEC-039), a rule or contract line it makes stale, the waiting-list entries its
  own review parks, and the waiting-list entry it fixes (DEC-042). A plan maps its tasks to pull requests before work
  starts. There is no line or file limit. Dependent slices merge in order, each based on `develop`; a pull request is
  never based on another work branch. A reviewer reports a pull request that mixes two changes as a `rule` finding.
  Release pull requests, the merge of `master` back into `develop` and Dependabot pull requests are exempt. The rule
  applies to pull requests opened after #99 merged; #99 was not split.
- **Why:** The owner, 2026-12-31: "Discuss: Should we also think of adding: Split your work into multiple PRs. Each PR
  should atomically describe one small change.", then "Yes as proposed, should we add it to the work we discussed
  after #99 already?", and "Yes that order". Of the last 20 pull requests, the single fixes had 1 to 3 commits, while
  #85, #98 and #99 had 25 to 38 commits and 30 to 64 files each, and #98 needed four review rounds.
- **Not taken:** a line or file limit; pull requests stacked on other work branches; splitting #99 after the fact.
- **Source:** the owner's three messages of 2026-12-31 quoted above.

## DEC-048 A changed golden row names its ID, and decisions.py checks it

- **Status:** active
- **Replaces:** DEC-041
- **Date:** 2026-12-31 (owner)
- **Governs:** `tests/fixtures/golden/**`, `scripts/decisions.py`, `scripts/golden_diff.py`
- **Decision:** A commit that changes a golden names, for every changed row, its defect ID (the findings spec's
  section 2) or the DEC ID of the decision it follows, beside the row's SV key (`chr1:pos1>chr2:pos2`): on the same
  line of the message, or on a line whose indented lines list the rows (an ID line above the pasted `golden_diff.py`
  output). A changed row with neither is a bug: the code is fixed, not the golden. `scripts/decisions.py` checks it
  in the commit-msg hook and in CI's `range` step, reading the rows through `scripts/golden_diff.py`; an Amends
  commit may name the rows of the commit it names. A golden added or deleted is not checked, nor are columns (the
  output rule, DEC-008). With the check in place, the prose copies of the rule are cut, as the owner's prune rule
  asks.
- **Why:** The owner, 2026-12-31: "Where a script or CI check can enforce a rule, write the check, show that it fails
  on the past mistake, then delete the prose. Start with: every changed golden row names its defect or decision ID."
  The check fails cae2c31 (eight cells in two SVs of the auto goldens changed, and no defect or DEC ID anywhere in its
  message) and passes a4977f2 (each changed row named D20). Of the 14 commits that changed a golden before this one,
  it also fails six fixes that named their defect in the subject or once below the rows (c4701ad, 0515b40, 58d070a,
  8cb5568, 998ab74, 40fb93b); those wordings would now need the ID beside the rows.
- **Not taken:** an ID anywhere in the message (a stray row in a commit that fixes one defect passes); an ID anywhere
  in the row's paragraph (one ID in a list covers every item of the list).
- **Source:** the owner's prune rule, quoted above, and the owner's answer of 2026-12-31, "Per row", over "One ID
  covers all"; DEC-041's decision, kept with its check.

## DEC-049 No file edits the import path

- **Status:** active
- **Date:** 2026-12-31 (owner)
- **Governs:** `**/*.py`, `pyproject.toml`, `.agents/rules/code-hygiene.md`
- **Decision:** No file edits `sys.path` or calls `site.addsitedir`; ruff's `TID251` (`banned-api` in
  `pyproject.toml`) flags it. Whoever starts Python sets the path: pytest's `pythonpath` (`iAnnotateSV` for the
  package's flat imports, and `scripts`), and for a child process `PYTHONPATH` in its environment or the CLI run as a
  file. The only exceptions are the files `per-file-ignores` lists: entry-point scripts run as files and never
  imported (`import_sv_annotator_oracle.py` runs under `python -I`, which ignores `PYTHONPATH`), and the files that had
  the edit when the rule came in, a baseline that only shrinks. Adding a file to either list needs a new entry.
- **Why:** The owner, 2026-12-31: "Find one workaround that is repeated in this repo. Show me every place it appears
  and the pattern we should use instead. Then plan two steps: 1) a lint rule that blocks new cases, 2) cleaning up
  the old ones." 11 files edited `sys.path`, and 17 `# noqa: E402` comments silenced a rule that ruff does not run.
- **Not taken:** package-relative imports (`python iAnnotateSV/iAnnotateSV.py` would stop working); `PYTHONPATH`
  for the six entry-point scripts (moves the path to every caller and does not work under `python -I`); one shared
  path module for the scripts (an import kept only for its side effect); `E402` instead of `TID251` (a `noqa`
  silences it, and it misses an edit inside a function, as in `docs_sync.cli_help`).
- **Source:** the owner's message of 2026-12-31 quoted above, and the owner's approval of the plan, 2026-12-31: "yes,
  as planned".

## DEC-050 The reference-sets spec holds the 1.8.0 to 2.0.0 decisions, P1-P28, until it is deleted

- **Status:** active
- **Replaces:** DEC-033
- **Date:** 2026-12-31 (owner)
- **Governs:** `docs/superpowers/specs/2026-12-23-reference-sets-and-profiles.md`, `iAnnotateSV/data/references/**`,
  `iAnnotateSV/data/canonicalInfo/**`, `iAnnotateSV/data/profiles/**`, `iAnnotateSV/FindTranscript.py`,
  `iAnnotateSV/FindCanonicalTranscript.py`
- **Decision:** The owner's decisions P1-P28 in the reference-sets spec's section 2, the items of its section 16 the
  owner accepts, and the answers to its section 17 questions bind the 1.8.0 to 2.0.0 work: reference sets, profiles,
  the table builder, the switch of the default and the separators inside cells, and in 1.9.0 the compact hg19 repeat
  file (P27) and the D23 fix (P28). They stay in that spec while it is being built, and its P, Q and R numbers keep
  their meaning there (its R numbers are not the phase 0 rulings'). When the spec is deleted, each of its decisions
  that still binds becomes its own entry (`.agents/rules/docs.md`).
- **Why:** The owner's answers of 2026-12-31 added P27 and P28 to the spec's section 2. DEC-033 names P1-P26, and an
  active entry's Decision is never rewritten (DEC-039). The spec is still being built, so copying its decisions now
  would hold each fact in two places.
- **Not taken:** an entry of their own for P27 and P28, which would split one spec's decisions over two entries;
  copying the spec's decisions into this record now.
- **Source:** the owner's answers of 2026-12-31: "Yes" (P27), "lets add it as part of 1.9.0" and "Yes, strand picks
  the gene" (P28), and "Replace DEC-033 (Recommended)" for this entry; DEC-033.

## DEC-051 The test-function cap is 42, for the reference-set builder

- **Status:** active
- **Replaces:** DEC-045
- **Date:** 2026-12-31 (owner)
- **Governs:** `scripts/test_budget.py`, `.agents/rules/testing.md`
- **Decision:** `MAX_TEST_FUNCTIONS` in `scripts/test_budget.py` is 42, up from 41, so the reference-set builder's
  checks (`test_build`, one case table on a small input; the reference-sets spec's R42) keep a test function of
  their own. The other caps do not change.
- **Why:** `develop` has 41 of 41 test functions after 1.8.0, and the 1.9.0 plan adds one. The builder is a behavior
  of its own, so DEC-037 gives it its own function. The owner, 2026-12-31, answered "Yes" to raising the cap for the
  table builder's checks.
- **Not taken:** the builder's cases as rows of an existing table, which would put a second behavior in that table.
- **Source:** the owner's answer of 2026-12-31, quoted above, relayed by the main session; the 1.9.0 plan
  (`docs/superpowers/plans/2026-12-31-iannotatesv-1-9-0.md`, deleted by the pull request that finishes it).
