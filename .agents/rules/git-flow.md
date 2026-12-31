# Git flow

Source: owner, 2026-12-21 ("can we follow git flow going forward"), after 1.4.0 shipped. Modelled on krewlyzer's
release guide (`docs/development/release-guide.md` in msk-access/krewlyzer), with a hotfix path added (that guide has
none). Who may push, tag and publish is in `security.md`; what the release workflow checks is in `data-and-lfs.md`.

## Branches

- `master` holds what is released. From 1.4.0 on it takes only release and hotfix merges, and every release is a tag
  on one of those merge commits.
- `develop` holds the next release. Work branches come off it, one change each (below), and return to it by pull
  request: `feature/*`, `fix/*`, `docs/*`, `chore/*`.
- `release/X.Y.Z` comes off `develop` when it is ready to ship. It carries only the release itself: the version, the
  CHANGES heading, and doc fixes found while checking the release.
- `hotfix/X.Y.Z` comes off `master` for a change to the released version that cannot wait for the next release, such
  as a broken release or a security update. It carries the fix, the version and its CHANGES section.
- Merges into `develop` and `master` are merge commits, never squash or rebase. Reason: the tag sits on that history,
  and a squash drops the commits that the merge back into `develop` relies on.
- A pull request's body lists every decision that applies, with its stance (the task-start step, `AGENTS.md`). Its
  review rounds are counted by commit trailers (`corrections.md`).

## One change per pull request

Applies to pull requests opened after 1.8.0's (#99) merged (DEC-047).

- A pull request holds one change: one defect fix (one D-ID, or a pair the owner bundles, as D20 with D21), one
  decision, one opt-in feature slice that works end to end, or one other change a reviewer can take or refuse whole,
  such as a fix with no D-ID, a waiting-list fix, a docs change, or a CI or dependency update. A slice that adds code
  nothing calls yet is not one (`code-hygiene.md`: no unused code).
- Agent files (`AGENTS.md`, `CLAUDE.md`, `REVIEW.md`, `.agents/**`) and product code never share a pull request,
  except the agent-file lines the code change itself forces: the decision entry it adds (DEC-039), a rule or
  contract line it makes stale, the waiting-list entries its own review parks, and the waiting-list entry it fixes
  (removed in the fixing commit, DEC-042).
- A plan maps its tasks to pull requests before work starts.
- There is no line or file limit.
- Slices that depend on each other merge in order, each based on `develop` after the one before has merged. A pull
  request is never based on another work branch.
- Release pull requests, the merge of `master` back into `develop`, and Dependabot pull requests are exempt.

## CHANGES.md

The file runs oldest first, one `## vX.Y.Z` heading per release. A change on `develop` adds its lines under a
`## Unreleased` heading at the end of the file, in the same commit as the change. The release branch renames that
heading to `## vX.Y.Z`. The GitHub Release takes its notes from the `## vX.Y.Z` section; its job fails when the section
is missing, after GHCR and PyPI have already published, so check the heading before the tag.

The file is Markdown, and the docs site includes it as its changelog page. Entries are separated by a blank line, so
each one is its own paragraph on the page. Put a name in angle brackets, such as
`<prefix>_iAnnotateSV.log`, in backticks: bare, Markdown reads it as an HTML tag and the page drops it.

## A release, step by step

Agents do steps 1-3, 6 and 7, and ask the owner before each merge, each manual workflow run and each branch deletion.
The owner does steps 4 and 5 (`security.md`).

1. Cut the branch: `release/X.Y.Z` from `develop`, or `hotfix/X.Y.Z` from `master`. Set the version in all four places:
   `pyproject.toml`, `iAnnotateSV/__init__.py`, `setup.cfg` (`current_version`) and `setup.py` (`download_url`). The
   release workflow checks only `pyproject.toml` against the tag. Rename `## Unreleased` to `## vX.Y.Z` (a hotfix
   writes its own section).
2. Open the PR to `master`. CI runs the gates (`validation-gates.md`). Merge it with a merge commit.
3. Run `release.yml` on `master` with `publish` off. It builds, checks and smoke-tests the wheel, the sdist and the
   image, and publishes nothing.
4. The owner tags the merge commit on `master` with an annotated tag and pushes it:
   `git tag -a X.Y.Z -m "Release X.Y.Z" <sha>`, then `git push origin X.Y.Z`. The tag's run pushes the image to GHCR,
   uploads to PyPI, then creates the GitHub Release.
5. Check that it shipped: PyPI shows X.Y.Z, `ghcr.io/rhshah/iannotatesv:X.Y.Z` exists, and the Releases page lists
   X.Y.Z.
   Check the docs: the version menu at `https://rhshah.github.io/iAnnotateSV/` lists `X.Y.Z` as `stable`. If it does
   not, ask the owner, then run the Docs workflow on the tag (`gh workflow run docs.yml --ref X.Y.Z`). The menu shows
   the title `X.Y.Z`: after a hotfix, an older title means that the deploy did not run.
   If the release changed an LFS file under `iAnnotateSV/data/`, pin its image: put the digest of
   `ghcr.io/rhshah/iannotatesv:X.Y.Z` in `.github/data-image.txt` (the file says how to get it), in a PR to `develop`.
   Until then, CI downloads the changed files from Git LFS on every run that needs them.
6. Merge `master` back into `develop`: push a branch at the tagged commit
   (`git push origin <sha>:refs/heads/chore/back-merge-X.Y.Z`) and open its PR to `develop`. Once it is merged,
   `git merge-base --is-ancestor origin/master origin/develop` succeeds.
   - Merge `master`, not the release branch. Merging the release branch leaves a merge commit on `master` that
     `develop` never gets, so `master` stays ahead and the check above never passes (krewlyzer, 0.9.0).
   - The PR's head is a branch at `master`'s commit, never `master` itself: Auto-fix pushes its fixes to the head
     branch, and nothing pushes to `master`.
7. Delete the release or hotfix branch and the back-merge branch.

## Dependabot

Dependabot opens its pull requests against `master`, the default branch (for example #58). Do not merge one there.
Take the update through `develop`, or through a hotfix when it is a security fix to the released version, and close
the Dependabot PR with a link to the PR that replaces it.
