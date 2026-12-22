# Releases

How a version gets from `develop` to PyPI, GHCR, the GitHub Releases page and this site, and who does each step.

<figure markdown>
```mermaid
flowchart TB
  accTitle: The steps of a release
  accDescr: A pull request takes release/X.Y.Z to master. The owner approves the merge. release.yml runs on master with publish off. The owner tags the merge commit and pushes the tag. The tag starts release.yml, which publishes to GHCR, PyPI and GitHub Releases, and docs.yml, which deploys the docs. Then the owner checks what shipped, and master is merged back into develop.
  pr["PR: release/X.Y.Z to master"]
  merge["Owner approves the merge"]:::breakpoint
  dry["release.yml on master,<br/>publish off"]:::exon
  tag["Owner tags X.Y.Z<br/>and pushes the tag"]:::breakpoint
  publish["release.yml: GHCR, PyPI,<br/>GitHub Release"]:::exon
  docs["docs.yml:<br/>X.Y and stable"]:::exon
  check["Check what shipped"]:::breakpoint
  back["PR: back-merge<br/>master to develop"]
  pr --> merge --> dry --> tag
  tag --> publish --> check
  tag --> docs --> check
  check --> back
  classDef exon fill:#3054d8,stroke:#3054d8,color:#ffffff
  classDef breakpoint fill:#e76975,stroke:#e76975,color:#ffffff
```
<figcaption>A release. Red: a step of the owner. Blue: a GitHub Actions workflow. A hotfix takes the same path from
<code>hotfix/X.Y.Z</code>.</figcaption>
</figure>

The owner tags, pushes the tag and checks what shipped. Agents do the other steps, and ask the owner before each
merge, each manual workflow run (such as the run with `publish` off) and each branch deletion.

The rule [`git-flow.md`](https://github.com/rhshah/iAnnotateSV/blob/develop/.agents/rules/git-flow.md) has each step
and its commands. This page says what the workflows do.

## The release workflow

[`release.yml`](https://github.com/rhshah/iAnnotateSV/blob/develop/.github/workflows/release.yml) runs on a tag push,
or by hand.

It always builds and tests:

- It checks that each LFS data file is real data, not a pointer.
- On a tag, it checks that the tag equals the version in `pyproject.toml`.
- It builds the wheel and the sdist, then checks their size and contents.
- It builds the Docker image from the wheel and compares the image's output on the test SVs with a golden.

It publishes only on a tag push, or on a run by hand on a tag with `publish` on:

1. It pushes the tested image to `ghcr.io/rhshah/iannotatesv`, as `X.Y.Z` and `latest`.
2. It uploads to PyPI. This comes after the image, because PyPI refuses a second upload of one version.
3. A separate job creates the GitHub Release. Its notes are the `## vX.Y.Z` section of `CHANGES.md`. The job fails
   when the section is missing. It can be run again alone.

!!! warning

    Check the `## vX.Y.Z` heading in `CHANGES.md` before the tag. When the GitHub Release job finds no section, GHCR
    and PyPI have already published.

## The docs deploy

The Docs workflow publishes this site with mike:

| Trigger | Version it deploys |
|---|---|
| a push to `develop` | `dev` |
| a tag `X.Y.Z` | `X.Y`, titled `X.Y.Z`, with the alias `stable` |
| a run by hand on `develop` or on a tag | the same again, which repairs a dropped run |

The site root opens `stable`, or `dev` while there is no `stable`.

Run or re-run the newest release tag only, because a run on a tag moves `stable` and the default to its version; a run
by hand needs the workflow on `master`, so until 1.6.0 "Re-run jobs" or another push to `develop` repairs `dev`.

## After the tag

The owner checks that the release shipped:

- PyPI shows `X.Y.Z`.
- `ghcr.io/rhshah/iannotatesv:X.Y.Z` exists.
- The GitHub Releases page lists `X.Y.Z`.
- The version menu of this site lists `X.Y.Z` as `stable`.

Then `master` goes back into `develop` through a pull request ([Git flow](git-flow.md)).
