# Git flow

Which branch a change starts from, where its pull request goes, and who merges and tags.

<figure markdown>
```mermaid
---
config:
  gitGraph:
    mainBranchName: master
    rotateCommitLabel: false
  themeCSS: ".branchLabel text, .branchLabel tspan { fill: #ffffff !important; }"
  themeVariables:
    git0: "#3054d8"
    git1: "#007248"
    git2: "#b10099"
    git3: "#ae3c03"
    gitBranchLabel0: "#ffffff"
    gitBranchLabel1: "#ffffff"
    gitBranchLabel2: "#ffffff"
    gitBranchLabel3: "#ffffff"
    commitLabelColor: "#ffffff"
    commitLabelBackground: "#191919"
---
gitGraph
  accTitle: One release with git flow
  accDescr: develop comes off master. A feature branch comes off develop and merges back into it. release/1.6.0 comes off develop and merges into master, where the merge commit gets the tag 1.6.0. Then master is merged back into develop.
  commit id: "last release"
  branch develop
  commit id: "next work"
  branch feature/x
  commit id: "a change"
  checkout develop
  merge feature/x
  branch release/1.6.0
  commit id: "version 1.6.0"
  checkout master
  merge release/1.6.0 tag: "1.6.0"
  checkout develop
  merge master id: "back-merge"
```
<figcaption>One release, here 1.6.0. Each merge is a pull request. The tag is on the merge commit on
<code>master</code>. The back-merge pull request comes from <code>chore/back-merge-1.6.0</code>, a branch at that
commit.</figcaption>
</figure>

## Branches

| Branch | Comes off | Its pull request goes to | Holds |
|---|---|---|---|
| `master` | | | what is released |
| `develop` | | | the next release |
| `feature/*`, `fix/*`, `docs/*`, `chore/*` | `develop` | `develop` | one change: one fix, one decision, one feature slice that works end to end, or one docs, CI or dependency change |
| `release/X.Y.Z` | `develop` | `master` | the release itself: the version, the CHANGES heading, doc fixes |
| `hotfix/X.Y.Z` | `master` | `master` | a fix to the released version that cannot wait |
| `chore/back-merge-X.Y.Z` | the tagged commit on `master` | `develop` | nothing new: it brings `master` back into `develop` |

A merge into `develop` or `master` is a merge commit, never a squash or a rebase.

A change on `develop` adds its lines to `CHANGES.md` under `## Unreleased`, in the same commit.

## Who merges and who tags

- `develop` and `master` change only through a pull request with passing checks. Nobody pushes to them.
- Agents ask the owner before each merge, each manual workflow run and each branch deletion.
- Only the owner creates and pushes a release tag. A tag push publishes a release ([Releases](releases.md)).
- The owner checks that the release shipped.

The rule [`git-flow.md`](https://github.com/rhshah/iAnnotateSV/blob/develop/.agents/rules/git-flow.md) has the steps
of a release and of a hotfix. The rule
[`security.md`](https://github.com/rhshah/iAnnotateSV/blob/develop/.agents/rules/security.md) says who may push,
tag and publish.
