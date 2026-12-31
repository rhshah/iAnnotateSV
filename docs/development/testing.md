# Testing

What a test may be, how large the suite may grow, and which checks a change passes.

<figure markdown>
```mermaid
flowchart TB
  accTitle: The gates in order
  accDescr: Gate 0 is the commit hooks, pre-commit on the staged files and commit-msg on the message. Then come gate 1, ruff, gate 2, the fast tests, and gate 3, the test budget, which CI runs on every pull request. Then come gate 4, the goldens, gate 5, the full-assets tier, and gate 6, the data checks. Last come gate 7, the docs sync check, which CI runs in the test job on Python 3.11, and gate 8, the strict docs build, which the Docs workflow runs on every pull request.
  hook["0. commit hooks"]
  lint["1. ruff"]:::exon
  fast["2. fast tests"]:::exon
  budget["3. test budget"]:::exon
  golden["4. goldens"]
  full["5. full-assets tier"]
  data["6. data checks"]
  sync["7. docs sync"]:::exon
  build["8. docs build"]:::exon
  hook --> lint --> fast --> budget --> golden --> full --> data --> sync --> build
  classDef exon fill:#3054d8,stroke:#3054d8,color:#ffffff
```
<figcaption>The gates, in the order to run them. CI runs the blue ones. Gates 1, 2 and 3 run in its <code>test</code>
job, on Python 3.11, 3.12, 3.13 and 3.14. Gate 7 runs in that job on Python 3.11 only. Gate 8 runs in the Docs
workflow, on a pull request.</figcaption>
</figure>

## The gates in order

Each gate is cheaper than the next, and a later gate assumes that the earlier ones passed.
[`AGENTS.md`](https://github.com/rhshah/iAnnotateSV/blob/develop/AGENTS.md), under "Verifying your work", gives
the commands to run before a change is reported done, and their pass conditions.

CI also runs these:

- A secrets scan, on every push and pull request to `develop` or `master`.
- The docs sync check, `scripts/docs_sync.py --check`, in the `test` job on Python 3.11.
- The strict docs build, on every pull request to `develop` or `master`.
- The full-assets workflow, on a pull request that changes the data, the slices, the goldens or their scripts. It
  takes the LFS files from the last release's image on GHCR, and downloads from Git LFS only the files that changed
  since that release. It is not a required check.

## Kinds of test

A test is one of four kinds:

| Kind | What it compares |
|---|---|
| goldens | the output files of the bundled test SVs with the files in `tests/fixtures/golden/` |
| case tables | one row per case, in `tests/cases/` or in a table in the test |
| sv_annotator oracle | the output with that of sv_annotator, apart from a list of known differences. The suite has none yet. |
| failure modes | one failure each, at most 5 per plan |

A test at a network boundary is allowed in addition, and it is the only place for a mock. A new case is a row in a
table, not a new function. The rule
[`testing.md`](https://github.com/rhshah/iAnnotateSV/blob/develop/.agents/rules/testing.md) and the decision
record, DEC-031, give each rule with its reason.

## Budget

`scripts/test_budget.py` checks these caps in CI. It exits 1 when one is exceeded.

<!-- docs_sync:begin budget -->
| Measure | Cap |
|---|---|
| Time of the fast suite | at most 60 s |
| Non-blank lines in `tests/**/*.py` | at most the non-blank lines in `iAnnotateSV/**/*.py` |
| Test functions | at most 41 |
| Duplicated lines in `iAnnotateSV/**/*.py` | at most 32 |
| Test file names that match `(?i)(v\d|task|round|review|plan)` | none |
<!-- docs_sync:end budget -->

Raising a cap needs a new entry in
[`.agents/decisions.md`](https://github.com/rhshah/iAnnotateSV/blob/develop/.agents/decisions.md), in the same
change.
