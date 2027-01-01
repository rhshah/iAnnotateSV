# Development

How to set up a clone, what to run before a change is done, and where the rules are.

## Set up

CI tests the package on Python 3.11, 3.12, 3.13 and 3.14. Run the commands from the repository root.

```bash
pip install poetry && poetry install      # (1)!
git config core.hooksPath .githooks       # (2)!
```

1. Installs the package and its development tools. Start each later `python` or `ruff` command with `poetry run`, or activate the environment first.
2. Once per clone. `.githooks/` holds the pre-commit and commit-msg hooks and the Git LFS hooks. The pre-commit hook needs `gitleaks` on the `PATH`, and `ruff` when a `.py` file is staged. The commit-msg hook needs `python3`.

The docs tools have their own environment. [Writing docs](<https://rhshah.github.io/iAnnotateSV/dev/development/docs/index.md#preview-a-page>) sets it up.

The tests read small slices of the data, so they need no Git LFS download.

## Before a change is done

Run these in order:

```bash
ruff check .
python -m pytest tests -q --junitxml=report.xml
python scripts/test_budget.py --junit report.xml
bash scripts/regen_golden.sh && git status --porcelain tests/fixtures/golden
```

The last command, the golden step, needs the five hg19 LFS files: `regen_golden.sh` reads the full data, not the slices, and fails on pointer files. The Source tab of [Install](<https://rhshah.github.io/iAnnotateSV/dev/get-started/install/index.md#get-the-package>) has the `git lfs pull --include` command.

The golden step prints nothing, unless the change fixes a listed defect or follows a recorded decision ([Decisions and reviews](<https://rhshah.github.io/iAnnotateSV/dev/development/decisions/index.md>)). If a test or a golden fails, fix the code. [Testing](<https://rhshah.github.io/iAnnotateSV/dev/development/testing/index.md#the-gates-in-order>) shows every gate.

## Where the rules are

- **AGENTS.md**

  ---

  The invariants, the commands and the checks to run before reporting work done.
- **Rules**

  ---

  One file per topic: the output contract, data, Git flow, testing, security, code hygiene, corrections and docs.
- **Skills**

  ---

  `qa-check` checks a change before it is reported done, and `golden-diff` lists changed golden cells.

## In this section

- **Branches**

  ---

  The branches, the pull requests, and who merges and tags.
- **Decisions and reviews**

  ---

  The decision record, the commit trailers and the review rounds.
- **Testing**

  ---

  The kinds of test, the budget and the gates.
- **Releases**

  ---

  What happens from the release branch to PyPI, GHCR and this site.
- **Writing docs**

  ---

  How to write, preview and check a page of this site.
