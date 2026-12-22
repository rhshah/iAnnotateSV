# iAnnotateSV docs site (Zensical, mike, GitHub Pages): implementation plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Replace the Sphinx and Read the Docs pages with one visual, versioned Zensical site on GitHub Pages (`dev`
from `develop`; `X.Y` and `stable` from tags), where each fact has one source.

**Architecture:**
- Zensical builds `mkdocs.yml` and the pages under `docs/` from a pinned `requirements-docs.txt` (Python 3.12 in CI).
- The mike fork deploys versions to `gh-pages`.
- `scripts/docs_sync.py` keeps the CLI page and the column tables equal to the code and the goldens.
- Snippets and table-reader include everything else when the site is built.

**Tech Stack:** Zensical 0.1.7, mkdocstrings-python 2.0.12, mike 2.2.0+zensical-0.1.2, Mermaid (native), GitHub
Actions, GitHub Pages. `docs_sync.py` runs in the package venv (Python 3.10).

**Spec:** `docs/superpowers/specs/2026-12-22-iannotatesv-docs-site.md`. **Runs in parallel with:** plan 2
(`docs/superpowers/plans/2026-12-19-iannotatesv-sv-annotator-merge.md`), as spec section 10 describes.

## Global Constraints

- `requirements-docs.txt` holds exactly these three lines:

  ```text
  zensical==0.1.7
  mkdocstrings-python==2.0.12
  mike @ https://github.com/squidfunk/mike/releases/download/2.2.0%2Bzensical-0.1.2/mike-2.2.0%2Bzensical.0.1.2-py3-none-any.whl#sha256=2a9fe25e6e496272068030d212c0a15fb2d9289d078ed613993e5f9147607c42
  ```

- **Docs environment:**
  - Docs packages never go in `pyproject.toml` or `poetry.lock`. CI builds the site on Python 3.12.
  - Locally: `python3.11 -m venv .venv-docs && .venv-docs/bin/pip install -r requirements-docs.txt`. Any Python 3.11
    or later works. pip checks the mike wheel's sha256.
  - `scripts/docs_sync.py` runs in the package venv: `.venv` (Python 3.10) locally, and CI's Python 3.10 leg.
    argparse help text can differ between Python versions.
  - Poetry is not installed on this machine. Run it as `uvx poetry@2.5.3`, the version that wrote `poetry.lock`.
  - **Installs:** Task 1 Steps 1 and 5 download packages from PyPI and the mike wheel from GitHub. Ask the owner
    once, before Task 1 Step 1.
- **Config:**
  - The config file is `mkdocs.yml`, with `site_url: https://rhshah.github.io/iAnnotateSV/`,
    `repo_url: https://github.com/rhshah/iAnnotateSV` and `edit_uri: edit/develop/docs/`.
  - `exclude_docs` holds `/superpowers/` and `/includes/` permanently.
  - Plugins: only the "yes" rows of spec section 4. Check any config key that this plan does not list with Context7
    (`/zensical/docs`) before using it.
- **mike:**
  - Version `dev` from `develop`.
  - Version `X.Y`, titled `X.Y.Z`, with the alias `stable`, from tag `X.Y.Z`.
  - The default is `stable`, or `dev` while no `stable` exists. The plugin sets `canonical_version: stable`.
- **No changes to package code** (`iAnnotateSV/**/*.py`), goldens, slices or data files: plan 2 owns them in
  parallel. `iAnnotateSV/data/README.md` is included, not edited. A docstring problem goes on a list for roadmap L1,
  not into the code.
- `zensical build --strict` passes with no warning at the end of every task. Run it from the repo root.
- **No data-type file** (`.tsv`, `.csv`, ...) under `docs/`, because the pre-commit gate 0 blocks it. Example rows
  are read from `tests/fixtures/golden/*.tsv` by table-reader.
- **Links:** link a repo file that is not a page (a rule, a spec, `LICENSE.txt`) by its absolute GitHub URL,
  `https://github.com/rhshah/iAnnotateSV/blob/develop/PATH`.
- **Figures and diagrams:**
  - A figure is an SVG file in `docs/assets/figures/`, shown as `<img>` on a light card, using palette values only,
    with a caption and alt text.
  - A Mermaid diagram has at most 12 nodes and uses the palette `classDef`s.
- No patient identifier in any page, figure or example (placeholders `P-0000000`, `C-000000-L000`). No e-mail address
  on the site; contact goes through GitHub issues.
- **Tests:** follow `.agents/rules/testing.md`. This plan adds one failure-mode test function
  (`tests/test_docs_sync.py`); 15 exist and the cap is 40.
- **Git flow:** the implementation branch is `docs/docs-site`, off `develop`, with a PR to `develop`. Stage files by
  name. Never push to `develop` or `master`. The owner approves each merge.
- **Skills:**
  - `markdown-mermaid-writing` for every Mermaid diagram;
  - `diagram-design` for every SVG figure;
  - `dataviz` for the palette;
  - `qa-check` before reporting a task done;
  - after any change to `AGENTS.md` or `.agents/rules/`, the check in `.agents/evals/rules-qa.md`.
- **Writing:** the repo's style: short sentences, present tense, one fact per sentence, no marketing words.
  `development/docs.md` states it.

## Review Focus

1. **The site root before any release tag.** The first deploy from `develop` must make
   `https://rhshah.github.io/iAnnotateSV/` open `dev`, not a 404. Task 8 Step 1 sets the default to `dev` while no
   `stable` exists; Task 8 Step 7 checks the root.
2. **A dropped release deploy.** A tag run that fails or is cancelled leaves `stable` on the old version. A manual
   run of the Docs workflow on the tag must redeploy it. Task 8 Step 1 (the workflow_dispatch path) and Step 3 (a
   release step that checks the version menu).
3. **Dark scheme.** A diagram or figure with fixed light colours can become unreadable when the reader picks dark.
   Task 2 checks the palette on both schemes. Tasks 5, 6 and 7 screenshot every page with a diagram or figure in both
   schemes.
4. **A new or renamed CLI option** (plan 2 adds several) leaves `reference/cli.md` stale while CI stays green. Task 3
   adds `docs_sync.py --check` in CI and a failure-mode test that a stale, missing or misordered block is reported.
5. **An include that finds nothing.** A wrong snippet path or a renamed golden builds a page with an empty section
   and no error. Task 1 sets `check_paths: true` on snippets, and table-reader keeps `allow_missing_files: false`.
   Tasks 3 and 6 grep the built HTML for each included table and file.

---

### Task 1: Toolchain, site skeleton, Sphinx removed

**Files:**
- Create: `requirements-docs.txt`, `mkdocs.yml`, `docs/index.md` (a heading and one line; Task 6 writes the page),
  `.github/workflows/docs.yml` (the pull-request build job only)
- Delete: `docs/conf.py`, `docs/index.rst`, `docs/modules.rst`, `docs/Makefile`, `docs/_build/` (77 files)
- Modify:
  - `pyproject.toml`: remove `sphinx = "*"` from the dev group and the `"docs/conf.py"` per-file ignore.
  - `poetry.lock`.
  - `requirements-dev.txt`: remove the `sphinx` line.
  - `.gitignore`: add `site/`, `.cache/` and `.venv-docs/`; remove `docs/_build/` and its `# Sphinx documentation`
    comment.
  - `.agents/rules/code-hygiene.md`: remove the `docs/conf.py` exemption line. The baseline line keeps its number and
    drops "outside `docs/conf.py`".
  - `.agents/rules/git-flow.md`: release step 1 no longer lists `docs/conf.py`; correct its count of places.

**Interfaces:**
- Produces: `mkdocs.yml` as in Step 2. Later tasks only add `nav` entries and the keys `extra_css`, snippets
  `auto_append`, `autorefs`, `mkdocstrings` and the final `llmstxt.sections`.

- [ ] **Step 1: Create the docs venv.** Ask the owner once about the installs (Global Constraints), then run
  `python3.11 -m venv .venv-docs && .venv-docs/bin/pip install -r requirements-docs.txt`. Expected:
  - the install succeeds;
  - `.venv-docs/bin/zensical --version` prints `0.1.7`;
  - `.venv-docs/bin/mike --version` names `2.2.0+zensical`.

- [ ] **Step 2: Write `mkdocs.yml`** with these values:

```yaml
site_name: iAnnotateSV
site_description: Annotate structural variants from NGS with genes, transcripts, sites, fusions and frame.
site_url: https://rhshah.github.io/iAnnotateSV/
repo_url: https://github.com/rhshah/iAnnotateSV
repo_name: rhshah/iAnnotateSV
edit_uri: edit/develop/docs/
copyright: Copyright &copy; Ronak H Shah and contributors, Apache License 2.0
docs_dir: docs
exclude_docs: |
  /superpowers/
  /includes/
  /README.md
  /iAnnotateSV.rst

theme:
  name: material
  language: en
  palette:
    - media: "(prefers-color-scheme)"
      toggle: {icon: lucide/sun-moon, name: Switch to light mode}
    - media: "(prefers-color-scheme: light)"
      scheme: default
      toggle: {icon: lucide/sun, name: Switch to dark mode}
    - media: "(prefers-color-scheme: dark)"
      scheme: slate
      toggle: {icon: lucide/moon, name: Switch to system preference}
  features: [navigation.instant, navigation.instant.prefetch, navigation.tracking, navigation.tabs,
    navigation.sections, navigation.indexes, navigation.path, navigation.top, navigation.footer, toc.follow,
    search.suggest, search.highlight, content.code.copy, content.code.annotate, content.tabs.link,
    content.tooltips, content.action.edit, content.action.view, content.action.copy]

extra:
  version: {provider: mike, default: stable, alias: true}
  social:
    - {icon: fontawesome/brands/github, link: "https://github.com/rhshah/iAnnotateSV"}
    - {icon: fontawesome/brands/python, link: "https://pypi.org/project/iAnnotateSV/"}

plugins:
  - search
  - mike: {canonical_version: stable}
  - glightbox
  - git-revision-date-localized: {type: date, enable_creation_date: true, fallback_to_build_date: true, strict: false}
  - social
  - privacy
  - minify: {minify_html: true}
  - table-reader
  - llmstxt:
      markdown_description: iAnnotateSV annotates structural variants (two breakpoints) with genes, transcripts, sites, fusions and frame.
      full_output: llms-full.txt
      sections:
        Home: [index.md]

markdown_extensions:
  - abbr
  - admonition
  - attr_list
  - def_list
  - footnotes
  - md_in_html
  - tables
  - toc: {permalink: true}
  - pymdownx.details
  - pymdownx.emoji:
      emoji_index: !!python/name:zensical.extensions.emoji.twemoji
      emoji_generator: !!python/name:zensical.extensions.emoji.to_svg
  - pymdownx.highlight: {anchor_linenums: true, line_spans: __span, pygments_lang_class: true}
  - pymdownx.inlinehilite
  - pymdownx.keys
  - pymdownx.mark
  - pymdownx.snippets: {base_path: ["."], check_paths: true}
  - pymdownx.superfences:
      custom_fences:
        - {name: mermaid, class: mermaid, format: !!python/name:pymdownx.superfences.fence_code_format}
  - pymdownx.tabbed: {alternate_style: true, combine_header_slug: true}
  - pymdownx.tasklist: {custom_checkbox: true}

nav:
  - Home: index.md
```

  Notes on these values:
  - `exclude_docs`:
    - `/includes/` keeps snippet files from being built as pages. Snippets read them from disk, so they still work.
    - `/README.md` and `/iAnnotateSV.rst` stay only while those files exist. Next to `index.md`, `docs/README.md`
      raises a conflict warning, and `--strict` turns it into a failure. Task 5 removes the `/iAnnotateSV.rst` line
      and Task 6 the `/README.md` line, each when it deletes the file.
  - `git-revision-date-localized`: with `fallback_to_build_date: true` and `strict: false`, a page that is not
    committed yet gets the build date, with an info message (not a warning). A local strict build of new pages
    therefore passes.

- [ ] **Step 3: Build.** Run `.venv-docs/bin/zensical build --strict`. Expected: exit 0 and no line containing
  `Warning`. If Zensical rejects a key above, check it with Context7 `/zensical/docs`, fix it, and record the change
  in the task report.

- [ ] **Step 4: Check that each plugin has an effect.** In `site/`, check for:
  - llmstxt: `llms.txt` and `llms-full.txt` exist;
  - social: a card image exists under `assets/images/social/`;
  - minify: `index.html` has few lines (`wc -l`);
  - git-revision-date-localized: the page shows a date;
  - privacy: the downloaded fonts are under `assets/external/` (or wherever Zensical puts them).

  glightbox, table-reader, mike, mkdocstrings and autorefs are checked in the tasks that first use them. Paste one
  line of evidence per plugin in the task report. A plugin with no effect is a finding: check the key with Context7,
  fix it, and build again.

- [ ] **Step 5: Remove Sphinx.**
  1. Run `git rm -r -q docs/conf.py docs/index.rst docs/modules.rst docs/Makefile docs/_build`.
  2. Edit `pyproject.toml` and `requirements-dev.txt`.
  3. Run `uvx poetry@2.5.3 lock`. By default it keeps the versions already locked.
  4. Expected:
     - `git diff --stat poetry.lock` removes only `sphinx` and packages that nothing else needs: docutils,
       alabaster, babel, imagesize, snowballstemmer, the `sphinxcontrib-*` set, and possibly jinja2.
     - No other version changes.
     - `grep -c -E '^name = "(sphinx|docutils)"' poetry.lock` prints `0`.
     - `uvx poetry@2.5.3 check --lock` passes.

- [ ] **Step 6: Update the references.** Edit `.gitignore`, `code-hygiene.md` and `git-flow.md`. Then
  `git grep -n -i -E 'docs/conf\.py|sphinx|docs/_build' -- . ':!docs/superpowers' ':!.agents/memory'` prints
  nothing. Specs, plans and decision records are history: leave them unchanged.

- [ ] **Step 7: Add `.github/workflows/docs.yml`** with the build job:

```yaml
name: Docs

on:
  pull_request:
    branches: [develop, master]

permissions:
  contents: read

jobs:
  build:
    runs-on: ubuntu-latest
    steps:
      - uses: actions/checkout@v7
        with: {fetch-depth: 0, lfs: false}
      - uses: actions/setup-python@v7
        with: {python-version: "3.12", cache: pip, cache-dependency-path: requirements-docs.txt}
      - uses: actions/cache@v6
        with:
          path: .cache
          key: docs-cache-${{ hashFiles('requirements-docs.txt') }}
      - run: pip install -r requirements-docs.txt
      - run: zensical build --strict
```

- [ ] **Step 8: Run the gates:** `ruff check .`, the fast tests and `python scripts/test_budget.py --junit
  report.xml`. Expected: they pass as before.

- [ ] **Step 9: Commit.** The deletions are already staged by `git rm`.

```bash
git add requirements-docs.txt mkdocs.yml docs/index.md .github/workflows/docs.yml pyproject.toml poetry.lock requirements-dev.txt .gitignore .agents/rules/code-hygiene.md .agents/rules/git-flow.md
git commit -m "docs: Zensical site skeleton; remove Sphinx and its build files"
```

### Task 2: Visual system and the docs rule

**Files:**
- Create: `docs/stylesheets/extra.css`, `docs/includes/abbreviations.md`, `docs/development/docs.md`,
  `.agents/rules/docs.md`
- Modify:
  - `mkdocs.yml`: set `extra_css: [stylesheets/extra.css]`, add snippets
    `auto_append: [docs/includes/abbreviations.md]`, and add the nav entry `Development > Writing docs`.
  - `AGENTS.md`: a line for `docs.md` in the rule-file list, and the docs commands in the Commands block.

**Interfaces:**
- Produces the palette:
  - CSS custom properties `--sv-exon`, `--sv-utr`, `--sv-intron`, `--sv-promoter`, `--sv-intergenic`,
    `--sv-breakpoint`, `--sv-read-top` and `--sv-read-bottom`. Each has one value that works on both schemes.
  - The same hex values as the Mermaid classes `exon`, `utr`, `intron`, `promoter`, `intergenic` and `breakpoint`, in
    a `classDef` block that every diagram copies from `development/docs.md`.
- Produces the figure pattern. `.sv-figure img` gets a white card (background, padding, rounded corners) on both
  schemes:

  ```markdown
  <figure class="sv-figure" markdown>
  ![ALT TEXT](../assets/figures/NAME.svg)
  <figcaption>CAPTION</figcaption>
  </figure>
  ```

- Produces `.agents/rules/docs.md`, which every later task follows.

- [ ] **Step 1: Choose the palette** with the `dataviz` skill: eight roles (six zones, two read strands).
  1. Run its validator against the light page background, the dark page background and the white figure card. To
     find the dark background, read `--md-default-bg-color` under `[data-md-color-scheme=slate]` in the built
     stylesheet under `site/assets/stylesheets/`.
  2. Each value needs a contrast of at least 3:1 against the backgrounds it appears on (WCAG 1.4.11, non-text
     graphics), and must stay distinguishable in the validator's colour-vision checks.
  3. Paste the validator output in the commit body.

- [ ] **Step 2: Write `extra.css`:**
  - the palette properties under `:root`;
  - `.sv-figure` (the card);
  - `.sv-swatch` (a colour chip for the style guide);
  - horizontal scroll for a wide Mermaid diagram (`overflow-x: auto` on its container).

- [ ] **Step 3: Write `docs/includes/abbreviations.md`:**
  - One `*[TERM]: text` line per acronym: SV, UTR, CDS, IGR, HGVS, DGV, COSMIC, LFS, GHCR.
  - One line for each defect D1–D13: a short form (at most 80 characters) of its row in the strategy spec's section
    2 table, ending with "fixed in X.Y.Z" when it is fixed.

- [ ] **Step 4: Write `development/docs.md`, the writing guide and living style guide.** It contains:
  - how to preview a page (`.venv-docs/bin/zensical serve`);
  - page shape: title, one-line purpose, the diagram first on concept pages;
  - the palette swatches, and the `classDef` block to copy;
  - one admonition of each kind, with its meaning (spec section 6);
  - a content-tabs example and an annotated code-block example;
  - the figure pattern;
  - the one-source-per-fact table from spec section 7;
  - the rules: no identifiers, real rows only, absolute GitHub links for repo files;
  - the writing style.

- [ ] **Step 5: Write `.agents/rules/docs.md`**, short, like the other rule files. Contents:
  1. Where each fact lives, and how the site shows it (spec section 7).
  2. What to update with which change:
     - a CLI change: run `python scripts/docs_sync.py --write` (Task 3);
     - an output column: the table in `reference/output.md`;
     - coordinates, sites, strands or frame behaviour: the concept page, in the same commit;
     - a data file: `iAnnotateSV/data/README.md`.
  3. Diagram and figure rules: the skills, the palette, at most 12 nodes, caption, alt text, the light card.
  4. The docs commands.
  5. The two gates: `docs_sync.py --check` and the strict build.

- [ ] **Step 6: Update `AGENTS.md`.**
  - Add the rule-file list line ``- `.agents/rules/docs.md`: the docs site, one source per fact, diagrams, docs
    commands``.
  - Add to the Commands block:

```text
python3.11 -m venv .venv-docs && .venv-docs/bin/pip install -r requirements-docs.txt   # docs env; any Python >= 3.11
.venv-docs/bin/zensical serve                             # preview the site
.venv-docs/bin/zensical build --strict                    # docs gate
```

- [ ] **Step 7: Build.** `zensical build --strict` exits 0, and `site/development/docs/index.html` contains
  `<abbr title=` (the tooltips work). `site/includes/` does not exist.

- [ ] **Step 8: Check it visually.**
  1. Run `zensical serve` in the background and open the address it prints in the browser pane, on
     `development/docs/`.
  2. Take screenshots with `resize_window` `colorScheme` light and dark, and once more after using the palette
     toggle.
  3. The swatches and the sample diagram must read in every case.
  4. Stop the server.

- [ ] **Step 9: Run the rules check** in `.agents/evals/rules-qa.md`, then commit:
  `git add docs/stylesheets/extra.css docs/includes/abbreviations.md docs/development/docs.md .agents/rules/docs.md mkdocs.yml AGENTS.md`.

### Task 3: Generated reference: CLI, input and output

**Files:**
- Create: `scripts/docs_sync.py`, `tests/test_docs_sync.py`, `docs/reference/index.md`, `docs/reference/cli.md`,
  `docs/reference/input.md`, `docs/reference/output.md`
- Modify: `mkdocs.yml` (nav Reference), `.github/workflows/ci.yml` (one step), `AGENTS.md` (the `docs_sync` command)

**Interfaces** (all in `scripts/docs_sync.py`):
- The markers are `<!-- docs_sync:begin NAME -->` and `<!-- docs_sync:end NAME -->`.
- `cli_help(module: str) -> str`:
  - loads `iAnnotateSV/<module>.py` by path, as `tests/support.py` `_load_cli` does, with `iAnnotateSV/` on
    `sys.path`;
  - sets `os.environ["COLUMNS"] = "100"` and `sys.argv[0] = f"{module}.py"`;
  - calls `main("-h")` under `contextlib.redirect_stdout`, catches `SystemExit`, and returns the printed text.
    Both `iAnnotateSV.main` and `AddExternalAnnotations.main` take `command=None` and parse `command.split()`.
- `replace_block(text: str, name: str, body: str) -> str` puts `body` in a `text` code fence between the markers of
  `name`. It raises `ValueError(f"no docs_sync block: {name}")` when either marker is missing.
- `table_rows(text: str, name: str) -> list[tuple[str, str]]` returns the `(column, with)` pairs of the Markdown
  table inside block `name`. It skips the header and separator rows and removes backticks. The first cell is the
  column; the second is `always` or `-c only`. It raises `ValueError` as `replace_block` does.
- `column_problems(rows: list[tuple[str, str]], with_c: list[str], without_c: list[str]) -> list[str]` compares
  every row's column with `with_c`, and the `always` rows with `without_c`. It returns one line per difference: a
  missing column, an extra column, or the first position where the order differs. It returns `[]` when both match.
- `main(argv: list[str] | None = None) -> int`:
  - `--write` rewrites the CLI blocks `iAnnotateSV` and `AddExternalAnnotations` in `docs/reference/cli.md`.
  - `--check` prints every stale CLI block and every column problem, and returns 1; otherwise it returns 0.
  - Block `functional` is checked against the headers of `tests/fixtures/golden/hg19_cv6_functional.tsv` (with `-c`)
    and `hg19_auto_functional.tsv` (without).
  - Block `annotated` lists only the columns that follow the functional ones. It is checked against the annotated
    goldens' headers with the functional headers removed.
  - When a CLI block differs, the message names the running Python version and says to regenerate with Python 3.10.

- [ ] **Step 1: Write the failing test** `tests/test_docs_sync.py`:

```python
import sys

import pytest

from support import REPO

sys.path.insert(0, str(REPO / 'scripts'))
import docs_sync as ds  # noqa: E402

PAGE = ("x\n<!-- docs_sync:begin a -->\n| Column | With |\n|---|---|\n| `chr1` | always |\n"
        "| `kinase_domain1` | `-c` only |\n<!-- docs_sync:end a -->\n")


def test_check_reports_stale_or_missing_blocks():
    """Catches a sync check that passes because it found no block or compared nothing."""
    assert 'new' in ds.replace_block(PAGE, 'a', 'new')
    with pytest.raises(ValueError):
        ds.replace_block(PAGE, 'b', 'new')
    rows = ds.table_rows(PAGE, 'a')
    assert rows == [('chr1', 'always'), ('kinase_domain1', '-c only')]
    assert ds.column_problems(rows, ['chr1', 'kinase_domain1'], ['chr1']) == []
    assert ds.column_problems(rows, ['kinase_domain1', 'chr1'], ['chr1'])            # order differs
    assert ds.column_problems(rows, ['chr1', 'kinase_domain1', 'site1'], ['chr1'])   # a column is missing
    assert ds.column_problems(rows, ['chr1', 'kinase_domain1'], ['chr1', 'pos1'])    # an always column is missing
```

- [ ] **Step 2: Run it.** `.venv/bin/python -m pytest tests/test_docs_sync.py -q`. Expected: it fails with
  `ModuleNotFoundError: No module named 'docs_sync'`.

- [ ] **Step 3: Implement `scripts/docs_sync.py`** with the interfaces above, using the standard library only. Read
  each golden header as its first line, split on tabs.

- [ ] **Step 4: Run the test.** Expected: it passes.

- [ ] **Step 5: Write the pages.** For every claim, read the parser in `iAnnotateSV.py` (`main`) and
  `AddExternalAnnotations.py` (`main`), and `.agents/rules/output-contract.md`.
  - `reference/cli.md`:
    - how to call the CLI today (the command from `release.yml`'s smoke test; the `igv` command does not work, D11,
      until roadmap L1);
    - the blocks `iAnnotateSV` and `AddExternalAnnotations`;
    - a notes table only for options whose help text is not enough: `-d`, `-c`, `--rna`, `--no-external`, `-r`/`-rf`.
  - `reference/input.md`:
    - the six columns `chr1 pos1 str1 chr2 pos2 str2`, 1-based positions, read strands (link to
      `concepts/strands.md#read-strands`, written in Task 5), and the header and chromosome naming that the code
      accepts;
    - example rows:
      `{{ read_csv('tests/fixtures/golden/hg19_auto_functional.tsv', sep='\t', nrows=3, usecols=['chr1','pos1','str1','chr2','pos2','str2']) }}`.
  - `reference/output.md`:
    - the files written, and what `--no-external` changes;
    - block `functional`: a table `| Column | With | Meaning | Example |` with 15 rows;
    - block `annotated`: a table with the 10 external columns;
    - the notes from `output-contract.md`: the repeat columns hold `repName-score-strand`, several hits are joined
      with `<=>`, and hg38 columns stay empty;
    - two example tables by table-reader: three rows of `gene1 site1 gene2 site2 fusion` from
      `hg19_auto_functional.tsv`, and three rows of five external columns from `hg19_auto_annotated.tsv`;
    - a link to `output-contract.md` for agents.
  - `reference/index.md`: grid cards to the reference pages.

- [ ] **Step 6: Fill and check the blocks.** Run `.venv/bin/python scripts/docs_sync.py --write`, then `--check`.
  Expected: exit 0. Then swap two rows of the `functional` table: `--check` exits 1 and names the block. Undo the
  swap.

- [ ] **Step 7: Add the CI step** to the `test` job in `.github/workflows/ci.yml`, after "Test budget":

```yaml
      - name: Docs match the CLI and the goldens
        if: matrix.python-version == '3.10'
        run: poetry run python scripts/docs_sync.py --check
```

- [ ] **Step 8: Build and check the tables.** Run `zensical build --strict`. Expected: exit 0.
  `site/reference/output/index.html` and `site/reference/input/index.html` contain the table-reader tables: the
  header cells, and three data rows each. If the build rejects `nrows` or `usecols`, apply this ruling: drop
  table-reader from the config, and let `docs_sync.py` write each excerpt as a block (`example-*`) that is checked
  like the CLI blocks. Record the ruling in the ledger.

- [ ] **Step 9: Update `AGENTS.md`.** Add to the Commands block:
  `python scripts/docs_sync.py --write                   # after a CLI or column change; --check is a CI gate`.

- [ ] **Step 10: Run the gates.** Expected: ruff is clean, the fast tests pass, and the budget shows 16 test
  functions.

- [ ] **Step 11: Run the rules check, then commit:**
  `git add scripts/docs_sync.py tests/test_docs_sync.py docs/reference mkdocs.yml .github/workflows/ci.yml AGENTS.md`.

### Task 4: Python API reference and glossary

**Files:**
- Create: `docs/reference/api.md`, `docs/reference/glossary.md`
- Modify: `mkdocs.yml` (the plugins below; nav)

```yaml
  - autorefs
  - mkdocstrings:
      default_handler: python
      handlers:
        python:
          paths: [iAnnotateSV]
          options:
            docstring_style: google
            members_order: source
            filters: ["!^_"]
            heading_level: 2
            show_root_heading: true
            show_root_full_path: false
            show_source: false
            show_signature_annotations: true
            separate_signature: true
            show_symbol_type_heading: true
            show_symbol_type_toc: true
```

`paths: [iAnnotateSV]` lets the flat imports (`import helper as hp`) resolve the same way they do when the package
runs.

**Interfaces:**
- Produces autorefs identifiers `MODULE.NAME`, for example `SiteDescription.describe_site` and `helper.ToOneBased`.
  Tasks 5 to 7 link to them with `[text][MODULE.NAME]`.

- [ ] **Step 1: Write `api.md`.**
  - Start with a note admonition: the modules are not a library yet, because they import each other by flat names
    (D11). Roadmap L1 adds `iAnnotateSV.annotate(...)`.
  - Then one `::: MODULE` section per module, in run order: `iAnnotateSV`, `helper`, `AnnotateEachBreakpoint`,
    `FindTranscript`, `SiteDescription`, `FindCanonicalTranscript`, `PredictFunction`,
    `AnnotationForKinaseDomain`, `AddExternalAnnotations`, `AnnotateForRepeatRegion`, `AnnotateForDGv`,
    `AnnotateForCosmic`, `models`.
  - Compare this list with `ls iAnnotateSV/*.py`, without `__init__.py`, and add any module that is missing.

- [ ] **Step 2: Build.** Run `zensical build --strict`. Expected: exit 0.
  - If Griffe or the docstring parser warns, change only handler options. Check each key with Context7
    `/mkdocstrings/mkdocstrings`. Try `docstring_options` first (for example, the options that turn off warnings for
    missing types), then `docstring_style` set to plain Markdown.
  - Never edit the package. List each docstring problem (module, message) in the task report, for roadmap L1.

- [ ] **Step 3: Check the API page.** `site/reference/api/index.html` has an entry for `describe_site` with the
  signature `describe_site(coord: pd.Series, tx: pd.Series) -> SiteAnnotation`.

- [ ] **Step 4: Write `glossary.md`.** A definition list, with one or two sentences per term and a link to the page
  that explains it. The terms:
  - breakpoint, site, site text;
  - zone (with the codes 1–5 from `SiteDescription.describe_site`), intergenic (IGR), promoter region (`-d`),
    junction (RNA);
  - transcript pick (auto mode), canonical list (`-c`, cv6), frame (in frame, out of frame);
  - read strand, transcript strand, genePred, HGVS offset;
  - golden, slice, LFS pointer file, defect ID.

- [ ] **Step 5: Build and commit.** `zensical build --strict` exits 0. Then commit:
  `git add docs/reference/api.md docs/reference/glossary.md mkdocs.yml`.

### Task 5: How it works (concept pages and figures)

**Files:**
- Create:
  - `docs/concepts/index.md`, `run-flow.md`, `coordinates.md`, `sites-and-zones.md`, `strands.md`,
    `fusions-and-frame.md`;
  - `docs/assets/figures/transcript-zones.svg`, `coordinate-ruler.svg`, `read-strands.svg`.
- Delete: `docs/iAnnotateSV.rst`. Its strand text moves to `concepts/strands.md`; its other text is also in
  `README.rst` and `docs/README.md`, which Task 6 replaces. Remove the `/iAnnotateSV.rst` line from `exclude_docs`.
- Modify:
  - `mkdocs.yml`: nav How it works.
  - `AGENTS.md`: invariant 3 names `docs/concepts/strands.md` instead of `docs/iAnnotateSV.rst`.
  - `.agents/rules/coordinates-and-sites.md`: the same change, and the line "For people:
    `docs/concepts/coordinates.md`, `sites-and-zones.md`, `strands.md`".
  - `.agents/rules/architecture.md`: the line "For people: `docs/concepts/run-flow.md`".

**Interfaces:**
- Consumes the palette classes and the figure pattern (Task 2), and the autorefs identifiers (Task 4).
- Produces anchors that Tasks 3 and 6 link to: `concepts/strands.md#read-strands`,
  `concepts/coordinates.md#genepred-starts`, `concepts/sites-and-zones.md#zones`, `#site-text` and `#distances`.

**How each page is built:**
1. The diagram or figure comes first.
2. Then a one-paragraph summary, then the details.
3. Then worked examples with real rows from the goldens: quoted, or rendered by table-reader.
4. At the end, a "For agents" link to the rule file, and links to the API entries.

The facts come from the rule files and the code; the page states them for users. Where a rule file and the code
disagree, stop and report it: that is a bug, not a choice for the docs.

| Page | Facts (sources) | Visual |
|---|---|---|
| `run-flow` | The steps of `main` and `processSV`, and what each one writes (`architecture.md`, `iAnnotateSV.py`). | Mermaid flowchart. Read input → load reference (`ToOneBased`, promoter extension `-d`) → zones per transcript → transcript pick (auto or `-c`) → site text → fusion and frame → `_functional.txt` → kinase domains (`-c`) → external annotations → `_Annotated` txt/xlsx/json. |
| `coordinates` | Input positions are 1-based. In the genePred file, `txStart`, `cdsStart` and `exonStarts` are 0-based, and the ends are 1-based. `helper.ToOneBased` converts once, at load (D3, D9; 1.4.0). In code every interval is 1-based and closed, and the exon test is `exonStarts[k] <= pos <= exonEnds[k]`. Before 1.4.0 there was an off-by-one: ETV1 547 bp before the fix and 548 bp after, where VEP gives `c.181+548` (`coordinates-and-sites.md`; strategy spec D3, D9). | `coordinate-ruler.svg`: bases 1–12; one exon with its 0-based file start and its 1-based end marked; a breakpoint on the boundary base. |
| `sites-and-zones` | The zones and their codes: 1 exon, 2 intron, 3 3′-UTR, 4 5′-UTR, 5 promoter, and intergenic. Every site text form: read each format string in `SiteDescription.py`, and the IGR text in `AnnotateEachBreakpoint.py` and `helper.py`. Distances: `d1 = pos − exonEnds[k]` and `d2 = exonStarts[k+1] − pos`. The nearer exon names the site; the distance equals the HGVS offset since 1.4.0. `bp2str` is exact below 1 kb and rounded to Kb from 1 kb up. UTR distances count from the CDS start or end. An exonic site has no distance. | `transcript-zones.svg`: a plus-strand transcript (promoter, 5′-UTR, CDS exons, introns, 3′-UTR) in zone colours, with four breakpoints labelled with their site text. Then a table of real rows (`gene1`, `site1`) from the goldens. |
| `strands` | `str1` and `str2` are read directions: 0 = top, plus, reference; 1 = bottom, minus. A transcript strand is `+` or `−`; do not mix the two. RNA convention: the 5′ partner has `str = 0` if its gene is on `+`, else 1; the 3′ partner has `str = 1` if on `+`, else 0 (`AGENTS.md` invariant 3; the old `docs/iAnnotateSV.rst`; the RNA section of `docs/README.md`). | `read-strands.svg`: two genes on opposite strands, reads with str 0 and str 1 arrows, and the junction. |
| `fusions-and-frame` | How `PredictFunction` builds the fusion text: read each output form from the code. When a frame is given, and where it comes from (intron frames from `exonFrames`). D1, fixed in 1.4.0: auto mode read the frame from the zone column. | Mermaid flowchart of the decision (same chromosome? same gene? both intronic? frames equal?), with the text each leaf writes. |
| `index` | One line per page. | grid cards |

- [ ] **Step 1: Draw the three figures** with the `diagram-design` skill.
  - Use palette values only, dark text (the card is white), and a transparent background.
  - Expected for each file:
    - it parses as XML: `python -c "import sys, xml.dom.minidom as m; m.parse(sys.argv[1])" FILE`;
    - it is under 50 KB;
    - it has no external reference: no `http` in an `href`, and no web font.

- [ ] **Step 2: Write the Mermaid diagrams** with the `markdown-mermaid-writing` skill: at most 12 nodes each,
  palette `classDef`s.

- [ ] **Step 3: Write the six pages.**

- [ ] **Step 4: Delete `docs/iAnnotateSV.rst` and update the references.** Edit `mkdocs.yml`, `AGENTS.md` and the two
  rule files. Then `git grep -n 'iAnnotateSV\.rst' -- . ':!docs/superpowers' ':!.agents/memory'` prints nothing.

- [ ] **Step 5: Build and check visually.**
  1. `zensical build --strict` exits 0.
  2. In the browser pane, screenshot each concept page in light and in dark.
  3. Click one figure: the lightbox opens it (glightbox).
  4. Put the screenshot paths in the task report.

- [ ] **Step 6: Run the rules check, then commit:**
  `git add docs/concepts docs/assets/figures mkdocs.yml AGENTS.md .agents/rules/coordinates-and-sites.md .agents/rules/architecture.md`.

### Task 6: User pages and the README swap

**Files:**
- Create:
  - `README.md`;
  - `docs/get-started/index.md`, `install.md`, `first-run.md`;
  - `docs/guides/index.md`, `dna.md`, `rna.md`, `transcripts.md`, `external.md`, `builds.md`;
  - `docs/reference/data.md`, `docs/changelog.md`, `docs/about.md`;
  - `docs/assets/figures/rna-edge.svg`.
- Modify:
  - `docs/index.md`: the home page.
  - `mkdocs.yml`: nav; remove the `/README.md` line from `exclude_docs`.
  - `pyproject.toml`: `readme = "README.md"`; `homepage = "https://rhshah.github.io/iAnnotateSV/"`;
    `repository = "https://github.com/rhshah/iAnnotateSV"`; `documentation = "https://rhshah.github.io/iAnnotateSV/"`.
  - `setup.cfg`: `long_description = file: README.md`.
  - `CHANGES.md`: moved from reStructuredText with `git mv` (owner's decision, 2026-12-22). Every old entry without a
    heading (for example `v1.0.5`) becomes `## vX.Y.Z`. Other text changes only where Markdown would not show it,
    and where the owner corrected the 1.4.0 entry's defect IDs.
- Delete: `README.rst`, `docs/README.md`.

| Page | Content | Source | Visual |
|---|---|---|---|
| `index` | One sentence on what it does; what you give and what you get; grid cards (Get started, Guides, How it works, Reference, Development, Changelog); two example rows. | `README.rst` intro | Mermaid: SV table → iAnnotateSV (reference, transcripts, data) → `_functional` and `_Annotated` outputs. table-reader: 2 rows of `gene1 site1 gene2 site2 fusion`. |
| `get-started/install` | Tab "pip": `pip install iAnnotateSV`; the wheel ships the data (about 86 MB). Tab "Docker": `ghcr.io/rhshah/iannotatesv:latest`, or a version tag, with `docker run`. Tab "From source": clone, `poetry install`, and `git lfs pull --include` with the four hg19 files from `AGENTS.md`; never a full pull. How to call the CLI today, copied from `release.yml`'s smoke test (`pkg=$(python -c ...)`, `python "$pkg/iAnnotateSV.py"`). A warning: the `igv` command in `pyproject.toml` does not work (D11) until roadmap L1. | `docs/README.md`, `release.yml`, `AGENTS.md` | tabs |
| `get-started/first-run` | The smoke-test command from `release.yml` (lines 77–81) as an annotated code block, one note per option. The files that appear. How to read one row (links to the concept pages). A warning: a data file that is an LFS pointer is refused (D12, `DataPath`). | `release.yml`, `output-contract.md` | Mermaid of the output files; one golden row |
| `guides/dna` | The usual DNA run; the options that matter (`-r`, `-d`, `-c`, `-o`, `-ofp`), with the defaults the parser sets. | `docs/README.md` "Quick Usage", `reference/cli.md` | annotated commands |
| `guides/rna` | `--rna --no-external -r hg38 -rf iAnnotateSV/data/references/ensembl_hg38.sv.table.txt.gz`. Positions are exon-boundary bases (STAR-Fusion, Arriba). The strand convention. What `--no-external` writes. Which hg38 `_Annotated` columns are empty. | `docs/README.md` "RNA fusions": copy its facts | `rna-edge.svg`: a junction on an exon boundary, with its `Junction of ...` site text |
| `guides/transcripts` | Auto mode versus `-c FILE`; the cv6 list; the file format (read `FindCanonicalTranscript.py`); ids match without their version; a malformed file stops the run (1.4.0). | code, `CHANGES.md` v1.4.0 | Mermaid flowchart of the pick |
| `guides/external` | The 10 external columns and where each comes from (repeat regions, DGV, COSMIC Cancer Census, COSMIC fusion counts); kinase domains with `-c`; `--no-external`; `AddExternalAnnotations` as a command of its own. | `output-contract.md`, the `AddExternalAnnotations` parser | table |
| `guides/builds` | Tabs hg19 and hg38: the reference file; what is empty on hg38 (repeat, DGV and kinase domains until roadmap L4); the LFS `--include` list per build. | `docs/README.md`, `iAnnotateSV/data/README.md` | tabs |
| `reference/data` | A short intro, then `--8<-- "iAnnotateSV/data/README.md"`. | — | — |
| `changelog` | `# Changelog`, then `--8<-- "CHANGES.md"`. | — | — |
| `about` | Citation (the current text and the Zenodo badge); acknowledgements (dRanger_annotate by Mike Lawrence, Broad Institute); contributors from `README.rst` (spelling corrected, GitHub links); the Apache 2.0 licence linked to `LICENSE.txt`; a "Third-party licences" section, empty until plan 2 adds sv_annotator's. | `README.rst` | — |
| `README.md` | The name and one sentence; badges (PyPI version, CI, docs); install (pip, Docker) in four lines; one run command; links to the docs site and the citation; the licence. Every link is absolute (PyPI shows this file). At most 40 lines. | | |

- [ ] **Step 1: Draw `rna-edge.svg`** with the `diagram-design` skill. It gets the same checks as Task 5 Step 1.

- [ ] **Step 2: Write the pages and `README.md`.** Draw each Mermaid diagram with the `markdown-mermaid-writing`
  skill.

- [ ] **Step 3: Edit `pyproject.toml` and `setup.cfg`.** Expected: `uvx poetry@2.5.3 check` reports no error.

- [ ] **Step 4: Move the changelog to `CHANGES.md` and normalize its old headings.** Expected:
  `grep -n -E '^v[0-9]' CHANGES.md` prints nothing, and `git diff -M --word-diff` shows added `## ` and only the
  listed Markdown fixes. `release.yml` reads `CHANGES.md` and still finds its `## vVERSION` section.

- [ ] **Step 5: Delete the old README files.** `git rm README.rst docs/README.md`. Then
  `git grep -n -E 'README\.rst|docs/README\.md' -- . ':!docs/superpowers' ':!.agents/memory'` prints nothing; point
  any match to the new page.

- [ ] **Step 6: Build and check the includes.** Run `zensical build --strict`; expected exit 0.
  - `site/changelog/index.html` contains `v1.5.0`.
  - `site/reference/data/index.html` contains a heading from the data README.
  - `site/index.html` contains the table-reader table.

- [ ] **Step 7: Check visually.** In the browser pane, check the home, install and RNA pages in light and in dark,
  and the home page at mobile width (`resize_window` preset `mobile`, then reset it to `desktop`).

- [ ] **Step 8: Run the gates, then commit.**
  `git add README.md docs/index.md docs/get-started docs/guides docs/reference/data.md docs/changelog.md docs/about.md docs/assets/figures/rna-edge.svg mkdocs.yml pyproject.toml setup.cfg CHANGES.md`.
  The deletions are already staged by `git rm`.

### Task 7: Development pages and the agents' view

**Files:**
- Create: `docs/development/index.md`, `git-flow.md`, `testing.md`, `releases.md`
- Modify: `mkdocs.yml`: the nav Development, and the final `llmstxt.sections`:

```yaml
      sections:
        Start: [index.md, get-started/*.md]
        Guides: [guides/*.md]
        How it works: [concepts/*.md]
        Reference: [reference/*.md]
        Development: [development/*.md]
        Project: [changelog.md, about.md]
```

| Page | Content | Source | Visual |
|---|---|---|---|
| `development/index` | Set up: `poetry install`, `git config core.hooksPath .githooks`, the docs venv. The gates, in order. Where the rules and skills are (`AGENTS.md`, `.agents/rules/`, `.agents/skills/`), with GitHub links. | `AGENTS.md` | grid cards |
| `development/git-flow` | The branches (`develop`, `feature/*`, `release/X.Y.Z`, `hotfix/X.Y.Z`, `master`, `chore/back-merge-X.Y.Z`); the PRs; who merges and who tags. Link the rule; do not copy its steps. | `.agents/rules/git-flow.md` | Mermaid git graph: develop, a feature branch, `release/1.6.0`, master, tag `1.6.0`, back-merge |
| `development/testing` | The four kinds of test; the budget table; the gates in order. Link `testing.md` and `validation-gates.md`. | those two rules | Mermaid flowchart of the gates |
| `development/releases` | Release branch → PR → merge → `release.yml` with publish off → the owner tags → `release.yml` publishes (PyPI, GHCR, GitHub Release) and `docs.yml` deploys (`X.Y` and `stable`) → checks → back-merge. | `git-flow.md`, `release.yml`, `docs.yml` | Mermaid flowchart; owner steps in their own class |

- [ ] **Step 1: Write the four pages.** Draw each Mermaid diagram with the `markdown-mermaid-writing` skill.

- [ ] **Step 2: Build and check the agents' files and the nav.** `zensical build --strict` exits 0.
  - `site/llms.txt` lists all six sections.
  - `site/llms-full.txt` contains a sentence from `concepts/sites-and-zones` and the `describe_site` entry from the
    API page.
  - Every page file is in the nav (spec section 14). This loop prints nothing:

    ```bash
    for f in $(cd docs && find . -name '*.md' -not -path './superpowers/*' -not -path './includes/*' | sed 's|^\./||'); do grep -q -F "$f" mkdocs.yml || echo "not in nav: $f"; done
    ```

- [ ] **Step 3: Check visually.** In the browser pane, check the git-graph and releases pages in light and in dark.

- [ ] **Step 4: Commit:** `git add docs/development mkdocs.yml`.

### Task 8: Deploy, gates and the plan 2 hand-off

**Files:**
- Modify:
  - `.github/workflows/docs.yml`: the triggers and the deploy job.
  - `.agents/rules/validation-gates.md` and `.agents/skills/qa-check/SKILL.md`: two rows each.
  - `.agents/rules/git-flow.md`: a docs check in the release steps.
  - `CHANGES.md`: lines under `## Unreleased`.
  - `docs/superpowers/plans/2026-12-19-iannotatesv-sv-annotator-merge.md`: point its `docs/README.md` references to
    the new pages.
- After the merge (settings only, no files): Pages and the repo homepage.

- [ ] **Step 1: Make `docs.yml` deploy.**
  - The triggers become `pull_request` to `[develop, master]`, `push` of branch `develop` and tags `"*.*.*"`, and
    `workflow_dispatch`.
  - Job `build` gets `if: github.event_name == 'pull_request'`.
  - Add job `deploy` with `if: github.event_name != 'pull_request'`, `permissions: contents: write` and
    `concurrency: {group: docs-deploy, cancel-in-progress: false}`.
  - Its steps: the same checkout (`fetch-depth: 0`), Python 3.12, `.cache` and install as `build`, then:

```yaml
      - name: Git identity for mike
        run: |
          git config user.name "github-actions[bot]"
          git config user.email "41898282+github-actions[bot]@users.noreply.github.com"
      - name: Deploy dev
        if: github.ref == 'refs/heads/develop'
        run: |
          mike deploy --push --title "dev (develop)" dev
          if ! mike list --json | python -c 'import json, sys; sys.exit(0 if any("stable" in v["aliases"] for v in json.load(sys.stdin)) else 1)'; then
            mike set-default --push dev
          fi
      - name: Deploy release
        if: startsWith(github.ref, 'refs/tags/')
        run: |
          [[ "$GITHUB_REF_NAME" =~ ^[0-9]+\.[0-9]+\.[0-9]+$ ]] || { echo "tag $GITHUB_REF_NAME is not X.Y.Z" >&2; exit 1; }
          mike deploy --push --update-aliases --title "$GITHUB_REF_NAME" "${GITHUB_REF_NAME%.*}" stable
          mike set-default --push stable
      - name: Neither develop nor a release tag
        if: github.ref != 'refs/heads/develop' && !startsWith(github.ref, 'refs/tags/')
        run: |
          echo "Run the Docs workflow on develop or on a release tag." >&2
          exit 1
```

  Comments at the top of `docs.yml` record why:
  - deploys are serialised and never cancelled;
  - a manual run on a tag repairs a dropped deploy;
  - `X.Y` and not `X.Y.Z`: a hotfix updates its minor version.

- [ ] **Step 2: Add the two gates.**
  - In `validation-gates.md`, row 7 "docs sync": `python scripts/docs_sync.py --check` passes with exit 0; it cannot
    see wording that is wrong but present.
  - Row 8 "docs build": `.venv-docs/bin/zensical build --strict` passes with exit 0 and no warning; it cannot see a
    page that renders but reads wrong, or a figure with wrong geometry.
  - In the `qa-check` table, rows 8 and 9 with the same commands and pass conditions.

- [ ] **Step 3: Add the docs check to `git-flow.md`.** After the step that verifies PyPI, GHCR and the GitHub
  Release, add: "Check the docs: the version menu at `https://rhshah.github.io/iAnnotateSV/` lists `X.Y (stable)`. If
  it does not, ask the owner, then run the Docs workflow on the tag (`gh workflow run docs.yml --ref X.Y.Z`)."

- [ ] **Step 4: Add the `CHANGES.md` lines.** Under `## Unreleased` (create the heading below `## v1.5.0` if it is
  missing), in the file's `RS:` style:
  - `RS:The docs are now a Zensical site on GitHub Pages (https://rhshah.github.io/iAnnotateSV/), versioned with mike (dev and stable). Read the Docs is retired.`
  - `RS:Sphinx and its files are removed (this also removes docutils, the subject of two Dependabot alerts). README.md replaces README.rst and docs/README.md.`

- [ ] **Step 5: Amend plan 2's text.**
  - In its Global Constraints, the licence line becomes: "named in `docs/about.md` (Third-party licences)".
  - Its Task 7 Step 3 "update the READMEs" becomes:
    - update the guide pages (MSK profile, OncoKB token);
    - update `reference/cli.md` (`python scripts/docs_sync.py --write`);
    - update `reference/output.md` (the new columns; `docs_sync.py --check` must pass);
    - update `about.md` (the licence) and `iAnnotateSV/data/README.md`.
  - Fix every other `docs/README.md` match in that file the same way.

- [ ] **Step 6: Open the PR.**
  1. Run `qa-check`.
  2. Push `docs/docs-site` and open a PR to `develop`. The body has the summary, the strict-build and plugin
     evidence, and "Deferred items" (the docstring list for roadmap L1, and any ruling).
  3. Turn on Auto-fix (`set_monitor`).
  4. Expected: CI is green, including the Docs `build` job and the `docs_sync` step.

- [ ] **Step 7: After the owner merges, check the first deploy and set up Pages.**
  1. The Docs run on `develop` succeeds.
  2. `git fetch origin gh-pages && git ls-tree --name-only origin/gh-pages` lists `dev`, `versions.json` and
     `index.html`.
  3. **`.nojekyll`:** if it is missing, open a follow-up PR that adds a deploy step: after mike, add `.nojekyll` to
     `gh-pages` when it is absent (a worktree of `gh-pages`, `touch`, commit, push).
  4. **Enable Pages** (a repo setting, done by Claude). Run `gh api repos/rhshah/iAnnotateSV/pages` first:
     - 404 (Pages is off): `gh api -X POST repos/rhshah/iAnnotateSV/pages -f "source[branch]=gh-pages" -f "source[path]=/"`;
     - Pages is on with another source: the same call with `-X PUT`.

     Then wait until `gh api repos/rhshah/iAnnotateSV/pages --jq .status` prints `built`.
  5. `curl -sIL https://rhshah.github.io/iAnnotateSV/ | grep -i -E '^HTTP|^location'` ends with 200 at `.../dev/`.
  6. Set the homepage: `gh repo edit rhshah/iAnnotateSV --homepage https://rhshah.github.io/iAnnotateSV/`.
  7. In the browser pane: the version menu shows `dev`, search finds `describe_site`, and one concept page reads in
     light and in dark.
  8. Ask the owner to retire the Read the Docs project.
  9. Message the plan 2 session (`SendMessage`): the docs pages are on `develop`; merge `develop` before its Task 7,
     and follow the amended Task 7 Step 3.

- [ ] **Step 8: After the 1.6.0 tag (part of plan 2's release; listed here so it is not lost).**
  - The Docs run on the tag deploys `1.6` with the alias `stable`.
  - The root opens `1.6`, and the menu lists `1.6 (stable)` and `dev`.
  - Dependabot alerts #412 and #413 are closed once 1.6.0 is on `master`.
