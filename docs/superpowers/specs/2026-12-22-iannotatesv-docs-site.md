# iAnnotateSV docs site: Zensical, mike and GitHub Pages (design)

**Date:** 2026-12-22. **Status:** draft for owner review. **Ships with:** 1.6.0. It lands in `develop` before plan 2
Task 7 and is built in parallel with plan 2.
**Plan:** `docs/superpowers/plans/2026-12-22-iannotatesv-docs-site.md`.

## 1. Problem

- The user text exists three times, and the copies drift. `README.rst` (452 lines) is the GitHub page.
  `docs/iAnnotateSV.rst` (420 lines) is the Sphinx page. `docs/README.md` (79 lines) is the PyPI page, through
  `pyproject.toml` `readme`.
- The Read the Docs site is out of date (it shows version 0.0.1), and it is still the repository homepage.
- 77 Sphinx build files are committed in `docs/_build/`, although `.gitignore` lists the folder.
- Sphinx is a dev dependency only for this site. It brings docutils 0.21.2, which has the two open Dependabot alerts
  (#412 high, #413 medium).
- The ideas a user needs most (zones, site text, coordinates, strands, frame) are explained only in the agent rule
  files. There is no diagram anywhere.

## 2. Decisions

| # | Decision | Reason | By |
|---|---|---|---|
| 1 | Host on GitHub Pages from the branch `gh-pages`, versioned with mike. | One host, one version per release, no external account. | Owner, 2026-12-22 |
| 2 | Retire Read the Docs. | Decision 1 replaces it. | Owner (does it) |
| 3 | Versions: `dev` from every push to `develop`. `X.Y` with the alias `stable` from every release tag `X.Y.Z`. The site root opens `stable`, or `dev` until the first release that has this site (1.6.0). | A hotfix `X.Y.Z+1` updates `X.Y`, so the version menu lists minor releases, not every patch. Without the `dev` default, the root would 404 until 1.6.0. | Owner ("dev and stable"); `X.Y` and the early default: this spec |
| 4 | Build with Zensical, configured in `mkdocs.yml`. | Section 3. | Owner's suggestion, 2026-12-22 |
| 5 | Plugins: every krewlyzer plugin that Zensical runs, plus the ones this project can use (section 4). | Same tools across the owner's repos. | Owner ("all available plugins, as in krewlyzer") |
| 6 | Visual first: every concept page opens with a diagram or figure, and all of them use one palette for site zones (section 6). | The concepts are spatial (positions on a transcript). | Owner ("keep it visual") |
| 7 | One source per fact (section 7). Facts that are already in the repo are included or generated; anything that cannot be included is checked in CI. | Three drifting copies are the problem this replaces. | This spec |
| 8 | The docs toolchain runs from `requirements-docs.txt`, outside the poetry lock: Python 3.12 in CI, any Python 3.11 or later locally. | Zensical 0.1.7 and mkdocstrings-python 2.0.12 need Python 3.11 or later; the package supports 3.10. | This spec |
| 9 | Lands in `develop` before plan 2 Task 7, ships with 1.6.0, and is built in parallel with plan 2 (section 10). | 1.6.0 adds columns and options that the new pages must show. | Owner ("in parallel", "agree on timing") |

## 3. Why Zensical, and the fallback

Facts checked on 2026-12-22 (Context7, PyPI, GitHub):

- Material for MkDocs is in maintenance mode. Its last feature release is 9.7.0 (2025-11-11). Its team promised
  critical and security fixes for at least 12 months.
- Upstream MkDocs 1.x is no longer developed. Its last release is 1.6.1 (2024-08-30). MkDocs 2.0 is a rewrite that
  stops with an error when it finds a `mkdocs.yml`. MkDocs NG is a community fork that continues 1.x.
- Zensical is made by the Material team (MIT licence). It reads `mkdocs.yml`, keeps Material's page features, and
  runs 36 MkDocs plugins natively; most of them need no install. Version 0.1.7 was released on 2026-12-17; there
  have been 82 releases since 2024-11. It needs Python 3.11 or later.
- For versions, Zensical needs its team's fork of mike (based on mike 2.2.0) until Zensical has native versioning.
  The fork publishes a wheel and SHA256SUMS on its GitHub release `2.2.0+zensical-0.1.2`.

**Choice:** Zensical, configured in `mkdocs.yml` and not in `zensical.toml`, for two reasons:

- krewlyzer uses `mkdocs.yml`, so the owner's repos use one format.
- The same file builds with Material 9.7 on MkDocs NG if Zensical blocks us. **Fallback steps:**
  1. In `requirements-docs.txt`, replace Zensical with `mkdocs-ng`, `mkdocs-material==9.7.*`, upstream `mike==2.2.0`
     and the pip packages of the plugins (glightbox, git-revision-date-localized, llmstxt).
  2. Change the two emoji lines from `zensical.extensions.emoji` to `material.extensions.emoji`.
  3. Remove any setting that only Zensical knows.

  The fallback is written down here; it is not tested now.

**Risks and what limits them:** section 13.

## 4. Plugins and Markdown extensions

| Plugin | krewlyzer | Here | Use |
|---|---|---|---|
| `search` | yes | yes | built in |
| `mermaid2` | yes | no, native | Zensical renders `mermaid` fences itself; diagrams follow light/dark and instant navigation |
| `glightbox` | yes | yes | click a figure to zoom it |
| `git-revision-date-localized` | yes | yes | "updated" and "created" dates on each page; CI checks out the full history |
| `social` | yes | yes | a social card (link preview) per page; needs `site_url` |
| `panzoom` | yes | no, unsupported | wide diagrams scroll sideways (frontmatter `useMaxWidth: false` and CSS); one idea per diagram keeps them small |
| `mkdocs-pdf` | yes | no, unsupported | `llms-full.txt` (the whole site in one file) and the browser's print view |
| `mike` | yes | yes (fork) | versions `dev`, `X.Y` and `stable`; `canonical_version: stable` |
| `mkdocstrings` with `mkdocstrings-python` | no | yes | the Python API page from docstrings. Griffe reads the source without importing it, so D11 does not block it |
| `autorefs` | no | yes | links from guide text to API entries |
| `llmstxt` | no | yes | `llms.txt` and `llms-full.txt` for agents, and a "Copy as Markdown" button (`content.action.copy`). Replaces krewlyzer's `build_all_docs.py` |
| `table-reader` | no | no, needs pandas | it needs pandas and tabulate, which the docs environment does not have. `scripts/docs_sync.py --write` writes the example rows from the goldens instead, and `--check` keeps them current (section 7) |
| `privacy` | no | yes | downloads external assets (fonts, scripts) during the build, so readers' browsers call no third party |
| `minify` | no | yes | `minify_html: true` |
| `tags`, `blog`, `rss`, `macros`, `markdown-exec`, `include-markdown`, `redirects`, `offline`, `optimize`, `git-authors` | no | not now | no use yet. Add `redirects` when a released page moves |

Zensical ignores the configuration of a plugin it does not support, without a warning. The config therefore lists
only plugins from the "yes" rows. Task 1 checks that each one has a visible effect on the built site.

**Markdown extensions:**
- `admonition`, `pymdownx.details`, `pymdownx.superfences` (with the `mermaid` fence)
- `pymdownx.highlight`, `pymdownx.inlinehilite`
- `pymdownx.snippets`, with `check_paths: true` and `docs/includes/abbreviations.md` auto-appended
- `pymdownx.tabbed` (alternate style), `pymdownx.tasklist`, `pymdownx.keys`, `pymdownx.mark`
- `pymdownx.emoji` (Zensical index)
- `abbr`, `attr_list`, `md_in_html`, `def_list`, `footnotes`, `tables`, `toc` (permalinks)

No math.

**Theme:**
- Default (modern) variant, with an automatic / light / dark toggle.
- Features:
  - `navigation.instant`, `navigation.instant.prefetch`, `navigation.tracking`, `navigation.tabs`,
    `navigation.sections`, `navigation.indexes`, `navigation.path`, `navigation.top`, `navigation.footer`
  - `toc.follow`, `search.suggest`, `search.highlight`
  - `content.code.copy`, `content.code.annotate`, `content.tabs.link`, `content.tooltips`, `content.action.edit`,
    `content.action.view`, `content.action.copy`

## 5. Site map

| Section | Page | What it answers | Visual |
|---|---|---|---|
| Home | `index.md` | What iAnnotateSV does, in one screen | grid cards; diagram of input → run → outputs; two example rows |
| Get started | `get-started/install.md` | Install with pip, Docker (GHCR) or from source; fetch the data; call the CLI today (`python "$pkg/iAnnotateSV.py"`; the `igv` command does not work until roadmap L1, D11) | content tabs |
| | `get-started/first-run.md` | Run on the bundled test SVs; which files appear; how to read one row | annotated command; file diagram; example row |
| Guides | `guides/dna.md` | Annotate DNA SVs; the options that matter (`-r`, `-d`, `-c`) | annotated commands |
| | `guides/rna.md` | RNA fusions from STAR-Fusion or Arriba (`--rna`, positions, strands) | figure of how a breakpoint snaps to the exon edge |
| | `guides/transcripts.md` | Auto mode versus a `-c` list (cv6) | flowchart of the transcript pick |
| | `guides/external.md` | Repeat, DGV, COSMIC and kinase-domain columns; `--no-external`; `AddExternalAnnotations` | table |
| | `guides/builds.md` | hg19 or hg38; which columns are empty on hg38; selective LFS pulls | content tabs |
| How it works | `concepts/run-flow.md` | The steps of a run and what each writes | flowchart |
| | `concepts/coordinates.md` | 1-based input, 0-based genePred starts, the one conversion at load | ruler figure |
| | `concepts/sites-and-zones.md` | The zones of a transcript, the site text and its distances (equal to the HGVS offset) | transcript figure; worked examples |
| | `concepts/strands.md` | Read strands (0/1) versus transcript strands (+/−) | figure |
| | `concepts/fusions-and-frame.md` | How the fusion text and the frame are decided | flowchart |
| Reference | `reference/cli.md` | Every option (generated help) and notes | — |
| | `reference/input.md` | The six-column input | example rows |
| | `reference/output.md` | Every column of both files, in order, with meaning and an example | example rows |
| | `reference/data.md` | Every data file (includes `iAnnotateSV/data/README.md`) | — |
| | `reference/api.md` | Python API, modules in run order | — |
| | `reference/glossary.md` | Terms | tooltips across the site |
| Development | `development/index.md` | Set up, the gates, where the rules are | — |
| | `development/git-flow.md` | Branches and releases | git graph |
| | `development/testing.md` | The four kinds of test, the budget, the gates in order | flowchart |
| | `development/releases.md` | Release, publish and docs deploy; who does what | flowchart |
| | `development/docs.md` | How to write and preview pages; the living style guide | palette swatches; one of each element |
| Changelog | `changelog.md` | Includes `CHANGES.md` | — |
| About | `about.md` | Citation, acknowledgements, licences, contributors | — |

Specs and plans under `docs/superpowers/` stay in the repo and are excluded from the site (`exclude_docs`).

## 6. Visual system

- **Palette.** Six roles for site zones (exon, UTR, intron, promoter, intergenic, breakpoint) and two for read
  strands. Each role has one value that reads on both the light and the dark scheme. The values are chosen and
  checked with the `dataviz` skill's validator (contrast, colour-blind safety). They are written once, as CSS custom
  properties in `docs/stylesheets/extra.css`. Mermaid `classDef`s and the SVG figures use the same values.
  `development/docs.md` shows the swatches.
- **Diagrams.** Mermaid for flows (flowchart, sequence, git graph); they follow light/dark natively.
- **Figures.** Hand-made SVG figures for genomic geometry (transcript zones, coordinate ruler, strands, edge
  snapping). Each is a file in `docs/assets/figures/`, shown as an image on its own light card, so it reads in both
  schemes and opens in the lightbox (glightbox) for zoom. The lightbox opens only `<img>` elements, so inline SVG
  would lose zoom.
- Every figure and diagram has a caption and alt text. One idea per diagram (at most 12 nodes); a wide one scrolls.
- **Layout.** Grid cards on the home page. Content tabs for install methods and for hg19/hg38, linked across pages
  (`content.tabs.link`). Annotated code blocks for commands.
- **Admonitions by meaning:**
  - `note` for background;
  - `tip` for shortcuts;
  - `warning` for data pitfalls (LFS pointer files, empty hg38 columns);
  - `example` for a worked SV.
- **Tooltips.** Defect IDs (D1–D13) and acronyms show tooltips from `docs/includes/abbreviations.md`.
- **Real rows.** Example rows come from the goldens (`scripts/docs_sync.py`), never from made-up data.

## 7. One source per fact

| Fact | Lives in | The site shows it by | Drift check |
|---|---|---|---|
| CLI options | argparse in `iAnnotateSV.py` and `AddExternalAnnotations.py` | a generated block in `reference/cli.md` | `scripts/docs_sync.py --check` in CI |
| Output columns and their order | the goldens | a hand-written table in `reference/output.md` (meaning and example per column) | the same script: names and order equal the golden headers |
| Example rows | the goldens | `example-*` tables that `scripts/docs_sync.py --write` writes | `scripts/docs_sync.py --check` in CI |
| Data files | `iAnnotateSV/data/README.md` | snippet include | none needed |
| Changes | `CHANGES.md` | snippet include | none needed |
| API | docstrings | mkdocstrings | the strict build |
| Coordinates, sites, strands, frame | `.agents/rules/*.md` (for agents) | concept pages (for people) | rule `.agents/rules/docs.md`: a change to one updates the other in the same commit |

The CLI help is captured by calling each module's `main("-h")`, so no package code changes (plan 2 owns it in
parallel). The capture runs in the CI leg on Python 3.10, which matches the local package venv. argparse output can
differ between Python versions.

## 8. Build, deploy and checks

`.github/workflows/docs.yml`:

- **Pull requests to `develop` or `master`:** `zensical build --strict`. There is no paths filter, because docstrings
  in the package feed the API page.
- **Push to `develop`:** mike deploys `dev`. While no `stable` exists, it also sets the default to `dev`.
- **Tag `X.Y.Z`:** mike deploys `X.Y`, titled `X.Y.Z`, with the alias `stable`, then sets the default to `stable`.
- **Manual run (workflow_dispatch) on `develop` or on a tag:** repeats that deploy. This repairs a dropped run;
  krewlyzer once left `stable` on the old version for a whole release.
- **Setup:**
  - Python 3.12; `pip install -r requirements-docs.txt`; checkout with the full history.
  - `concurrency: docs-deploy` without cancel.
  - `contents: write` only in the deploy job; github-actions[bot] commits.
  - Cache `.cache/` (social cards, privacy downloads).

Other checks:
- `ci.yml` gains one step in the Python 3.10 leg: `python scripts/docs_sync.py --check`.
- `validation-gates.md` and the `qa-check` skill gain two gates: the sync check and the strict build.
- Pages settings: source is the branch `gh-pages`, folder `/`. On a branch source, GitHub Pages runs Jekyll unless
  `.nojekyll` exists. Task 8 checks for it.

## 9. Repository changes

- **Create:**
  - `mkdocs.yml`, `requirements-docs.txt`, `.github/workflows/docs.yml`, `scripts/docs_sync.py`,
    `tests/test_docs_sync.py`, `.agents/rules/docs.md`, `README.md` (short, with absolute links: PyPI cannot resolve
    relative ones);
  - the pages of section 5, `docs/stylesheets/extra.css`, `docs/includes/abbreviations.md`,
    `docs/assets/figures/*.svg`.
- **Delete:** `README.rst`, `docs/README.md`, `docs/iAnnotateSV.rst`, `docs/index.rst`, `docs/modules.rst`,
  `docs/conf.py`, `docs/Makefile`, `docs/_build/` (77 files).
- **Modify:**
  - `pyproject.toml`: set `readme = "README.md"` and the `homepage`, `repository` and `documentation` URLs; remove
    `sphinx` and the `docs/conf.py` per-file ignore.
  - `poetry.lock`: Sphinx and its own dependencies leave. `requirements-dev.txt` loses its `sphinx` line.
  - `setup.cfg`: `long_description` points to `README.md`.
  - `.gitignore`: add `site/`, `.cache/` and `.venv-docs/`.
  - `CHANGES.md`: the changelog moves from reStructuredText to Markdown (owner's decision, 2026-12-22, `git mv`). The
    old entries get `## vX.Y.Z` headings. Other text changes only where Markdown would not show it, and where the
    owner corrected the 1.4.0 entry's defect IDs.
  - `AGENTS.md`, and the rule files that name the removed files: `code-hygiene.md`, `git-flow.md`,
    `coordinates-and-sites.md`.
  - `validation-gates.md`, the `qa-check` skill and `ci.yml`.

## 10. Working in parallel with plan 2

- Plan 2 runs in its own worktree on `feature/sv-annotator-merge`. This plan does not edit package code
  (`iAnnotateSV/**/*.py`), goldens, slices or data files, so the two branches share few files.
- **Shared files:**
  - `docs/README.md`: deleted here, but plan 2's Global Constraints and Task 7 Step 3 name it. This plan's Task 8
    moves those references to `docs/about.md` (licences) and the guide and reference pages. It also messages the plan
    2 session.
  - `CHANGES.md`: both add lines under `## Unreleased`; it merges normally.
  - `AGENTS.md` and `.agents/rules/*`: each plan changes different lines.
  - `iAnnotateSV/data/README.md`: plan 2 edits it; this plan only includes it.
- **After this plan lands:** plan 2's new options and columns fail `docs_sync.py --check` until plan 2 updates
  `reference/cli.md` and `reference/output.md`. This is intended: 1.6.0 ships with current docs.
- **If plan 2 reaches Task 7 first:** it edits `docs/README.md` as its plan says. Whichever branch merges second
  moves that text to the new pages.

## 11. Owner and settings steps

| Step | Who | When |
|---|---|---|
| Approve each merge | owner | each PR |
| Enable Pages from `gh-pages`, folder `/` | Claude (a repo setting) | after the first `dev` deploy |
| Set the repo homepage to `https://rhshah.github.io/iAnnotateSV/` | Claude | after Pages serves the site |
| Retire the Read the Docs project | owner | after Pages serves the site |
| Tag 1.6.0 | owner | release |

## 12. Out of scope

- Pages for plan 2 features (MSK profile, OncoKB, new columns). Plan 2 Task 7 writes them into the new pages.
- Library API beyond today's modules (roadmap L1).
- Docs for 1.5.0 and older: their tags have no site config, so the version menu starts at 1.6.
- PDF, translations, blog.

## 13. Risks

| Risk | Effect | What limits it |
|---|---|---|
| Zensical 0.x changes behaviour | a build breaks after an upgrade | exact pins; each upgrade is its own PR with the strict build; the fallback (section 3) |
| The mike fork lags or goes away | no deploys | the wheel is pinned by URL and sha256; fallback to upstream mike with Material |
| An unsupported setting is silently ignored | a feature is quietly missing | only supported plugins; Task 1 checks each plugin's effect |
| A deploy is dropped | `stable` shows the old version | manual run on the tag; the release steps check the version menu |
| Jekyll drops files whose names start with `_` | broken assets | Task 8 checks `.nojekyll` |
| Plan 2 conflicts | merge work | section 10 |

## 14. Done when

- `zensical build --strict` passes with no warning, and every page is in the navigation.
- The home page and every concept page have a diagram or figure, and each one reads in light and dark.
- `scripts/docs_sync.py --check` passes in CI.
- Sphinx, its files and `docs/_build/` are gone, and `poetry.lock` has no Sphinx or docutils.
- `https://rhshah.github.io/iAnnotateSV/` opens `dev`. After the 1.6.0 tag it opens `1.6`, and the menu lists
  `1.6 (stable)` and `dev`.
- `llms.txt` and `llms-full.txt` are served.
- Dependabot alerts #412 and #413 close when 1.6.0 reaches `master` (alerts read the default branch).
