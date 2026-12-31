# Docs site

Sources: docs-site spec `docs/superpowers/specs/2026-12-22-iannotatesv-docs-site.md` sections 6 and 7, and its plan
`docs/superpowers/plans/2026-12-22-iannotatesv-docs-site.md`. The site is built by Zensical from `mkdocs.yml` and the
pages under `docs/`. The guide for people, with the palette and one of each page element, is
`docs/development/docs.md`.

## One source per fact

| Fact | Lives in | The site shows it by | Drift check |
|---|---|---|---|
| CLI options | argparse in `iAnnotateSV.py` and `AddExternalAnnotations.py` | a generated block in `docs/reference/cli.md` | `scripts/docs_sync.py --check` in CI |
| Output columns and their order | the goldens | a hand-written table in `docs/reference/output.md` | the same script: names and order equal the golden headers |
| Example rows | the goldens | `example-*` tables that `scripts/docs_sync.py --write` writes | `scripts/docs_sync.py --check` in CI |
| Data files | `iAnnotateSV/data/README.md` | a snippet include | none needed |
| Profiles and reference sets | the manifests, `iAnnotateSV/data/profiles/*/profile.json` and `iAnnotateSV/data/reference_sets/*/set.json` | snippet includes of the manifests and the text of `docs/guides/profiles.md` and `docs/reference/reference-sets.md` | `scripts/check_data.py` checks the files the manifests name; the pages' text by eye |
| Changes | `CHANGES.md` | a snippet include | none needed |
| API | docstrings | mkdocstrings | the strict build |
| Coordinates, sites, strands, frame | `.agents/rules/*.md` (for agents) | the pages under `docs/concepts/` (for people) | this rule: a change to one updates the other in the same commit |

## What to update with which change

- **A CLI option** (added, renamed, new help text): run `python scripts/docs_sync.py --write` (docs-site plan Task 3)
  and commit `docs/reference/cli.md` with the change.
- **An output column**: its row in the table of `docs/reference/output.md`, in the same commit.
- **A regenerated golden**: run `python scripts/docs_sync.py --write`; it rewrites the `example-*` tables from the
  goldens: the first three rows, or the rows a page's entry in `generated_blocks` names (the home page, the first-run
  page and the concept pages). Commit them with the goldens. The text of those pages that explains a row by its values
  is checked by eye.
- **Generated blocks**: `scripts/docs_sync.py` owns the text between `<!-- docs_sync:begin NAME -->` and
  `<!-- docs_sync:end NAME -->`; never edit it by hand. The column tables `functional` and `annotated` in
  `docs/reference/output.md` are the exception: they are hand-written, and `--check` compares their columns with the
  golden headers.
- **Coordinates, sites, strands or frame**: the concept page under `docs/concepts/` and the rule file
  (`coordinates-and-sites.md`, `architecture.md`), in the same commit.
- **A data file**: its row in `iAnnotateSV/data/README.md`. The site includes that file; never copy it.
- **A new acronym or defect**: a line in `docs/includes/abbreviations.md` (tooltip text of at most 80 characters).
  The release that fixes a defect ends its line with "fixed in X.Y.Z".

## Diagrams and figures

- **Mermaid diagram:** write it with the `markdown-mermaid-writing` skill. At most 12 nodes, an `accTitle` and an
  `accDescr` (the alt text), a caption, and the palette `classDef` lines copied from `docs/development/docs.md`.
  A diagram scales down to the column width, so a left-to-right chain of more than about five nodes goes
  `flowchart TB`, or sets `useMaxWidth: false` in its frontmatter and scrolls sideways (the `.mermaid` rule in
  `docs/stylesheets/extra.css`; the frontmatter is in `docs/development/docs.md`).
- **SVG figure:** draw it with the `diagram-design` skill as a file in `docs/assets/figures/`: the palette hex values
  and the ink `#191919` only (text in the ink, never white on a fill), a transparent background, under 50 KB, no
  external reference. Show it with the `sv-figure` pattern from `docs/development/docs.md` (a white card in both
  schemes and in the lightbox), with alt text and a caption.
- **Palette:** the eight values and the ink (`--sv-ink`, figures only, 17.58:1 on `#ffffff`) are CSS custom
  properties in `docs/stylesheets/extra.css`. A change reruns the `dataviz` skill's validator (contrast of at least
  3:1 on `#ffffff` and `#0b0c0f`, `--pairs all`) and updates `extra.css`, the swatch table and the `classDef` block in
  one commit.
- **Images and Mermaid only.** No runnable code block: it would load pyodide or ace from a third-party host. No video
  in the lightbox: it would load the plyr, Vimeo or Google video code.

## Pages

- No patient identifier on any page, figure or example (placeholders `P-0000000`, `C-000000-L000`; `security.md`).
  No e-mail address; contact goes through GitHub issues.
- Example rows come from the goldens, written by `scripts/docs_sync.py --write`; never typed or invented. No
  data-type file (`.tsv`, `.csv`, ...) under `docs/`: gate 0 blocks it.
- Link only to a page that exists. Link a repo file that is not a page by its absolute URL,
  `https://github.com/rhshah/iAnnotateSV/blob/develop/PATH`.
- Writing: short sentences, present tense, one fact per sentence, no marketing words. Call an open defect a defect.
- `mkdocs.yml` `exclude_docs` keeps `docs/superpowers/` (specs and plans) and `docs/includes/` off the site.

## Specs and plans (`docs/superpowers/`)

Decision DEC-035.

- A spec and its plan stay in `docs/superpowers/` only while their work is in progress. The pull request that merges
  a plan's last task into `develop` also deletes the plan, and the spec unless another open plan still argues from it.
- The findings spec, `docs/superpowers/specs/2026-12-03-sv-annotation-findings-and-strategy.md`, is never deleted.
  It holds the defect register (section 2), the output rule (section 4) and the open questions (section 6).
- Before deleting, move what lasts: decisions to `.agents/decisions.md`, one entry each, rules to `.agents/rules/`,
  user-facing changes to `CHANGES.md` and the site. Then `git grep` the file name and reword every pointer that sends
  a reader to the file for instructions. A "Sources" line that names the file as history may stay, and so may
  `.gitleaksignore` entries for it: the scan covers commits that still hold the file.
- Deleting does not unpublish. The repository is public, and its history keeps every deleted file.

## Commands (repo root)

```
python3.11 -m venv .venv-docs && .venv-docs/bin/pip install -r requirements-docs.txt   # docs env; any Python >= 3.11
.venv-docs/bin/zensical serve                             # preview the site
.venv-docs/bin/zensical build --strict                    # docs gate
```

## Gates

| Gate | Command | Pass condition | What it cannot see |
|---|---|---|---|
| sync check | `python scripts/docs_sync.py --check` | exit 0: the CLI blocks equal the `-h` output, the `example-*` tables equal their golden rows, and the column tables equal the golden headers | the meaning and example text of a row; any other page |
| strict build | `.venv-docs/bin/zensical build --strict` | exit 0 with no warning: links resolve, snippet paths exist (`check_paths`), docstrings render | whether a concept page still matches the code and the rule files; whether a diagram reads in both schemes |

Run the sync check in the package venv: argparse help text differs between Python versions, and CI captures it on
Python 3.11. Check a changed diagram or figure by eye in both schemes (`zensical serve`).
