# Docs site

## One source per fact

Each fact lives in one place. A page shows it by a generated block, a snippet include or a link, never by a copy.

## Diagrams and figures

- A Mermaid diagram scales down to the column width, so a left-to-right chain of more than about five nodes goes
  `flowchart TB`, or sets `useMaxWidth: false` in its frontmatter and scrolls sideways (the `.mermaid` rule in
  `docs/stylesheets/extra.css`; the frontmatter is in `docs/development/docs.md`).
- Show an SVG figure with the `sv-figure` pattern from `docs/development/docs.md` (a white card in both schemes and in
  the lightbox).
- Check a changed diagram or figure by eye in both schemes (`.venv-docs/bin/zensical serve`).

## Pages

- Example rows come from the goldens, written by `scripts/docs_sync.py --write`; never typed or invented.

## Specs and plans (`docs/superpowers/`)

Decision DEC-035.

- A spec and its plan stay in `docs/superpowers/` only while their work is in progress. The pull request that merges
  a plan's last task into `develop` also deletes the plan, and the spec unless another open plan still argues from it.
- Before deleting, move what lasts: decisions to `.agents/decisions.md`, one entry each, rules to `.agents/rules/`,
  user-facing changes to `CHANGES.md` and the site. Then `git grep` the file name and reword every pointer that sends
  a reader to the file for instructions. A "Sources" line that names the file as history may stay, and so may
  `.gitleaksignore` entries for it: the scan covers commits that still hold the file.
