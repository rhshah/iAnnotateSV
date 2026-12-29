# Writing docs

How to write, preview and check a page of this site. This page is also the style guide: each element below renders
here as it does on every other page.

## Preview a page

```bash
python3.11 -m venv .venv-docs  # (1)!
.venv-docs/bin/pip install -r requirements-docs.txt  # (2)!
.venv-docs/bin/zensical serve  # (3)!
```

1. Any Python 3.11 or later works. The docs tools stay out of `pyproject.toml` and `poetry.lock`, because the
   docs build installs only the docs tools.
2. `requirements-docs.txt` pins Zensical, mkdocstrings-python and the Zensical fork of mike. pip checks the mike
   wheel against its sha256.
3. Serves the site on `localhost:8000` and rebuilds it when a file changes.

Run the commands from the repository root. Before a commit that changes a page, `mkdocs.yml` or a docstring, run the
docs gate: `.venv-docs/bin/zensical build --strict`. It exits 0 with no warning.

## Page shape

- The title is the only `#` heading.
- The line under the title says what the page is for, in one sentence.
- A concept page shows its diagram or figure next, before any section.
- One idea per section. A section that grows a second idea becomes two sections.
- Every page has an entry in the `nav` of `mkdocs.yml`.

## Writing style

- Short sentences, in the present tense. One fact per sentence.
- No marketing words: not "powerful", "seamless", "simply" or "easy".
- Name things exactly: a file by its path, an option by its flag, a column by its name, all in code font.
- Give numbers with their units: `500bp`, `3:1`.
- Call an open defect a defect, with its ID (D11), never as intended behaviour.

## Palette

Six colours mark the zones of a transcript and a breakpoint. Two mark the read strands. Each role has one value
that reads on the light page, on the dark page and on the white figure card. One ink is for the text and lines of a
figure, which always sits on the white card. The values are CSS custom properties in `docs/stylesheets/extra.css`.

| | Role | Property | Hex | Marks |
|---|---|---|---|---|
| <span class="sv-swatch" style="background-color: var(--sv-exon)" aria-hidden="true"></span> | exon | `--sv-exon` | `#3054d8` | an exon, or its coding part |
| <span class="sv-swatch" style="background-color: var(--sv-utr)" aria-hidden="true"></span> | UTR | `--sv-utr` | `#219fbd` | a 5′-UTR or a 3′-UTR |
| <span class="sv-swatch" style="background-color: var(--sv-intron)" aria-hidden="true"></span> | intron | `--sv-intron` | `#9078ff` | an intron |
| <span class="sv-swatch" style="background-color: var(--sv-promoter)" aria-hidden="true"></span> | promoter | `--sv-promoter` | `#007248` | a promoter |
| <span class="sv-swatch" style="background-color: var(--sv-intergenic)" aria-hidden="true"></span> | intergenic | `--sv-intergenic` | `#998400` | an intergenic region |
| <span class="sv-swatch" style="background-color: var(--sv-breakpoint)" aria-hidden="true"></span> | breakpoint | `--sv-breakpoint` | `#e76975` | a breakpoint |
| <span class="sv-swatch" style="background-color: var(--sv-read-top)" aria-hidden="true"></span> | top read | `--sv-read-top` | `#ae3c03` | a read with `str` 0 (top, plus, reference) |
| <span class="sv-swatch" style="background-color: var(--sv-read-bottom)" aria-hidden="true"></span> | bottom read | `--sv-read-bottom` | `#b10099` | a read with `str` 1 (bottom, minus) |
| <span class="sv-swatch" style="background-color: var(--sv-ink)" aria-hidden="true"></span> | ink | `--sv-ink` | `#191919` | the text and lines of a figure, on the white card only |

The `dataviz` skill's validator checked the eight values on 2026-12-22:

- **Contrast.** Each value has at least 3:1 against the light page (`#ffffff`), the dark page (`#0b0c0f`) and the
  white card (WCAG 1.4.11, non-text graphics). The lowest are 3.11:1 for UTR on light and 3.10:1 for bottom read on
  dark.
- **Colour vision.** All 28 pairs pass. The closest pair under simulated deuteranopia is top read and promoter (ΔE
  8.7; the target is 8). The closest pair in normal vision is intron and exon (ΔE 17.2; the floor is 15).
- **Ink.** The validator's `contrast()` and `apca()` give `#191919` on `#ffffff` 17.58:1 and APCA Lc 104.4. Its
  lightness and chroma checks are for series colours, not for an ink, so they do not apply.

To change a value, rerun the validator on all eight values against both page colours, with `--pairs all`, and
check the ink's contrast on `#ffffff`. Then change `extra.css`, this table and the `classDef` block below in one
commit.

### Mermaid classes

Copy the lines a diagram uses into the diagram, then give each node its class with `:::name`. The label text is
white: it reaches APCA Lc 63 or more on every fill.

```text
classDef exon fill:#3054d8,stroke:#3054d8,color:#ffffff
classDef utr fill:#219fbd,stroke:#219fbd,color:#ffffff
classDef intron fill:#9078ff,stroke:#9078ff,color:#ffffff
classDef promoter fill:#007248,stroke:#007248,color:#ffffff
classDef intergenic fill:#998400,stroke:#998400,color:#ffffff
classDef breakpoint fill:#e76975,stroke:#e76975,color:#ffffff
```

A diagram has at most 12 nodes, an `accTitle` and an `accDescr` (the alt text), and a caption. It scales down to
the column width, so keep a left-to-right chain to about five nodes. Draw a longer chain top to bottom
(`flowchart TB`), or start it with this frontmatter: the diagram then keeps its natural size and scrolls sideways.

```text
---
config:
  flowchart:
    useMaxWidth: false
---
flowchart LR
```

The key under `config` is the diagram type: a sequence diagram uses `sequence`.

Wrap the diagram in a figure with a caption. This is the source of the example below:

````markdown
<figure markdown>
```mermaid
flowchart LR
  accTitle: The zones of a breakpoint
  accDescr: A breakpoint falls in one zone, coded in the internal zone column: ...
  breakpoint(["Breakpoint"]):::breakpoint
  breakpoint -->|"1"| exon["Exon"]:::exon
  classDef exon fill:#3054d8,stroke:#3054d8,color:#ffffff
  classDef breakpoint fill:#e76975,stroke:#e76975,color:#ffffff
```
<figcaption>CAPTION</figcaption>
</figure>
````

<figure markdown>
```mermaid
flowchart LR
  accTitle: The zones of a breakpoint
  accDescr: A breakpoint falls in one zone, coded in the internal zone column: exon 1, intron 2, 3′-UTR 3, 5′-UTR 4, promoter 5, intergenic 0.
  breakpoint(["Breakpoint"]):::breakpoint
  breakpoint -->|"1"| exon["Exon"]:::exon
  breakpoint -->|"2"| intron["Intron"]:::intron
  breakpoint -->|"3 or 4"| utr["3′- or 5′-UTR"]:::utr
  breakpoint -->|"5"| promoter["Promoter"]:::promoter
  breakpoint -->|"0"| intergenic["Intergenic"]:::intergenic
  classDef exon fill:#3054d8,stroke:#3054d8,color:#ffffff
  classDef utr fill:#219fbd,stroke:#219fbd,color:#ffffff
  classDef intron fill:#9078ff,stroke:#9078ff,color:#ffffff
  classDef promoter fill:#007248,stroke:#007248,color:#ffffff
  classDef intergenic fill:#998400,stroke:#998400,color:#ffffff
  classDef breakpoint fill:#e76975,stroke:#e76975,color:#ffffff
```
<figcaption>The zones a breakpoint can fall in, with their codes in the internal <code>zone</code> column. Zone 5 is
the promoter, the <code>-d</code> bases upstream of a transcript's transcription start.</figcaption>
</figure>

## Figures

A figure is an SVG file in `docs/assets/figures/`. It uses the palette hex values and the ink only, and a
transparent background. Text is in the ink, never white on a fill. The page shows it as an image on a white card, so
it reads in both schemes, and a click opens it in the lightbox, on the same white card:

```markdown
<figure class="sv-figure" markdown>
![ALT TEXT](../assets/figures/NAME.svg)
<figcaption>CAPTION</figcaption>
</figure>
```

- The alt text says what the figure shows. The caption says what to read from it.
- The file parses as XML, is under 50 KB and has no external reference: no `http` link and no web font.
- Draw figures with the `diagram-design` skill, and diagrams with the `markdown-mermaid-writing` skill.
- Use images and Mermaid only. A runnable code block would load pyodide or ace from a third-party host, and a video
  in the lightbox would load the plyr, Vimeo or Google video code.

## Admonitions

Each kind has one meaning:

| Kind | Use |
|---|---|
| `note` | background |
| `tip` | a shortcut |
| `warning` | a data pitfall, such as an LFS pointer file or an empty hg38 column |
| `example` | a worked SV |

!!! note

    genePred starts are 0-based in the file. `main` converts them once, with `helper.ToOneBased`, when it loads the
    transcript table.

!!! tip

    Fetch only the LFS file a run needs: `git lfs pull --include <path>`. Never run a full `git lfs pull`.

!!! warning

    A data file that starts with `version https://git-lfs.github.com/spec/v1` is a Git LFS pointer, not data.
    iAnnotateSV stops and names the `git lfs pull --include` command that fetches the file (D12).

!!! example

    The header and the first row of `tests/fixtures/golden/hg19_auto_functional.tsv`, included when the site is
    built. Each breakpoint gets a gene, a transcript and a site. The last column describes the pair.

    ```text
    --8<-- "tests/fixtures/golden/hg19_auto_functional.tsv:1:2"
    ```

## Content tabs

Tabs with the same label switch together on every page. Use the labels `pip`, `Docker` and `Source` for install
methods, and `hg19` and `hg38` for builds.

=== "hg19"

    Without `-rf`, `-r hg19` reads `iAnnotateSV/data/references/hg19.sv.table.txt`.

=== "hg38"

    Without `-rf`, `-r hg38` reads `iAnnotateSV/data/references/hg38.sv.table.txt`.

## Tooltips

`docs/includes/abbreviations.md` is appended to every page. Each line gives a term its tooltip, as for SV, UTR and
D3. Add a line for a new acronym or defect, and add "fixed in X.Y.Z" to a defect's line in the release that fixes
it. A tooltip has at most 80 characters.

## One source per fact

Each fact lives in one place. The site includes or generates it from there, or a check compares the two.

| Fact | Lives in | The site shows it by | Drift check |
|---|---|---|---|
| CLI options | argparse in `iAnnotateSV.py` and `AddExternalAnnotations.py` | a generated block in `reference/cli.md` | `scripts/docs_sync.py --check` in CI |
| Output columns and their order | the goldens | a hand-written table in `reference/output.md`, with the meaning and an example per column | the same script: names and order equal the golden headers |
| Example rows | the goldens | `example-*` tables that `scripts/docs_sync.py --write` writes into the home, first-run, reference and concept pages | `scripts/docs_sync.py --check` in CI |
| Data files | `iAnnotateSV/data/README.md` | a snippet include in `reference/data.md` | none needed |
| Changes | `CHANGES.md` | a snippet include in `changelog.md` | none needed |
| API | docstrings | mkdocstrings in `reference/api.md` | the strict build |
| Coordinates, sites, strands, frame | `.agents/rules/*.md`, for agents | the pages under `concepts/`, for people | the rule [`docs.md`](https://github.com/rhshah/iAnnotateSV/blob/develop/.agents/rules/docs.md): a change to one updates the other in the same commit |

## Rules

- **No identifiers.** No patient identifier on any page, figure or example. Use the placeholders `P-0000000` and
  `C-000000-L000`. No e-mail address: contact goes through GitHub issues.
- **Real rows only.** An example row comes from a golden. `scripts/docs_sync.py --write` copies rows of a golden
  into an `example-*` block: the first three, or the rows that the page's entry in `generated_blocks` names. `--check`
  in CI fails when the block differs from the golden. A snippet line range shows a raw row instead, as in the example
  above. Never type or invent a row. No data-type file (`.tsv`, `.csv`, ...) goes under `docs/`: the pre-commit hook
  blocks it.
- **Generated blocks.** `scripts/docs_sync.py` owns the text between `<!-- docs_sync:begin NAME -->` and
  `<!-- docs_sync:end NAME -->`. Do not edit it by hand: `--write` rewrites it. The column tables `functional` and
  `annotated` in `reference/output.md` are the exception: they are written by hand, and `--check` compares their
  columns with the golden headers.
- **Links.** Link a page by its relative path, and only a page that exists: the strict build checks every link. Link
  a repo file that is not a page by its absolute GitHub URL, such as
  [`LICENSE.txt`](https://github.com/rhshah/iAnnotateSV/blob/develop/LICENSE.txt).
