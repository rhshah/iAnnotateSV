# Coordinates

Input positions are 1-based. In the transcript table, the starts are 0-based and the ends are 1-based.

[![A ruler of bases 1 to 12 with a transcript above it. The exon covers bases 4 to 9. Its start is 3 in the file, the 0-based edge before base 4, and 4 in code after ToOneBased adds 1. Its end is 9 in the file and in code. A breakpoint at position 3 is the last intron base, 1bp before the exon.](<https://rhshah.github.io/iAnnotateSV/stable/assets/figures/coordinate-ruler.svg>)](<https://rhshah.github.io/iAnnotateSV/stable/assets/figures/coordinate-ruler.svg>)

One exon on a ruler. A 1-based position names a base. A 0-based start names the edge before a base. The file stores the exon start as 3; in code it is 4.

A position in the SV file names one base, and the first base of a chromosome is 1. The transcript table is in UCSC genePred format. There, `txStart`, `cdsStart` and every `exonStarts` value are 0-based: each names the edge before the first base. `txEnd`, `cdsEnd` and every `exonEnds` value are 1-based: each names the last base. `main` adds 1 to every start once, when it reads the table. After that, every interval in code is 1-based and closed.

## Input positions

- `pos1` and `pos2` are 1-based ([Input](<https://rhshah.github.io/iAnnotateSV/stable/reference/input/index.md#columns>)).
- A position is a base, not an edge. Position 3 is the third base of the chromosome.
- The code never converts a position.

## genePred starts

The table holds one transcript per row ([Glossary](<https://rhshah.github.io/iAnnotateSV/stable/reference/glossary/index.md#genepred>)). Its columns have two conventions:

| Column | In the file | In code |
| --- | --- | --- |
| `txStart`, `cdsStart` | 0-based: the edge before the first base | 1-based: the first base |
| every value in `exonStarts` | 0-based: the edge before the first base | 1-based: the first base |
| `txEnd`, `cdsEnd` | 1-based: the last base | the same |
| every value in `exonEnds` | 1-based: the last base | the same |

`helper.ToOneBased` adds 1 to `txStart`, `cdsStart` and every `exonStarts` value. `main` calls it once, right after it reads the table. The function marks the table it converted, so a second call changes nothing.

> [!WARNING]
>
> **Never convert again**
>
> Code that reads the table after `main` already sees 1-based starts. A second +1 shifts every start by one more base.

## The exon test

With 1-based starts, a position is in exon `k` when

```text
exonStarts[k] <= pos <= exonEnds[k]
```

Both ends count. A position between two exons is in the intron:

```text
exonEnds[k] < pos < exonStarts[k+1]
```

Its distances to the two exons are `pos - exonEnds[k]` and `exonStarts[k+1] - pos` ([Distances](<https://rhshah.github.io/iAnnotateSV/stable/concepts/sites-and-zones/index.md#distances>)).

## Before 1.4.0

Before 1.4.0, the code compared positions with the 0-based starts as they are in the file (D3). The intron loop had a second defect (D9).

- **D3.** Each start was one base too early. A breakpoint on the last intron base before an exon was called exonic. On hg38, position 42301240 is the last intron base before exon 14 of EML4 `ENST00000318522` (the Ensembl table). It gave `Exon 14 of EML4(+)`; 1.4.0 gives `Intron of EML4(+):1bp before exon 14`. An intron distance to the next exon was 1bp short: sv\_annotator's reference output has `Intron of ETV1(-):547bp after exon 4`, where VEP gives `c.181+548`.
- **D9.** The intron loop read `exonStarts[k+1]` past the last exon.

1.4.0 fixed both: `main` converts the starts at load (D3), and the intron loop stops at the last intron (D9). The intron distance in the site text is now the HGVS intron offset, as VEP writes it.

## Example

Row 16 of `tests/fixtures/golden/hg19_auto_functional.tsv`, an SV with both breakpoints in ERBB3 (`NM_001982`, `+` strand). Rows count from the first row under the header.

| `chr1` | `pos1` | `site1` | `pos2` | `site2` |
| --- | --- | --- | --- | --- |
| 12 | 56493348 | Intron of ERBB3(+):84bp before exon 24 | 56494163 | Intron of ERBB3(+):134bp after exon 26 |

- Exon 24 of `NM_001982` starts at 56493431 in the file, so at 56493432 in code.
- `pos1`, 56493348, is in the intron between exon 23 (ends at 56492689) and exon 24. Exon 24 is nearer: 56493432 − 56493348 = 84. Before 1.4.0 the site text said `83bp`.
- `pos2`, 56494163, is 134 bases after the end of exon 26 (56494029). An end is 1-based in the file, so this distance did not change in 1.4.0.

## For agents

The rule file [`coordinates-and-sites.md`](<https://github.com/rhshah/iAnnotateSV/blob/develop/.agents/rules/coordinates-and-sites.md>) states these conventions for agents. In the API reference: [`ToOneBased`](<https://rhshah.github.io/iAnnotateSV/stable/reference/api/index.md#helper.ToOneBased> "<code class=\"doc-symbol doc-symbol-heading doc-symbol-function\"></code>            <span class=\"doc doc-object-name doc-function-name\">ToOneBased</span>"), [`ReadFile`](<https://rhshah.github.io/iAnnotateSV/stable/reference/api/index.md#helper.ReadFile> "<code class=\"doc-symbol doc-symbol-heading doc-symbol-function\"></code>            <span class=\"doc doc-object-name doc-function-name\">ReadFile</span>"), [`AnnotateEachBreakpoint`](<https://rhshah.github.io/iAnnotateSV/stable/reference/api/index.md#AnnotateEachBreakpoint.AnnotateEachBreakpoint> "<code class=\"doc-symbol doc-symbol-heading doc-symbol-function\"></code>            <span class=\"doc doc-object-name doc-function-name\">AnnotateEachBreakpoint</span>").
