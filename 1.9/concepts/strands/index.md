# Strands

iAnnotateSV uses two kinds of strand. A read strand is `0` or `1`. A transcript strand is `+` or `-`.

[![Gene A on the plus strand and gene B on the minus strand, with breakpoint bp1 in A and bp2 in B. Reads with str 0 are on the top strand, left of each breakpoint, and point right to it. Reads with str 1 are on the bottom strand, right of each breakpoint, and point left to it. Below, the str 0 reads give the junction A:B, exons A1 and A2 joined to B3, with A as the 5′ partner. The str 1 reads give the junction B:A, exons B1 and B2 joined to A3, with B as the 5′ partner.](<https://rhshah.github.io/iAnnotateSV/1.9/assets/figures/read-strands.svg>)](<https://rhshah.github.io/iAnnotateSV/1.9/assets/figures/read-strands.svg>)

Read strands at the two junctions of an inversion between gene A (+) and gene B (−). The 5′ partner is the gene whose read strand matches its transcript strand: `+` with `0`, or `-` with `1`.

`str1` and `str2` in the SV file are read strands: the direction of the reads at each breakpoint. `0` is the top strand (plus, reference) and `1` is the bottom strand (minus). The strand in the site text, as in `ETV6(+)`, is the transcript strand from the transcript table. The two are not the same thing, and the code never compares them as equals. It asks whether they match: `+` with `0`, or `-` with `1`. The gene that matches is the 5′ partner of a fusion.

## Read strands

- `str1` is the read strand at breakpoint 1, and `str2` at breakpoint 2 ([Input](<https://rhshah.github.io/iAnnotateSV/1.9/reference/input/index.md#columns>)).
- `0`: the reads are on the top strand. They lie before the breakpoint, at lower positions, and point to it.
- `1`: the reads are on the bottom strand. They lie after the breakpoint, at higher positions, and point to it.
- So `0` keeps the sequence before a breakpoint at the junction, and `1` keeps the sequence after it. A deletion inside one gene is `str1 0, str2 1`: the junction joins the sequence before breakpoint 1 to the sequence after breakpoint 2.

This is the convention that `PredictFunctionForSV` assumes. A caller that writes strands another way gives wrong `fusion` text.

## Transcript strands

- Each transcript in the table has a strand, `+` or `-`.
- The site text shows it after the gene: `ETV6(+)`, `BRAF(-)`.
- Exon numbers and the words `before` and `after` in an intron text follow the transcript strand ([Site text](<https://rhshah.github.io/iAnnotateSV/1.9/concepts/sites-and-zones/index.md#site-text>)).
- `before` and `after` in an intergenic text do not: they follow position order.

## Match

A breakpoint matches when its read strand and its transcript strand agree:

| Transcript strand | Read strand that matches |
| --- | --- |
| `+` | `0` |
| `-` | `1` |

For a `+` gene, the 5′ part lies before the breakpoint; for a `-` gene, after it. So a matching breakpoint keeps the 5′ part of its gene, and that gene is the 5′ partner. The `fusion` text names the 5′ partner first, whichever breakpoint it is ([Fusions and frame](<https://rhshah.github.io/iAnnotateSV/1.9/concepts/fusions-and-frame/index.md>)).

A matching breakpoint in a promoter keeps only DNA upstream of the transcript. Between two genes, that gene is no fusion partner (D19, [A promoter on the 5′ side](<https://rhshah.github.io/iAnnotateSV/1.9/concepts/fusions-and-frame/index.md#promoter-on-the-5-side>)).

## RNA fusions

For RNA fusion calls, such as those from STAR-Fusion or Arriba, write the strands this way:

- the 5′ partner has `str = 0` if its gene is on `+`, else `1`;
- the 3′ partner has `str = 1` if its gene is on `+`, else `0`.

The 5′ partner then matches and the 3′ partner does not. Use `--rna` for these calls ([RNA fusions](<https://rhshah.github.io/iAnnotateSV/1.9/guides/rna/index.md>), [Command line](<https://rhshah.github.io/iAnnotateSV/1.9/reference/cli/index.md#notes>)).

Genes on both strands can cover a breakpoint between their `txStart` and `txEnd`. With `--rna`, the read strands then pick the gene that can pair (D23):

- A transcript can pair if, at the other breakpoint, some transcript differs from it in the match: one matches its read strand and the other does not. The run drops the transcripts that cannot pair. If none can pair, as with an intergenic partner, it keeps them all.
- A transcript that holds the breakpoint only in its promoter does not count: it is never dropped, and the other breakpoint cannot pair with it.
- A breakpoint transcript file still wins. A breakpoint keeps all its transcripts when the file's transcript for it is one of them, and the other breakpoint pairs only with that transcript.
- The gene list, or else the [transcript pick](<https://rhshah.github.io/iAnnotateSV/1.9/reference/glossary/index.md#transcript-pick>), then chooses among the transcripts that stay.

## Examples

Rows 41 and 23 of `tests/fixtures/golden/hg19_auto_functional.tsv`. Rows count from the first row under the header.

| `str1` | `site1` | `str2` | `site2` | `fusion` |
| --- | --- | --- | --- | --- |
| 0 | Intron of EWSR1(+):131bp after exon 10 | 0 | Intron of ERG(-):394bp after exon 4 | Protein Fusion: in frame {EWSR1:ERG} |
| 1 | Intron of GLTSCR1L(+):7Kb before exon 6 | 0 | Intron of REL(+):47bp after exon 4 | Protein Fusion: out of frame {REL:GLTSCR1L} |

- **EWSR1 and ERG.** EWSR1 is on `+` with `str1 0`: it matches. ERG is on `-` with `str2 0`: it does not. EWSR1 is the 5′ partner, so the text is `{EWSR1:ERG}`. This is the junction A:B of the figure.
- **GLTSCR1L and REL.** Both genes are on `+`. GLTSCR1L has `str1 1`, so it does not match. REL has `str2 0`, so it matches. REL is the 5′ partner and comes first, `{REL:GLTSCR1L}`, although it is breakpoint 2.

## In the code

In the API reference: [`PredictFunctionForSV`](<https://rhshah.github.io/iAnnotateSV/1.9/reference/api/index.md#PredictFunction.PredictFunctionForSV> "<code class=\"doc-symbol doc-symbol-heading doc-symbol-function\"></code>            <span class=\"doc doc-object-name doc-function-name\">PredictFunctionForSV</span>"), [`AnnotateEachBreakpoint`](<https://rhshah.github.io/iAnnotateSV/1.9/reference/api/index.md#AnnotateEachBreakpoint.AnnotateEachBreakpoint> "<code class=\"doc-symbol doc-symbol-heading doc-symbol-function\"></code>            <span class=\"doc doc-object-name doc-function-name\">AnnotateEachBreakpoint</span>").
