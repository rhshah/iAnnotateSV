# Sites and zones

Each breakpoint gets a zone code and a site text for the transcript that holds it.

[![A plus-strand transcript with four exons, introns between them, a 5′-UTR at the start of exon 1 and a 3′-UTR at the end of exon 4. Four breakpoints are labelled with their site text: 5′-UTR of GENE(+):40bp before coding start, Exon 2 of GENE(+), Intron of GENE(+):300bp before exon 3, and 3′-UTR of GENE(+):80bp after coding stop. A legend lists the zone codes.](<https://rhshah.github.io/iAnnotateSV/stable/assets/figures/transcript-zones.svg>)](<https://rhshah.github.io/iAnnotateSV/stable/assets/figures/transcript-zones.svg>)

The zones of a plus-strand transcript. Thin boxes are UTR, tall boxes are coding exon. The short bars show the distance in each site text. The transcript is made up; the site texts are what the code prints for it.

`AnnotateEachBreakpoint` keeps every transcript whose `txStart` to `txEnd` holds the breakpoint. For each one, it finds the zone: exon, intron, 3′-UTR or 5′-UTR. A breakpoint that no transcript holds is intergenic. After the run picks a transcript ([Run flow](<https://rhshah.github.io/iAnnotateSV/stable/concepts/run-flow/index.md#each-breakpoint>)), `describe_site` writes the site text. The text names the gene, the transcript strand, and an exon number, a distance or both. All positions here are 1-based ([Coordinates](<https://rhshah.github.io/iAnnotateSV/stable/concepts/coordinates/index.md>)).

## Zones

| Code | Zone | When |
| --- | --- | --- |
| 1 | exon | `exonStarts[k] <= pos <= exonEnds[k]` for some exon `k`, inside the coding region |
| 2 | intron | between two exons, inside the coding region; also an RNA junction ([below](<#rna-junctions>)) |
| 3 | 3′-UTR | after `cdsEnd` on a `+` transcript; before `cdsStart` on a `-` transcript |
| 4 | 5′-UTR | before `cdsStart` on a `+` transcript; after `cdsEnd` on a `-` transcript |
| 5 | promoter | never: a transcript is kept only when the breakpoint is between `txStart` and `txEnd` |
| 0 | intergenic | no transcript holds the breakpoint |

The tests run in this order: promoter, UTR, exon, intron. So a breakpoint in an intron inside the UTR is in the UTR zone, and its site text gives no intron.

The zone code is not an output column. It picks the transcript with `-c` (the lowest code wins), and it decides the `fusion` text ([Fusions and frame](<https://rhshah.github.io/iAnnotateSV/stable/concepts/fusions-and-frame/index.md>)).

> [!NOTE]
>
> **No promoter zone**
>
> `-d` is meant to extend each transcript by a promoter region. `helper.ExtendPromoterRegion` does not extend it, so `-d` has no effect and zone 5 never occurs ([Command line](<https://rhshah.github.io/iAnnotateSV/stable/reference/cli/index.md#notes>)).

## Site text

Every form that `describe_site` and `AnnotateEachBreakpoint` write. `GENE(s)` is the gene and the transcript strand, as in `ETV6(+)`. `N` is an exon number. `D` is a distance ([Distances](<#distances>)).

| Zone | Site text |
| --- | --- |
| 1 exon | `Exon N of GENE(s)` |
| 2 intron | `Intron of GENE(s):D after exon N` or `Intron of GENE(s):D before exon N` |
| 2 junction, with `--rna` | `Junction of GENE(s): after exon N` or `Junction of GENE(s): before exon N` |
| 3 3′-UTR | `3'-UTR of GENE(s):D after coding stop` |
| 4 5′-UTR | `5'-UTR of GENE(s):D before coding start` |
| 5 promoter | `Promoter of GENE(s):D from tx start` (never written) |
| 0 intergenic | `IGR: D before GENE(s)` or `IGR: D after GENE(s)` |

- Exon numbers follow the transcript, from its 5′ end. On a `-` transcript, exon 1 is the exon with the highest position.
- `after` and `before` in an intron or junction text follow the transcript too. `after exon 5` means the intron that follows exon 5 from 5′ to 3′.
- A breakpoint that cannot be annotated gets `-` as its gene, transcript and site: a chromosome outside `1` to `22`, `X` and `Y`, or one with no transcript (D6).

## Distances

The distance `D` is a count of bases.

- **Intron.** Between exon `k` and exon `k+1` in position order, `d1 = pos - exonEnds[k]` and `d2 = exonStarts[k+1] - pos`. The nearer exon names the site. On a tie, the exon at `exonStarts[k+1]` names it. Below 1,000 bases the text gives the exact count, and it is the HGVS intron offset: `Intron of ERBB3(+):84bp before exon 24` is `c.N-84` in HGVS.
- **3′-UTR and 5′-UTR.** The distance to the coding region: `pos - cdsEnd` after it, `cdsStart - pos` before it. It counts every base in between, intron bases too. So it is not the HGVS `c.-N` or `c.*N` number, which counts only transcript bases.
- **Intergenic.** `txStart - pos` to a transcript that starts after the breakpoint (`before`), and `pos - txEnd` to one that ends before it (`after`). `before` and `after` follow position order, not the transcript strand. The nearest transcript wins; on a tie, `before` wins.
- **Exon and junction.** No distance.

`helper.bp2str` writes the distance as whole numbers: in `bp` below 1,000 bases, in `Kb` from 1,000 bases and in `Mb` from 1,000,000 bases. It rounds to the nearest whole number, and an exact half goes to the even number: 1,500 bases is `2Kb` and 2,500 bases is `2Kb`.

## Intergenic

A breakpoint that no transcript holds gets zone 0. Its `gene` and `transcript` columns name the nearest transcript on the chromosome, and its site text gives the distance to it, as in `IGR: 11Kb before ZNF37A(+)`.

## RNA junctions

With `--rna`, a breakpoint on the edge of a coding exon that faces an intron is a junction. It is in zone 2, takes the frame of that intron, and its site text starts with `Junction of`. The outer edges of the first and last exon face no intron, so they are never junctions. Without `--rna`, such a breakpoint is in the exon ([RNA fusions](<https://rhshah.github.io/iAnnotateSV/stable/guides/rna/index.md>), [Command line](<https://rhshah.github.io/iAnnotateSV/stable/reference/cli/index.md#notes>)).

## Non-coding transcripts

A non-coding transcript has `cdsStart` equal to `cdsEnd` in the table; both equal `txEnd`. After the load, `cdsStart` is one base after `txEnd`. So every breakpoint in it is in the UTR: 5′-UTR on a `+` transcript and 3′-UTR on a `-` transcript. The distance runs to the base after `txEnd`. This is known, and it is kept as is.

## Examples

Rows 24, 1, 16, 12, 99, 96, 15, 28 and 53 of `tests/fixtures/golden/hg19_auto_functional.tsv`, first breakpoint only. Rows count from the first row under the header.

| `pos1` | `gene1` | `transcript1` | `site1` |
| --- | --- | --- | --- |
| 6414400 | RAC1 | NM\_018890 | Exon 1 of RAC1(+) |
| 12026474 | ETV6 | NM\_001987 | Intron of ETV6(+):4Kb after exon 5 |
| 56493348 | ERBB3 | NM\_001982 | Intron of ERBB3(+):84bp before exon 24 |
| 140488786 | BRAF | NM\_004333 | Intron of BRAF(-):1Kb before exon 9 |
| 32456974 | WT1 | NM\_000378 | 5'-UTR of WT1(-):83bp before coding start |
| 6442157 | RAC1 | NM\_018890 | 3'-UTR of RAC1(+):80bp after coding stop |
| 27578840 | ARNTL2-AS1 | NR\_109975 | 3'-UTR of ARNTL2-AS1(-):21Kb after coding stop |
| 38372709 | ZNF37A | NM\_001178101 | IGR: 11Kb before ZNF37A(+) |
| 57571701 | PMAIP1 | NM\_021127 | IGR: 163bp after PMAIP1(+) |

- **ETV6**, `+`: the breakpoint is in the intron after exon 5, and exon 5 is nearer.
- **BRAF**, `-`: the breakpoint is 1,402 bases from exon 9 and 5,322 bases from exon 8, so exon 9 names the site. On a `-` transcript exon 9 has the lower position, and the intron comes before it along the transcript. 1,402 bases is written `1Kb`.
- **WT1**, `-`: `pos1` is 83 bases after `cdsEnd`. On a `-` transcript that is before the coding start.
- **ARNTL2-AS1**, `-`: a non-coding transcript, so the breakpoint is in the 3′-UTR. The distance, 20,728 bases, runs to the base after `txEnd`.
- **ZNF37A** and **PMAIP1**: intergenic. ZNF37A starts 10,555 bases after the breakpoint; PMAIP1 ends 163 bases before it.

## For agents

The rule file [`coordinates-and-sites.md`](<https://github.com/rhshah/iAnnotateSV/blob/develop/.agents/rules/coordinates-and-sites.md>) states zones, site text and distances for agents. In the API reference: [`AnnotateEachBreakpoint`](<https://rhshah.github.io/iAnnotateSV/stable/reference/api/index.md#AnnotateEachBreakpoint.AnnotateEachBreakpoint> "<code class=\"doc-symbol doc-symbol-heading doc-symbol-function\"></code>            <span class=\"doc doc-object-name doc-function-name\">AnnotateEachBreakpoint</span>"), [`describe_site`](<https://rhshah.github.io/iAnnotateSV/stable/reference/api/index.md#SiteDescription.describe_site> "<code class=\"doc-symbol doc-symbol-heading doc-symbol-function\"></code>            <span class=\"doc doc-object-name doc-function-name\">describe_site</span>"), [`SiteAnnotation`](<https://rhshah.github.io/iAnnotateSV/stable/reference/api/index.md#SiteDescription.SiteAnnotation> "<code class=\"doc-symbol doc-symbol-heading doc-symbol-class\"></code>            <span class=\"doc doc-object-name doc-class-name\">SiteAnnotation</span>"), [`bp2str`](<https://rhshah.github.io/iAnnotateSV/stable/reference/api/index.md#helper.bp2str> "<code class=\"doc-symbol doc-symbol-heading doc-symbol-function\"></code>            <span class=\"doc doc-object-name doc-function-name\">bp2str</span>"), [`ExtendPromoterRegion`](<https://rhshah.github.io/iAnnotateSV/stable/reference/api/index.md#helper.ExtendPromoterRegion> "<code class=\"doc-symbol doc-symbol-heading doc-symbol-function\"></code>            <span class=\"doc doc-object-name doc-function-name\">ExtendPromoterRegion</span>").
