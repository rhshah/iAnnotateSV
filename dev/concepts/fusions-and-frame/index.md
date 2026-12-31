# Fusions and frame

How `PredictFunctionForSV` writes the `fusion` text of a pair, and when the text gives a frame.

```
flowchart TB
  accTitle: How the fusion text is decided
  accDescr: A breakpoint is active when it is in an exon, an intron, a 5-prime UTR or a promoter, except a promoter on the matching side between two genes, and it matches when its read strand agrees with its transcript strand. If both breakpoints are active and match, the text is Antisense Fusion. If one does and the other is active, the text depends on whether the genes are the same and on the zones. Otherwise the text is a dash.
  q1{"Active and<br/>matching?"}
  antisense["Antisense Fusion"]
  none["-"]
  q2{"Same gene?"}
  q3{"Both in an intron?"}:::intron
  intragenic["One intron: TYPE within intron<br/>Two: TYPE of N exons, with frame"]
  transcript["TYPE within transcript,<br/>: mid-exon if one is in an exon"]
  q4{"Both in an intron?"}:::intron
  protein["Protein Fusion: in frame<br/>or out of frame {A:B}"]
  q5{"One in an exon?"}:::exon
  midexon["Protein Fusion: mid-exon {A:B}"]
  transcriptfusion["Transcript Fusion {A:B}"]
  q1 -->|"both"| antisense
  q1 -->|"one, other active"| q2
  q1 -->|"otherwise"| none
  q2 -->|"yes"| q3
  q2 -->|"no"| q4
  q3 -->|"yes"| intragenic
  q3 -->|"no"| transcript
  q4 -->|"yes"| protein
  q4 -->|"no"| q5
  q5 -->|"yes"| midexon
  q5 -->|"no"| transcriptfusion
  classDef exon fill:#3054d8,stroke:#3054d8,color:#ffffff
  classDef intron fill:#9078ff,stroke:#9078ff,color:#ffffff
```

The decision in `PredictFunctionForSV`. `TYPE` is Deletion, Duplication or Inversion, from the read strands. `{A:B}` names the 5′ partner first.

`PredictFunctionForSV` looks at the two annotated breakpoints of a row. For each one it asks two things. Is the breakpoint active: in an exon, an intron, a 5′-UTR or a promoter? Does its read strand match its transcript strand ([Strands](<https://rhshah.github.io/iAnnotateSV/dev/concepts/strands/index.md#match>))? The answers, the gene names and the zones then pick the text. Only a pair of intron breakpoints in different introns gets a frame. A row with a `-` breakpoint gets `-` without this step.

## Active and matching

| Zone | Active |
| --- | --- |
| 1 exon, 2 intron, 4 5′-UTR | yes |
| 5 promoter | yes, except between two genes on the matching side ([below](<#promoter-on-the-5-side>)) |
| 3 3′-UTR, 0 intergenic | no |

A breakpoint matches when its transcript is `+` and its read strand is `0`, or its transcript is `-` and its read strand is `1`. The matching gene keeps its 5′ part at the junction.

- **Both breakpoints active and matching:** `Antisense Fusion`.
- **One active and matching, the other active:** the text below.
- **Anything else:** `-`. This covers a pair where one breakpoint is in a 3′-UTR, is intergenic, or is a [promoter on the 5′ side](<#promoter-on-the-5-side>) between two genes.

## Same gene

When the two genes have the same name, the read strands name the event `TYPE`:

| `str1` | `str2` | `TYPE` |
| --- | --- | --- |
| `0` | `1` | Deletion |
| `1` | `0` | Duplication |
| `0` | `0`, or `1` and `1` | Inversion |

Then the zones pick the text:

| Zones | Text |
| --- | --- |
| both intron, the same intron | `TYPE within intron` (with a space at the end) |
| both intron, different introns | `TYPE of N exon` or `TYPE of N exons`, then `: in frame` or `: out of frame` (no frame for an Inversion) |
| any other pair | `TYPE within transcript`, then `: mid-exon` when one breakpoint is in an exon |

`N` is the number of exons between the two introns.

The intron numbers follow the transcript: intron `i` lies between exons `i` and `i+1`. Before 1.6.0, the number was one too high on a `-` transcript (D18). It is not an output column, and the site text was right. For two breakpoints in transcripts of one strand the error cancelled, so only two introns of transcripts of opposite strands that share a gene name could get another text.

> [!NOTE]
>
> **An inversion inside one gene**
>
> The two breakpoints of an inversion have the same read strand, and the two transcripts of one gene have the same strand. So both breakpoints match or neither does, and the text is `Antisense Fusion` or `-`. The `Inversion` texts above are in the code, but no row in the goldens reaches them.

## Different genes

The genes are partners. The partner that matches is the 5′ partner; it comes first in `{A:B}`.

| Zones | Text |
| --- | --- |
| both intron | `Protein Fusion: in frame  {A:B}` or `Protein Fusion: out of frame  {A:B}` |
| one in an exon | `Protein Fusion: mid-exon  {A:B}` |
| any other pair, such as an intron and a 5′-UTR | `Transcript Fusion {A:B}` |

The `Protein Fusion` texts have two spaces before `{`. The code writes them that way, and the output keeps them.

## A promoter on the 5′ side

Between two genes, a promoter breakpoint on the matching side is no fusion partner (D19). The read that matches its transcript keeps the gene's 5′ end ([Match](<https://rhshah.github.io/iAnnotateSV/dev/concepts/strands/index.md#match>)). At a promoter, that piece holds only DNA upstream of the transcript. The transcription start and the exons go to the other piece. So that breakpoint is not active, and the row's `fusion` is `-`.

- The exception: another transcript of the same gene, on the same chromosome and strand, holds the breakpoint between its `txStart` and `txEnd`. The side then counts as before. This happens only with a gene list or a breakpoint transcript file: without a list, a hit in a transcript's body is picked before a promoter.
- A promoter on the other side, the 3′ partner, counts, as in a promoter swap.
- A promoter within one gene counts: a deletion from a gene's promoter into its intron stays `Deletion within transcript`.
- The gene, transcript and site columns still describe the chosen transcript.
- With a list, the row's `kinase_domain1` and `kinase_domain2` are empty, as for any row with `fusion` `-`. With an OncoKB token, its query says that the SV is not a functional fusion.

`processSV` finds the exception with `geneBodyHolds`, and passes it to `PredictFunctionForSV` as `isoformBody1` and `isoformBody2`. They matter only for a promoter site. A caller that leaves them `False` gets no fusion for a promoter on the 5′ side between two genes.

> [!NOTE]
>
> **Example**
>
> Row 112 of `tests/fixtures/golden/hg19_auto_functional.tsv`, with its header. SNAR-E is on the `-` strand and `str1` is `1`, so breakpoint 1 matches. It is in SNAR-E's promoter, so that piece keeps only DNA upstream of SNAR-E. CASP8 is on `+` with `str2` `1`, so it does not match. The `fusion` is `-`. With promoters back (D17) and no D19 rule, the row read `Transcript Fusion {SNAR-E:CASP8}`.
>
> ```text
> chr1    pos1    str1    chr2    pos2    str2    gene1   transcript1 site1   gene2   transcript2 site2   fusion  svtype  cdna1   cdna2   cytoband1   cytoband2   oncokb_known_fusion oncokb_oncogenic    oncokb_highest_level    oncokb_source   Note    Annotation  Position    oncokb_sv_type
> 19  47336724    1   2   202146650   1   SNAR-E  NR_024258   Promoter of SNAR-E(-):3Kb from tx start CASP8   NM_033355   Intron of CASP8(+):3Kb before exon 9    -   TRANSLOCATION   chr19:g.47336724    c.803-2889  q13.32  q33.1               fallback-2019-01    Note: The CASP8 rearrangement is a translocation with a breakpoint in intron 8. Functional significance is undetermined.    CASP8 (NM_033355) rearrangement: t(2;19)(q33.1;q13.32)(chr2:g.202146650::chr19:g.47336724)  intron 8    
> ```

## Frame

- The frame of an intron is a value of the transcript's `exonFrames` column: the frame of the exon that follows the intron along the transcript. That is index `k+1` on a `+` transcript and index `k` on a `-` transcript, where the intron lies between exons `k` and `k+1` in position order.
- Two intron breakpoints are `in frame` when their two frames are equal, and `out of frame` when they differ.
- A breakpoint in an exon has no frame. Its pair gets `mid-exon` instead.
- With `--rna`, a junction takes the frame of its intron ([RNA junctions](<https://rhshah.github.io/iAnnotateSV/dev/concepts/sites-and-zones/index.md#rna-junctions>)).

Before 1.4.0, auto mode read the frame from the zone column, so every intron-to-intron call came out `in frame` (D1). 1.4.0 reads it from the frame column in both modes.

## Examples

Rows 41, 23, 44, 29, 2, 1, 43, 26 and 3 of `tests/fixtures/golden/hg19_auto_functional.tsv`. Rows count from the first row under the header.

| `str1` | `site1` | `str2` | `site2` | `fusion` |
| --- | --- | --- | --- | --- |
| 0 | Intron of EWSR1(+):131bp after exon 10 | 0 | Intron of ERG(-):394bp after exon 4 | Protein Fusion: in frame {EWSR1:ERG} |
| 1 | Intron of GLTSCR1L(+):7Kb before exon 6 | 0 | Intron of REL(+):47bp after exon 4 | Protein Fusion: out of frame {REL:GLTSCR1L} |
| 0 | Exon 28 of ROS1(-) | 0 | Intron of SLC35F1(+):104Kb after exon 1 | Protein Fusion: mid-exon {SLC35F1:ROS1} |
| 1 | Intron of PTPRD(-):83bp after exon 24 | 1 | 5'-UTR of LINC00486(+):62Kb before coding start | Transcript Fusion {PTPRD:LINC00486} |
| 0 | Intron of PIK3CD(+):86bp after exon 19 | 0 | Intron of PIK3CD(+):87bp after exon 20 | Antisense Fusion |
| 0 | Intron of ETV6(+):4Kb after exon 5 | 1 | Intron of ETV6(+):4Kb after exon 5 | Deletion within intron |
| 0 | Intron of RET(+):164bp before exon 18 | 1 | Intron of RET(+):464bp after exon 18 | Deletion of 1 exon : out of frame |
| 0 | Intron of TNFAIP3(+):515bp before exon 3 | 1 | Exon 3 of TNFAIP3(+) | Deletion within transcript : mid-exon |
| 1 | Intron of SDHC(+):953bp before exon 4 | 1 | Intron of SDHC(+):123bp before exon 4 | \- |

- **EWSR1 and ERG:** two introns with equal frames, so `in frame`. EWSR1 matches and comes first.
- **GLTSCR1L and REL:** two introns with different frames. REL matches, so it comes first.
- **ROS1 and SLC35F1:** ROS1 is in an exon, so `mid-exon`.
- **PTPRD and LINC00486:** an intron and a 5′-UTR, so `Transcript Fusion`. LINC00486 is non-coding, so its breakpoint is in the UTR ([Non-coding transcripts](<https://rhshah.github.io/iAnnotateSV/dev/concepts/sites-and-zones/index.md#non-coding-transcripts>)).
- **PIK3CD:** both breakpoints have `str 0` on a `+` gene. Both match, so `Antisense Fusion`.
- **ETV6:** `str1 0`, `str2 1` in one intron: a deletion within it.
- **RET:** a deletion from the intron before exon 18 to the intron after it: one exon, `out of frame`.
- **TNFAIP3:** a deletion that ends in exon 3: `mid-exon`.
- **SDHC:** both breakpoints have `str 1` on a `+` gene. Neither matches, so `-`.

## For agents

The rule file [`coordinates-and-sites.md`](<https://github.com/rhshah/iAnnotateSV/blob/develop/.agents/rules/coordinates-and-sites.md>) states the strand and frame rules for agents. In the API reference: [`PredictFunctionForSV`](<https://rhshah.github.io/iAnnotateSV/dev/reference/api/index.md#PredictFunction.PredictFunctionForSV> "<code class=\"doc-symbol doc-symbol-heading doc-symbol-function\"></code>            <span class=\"doc doc-object-name doc-function-name\">PredictFunctionForSV</span>"), [`describe_site`](<https://rhshah.github.io/iAnnotateSV/dev/reference/api/index.md#SiteDescription.describe_site> "<code class=\"doc-symbol doc-symbol-heading doc-symbol-function\"></code>            <span class=\"doc doc-object-name doc-function-name\">describe_site</span>"), [`SiteAnnotation`](<https://rhshah.github.io/iAnnotateSV/dev/reference/api/index.md#SiteDescription.SiteAnnotation> "<code class=\"doc-symbol doc-symbol-heading doc-symbol-class\"></code>            <span class=\"doc doc-object-name doc-class-name\">SiteAnnotation</span>").
