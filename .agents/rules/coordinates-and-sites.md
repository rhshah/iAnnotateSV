# Coordinates, zones, site text, strand, frame, intergenic

Sources: spec sections 2 (D1-D5, D9, D17-D19), 3 (decisions 3, 4, 5); `AnnotateEachBreakpoint.py`,
`SiteDescription.py`, `PredictFunction.py`, `helper.ExtendPromoterRegion`; `docs/concepts/strands.md` (strands). The
defects still open are named below and in the spec; D1, D2, D3, D4, D5, D8 and D9 are fixed in 1.4.0, D17-D19 in
1.6.0. Describe an open defect as a defect, never as intended behaviour.
For people: `docs/concepts/coordinates.md`, `sites-and-zones.md`, `strands.md`.

## Coordinates

- Input `pos1`/`pos2` are **1-based**.
- Reference tables are genePred: in the file `txStart`, `cdsStart` and each value of `exonStarts` are **0-based**;
  `txEnd`, `cdsEnd` and `exonEnds` are 1-based.
- `main` converts the file at load with `helper.ToOneBased(df)`: `txStart`, `cdsStart` and every `exonStarts` value
  get +1 (idempotent), so in code every interval is 1-based closed (spec section 3, decision 3; D3, fixed in 1.4.0).
  The intron loop stops at the last intron (D9, fixed in 1.4.0). Never add or subtract 1 again by hand.
  `AnnotationForKinaseDomain` reads its own copy of the file.
- The `-rr` repeat file and the `-dgv` DGV file follow UCSC's `rmsk` and DGV tables: starts **0-based**, ends
  1-based. `ReadRepeatFile` and `ReadDGvFile` add 1 to every start, so repeats and DGV entries are 1-based closed too
  (D20, D21, fixed in 1.6.2).
- A chromosome is accepted with or without `chr`; only `chr1-22`, `chrX`, `chrY` are annotated, anything else is a
  `ChrError` (a `-` row, never a crash, with or without a transcript list; D6 fixed in 1.4.0).

## Zones (`zone` column of the internal series)

`0` intergenic, `1` exon, `2` intron, `3` 3'-UTR, `4` 5'-UTR, `5` promoter. A non-coding transcript
(`cdsStart == cdsEnd`) is described as UTR; that is kept as is (spec section 2, "Not defects").

Promoter (zone 5, D17, fixed in 1.6.0; from 2017 to 1.5.0 `-d` had no effect and zone 5 never occurred): the `-d`
bases (default 3000) upstream of the transcription start, by strand. In code (1-based closed) that is
`txStart - d` to `txStart - 1` on a `+` transcript and `txEnd + 1` to `txEnd + d` on a `-` one;
`helper.ExtendPromoterRegion` adds it to `geneStart`-`geneEnd`, the span in which `AnnotateEachBreakpoint` finds a
transcript. The site's distance is from the TSS: `txStart - position` on `+`, `position - txEnd` on `-` (1 for the
base next to the TSS). The downstream side (after `txEnd` on `+`, before `txStart` on `-`) is never a promoter: that
position is intergenic or another transcript's site. `-d 0` turns promoters off; a negative or fractional `-d` stops
the run with argparse's usage error. A promoter is the highest zone, so in auto mode any transcript's exon, intron or
UTR beats another transcript's promoter (D16); with a transcript list, see `architecture.md` step 4.

## Site text (the grammar does not change except the RNA junction)

| Zone | Text |
|---|---|
| 1 | `Exon N of GENE(s)` |
| 2 | `Intron of GENE(s):X after exon N` or `Intron of GENE(s):X before exon N` |
| 3 | `3'-UTR of GENE(s):X after coding stop` |
| 4 | `5'-UTR of GENE(s):X before coding start` |
| 5 | `Promoter of GENE(s):X from tx start` |
| 0 | `IGR: X before GENE(s)` or `IGR: X after GENE(s)` |
| `--rna` | `Junction of GENE(s): after exon N` or `Junction of GENE(s): before exon N` (spec decision 4) |

`s` is the transcript strand `+` or `-`. `X` comes from `helper.bp2str(distance, 2)`, which prints 0 decimals:
`500bp`, `78Kb`. Do not change that; the `locals()` variant on `feature/try_polars` would print `500.00bp`.

- UTR distance: 3'-UTR on `+` and 5'-UTR on `-` are measured from `cdsEnd` (fixed in 1.4.0, D4); 5'-UTR on `+` and
  3'-UTR on `-` are measured from `cdsStart`.
- `--rna` junctions (the command-line flag `--rna` sets `rnaJunction`; spec decision 4; rule in
  `AnnotateEachBreakpoint(..., rnaJunction=True)`, text from `SiteDescription.describe_site`): an exon-edge
  breakpoint with an intron on that side is a junction, keeps zone 2 and takes the frame of the adjacent intron, so
  `PredictFunction` calls the frame unchanged. Outer edges of the first and last exon are not junctions. DNA mode is
  unchanged. Without `--rna`, an exon-edge breakpoint is exonic (D2 is the RNA case, fixed in 1.4.0 by `--rna`).

## Strand and frame

- Transcript strand `+`/`-` comes from the table. Read strand `str1`/`str2` is `0` (top/plus/reference) or `1`
  (bottom/minus). A read "matches" its transcript when `+` with 0 or `-` with 1 (`PredictFunction.py`): that piece
  keeps the gene's 5' end, and its gene is the 5' partner, first in `{A:B}`.
- In the `fusion` text a site is part of its transcript in zones 1, 2, 4 and 5, not in 0 or 3. Between two genes, a
  promoter (zone 5) on the matching side is not: that piece keeps only DNA upstream of the chosen transcript's TSS,
  and its TSS and exons go to the other piece (D19, fixed in 1.6.0; with promoters back (D17) it gave
  `Transcript Fusion`, `Antisense Fusion` or `Protein Fusion`, as sv_annotator's iAnnotateSV did). The exception:
  the side still counts when another transcript of the same gene (same `name2`, `chrom` and `strand`) has the
  breakpoint between its `txStart` and `txEnd` (`geneBodyHolds` in `iAnnotateSV.py`; this can happen with a transcript
  list or a breakpoint file only). The site and the other columns stay those of the chosen transcript. A promoter on the
  other side (the 3' partner, as in a promoter swap) still counts, and so does a promoter within one gene (a deletion
  from a gene's promoter into its intron stays `Deletion within transcript`).
- Exon and intron numbers are counted along the transcript. For a `-` transcript the table lists exons in genomic
  order, so the number is `exonCount - k + 1`, and "after"/"before" swap relative to the genomic side. Intron i lies
  between exons i and i + 1, so `describe_site`'s intron number is the smaller of its two exon numbers
  (`exonCount - k` on `-` for the gap after genomic exon k; D18, fixed in 1.6.0, it was one higher on `-`). An
  `--rna` junction has the number of the intron it faces. `SiteFacts.exon_intron` numbers introns the same way.
- The frame belongs to the intron (zone 2) and comes from `exonFrames`: index `k+1` on `+`, `k` on `-`. A pair
  of intron breakpoints is `in frame` when the two frames are equal. Both modes read it from the frame column
  `f` through `SiteDescription.describe_site` (D1, fixed in 1.4.0: auto mode used to read the zone column, so
  every intron-to-intron fusion and intragenic exon deletion or duplication came out `in frame`).

## Intergenic (spec section 3, decision 5)

A breakpoint is intergenic when it is in no transcript and in no transcript's promoter (D17). It is "before" the
nearest transcript that starts after it, or "after" the nearest transcript that ends before it, whichever is closer;
ties go to "before". The distances are from `txStart`/`txEnd`, never from the promoter's end. "Before/after" is genomic orientation, not transcript
orientation (spec section 2, "Not defects"). D5 (wrong distances, a "before" distance printed in the "after" text,
and `idxmin(axis=1)` raising on pandas 2) is fixed in 1.4.0 by `AnnotateEachBreakpoint._nearest_transcript`.
