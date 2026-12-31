# Output contract

Source: spec section 4 "Output rule" and DEC-008. Columns below are read from
`iAnnotateSV.py` (`processSV`), `AnnotationForKinaseDomain.run`, `AnnotateFactsAndProfile.run` (names in
`OutputColumns.py`) and `AddExternalAnnotations.main`.

## The rule

With today's input format, the existing columns of both files keep their **names, order and values**, except where a
listed defect fix applies (a defect ID in the spec's section 2 table). Every changed golden row names its defect ID or DEC ID (DEC-041). New results go in **new
columns after all existing columns, in both files**: never inserted among them, never renamed, never reordered.
New inputs get their own outputs (VCF in gives annotated VCF out; the API returns JSON).

## `PREFIX_functional.txt`

The 1.3.0 columns, then the appended columns below (9, or 13 with the MSK wording: `msk`, `msk-legacy`). 13 columns
without a transcript list:

`chr1 pos1 str1 chr2 pos2 str2 gene1 transcript1 site1 gene2 transcript2 site2 fusion`

15 columns with a transcript list, the profile's or `-c` (`kinase_domain1` and `kinase_domain2` are inserted at
positions 9 and 13 by `AnnotationForKinaseDomain.run`, and are empty unless `fusion` names an `{A:B}` pair, so also for
a D19 row whose fusion is `-`):

`chr1 pos1 str1 chr2 pos2 str2 gene1 transcript1 site1 kinase_domain1 gene2 transcript2 site2 kinase_domain2 fusion`

`--no-external` writes only this file: no `_Annotated.txt`, `.xlsx` or `.json`. With a transcript list the two
kinase columns are still present and empty.

## `PREFIX_Annotated.txt` (also written as `.xlsx` and `.json`)

The 1.3.0 functional columns, then these 10 external columns in this order (23 columns without a transcript list,
25 with one), then the appended columns below.

1. `Cosmic_Fusion_Counts`
2. `repName-repClass-repFamily:-site1`
3. `repName-repClass-repFamily:-site2`
4. `CC_Chr_Band`
5. `CC_Tumour_Types(Somatic)`
6. `CC_Cancer_Syndrome`
7. `CC_Mutation_Type`
8. `CC_Translocation_Partner`
9. `DGv_Name-DGv_VarType-site1`
10. `DGv_Name-DGv_VarType-site2`

The repeat columns are named `repName-repClass-repFamily` but hold the file's `repName-score-strand`
(for example `AluSp-2147-+`); that is kept, not a defect (spec section 2, "Not defects").
Several hits in one cell are joined with `<=>`.

A default data file that does not exist for the build (the hg38 repeat, DGV and UniProt files) leaves its columns
present and empty (repeat, DGV, `kinase_domain1/2`), with one warning from `main` naming the file.

An input with a header and no SV never fails the run (DEC-046): exit status 0, one warning, and every output a run
with SVs writes, with the same columns in the same order and no row. No data file is read for the external columns.

## Appended columns (plan 2, 1.6.0)

After the last column above, in both files (`_Annotated.txt` puts the ten external columns before them): the 9 fact
columns (`OutputColumns.FACT`), always written, then the 4 MSK profile columns (`OutputColumns.PROFILE`,
sv_annotator's names), with a profile that has the MSK wording (`msk`, `msk-legacy`). Both are computed on the
transcript iAnnotateSV chose for each site.
A row with a `-` site (an unsupported chromosome, or one with no transcripts) has every appended cell empty.

| Column | Value |
|---|---|
| `svtype` | `DELETION`, `DUPLICATION`, `INVERSION` or `TRANSLOCATION`: the SV file's own type when it has an `SV_Type` column (else an `svtype` column) holding `DEL`, `DUP`, `INV`, `TRA`, `BND` or a full name, any case; otherwise, and for an empty or unknown value (one warning per run), inferred from the chromosomes and read strands (`SiteFacts.sv_type`). The MSK wording and the OncoKB query use the same value |
| `cdna1`, `cdna2` | the site's HGVS c. position on the chosen transcript (`c.1012`, `c.667+1302`, `c.3173-644`); a UTR, non-coding, intergenic or out-of-transcript site is `chrN:g.POS` (`SiteFacts.breakpoint_cdna`) |
| `cytoband1`, `cytoband2` | arm and band (`q34.12`); empty when no single band holds the site or the build has no cytoband file (hg18) |
| `oncokb_known_fusion` | `True` or `False` (OncoKB's `variantExist` for the exact query); empty without a live answer |
| `oncokb_oncogenic` | OncoKB's `oncogenic` text (for example `Oncogenic`, `Likely Oncogenic`, `Unknown`); empty without a live answer, or when the text holds a character other than a letter, digit, space, underscore or hyphen (it could run as a formula in the XLSX; one warning per run) |
| `oncokb_highest_level` | OncoKB's highest sensitive level (for example `LEVEL_1`); empty when OncoKB gives none, without a live answer, or under the same character rule as `oncokb_oncogenic` |
| `oncokb_source` | `live` when OncoKB answered this row's query; otherwise `fallback-2019-01` with the MSK wording (the wording read known fusions from the bundled January 2019 list) and empty with `--profile legacy` (or `none`) |
| `Note` | sv_annotator's note, starting `Note: ` |
| `Annotation` | sv_annotator's annotation, for example `EML4 (NM_019063) - ALK (NM_004304) fusion: c.667+1302:EML4_c.3173-644:ALKinv` or `BCR (NM_004327) - ABL1 (NM_005157) fusion: t(9;22)(q34.12;q11.23)(chr9:g.133729722::chr22:g.23632014)` |
| `Position` | sv_annotator's position (`EML4 exon 6 to ALK exon 20`, `exons 8 - 11`, `intron 5`) |
| `oncokb_sv_type` | `FUSION` for a known fusion, `vIII`, `CTD` or `KDD` for those EGFR alterations, else empty |

The OncoKB query of a row is `(geneA, geneB, svtype, functional_fusion)`: the `{A:B}` partners of the `fusion` text,
else `gene1` and `gene2`; `functional_fusion` is true when `fusion` starts with `Protein Fusion` or
`Transcript Fusion`. One call covers the run, and only with a token (`--oncokb-token` or `ONCOKB_TOKEN`); without
one, or when the call fails, the three OncoKB value columns are empty and one warning says so.
The four profile columns are empty, with one warning naming the SV, where sv_annotator raised: neither gene on the
MSK panel, no breakpoint both on the panel and coding, no single cytoband for a translocation site, a coding site
with no transcript model or no exon or intron number, a fusion text naming other genes, unresolved CDKN2A isoforms;
and two cases sv_annotator did not have: a coding kinase-gene site whose kinase domain is unknown (below), and an SV
with both breakpoints coding in one gene but on two of its transcripts (each breakpoint's transcript is picked on its
own, D16; its Note would describe two isoforms, for example "includes the kinase domain of AXL and does not include
the kinase domain of AXL"; the warning says to pass `-c` with one transcript of the gene that covers both).

Kinase domains (S5): once per run, each gene's domain is placed on the build in use, from the profile's c.
numbers (`kinase_domains_cds.tsv`) on the kinase table's own transcript, found in the reference without its version
(`MskReport.place_kinase_domains`). Where the reference lacks that transcript (an Ensembl `-rf` table, so the RNA
workflow), the domain is placed on the reference set's table for the build (refseq-2015:
`references/<build>.sv.table.txt`) instead, read only then: a genomic range depends only on the build; a set's table
that is missing or a Git LFS pointer is skipped
with one warning naming it, never an error. Every site of that gene uses that genomic range, whatever
transcript the site is on. Where neither table places it, the domain is unknown, and an SV with a coding site in
that kinase gene gets empty profile columns and one warning saying to pass `-rf` a table that has the transcript,
never a Note saying the SV does not include the kinase domain. The Note's opening words drop the transcript ids,
`(NM_…)` or `(ENST…)`; the `Annotation` keeps them.

Without a transcript list (the default `msk` profile has none), iAnnotateSV picks transcripts itself, so the MSK columns
can use transcripts sv_annotator does not. `ReferenceSet.resolve` warns once and prints the path of
`profiles/msk/canonical_transcripts.tsv`: pass it as `-c`, or run `--profile msk-legacy`, to match sv_annotator. When
`-a` dropped msk-legacy's list, the warning says to drop `-a` instead and prints no path. Even
with that list, FindCanonicalTranscript's gene rule (`FindCanonicalTranscript.FindCT`) takes the first gene the list
names among the candidates with an exon, intron or UTR hit, not the lowest zone; with the MSK list's ~18,000 genes this
can change `gene2`/`site2` where genes overlap (oracle row 10: FTSJ3 5'-UTR instead of PSMC5 exon 1). A listed gene
whose only hit is a promoter is chosen only when no candidate has such a hit (D17; oracle row 33 keeps `Exon 4 of
RECQL4(-)`, not LRRC14's promoter 790 bp away). Within the chosen gene its listed transcript wins even where its hit is
its promoter, also over another gene's exon, intron or UTR (hg19 11:2163205 with cv6: `Promoter of IGF2(-):851bp`, where
1.5.0 gave INS-IGF2's 3'-UTR). A transcript of a breakpoint file (`bkpTx`) applies before the gene rule.

Promoter sites differ from sv_annotator's (D17, D19). sv_annotator's iAnnotateSV extended both ends of every transcript
by 3,000 bases, called both flanks promoter and measured the distance from the genomic `txStart`; 1.6.0 takes only the
`-d` bases upstream of the transcription start and measures from it. The oracle rows with a promoter site in either
tool, run with `-c` the MSK list, on gene1, gene2, site1, site2, fusion, Note, Annotation and Position ("1 bp":
sv_annotator's off-by-one exon and transcript starts, D3). Row 72 matches in all eight but the 1-bp items (site1, a `+`
promoter, and site2). Rows 44 and 57 differ in fusion only, apart from site1 of row 57 (1 bp): their RTP5 and ABL1
promoters are on the 5'-partner side and no RTP5 or ABL1 row's body holds the breakpoint (row 57's is upstream of both
ABL1 first exons), so the fusion is `-` here (D19), where sv_annotator, which counted every promoter as part of its
transcript, wrote `Protein Fusion: mid-exon  {RTP5:PDCD1}` and `Transcript Fusion {ABL1:BCR}`. Row 28's site1 and fusion
differ because the list names ERG NM_004449 (an intron here), as before D17.
The rows that differ because of D17:
- row 31: site2 is `3'-UTR of PKD1(-):499bp after coding stop` (sv_annotator `Promoter of TSC2(+):41Kb from tx
  start`, 516 bp past TSC2's 3' end), so gene2 (PKD1, not TSC2) and fusion (`-`, not `Deletion within transcript`)
  differ too; site1 differs by 1 bp; gene1, Note, Annotation and Position match.
- row 37: site1 differs (`32bp`, sv_annotator `86Kb`); gene2 and site2 differ as they did before 1.6.0 (the `-c`
  gene rule names the listed MAP1A, sv_annotator RNU6-28P); gene1, fusion, Note, Annotation and Position match.
- row 70: site2 differs (`578bp`, sv_annotator `2Kb`); gene1, gene2, site1, fusion, Note, Annotation and Position match.
- row 92: site1 differs (`6bp`, sv_annotator `42Kb`) and site2 by 1 bp; gene1, gene2, fusion, Note, Annotation and
  Position match.

sv_annotator's own test SVs and every difference from its output in Note, Annotation and Position are in
`tests/fixtures/sv_annotator/` (`oracle.tsv`, `known_differences.tsv`).

## Where new columns go

After the last existing column of each file, in both files, after the columns above. When a later change adds
columns, add them to this file in the same commit and regenerate the goldens (`validation-gates.md`); a golden gains
the new columns and `golden_diff.py` prints `added column  NAME` for each. Existing cells do not change, except for
a listed defect fix.
