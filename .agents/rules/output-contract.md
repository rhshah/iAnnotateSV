# Output contract

Source: spec section 4 "Output rule" and decision record `2026-12-19-output-rule.md`. Columns below are read from
`iAnnotateSV.py` (`processSV`), `AnnotationForKinaseDomain.run` and `AddExternalAnnotations.main`.

## The rule

With today's input format, the existing columns of both files keep their **names, order and values**, except where a
listed defect fix applies (D1-D13 in the spec). Every changed golden row names its defect. New results go in **new
columns after all existing columns, in both files**: never inserted among them, never renamed, never reordered.
New inputs get their own outputs (VCF in gives annotated VCF out; the API returns JSON).

## `PREFIX_functional.txt`

13 columns without `-c`:

`chr1 pos1 str1 chr2 pos2 str2 gene1 transcript1 site1 gene2 transcript2 site2 fusion`

15 columns with `-c` (`kinase_domain1` and `kinase_domain2` are inserted at positions 9 and 13 by
`AnnotationForKinaseDomain.run`):

`chr1 pos1 str1 chr2 pos2 str2 gene1 transcript1 site1 kinase_domain1 gene2 transcript2 site2 kinase_domain2 fusion`

`--no-external` writes only this file: no `_Annotated.txt`, `.xlsx` or `.json`. With `-c` the two kinase columns
are still present and empty.

## `PREFIX_Annotated.txt` (also written as `.xlsx` and `.json`)

The functional columns, then these 10 external columns in this order: 23 columns without `-c`, 25 with `-c`.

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

## Where new columns go

After the last existing column of each file, in both files. Planned order of the next releases (plan 2, 1.5.0): the
fact columns `svtype cdna1 cdna2 cytoband1 cytoband2 oncokb_known_fusion oncokb_oncogenic oncokb_highest_level
oncokb_source`, then with the MSK profile `Note Annotation Position oncokb_sv_type` (sv_annotator's names).
When a later change adds columns, add them to this file in the same commit and regenerate the goldens
(`validation-gates.md`); a golden gains the new columns and `golden_diff.py` prints `added column  NAME` for each.
Existing cells do not change, except for a listed defect fix.
