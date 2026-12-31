# Output contract

The 1.3.0 columns, which keep their names, order and values (DEC-008). Appended columns come after them, in both
files, and are named in `iAnnotateSV/OutputColumns.py`.

## `PREFIX_functional.txt`

Without a transcript list:

`chr1 pos1 str1 chr2 pos2 str2 gene1 transcript1 site1 gene2 transcript2 site2 fusion`

With a transcript list, the profile's or `-c` (`AnnotationForKinaseDomain.run` inserts the two kinase columns):

`chr1 pos1 str1 chr2 pos2 str2 gene1 transcript1 site1 kinase_domain1 gene2 transcript2 site2 kinase_domain2 fusion`

## `PREFIX_Annotated.txt` (also written as `.xlsx` and `.json`)

The functional columns, then these 10 external columns in this order:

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
