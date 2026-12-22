# Data files

The reference tables, annotation files, transcript lists and test SVs that the package holds, with the source and version of each. The paths are relative to `iAnnotateSV/data/`. This table is [`iAnnotateSV/data/README.md`](<https://github.com/rhshah/iAnnotateSV/blob/develop/iAnnotateSV/data/README.md>), included as is.

One row per file under `iAnnotateSV/data/`. "Unknown" means the repo, the file's header and git history do not record it. Rules for LFS and slices: `.agents/rules/data-and-lfs.md`. Paths below are relative to this folder.

| Path | Source | Version or date | LFS | How it was built |
| --- | --- | --- | --- | --- |
| `references/hg19.sv.table.txt` | unknown | unknown | yes | unknown; genePred-style transcript table (`#name chrom strand txStart txEnd cdsStart cdsEnd exonCount exonStarts exonEnds name2 exonFrames`) |
| `references/ensembl_hg38.sv.table.txt.gz` | Ensembl hg38 transcripts (unversioned `ENST` ids, `ENST00000318522`); exact release not recorded | unknown (copied from the `msk-target` branch, 9,454,044 bytes) | yes | unknown; genePred-style columns as hg19, gzip; for `--rna` runs (`-rf`) |
| `references/hg18.sv.table.txt` | unknown | unknown | no (plain git, 1 MB or more by exception) | unknown; same format as hg19 |
| `references/hg38.sv.table.txt` | unknown | unknown | no (plain git, 1 MB or more by exception) | unknown; same format as hg19 |
| `repeat_region/hg19_repeatRegion.tsv` | unknown | unknown (added to git 2016-05-01) | yes | unknown; no header, columns `chrom start end repName score strand` |
| `database_of_genomic_variants/hg19_DGv_Annotation.tsv` | UCSC DGV table (22-column UCSC format; origin of the download unknown) | unknown (added to git 2016-05-02) | yes | `scripts/slim_dgv.py` from the UCSC table: header `chrom chromStart chromEnd name varType`, input row order kept |
| `UcscUniprotdomainInfo/hg19.uniprot.spAnnot.table.txt` | unknown (UCSC UniProt annotation table format) | unknown | yes | unknown |
| `cosmic/CosmicConsensus_transFeb2014.tsv` | COSMIC (Cancer Gene Census consensus) | the file name says February 2014 | no | unknown |
| `cosmic/cancer_gene_census.tsv` | COSMIC (Cancer Gene Census) | unknown | no | unknown |
| `cosmic/cosmic_fusion_counts.tsv` | COSMIC (fusion counts per tissue) | unknown (added to git 2016-08-31) | no | unknown |
| `canonicalInfo/canonical_transcripts.txt` | unknown | unknown | no | unknown; columns `Gene`, `Transcripts` |
| `canonicalInfo/canonical_transcripts_cv5.txt` | unknown | cv5 (added to git 2017-07-13) | no | unknown; same columns |
| `canonicalInfo/canonical_transcripts_cv6.txt` | unknown | cv6 | no | unknown; same columns |
| `test/testData.txt` | written for this project | unknown | no | hand-made SV table, `chr1 pos1 str1 chr2 pos2 str2` |
| `test/bigTestData.txt` | written for this project | unknown | no | hand-made SV table, same columns |

[Builds](<https://rhshah.github.io/iAnnotateSV/stable/guides/builds/index.md>) says which files each build reads.
