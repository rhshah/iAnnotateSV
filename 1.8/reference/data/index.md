# Data files

The reference tables, annotation files, transcript lists and test SVs that the package holds, with the source and version of each. The paths are relative to `iAnnotateSV/data/`. This table is [`iAnnotateSV/data/README.md`](<https://github.com/rhshah/iAnnotateSV/blob/develop/iAnnotateSV/data/README.md>), included as is.

One row per file under `iAnnotateSV/data/`. "Unknown" means the repo, the file's header and git history do not record it. Rules for LFS and slices: `.agents/rules/data-and-lfs.md`. Paths below are relative to this folder.

**Manifests.** `reference_sets/refseq-2015/set.json` names the 2015 tables, the kinase fallback list and the COSMIC files of each build, with their sha256. `profiles/<name>/profile.json` names a profile's reference set, its transcript list and its wording files. `scripts/check_data.py` checks both.

Files marked sv\_annotator come from andurill/sv\_annotator at commit `de479f1`, under its MIT licence (`licenses/sv_annotator-LICENSE.txt` in the repo, `iAnnotateSV/licenses/` in the wheel). `scripts/export_sv_annotator_data.py` writes them from a clone of that commit, reading `main/constants.py` with `ast`; dates are the ones its source comments give.

| Path | Source | Version or date | LFS | How it was built |
| --- | --- | --- | --- | --- |
| `references/hg19.sv.table.txt` | unknown | unknown | yes | unknown; genePred-style transcript table (`#name chrom strand txStart txEnd cdsStart cdsEnd exonCount exonStarts exonEnds name2 exonFrames`) |
| `references/ensembl_hg38.sv.table.txt.gz` | Ensembl hg38 transcripts (unversioned `ENST` ids, `ENST00000318522`); exact release not recorded | unknown (copied from the `msk-target` branch, 9,454,044 bytes) | yes | unknown; genePred-style columns as hg19, gzip; for `--rna` runs (`-rf`) |
| `references/hg18.sv.table.txt` | unknown | unknown | no (plain git, 1 MB or more by exception) | unknown; same format as hg19 |
| `references/hg38.sv.table.txt` | unknown | unknown | no (plain git, 1 MB or more by exception) | unknown; same format as hg19 |
| `repeat_region/hg19_repeatRegion.tsv` | UCSC hg19 `rmsk` table (`rmsk.txt.gz`; matched row for row 2026-12-28) | unknown (added to git 2016-05-01) | yes | UCSC's `genoName genoStart genoEnd repName swScore strand` with `chr` dropped, rows on the original hg19 sequences only (not the `_fix`, `_alt` and `chrMT` sequences UCSC added later); no header; starts 0-based as UCSC writes them, and the reader adds 1 (D20, fixed in 1.6.2) |
| `database_of_genomic_variants/hg19_DGv_Annotation.tsv` | UCSC DGV table (22-column UCSC format; origin of the download unknown) | unknown (added to git 2016-05-02) | yes | `scripts/slim_dgv.py` from the UCSC table: header `chrom chromStart chromEnd name varType`, input row order kept; starts 0-based as UCSC writes them (checked against dbVar 2026-12-28), and the reader adds 1 (D21, fixed in 1.6.2) |
| `UcscUniprotdomainInfo/hg19.uniprot.spAnnot.table.txt` | unknown (UCSC UniProt annotation table format) | unknown | yes | unknown |
| `cosmic/CosmicConsensus_transFeb2014.tsv` | COSMIC (Cancer Gene Census consensus) | the file name says February 2014 | no | unknown |
| `cosmic/cancer_gene_census.tsv` | COSMIC (Cancer Gene Census) | unknown | no | unknown |
| `cosmic/cosmic_fusion_counts.tsv` | COSMIC (fusion counts per tissue) | unknown (added to git 2016-08-31) | no | unknown |
| `canonicalInfo/canonical_transcripts.txt` | unknown | unknown | no | unknown; columns `Gene`, `Transcripts` |
| `canonicalInfo/canonical_transcripts_cv5.txt` | unknown | cv5 (added to git 2017-07-13) | no | unknown; same columns |
| `canonicalInfo/canonical_transcripts_cv6.txt` | unknown | cv6 | no | unknown; same columns |
| `profiles/msk/refseq_canonical_transcripts.tsv` | sv\_annotator `data/REFERENCE_refseq_canonical_transcripts.txt` | `de479f1` (created 2018-10-28) | no | byte copy; columns `IsPanel Description Gene Lookup_Transcript Reported_Transcript`, 18,238 rows (cv6 genes and SV-targeted introns), kept as given, including repeated genes and names such as `1-Mar` |
| `profiles/msk/canonical_transcripts.tsv` | merged from `profiles/msk/refseq_canonical_transcripts.tsv` and `canonicalInfo/canonical_transcripts_cv6.txt` | the two inputs' versions | no | `scripts/build_msk_canonical.py`; columns `Gene Transcripts Reported_Transcript IsPanel`, one row per gene in the source's order; `Transcripts` is sv\_annotator's versioned id, except where cv6 disagrees: cv6 wins (spec section 6, open). For a gene sv\_annotator lists twice its transcript is the first row: ERG (NM\_182918, then NM\_004449, which its notes call non-canonical; cv6's NM\_004449 is kept) and CDKN2A (NM\_058195, then NM\_000077; no cv6 entry, so NM\_058195). The source's stray header row is skipped |
| `profiles/msk/canonical_differences.tsv` | the same two inputs | the two inputs' versions | no | `scripts/build_msk_canonical.py`; columns `Gene cv6 sv_annotator`, the genes where the unversioned ids differ and cv6 won (an empty `sv_annotator`: a cv6 gene that list lacks), for the open question in spec section 6 |
| `profiles/msk/hotspots.txt` | sv\_annotator `main/constants.py` `IMPACT_Hotspots` | `de479f1` (updated 2019-02-25) | no | one gene per line, no header, source order; 27 genes |
| `profiles/msk/tumour_suppressors.txt` | sv\_annotator `main/constants.py` `IMPACT_TumourSuppressors` | `de479f1` (created 2018-10-28) | no | one gene per line, no header, source order; 259 genes |
| `profiles/msk/kinase_domains_hg19_genomic.tsv` | sv\_annotator `main/constants.py` `impact_468_kinase_domain_annotation` | `de479f1` (updated 2019-02-25) | no | hg19 genomic kinase-domain ranges, columns `Chr Start End Refseq_transcriptID HUGO`, values as given (`Start` \> `End` on minus-strand genes); the 12 rows of the six genes sv\_annotator marks with `#` to skip them (`#RPS6KA4`, `#LATS2`, `#JAK3`, `#JAK1`, `#LATS1`, `#JAK2`) are dropped; 77 rows |
| `profiles/msk/kinase_domains_cds.tsv` | built from `profiles/msk/kinase_domains_hg19_genomic.tsv` and `references/hg19.sv.table.txt` | the two inputs' versions | no | `scripts/kinase_to_cds.py`; columns `gene transcript cds_from cds_to` (`cds_from` \<= `cds_to`): each hg19 genomic range's two ends as coding c. numbers on its transcript in the hg19 table, matched without version; all 77 ranges converted, none skipped (a range whose transcript is missing or with an end outside the coding bases would be skipped and listed here); every range starts on the first base of a codon and ends on the last. `Profile.kinase_cds` reads it, and `SiteFacts.genomic_from_cds` maps it onto the build in use (spec S5) |
| `profiles/msk/oncokb_fusions_2019-01.tsv` | sv\_annotator `main/constants.py` `OncoKb_known_fusions`, taken from the OncoKB API v1.19 (last updated 2019-01-24) | `de479f1` (created 2019-02-03) | no | one column `fusion`, `A:B` as in the source; 183 fusions (the source lists `EWSR1:ERG`, `EWSR1:ETV1`, `TMPRSS2:ETV1` and `ETV6:NTRK3` twice) |
| `cytoband/cytoband_hg19.tsv` | sv\_annotator `main/constants.py` `ideogram_9606_GCF_000001305_13_850_V1`; its `data/data_sources.txt` names NCBI MapView `BUILD.37.3/initial_release/ideogram_9606_GCF_000001305.13_850_V1` | `de479f1` (created 2018-10-28) | no | columns `chrom start end arm band` (`chrom` without `chr`), 862 bands, values unchanged: neighbouring bands share their boundary base (`1-2300000`, then `2300000-5400000`) |
| `cytoband/cytoband_hg38.tsv` | UCSC hg38 `database/cytoBand.txt.gz` (https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cytoBand.txt.gz), sha256 `e514e48b0a12a516fd5231b44241a20a282f290bdd6131cadcddc6276ee26082` | Last-Modified 2022-10-29 | no | `scripts/build_hg38_cytoband.py`; columns as `cytoband_hg19.tsv`, 862 bands on 1-22, X and Y (chrM and unplaced contigs left out), neighbouring bands sharing their boundary base as there |
| `test/testData.txt` | written for this project | unknown | no | hand-made SV table, `chr1 pos1 str1 chr2 pos2 str2` |
| `test/bigTestData.txt` | written for this project | unknown | no | hand-made SV table, same columns |

Test-only files from sv\_annotator (`de479f1`, MIT), under `tests/fixtures/sv_annotator/`:

| Path | Source | How it was built |
| --- | --- | --- |
| `oracle.tsv` | sv\_annotator `test/test_data_with_results.xlsx` (157 SVs) | `scripts/import_sv_annotator_oracle.py`; its docstring defines `row` (sheet row counted from 0, so row 6 is BCR-ABL1) and `strands` (`type`, `inferred` by this repo's iAnnotateSV on the hg19 data with the cv6 list, or `none`) |
| `refflat_summary_hg19.tsv` | sv\_annotator `data/refFlat_summary.txt` | `scripts/export_sv_annotator_data.py`; the rows of six transcripts, columns as in the source: `Chrom Strand Gene Transcript`, `first_exon last_exon` (lowest and highest coding exon number), `pos1 pos2` (lowest and highest genomic base of the coding exons) |

[Builds](<https://rhshah.github.io/iAnnotateSV/1.8/guides/builds/index.md>) says which files each build reads.
