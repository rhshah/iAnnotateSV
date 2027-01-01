# Data files

One row per file under `iAnnotateSV/data/`. "Unknown" means the repo, the file's header and git history do not
record it. Rules for LFS and slices: `.agents/rules/data-and-lfs.md`. Paths below are relative to this folder.

**Manifests.** `reference_sets/refseq-2015/set.json` names the 2015 tables, the kinase fallback list and the COSMIC
files of each build, with their sha256. `reference_sets/refseq-2026-12/set.json` names the same for the set
`scripts/build_reference_set.py` builds, and also its default lists, each download's url, release, Last-Modified,
size and sha256, the builder's commit (`built_by`) and the build report (`counts`). `profiles/<name>/profile.json`
names a profile's reference set, its transcript list and its wording files. `scripts/check_data.py` checks them all.

Files marked sv_annotator come from andurill/sv_annotator at commit `de479f1`, under its MIT licence
(`licenses/sv_annotator-LICENSE.txt` in the repo, `iAnnotateSV/licenses/` in the wheel). `scripts/export_sv_annotator_data.py` writes them from a clone of
that commit, reading `main/constants.py` with `ast`; dates are the ones its source comments give.

Files under `reference_sets/refseq-2026-12/` are written by `scripts/build_reference_set.py` from three downloads
pinned in `scripts/pins/refseq-2026-12.json` (url, release, Last-Modified, size and sha256) and from files of this
folder (the 2015 tables, the MSK kinase table and the COSMIC files); the downloads are not in the repo. Their terms,
read on 2027-01-01:

- **NCBI RefSeq**, the content of both tables: NCBI places no restrictions of its own on the use or distribution of
  its molecular data, and notes that submitters may claim patent, copyright or other rights in some of it, on which
  it cannot comment (https://www.ncbi.nlm.nih.gov/home/about/policies/, "Molecular Data Usage").
- **UCSC**, whose `ncbiRefSeqCurated` tables convert a RefSeq release to genePred: its data files and database tables
  need no licence and are free for public and commercial use, except some data sets restricted by their source
  (https://genome.ucsc.edu/conditions.html, https://genome.ucsc.edu/license/). RefSeq is not on UCSC's list of
  restricted tracks (https://genome.ucsc.edu/goldenPath/help/mirrorTracks.html), and UCSC's track pages name the
  release each table converts: NCBI RefSeq `GCF_000001405.25-RS_2024_09` on hg19, `GCF_000001405.40-RS_2025_08` on
  hg38.
- **MANE** (NCBI and EMBL-EBI), read for the `mane` column and the default lists: neither its page
  (https://www.ncbi.nlm.nih.gov/refseq/MANE/) nor its README (https://ftp.ncbi.nlm.nih.gov/refseq/MANE/README.txt)
  states terms. The file comes from NCBI's FTP, under NCBI's policy above, and EMBL-EBI places no restrictions of its
  own on data it makes available either (https://www.ebi.ac.uk/about/terms-of-use/).
- The two files in `cosmic/` are the COSMIC files of the same names in this folder's `cosmic/`, with gene names
  translated: COSMIC data, with the same status as those files.

| Path | Source | Version or date | LFS | How it was built |
|---|---|---|---|---|
| `references/hg19.sv.table.txt` | unknown | unknown | yes | unknown; genePred-style transcript table (`#name chrom strand txStart txEnd cdsStart cdsEnd exonCount exonStarts exonEnds name2 exonFrames`) |
| `references/ensembl_hg38.sv.table.txt.gz` | Ensembl hg38 transcripts (unversioned `ENST` ids, `ENST00000318522`); exact release not recorded | unknown (copied from the `msk-target` branch, 9,454,044 bytes) | yes | unknown; genePred-style columns as hg19, gzip; for `--rna` runs (`-rf`) |
| `references/hg18.sv.table.txt` | unknown | unknown | no (plain git, 1 MB or more by exception) | unknown; same format as hg19 |
| `references/hg38.sv.table.txt` | unknown | unknown | no (plain git, 1 MB or more by exception) | unknown; same format as hg19 |
| `reference_sets/refseq-2026-12/hg19.sv.table.txt.gz` | UCSC hg19 `ncbiRefSeqCurated` (https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/ncbiRefSeqCurated.txt.gz, 4,607,912 bytes, sha256 `daf41b6c1a7465f71e0de1e680b973249b9345bab6adad15b48acd620ea30062`), UCSC's conversion of NCBI RefSeq `GCF_000001405.25-RS_2024_09`; the MANE v1.5 summary for `mane`. Terms: NCBI, UCSC and MANE (above) | Last-Modified 2024-09-18; MANE v1.5 | yes | `scripts/build_reference_set.py build`: `NM_` and `NR_` rows on chr1-22, X and Y only; the 2015 tables' 12 columns, `#name` without its version, then `accession` (versioned) and `mane` (`MANE Select`, `MANE Plus Clinical` or empty, from MANE's `MANE_status`, matched by accession without version on both builds, as MANE has no GRCh37 placement); starts 0-based as UCSC writes them; rows sorted by chromosome, `txStart`, `txEnd`, `#name`; gzip without a time stamp |
| `reference_sets/refseq-2026-12/hg38.sv.table.txt.gz` | UCSC hg38 `ncbiRefSeqCurated` (https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/ncbiRefSeqCurated.txt.gz, 4,801,131 bytes, sha256 `67090326b606658bdabdfe5f8dcb97b7943ac802c7945399522be7174ec021ca`), UCSC's conversion of NCBI RefSeq `GCF_000001405.40-RS_2025_08`; the MANE v1.5 summary for `mane`. Terms: NCBI, UCSC and MANE (above) | Last-Modified 2025-08-13; MANE v1.5 | yes | as `hg19.sv.table.txt.gz` |
| `reference_sets/refseq-2026-12/hg19.transcripts.tsv` | NCBI's MANE v1.5 summary (https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5/MANE.GRCh38.v1.5.summary.txt.gz, 1,115,288 bytes, sha256 `d10ace2720681a3b2e0eefd9da4f551274a6b4141ac9bfd6a2565dfb6e9ad55c`) and `hg19.sv.table.txt.gz`. Terms: MANE, NCBI and UCSC (above) | MANE v1.5 (Last-Modified 2025-12-04) | no | `scripts/build_reference_set.py build`: columns `Gene Transcripts`, each MANE Select transcript in the hg19 table, as the table's `name2` and `accession` (the table's version, which `set.json` counts where it differs from MANE's), sorted; the set's default list and kinase fallback list. MANE Select transcripts that the table lacks, or places only off chr1-22, X and Y, are left out and named in `set.json` (`mane_left_out`) |
| `reference_sets/refseq-2026-12/hg38.transcripts.tsv` | the MANE v1.5 summary (as above) and `hg38.sv.table.txt.gz`. Terms: MANE, NCBI and UCSC (above) | MANE v1.5 (Last-Modified 2025-12-04) | no | as `hg19.transcripts.tsv`, from the hg38 table |
| `reference_sets/refseq-2026-12/cosmic/cancer_gene_census.tsv` | `cosmic/cancer_gene_census.tsv` (COSMIC); COSMIC data, with that file's status | as `cosmic/cancer_gene_census.tsv` | no | `scripts/build_reference_set.py build`: each `Symbol` takes the MANE v1.5 symbol of its `GeneID` when the set's tables use that name, else the one `name2` the new tables give its 2015 accessions, else stays as it is; one name for both builds; every other byte as in the source file. The symbols whose name a build's table does not use are listed, per build, in `set.json` (`cosmic_untranslated`) |
| `reference_sets/refseq-2026-12/cosmic/cosmic_fusion_counts.tsv` | `cosmic/cosmic_fusion_counts.tsv` (COSMIC); COSMIC data, with that file's status | as `cosmic/cosmic_fusion_counts.tsv` | no | as `cosmic/cancer_gene_census.tsv` above, for `Gene1` and `Gene2` (a gene with no census `GeneID` takes the one `name2` the new tables give its 2015 accessions) |
| `repeat_region/hg19_repeatRegion.npz` | UCSC hg19 `rmsk` table (`rmsk.txt.gz`; matched row for row 2026-12-28) | unknown (added to git 2016-05-01) | yes | UCSC's `genoName genoStart genoEnd repName swScore strand` with `chr` dropped, rows on the original hg19 sequences only (not the `_fix`, `_alt` and `chrMT` sequences UCSC added later); no header; starts 0-based as UCSC writes them, and the reader adds 1 (D20, fixed in 1.6.2). Stored as `.npz` with `ResourceIntervals.py to-npz repeat`, values unchanged (`to-text repeat` gives the text back byte for byte); sha256 `613b8aa0c8a7cc39d819219d225fa3a344b5d0d6ecf1ff0fb61c7e8cd54f3a9d` |
| `database_of_genomic_variants/hg19_DGv_Annotation.tsv` | UCSC DGV table (22-column UCSC format; origin of the download unknown) | unknown (added to git 2016-05-02) | yes | `scripts/slim_dgv.py` from the UCSC table: header `chrom chromStart chromEnd name varType`, input row order kept; starts 0-based as UCSC writes them (checked against dbVar 2026-12-28), and the reader adds 1 (D21, fixed in 1.6.2) |
| `UcscUniprotdomainInfo/hg19.uniprot.spAnnot.table.txt` | unknown (UCSC UniProt annotation table format) | unknown | yes | unknown |
| `cosmic/CosmicConsensus_transFeb2014.tsv` | COSMIC (Cancer Gene Census consensus) | the file name says February 2014 | no | unknown |
| `cosmic/cancer_gene_census.tsv` | COSMIC (Cancer Gene Census) | unknown | no | unknown |
| `cosmic/cosmic_fusion_counts.tsv` | COSMIC (fusion counts per tissue) | unknown (added to git 2016-08-31) | no | unknown |
| `canonicalInfo/canonical_transcripts.txt` | unknown | unknown | no | unknown; columns `Gene`, `Transcripts` |
| `canonicalInfo/canonical_transcripts_cv5.txt` | unknown | cv5 (added to git 2017-07-13) | no | unknown; same columns |
| `canonicalInfo/canonical_transcripts_cv6.txt` | unknown | cv6 | no | unknown; same columns |
| `profiles/msk/refseq_canonical_transcripts.tsv` | sv_annotator `data/REFERENCE_refseq_canonical_transcripts.txt` | `de479f1` (created 2018-10-28) | no | byte copy; columns `IsPanel Description Gene Lookup_Transcript Reported_Transcript`, 18,238 rows (cv6 genes and SV-targeted introns), kept as given, including repeated genes and names such as `1-Mar` |
| `profiles/msk/canonical_transcripts.tsv` | merged from `profiles/msk/refseq_canonical_transcripts.tsv` and `canonicalInfo/canonical_transcripts_cv6.txt` | the two inputs' versions | no | `scripts/build_msk_canonical.py`; columns `Gene Transcripts Reported_Transcript IsPanel`, one row per gene in the source's order; `Transcripts` is sv_annotator's versioned id, except where cv6 disagrees: cv6 wins (spec section 6, open). For a gene sv_annotator lists twice its transcript is the first row: ERG (NM_182918, then NM_004449, which its notes call non-canonical; cv6's NM_004449 is kept) and CDKN2A (NM_058195, then NM_000077; no cv6 entry, so NM_058195). The source's stray header row is skipped |
| `profiles/msk/canonical_differences.tsv` | the same two inputs | the two inputs' versions | no | `scripts/build_msk_canonical.py`; columns `Gene cv6 sv_annotator`, the genes where the unversioned ids differ and cv6 won (an empty `sv_annotator`: a cv6 gene that list lacks), for the open question in spec section 6 |
| `profiles/msk/hotspots.txt` | sv_annotator `main/constants.py` `IMPACT_Hotspots` | `de479f1` (updated 2019-02-25) | no | one gene per line, no header, source order; 27 genes |
| `profiles/msk/tumour_suppressors.txt` | sv_annotator `main/constants.py` `IMPACT_TumourSuppressors` | `de479f1` (created 2018-10-28) | no | one gene per line, no header, source order; 259 genes |
| `profiles/msk/kinase_domains_hg19_genomic.tsv` | sv_annotator `main/constants.py` `impact_468_kinase_domain_annotation` | `de479f1` (updated 2019-02-25) | no | hg19 genomic kinase-domain ranges, columns `Chr Start End Refseq_transcriptID HUGO`, values as given (`Start` > `End` on minus-strand genes); the 12 rows of the six genes sv_annotator marks with `#` to skip them (`#RPS6KA4`, `#LATS2`, `#JAK3`, `#JAK1`, `#LATS1`, `#JAK2`) are dropped; 77 rows |
| `profiles/msk/kinase_domains_cds.tsv` | built from `profiles/msk/kinase_domains_hg19_genomic.tsv` and `references/hg19.sv.table.txt` | the two inputs' versions | no | `scripts/kinase_to_cds.py`; columns `gene transcript cds_from cds_to` (`cds_from` <= `cds_to`): each hg19 genomic range's two ends as coding c. numbers on its transcript in the hg19 table, matched without version; all 77 ranges converted, none skipped (a range whose transcript is missing or with an end outside the coding bases would be skipped and listed here); every range starts on the first base of a codon and ends on the last. `Profile.kinase_cds` reads it, and `SiteFacts.genomic_from_cds` maps it onto the build in use (spec S5) |
| `profiles/msk/oncokb_fusions_2019-01.tsv` | sv_annotator `main/constants.py` `OncoKb_known_fusions`, taken from the OncoKB API v1.19 (last updated 2019-01-24) | `de479f1` (created 2019-02-03) | no | one column `fusion`, `A:B` as in the source; 183 fusions (the source lists `EWSR1:ERG`, `EWSR1:ETV1`, `TMPRSS2:ETV1` and `ETV6:NTRK3` twice) |
| `cytoband/cytoband_hg19.tsv` | sv_annotator `main/constants.py` `ideogram_9606_GCF_000001305_13_850_V1`; its `data/data_sources.txt` names NCBI MapView `BUILD.37.3/initial_release/ideogram_9606_GCF_000001305.13_850_V1` | `de479f1` (created 2018-10-28) | no | columns `chrom start end arm band` (`chrom` without `chr`), 862 bands, values unchanged: neighbouring bands share their boundary base (`1-2300000`, then `2300000-5400000`) |
| `cytoband/cytoband_hg38.tsv` | UCSC hg38 `database/cytoBand.txt.gz` (https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cytoBand.txt.gz), sha256 `e514e48b0a12a516fd5231b44241a20a282f290bdd6131cadcddc6276ee26082` | Last-Modified 2022-10-29 | no | `scripts/build_hg38_cytoband.py`; columns as `cytoband_hg19.tsv`, 862 bands on 1-22, X and Y (chrM and unplaced contigs left out), neighbouring bands sharing their boundary base as there |
| `test/testData.txt` | written for this project | unknown | no | hand-made SV table, `chr1 pos1 str1 chr2 pos2 str2` |
| `test/bigTestData.txt` | written for this project | unknown | no | hand-made SV table, same columns |

Test-only files from sv_annotator (`de479f1`, MIT), under `tests/fixtures/sv_annotator/`:

| Path | Source | How it was built |
|---|---|---|
| `oracle.tsv` | sv_annotator `test/test_data_with_results.xlsx` (157 SVs) | `scripts/import_sv_annotator_oracle.py`; its docstring defines `row` (sheet row counted from 0, so row 6 is BCR-ABL1) and `strands` (`type`, `inferred` by this repo's iAnnotateSV on the hg19 data with the cv6 list, or `none`) |
| `refflat_summary_hg19.tsv` | sv_annotator `data/refFlat_summary.txt` | `scripts/export_sv_annotator_data.py`; the rows of six transcripts, columns as in the source: `Chrom Strand Gene Transcript`, `first_exon last_exon` (lowest and highest coding exon number), `pos1 pos2` (lowest and highest genomic base of the coding exons) |
