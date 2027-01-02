# Reference sets

A reference set names, for each build, the transcript table and the files that go with it. Each profile names one set ([Profiles](<https://rhshah.github.io/iAnnotateSV/1.9/guides/profiles/index.md>)). The package has two sets: `refseq-2015`, which `msk`, `msk-legacy` and `legacy` use, and `refseq-2026-12`, which `default` uses.

## Where the files are

The paths are relative to `iAnnotateSV/data/`:

```text
reference_sets/
  refseq-2015/set.json       the set: its files for hg18, hg19 and hg38
  refseq-2026-12/
    set.json                 the set: its files for hg19 and hg38
    hg19.sv.table.txt.gz     the transcript tables
    hg38.sv.table.txt.gz
    hg19.transcripts.tsv     the default lists, MANE Select; also the kinase fallback lists
    hg38.transcripts.tsv
    cosmic/                  the COSMIC files, with the gene names of these tables
profiles/
  msk/profile.json           the msk profile; the MSK wording files are in this folder
  msk-legacy/profile.json    names the files in profiles/msk/
  legacy/profile.json
  default/profile.json
references/                  the 2015 transcript tables that refseq-2015 names
canonicalInfo/               the gene lists; refseq-2015 names canonical_transcripts.txt
cosmic/                      the COSMIC files that refseq-2015 names
```

- The 2015 tables are where they were in 1.6.0, so a path given to `-rf` still works.
- The manifests, `set.json` and `profile.json`, are plain git. A clone has them without an LFS download. The two tables of `refseq-2026-12` are in Git LFS; its lists and COSMIC files are plain git ([Builds](<https://rhshah.github.io/iAnnotateSV/1.9/guides/builds/index.md>)).

## refseq-2015

The set's manifest, as the package holds it:

```json
{
  "format": 1,
  "name": "refseq-2015",
  "description": "RefSeq transcript tables of about 2015, without versions; the owner recalls UCSC's Table Browser as their source.",
  "builds": {
    "hg18": {
      "table": "references/hg18.sv.table.txt",
      "kinase_fallback_list": "canonicalInfo/canonical_transcripts.txt",
      "cosmic_census": "cosmic/cancer_gene_census.tsv",
      "cosmic_fusion_counts": "cosmic/cosmic_fusion_counts.tsv",
      "sha256": {
        "table": "dcafe884e31a4d850c4e3f91d6839a1871b2670ed0b2a3ec469ee9d932614855",
        "kinase_fallback_list": "069bc07961c44b16275c540904efd66db3279b6c06e25672daf860debef6f694",
        "cosmic_census": "9bfcd57090d741e2f0b22a3587d3ffc1c600770afdde9d9b6c0bf6346ce08365",
        "cosmic_fusion_counts": "b10a0e189b6134e6816f472e1d19ef1426683b9fc6556f8a18aa1267fe8c5869"
      },
      "sources": []
    },
    "hg19": {
      "table": "references/hg19.sv.table.txt",
      "kinase_fallback_list": "canonicalInfo/canonical_transcripts.txt",
      "cosmic_census": "cosmic/cancer_gene_census.tsv",
      "cosmic_fusion_counts": "cosmic/cosmic_fusion_counts.tsv",
      "sha256": {
        "table": "e3cb4593f77326b187121a6423f6accce083f2b459713eb878f08f89d6f43b84",
        "kinase_fallback_list": "069bc07961c44b16275c540904efd66db3279b6c06e25672daf860debef6f694",
        "cosmic_census": "9bfcd57090d741e2f0b22a3587d3ffc1c600770afdde9d9b6c0bf6346ce08365",
        "cosmic_fusion_counts": "b10a0e189b6134e6816f472e1d19ef1426683b9fc6556f8a18aa1267fe8c5869"
      },
      "sources": []
    },
    "hg38": {
      "table": "references/hg38.sv.table.txt",
      "kinase_fallback_list": "canonicalInfo/canonical_transcripts.txt",
      "cosmic_census": "cosmic/cancer_gene_census.tsv",
      "cosmic_fusion_counts": "cosmic/cosmic_fusion_counts.tsv",
      "sha256": {
        "table": "837700fc2f43c0174cd5f0e306f056a2217c72d13996ce205d5a5f35ffe5fc08",
        "kinase_fallback_list": "069bc07961c44b16275c540904efd66db3279b6c06e25672daf860debef6f694",
        "cosmic_census": "9bfcd57090d741e2f0b22a3587d3ffc1c600770afdde9d9b6c0bf6346ce08365",
        "cosmic_fusion_counts": "b10a0e189b6134e6816f472e1d19ef1426683b9fc6556f8a18aa1267fe8c5869"
      },
      "sources": []
    }
  }
}
```

- The tables are RefSeq transcript tables of about 2015, without versions. Their source is not recorded ([Data files](<https://rhshah.github.io/iAnnotateSV/1.9/reference/data/index.md>)), beyond what the owner recalls in the description.
- The kinase step reads the kinase fallback list for a gene that a gene list does not name ([Kinase domains](<https://rhshah.github.io/iAnnotateSV/1.9/guides/external/index.md#kinase-domains>)).
- The set lists no sources and no default transcript list.

## refseq-2026-12

`scripts/build_reference_set.py` builds this set from pinned downloads. It covers hg19 and hg38.

- The tables hold the `NM_` and `NR_` transcripts of UCSC's `ncbiRefSeqCurated` on chr1-22, X and Y. `#name` is the accession without its version. Two columns follow the 12 of the 2015 tables: `accession`, with the version, and `mane` (`MANE Select`, `MANE Plus Clinical` or empty).
- The default list of a build is its MANE Select transcripts, by the table's gene names. It is the kinase fallback list too.
- The COSMIC files are the 2015 set's, with gene names translated to the ones of these tables. No count or other text changes. A Census `GeneID` counts only when MANE places that gene on the Census row's chromosome.
- The sources are UCSC's two tables and NCBI's MANE v1.5 summary, pinned in `scripts/pins/refseq-2026-12.json`. [Data files](<https://rhshah.github.io/iAnnotateSV/1.9/reference/data/index.md>) gives their releases, their terms, how each file was built and the row counts.

The manifest, as the package holds it:

> [!NOTE]
>
> **refseq-2026-12/set.json**
>
> ```json
> {
>   "format": 1,
>   "name": "refseq-2026-12",
>   "description": "RefSeq NM_ and NR_ transcripts of UCSC's ncbiRefSeqCurated on chr1-22, X and Y, with MANE Select as the default list, built from pinned sources.",
>   "builds": {
>     "hg19": {
>       "table": "reference_sets/refseq-2026-12/hg19.sv.table.txt.gz",
>       "default_list": "reference_sets/refseq-2026-12/hg19.transcripts.tsv",
>       "kinase_fallback_list": "reference_sets/refseq-2026-12/hg19.transcripts.tsv",
>       "cosmic_census": "reference_sets/refseq-2026-12/cosmic/cancer_gene_census.tsv",
>       "cosmic_fusion_counts": "reference_sets/refseq-2026-12/cosmic/cosmic_fusion_counts.tsv",
>       "sha256": {
>         "table": "03b853f03b3975a3a9a0650cac96fc74d1b8d3649d7f7bf10945c534ac5981a5",
>         "default_list": "ee14b9500d331130870f4ac665c7a745c06d12e32c175f74152370aa01e6d5a9",
>         "kinase_fallback_list": "ee14b9500d331130870f4ac665c7a745c06d12e32c175f74152370aa01e6d5a9",
>         "cosmic_census": "49ea49eff2f6b34db60b476afc1b6153bbacd6504bf357048a3a979419ea5a94",
>         "cosmic_fusion_counts": "98a8c3b2d67097503390c4fe102032c73e3006c28f6f9a24f9d77613eca12b91"
>       },
>       "sources": [
>         {
>           "name": "ncbiRefSeqCurated",
>           "url": "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/ncbiRefSeqCurated.txt.gz",
>           "release": "GCF_000001405.25-RS_2024_09",
>           "last_modified": "Wed, 18 Sep 2024 15:29:04 GMT",
>           "downloaded": "2027-01-01",
>           "size": 4607912,
>           "sha256": "daf41b6c1a7465f71e0de1e680b973249b9345bab6adad15b48acd620ea30062"
>         },
>         {
>           "name": "MANE",
>           "url": "https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5/MANE.GRCh38.v1.5.summary.txt.gz",
>           "release": "v1.5",
>           "last_modified": "Thu, 04 Dec 2025 19:53:44 GMT",
>           "downloaded": "2027-01-01",
>           "size": 1115288,
>           "sha256": "d10ace2720681a3b2e0eefd9da4f551274a6b4141ac9bfd6a2565dfb6e9ad55c"
>         },
>         {
>           "name": "iAnnotateSV/data/references/hg19.sv.table.txt",
>           "url": null,
>           "release": null,
>           "last_modified": null,
>           "downloaded": null,
>           "size": 13691278,
>           "sha256": "e3cb4593f77326b187121a6423f6accce083f2b459713eb878f08f89d6f43b84"
>         },
>         {
>           "name": "iAnnotateSV/data/profiles/msk/kinase_domains_hg19_genomic.tsv",
>           "url": null,
>           "release": null,
>           "last_modified": null,
>           "downloaded": null,
>           "size": 2859,
>           "sha256": "70c6f53218ceec7a20b3b6a84a94dbf02de879af36d5abe6baee74bc842bb7b6"
>         },
>         {
>           "name": "iAnnotateSV/data/cosmic/cancer_gene_census.tsv",
>           "url": null,
>           "release": null,
>           "last_modified": null,
>           "downloaded": null,
>           "size": 66949,
>           "sha256": "9bfcd57090d741e2f0b22a3587d3ffc1c600770afdde9d9b6c0bf6346ce08365"
>         },
>         {
>           "name": "iAnnotateSV/data/cosmic/cosmic_fusion_counts.tsv",
>           "url": null,
>           "release": null,
>           "last_modified": null,
>           "downloaded": null,
>           "size": 11925,
>           "sha256": "b10a0e189b6134e6816f472e1d19ef1426683b9fc6556f8a18aa1267fe8c5869"
>         }
>       ]
>     },
>     "hg38": {
>       "table": "reference_sets/refseq-2026-12/hg38.sv.table.txt.gz",
>       "default_list": "reference_sets/refseq-2026-12/hg38.transcripts.tsv",
>       "kinase_fallback_list": "reference_sets/refseq-2026-12/hg38.transcripts.tsv",
>       "cosmic_census": "reference_sets/refseq-2026-12/cosmic/cancer_gene_census.tsv",
>       "cosmic_fusion_counts": "reference_sets/refseq-2026-12/cosmic/cosmic_fusion_counts.tsv",
>       "sha256": {
>         "table": "486b544dcefd59f1d07034e9651d6c1347396ddcbbfe22b62e0eb3ec37e47c96",
>         "default_list": "67e70f09dbc7a17fa27637fd9b5ca0f75362c185d2b6b7942e81f58b865550ef",
>         "kinase_fallback_list": "67e70f09dbc7a17fa27637fd9b5ca0f75362c185d2b6b7942e81f58b865550ef",
>         "cosmic_census": "49ea49eff2f6b34db60b476afc1b6153bbacd6504bf357048a3a979419ea5a94",
>         "cosmic_fusion_counts": "98a8c3b2d67097503390c4fe102032c73e3006c28f6f9a24f9d77613eca12b91"
>       },
>       "sources": [
>         {
>           "name": "ncbiRefSeqCurated",
>           "url": "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/ncbiRefSeqCurated.txt.gz",
>           "release": "GCF_000001405.40-RS_2025_08",
>           "last_modified": "Wed, 13 Aug 2025 15:30:40 GMT",
>           "downloaded": "2027-01-01",
>           "size": 4801131,
>           "sha256": "67090326b606658bdabdfe5f8dcb97b7943ac802c7945399522be7174ec021ca"
>         },
>         {
>           "name": "MANE",
>           "url": "https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5/MANE.GRCh38.v1.5.summary.txt.gz",
>           "release": "v1.5",
>           "last_modified": "Thu, 04 Dec 2025 19:53:44 GMT",
>           "downloaded": "2027-01-01",
>           "size": 1115288,
>           "sha256": "d10ace2720681a3b2e0eefd9da4f551274a6b4141ac9bfd6a2565dfb6e9ad55c"
>         },
>         {
>           "name": "iAnnotateSV/data/references/hg38.sv.table.txt",
>           "url": null,
>           "release": null,
>           "last_modified": null,
>           "downloaded": null,
>           "size": 14481383,
>           "sha256": "837700fc2f43c0174cd5f0e306f056a2217c72d13996ce205d5a5f35ffe5fc08"
>         },
>         {
>           "name": "iAnnotateSV/data/profiles/msk/kinase_domains_hg19_genomic.tsv",
>           "url": null,
>           "release": null,
>           "last_modified": null,
>           "downloaded": null,
>           "size": 2859,
>           "sha256": "70c6f53218ceec7a20b3b6a84a94dbf02de879af36d5abe6baee74bc842bb7b6"
>         },
>         {
>           "name": "iAnnotateSV/data/cosmic/cancer_gene_census.tsv",
>           "url": null,
>           "release": null,
>           "last_modified": null,
>           "downloaded": null,
>           "size": 66949,
>           "sha256": "9bfcd57090d741e2f0b22a3587d3ffc1c600770afdde9d9b6c0bf6346ce08365"
>         },
>         {
>           "name": "iAnnotateSV/data/cosmic/cosmic_fusion_counts.tsv",
>           "url": null,
>           "release": null,
>           "last_modified": null,
>           "downloaded": null,
>           "size": 11925,
>           "sha256": "b10a0e189b6134e6816f472e1d19ef1426683b9fc6556f8a18aa1267fe8c5869"
>         }
>       ]
>     }
>   },
>   "built_by": "scripts/build_reference_set.py at 4861c8e",
>   "counts": {
>     "hg19": {
>       "rows": {
>         "NM_": 67235,
>         "NR_": 23209
>       },
>       "dropped_prefix": {
>         "YP_": 13
>       },
>       "dropped_chromosome": 9060,
>       "mane_select": 19276,
>       "mane_plus_clinical": 73,
>       "mane_version_differences": 9,
>       "mane_left_out": [
>         "NM_000804.4",
>         "NM_000854.5",
>         "NM_001001418.6",
>         "NM_001002905.2",
>         "NM_001005513.1",
>         "NM_001010890.3",
>         "NM_001012989.3",
>         "NM_001013356.2",
>         "NM_001013357.1",
>         "NM_001013358.2",
>         "NM_001017438.3",
>         "NM_001018081.2",
>         "NM_001083539.3",
>         "NM_001097610.3",
>         "NM_001099850.2",
>         "NM_001100631.2",
>         "NM_001123391.4",
>         "NM_001129826.3",
>         "NM_001145440.3",
>         "NM_001164522.3",
>         "NM_001191016.3",
>         "NM_001193289.2",
>         "NM_001194958.2",
>         "NM_001242823.2",
>         "NM_001276254.2",
>         "NM_001278141.3",
>         "NM_001291463.2",
>         "NM_001291464.2",
>         "NM_001291466.2",
>         "NM_001302551.2",
>         "NM_001306068.3",
>         "NM_001310134.3",
>         "NM_001317107.2",
>         "NM_001330061.2",
>         "NM_001330066.2",
>         "NM_001330067.2",
>         "NM_001348208.2",
>         "NM_001348221.2",
>         "NM_001348230.2",
>         "NM_001348271.2",
>         "NM_001348273.1",
>         "NM_001348286.3",
>         "NM_001351349.3",
>         "NM_001351365.2",
>         "NM_001352000.1",
>         "NM_001354437.3",
>         "NM_001355407.2",
>         "NM_001359084.1",
>         "NM_001360171.2",
>         "NM_001364008.2",
>         "NM_001364013.2",
>         "NM_001365389.2",
>         "NM_001367790.1",
>         "NM_001368128.3",
>         "NM_001370184.1",
>         "NM_001370475.1",
>         "NM_001382358.1",
>         "NM_001382497.1",
>         "NM_001382554.3",
>         "NM_001394668.1",
>         "NM_001395253.1",
>         "NM_001395296.1",
>         "NM_001395930.1",
>         "NM_001396072.1",
>         "NM_001396855.1",
>         "NM_001397211.1",
>         "NM_001405530.2",
>         "NM_001433705.1",
>         "NM_001433706.1",
>         "NM_001436401.1",
>         "NM_001441683.1",
>         "NM_001441699.1",
>         "NM_001441815.1",
>         "NM_001460.5",
>         "NM_001586.3",
>         "NM_002770.4",
>         "NM_002783.3",
>         "NM_003386.3",
>         "NM_005396.5",
>         "NM_006220.3",
>         "NM_006865.5",
>         "NM_012312.5",
>         "NM_012313.2",
>         "NM_012314.6",
>         "NM_014219.3",
>         "NM_014512.1",
>         "NM_014513.3",
>         "NM_020407.5",
>         "NM_020535.3",
>         "NM_020973.5",
>         "NM_021983.5",
>         "NM_022555.4",
>         "NM_022661.4",
>         "NM_024164.6",
>         "NM_024318.5",
>         "NM_152582.7",
>         "NM_173858.1",
>         "NM_176886.2",
>         "NM_207007.4",
>         "NM_207355.5",
>         "NM_207414.3",
>         "NR_002716.3",
>         "NR_199791.1",
>         "NR_199865.1"
>       ],
>       "vs_2015": {
>         "identical": 8476,
>         "changed": 39058,
>         "new": 42910,
>         "gone": 1457
>       },
>       "renamed_genes": 2404,
>       "required": {
>         "kinase table": {
>           "transcripts": 77,
>           "version_differences": 0
>         }
>       },
>       "cosmic_untranslated": [
>         "BCL5",
>         "C12orf9",
>         "C15orf21",
>         "CT45A2",
>         "DUX4",
>         "IGH@",
>         "IGK@",
>         "IGL@",
>         "KIAA0284",
>         "RUNDC2A",
>         "STL",
>         "TRA@",
>         "TRB@",
>         "TRD@",
>         "oEZR",
>         "oMAPRE1"
>       ],
>       "cosmic_other_chromosome": [
>         "HIST1H3B"
>       ],
>       "cosmic_shared_names": {
>         "CCDC6": [
>           "CCDC6",
>           "D10S170"
>         ],
>         "CDKN2A": [
>           "CDKN2A",
>           "CDKN2a(p14)"
>         ],
>         "MECOM": [
>           "EVI1",
>           "MDS1"
>         ]
>       }
>     },
>     "hg38": {
>       "rows": {
>         "NM_": 69706,
>         "NR_": 23736
>       },
>       "dropped_prefix": {
>         "YP_": 13
>       },
>       "dropped_chromosome": 11564,
>       "mane_select": 19334,
>       "mane_plus_clinical": 74,
>       "mane_version_differences": 0,
>       "mane_left_out": [
>         "NM_000853.4",
>         "NM_000854.5",
>         "NM_001005513.1",
>         "NM_001012989.3",
>         "NM_001013356.2",
>         "NM_001013357.1",
>         "NM_001013358.2",
>         "NM_001018081.2",
>         "NM_001083539.3",
>         "NM_001100631.2",
>         "NM_001191016.3",
>         "NM_001193289.2",
>         "NM_001242823.2",
>         "NM_001276254.2",
>         "NM_001348208.2",
>         "NM_001348221.2",
>         "NM_001348230.2",
>         "NM_001348271.2",
>         "NM_001348273.1",
>         "NM_001348286.3",
>         "NM_001352000.1",
>         "NM_001354437.3",
>         "NM_001360171.2",
>         "NM_001367790.1",
>         "NM_001396855.1",
>         "NM_001405530.2",
>         "NM_005396.5",
>         "NM_006220.3",
>         "NM_006865.5",
>         "NM_012312.5",
>         "NM_012313.2",
>         "NM_012314.6",
>         "NM_014219.3",
>         "NM_014512.1",
>         "NM_014513.3",
>         "NM_020469.4",
>         "NM_020535.3",
>         "NM_020973.5",
>         "NM_021006.6",
>         "NM_021983.5",
>         "NM_022555.4",
>         "NM_032790.4",
>         "NM_173858.1",
>         "NM_176886.2",
>         "NM_207007.4",
>         "NM_207414.3"
>       ],
>       "vs_2015": {
>         "identical": 8733,
>         "changed": 39132,
>         "new": 45577,
>         "gone": 2122
>       },
>       "renamed_genes": 2518,
>       "required": {
>         "kinase table": {
>           "transcripts": 77,
>           "version_differences": 0
>         }
>       },
>       "cosmic_untranslated": [
>         "BCL5",
>         "C12orf9",
>         "C15orf21",
>         "IGH@",
>         "IGK@",
>         "IGL@",
>         "KIAA0284",
>         "RUNDC2A",
>         "STL",
>         "TRA@",
>         "TRB@",
>         "TRD@",
>         "oEZR",
>         "oMAPRE1"
>       ],
>       "cosmic_other_chromosome": [
>         "HIST1H3B"
>       ],
>       "cosmic_shared_names": {
>         "CCDC6": [
>           "CCDC6",
>           "D10S170"
>         ],
>         "CDKN2A": [
>           "CDKN2A",
>           "CDKN2a(p14)"
>         ],
>         "MECOM": [
>           "EVI1",
>           "MDS1"
>         ]
>       }
>     }
>   }
> }
> ```

- `sources`, per build, names each download (url, release, Last-Modified, download date, size and sha256) and each input file of the repository (its path there, size and sha256).
- `built_by` is the builder script and its last commit, 7 characters.
- `counts`, per build, is the build report:

  | Key | Holds |
  | --- | --- |
  | `rows` | the table's rows, by accession prefix |
  | `dropped_prefix`, `dropped_chromosome` | the source rows left out: another prefix, or off chr1-22, X and Y |
  | `mane_select`, `mane_plus_clinical` | how many rows have each mark |
  | `mane_version_differences` | how many MANE accessions the table has at another version |
  | `mane_left_out` | the MANE Select transcripts that the table lacks |
  | `vs_2015` | how many rows are `identical` to, `changed` from and `new` since the 2015 table, and how many of its rows are `gone` |
  | `renamed_genes` | how many different pairs of an old and a new gene name there are, over the accessions that both tables hold |
  | `required` | per list of transcripts that the build requires (here the MSK kinase table): how many it names (`transcripts`), and how many of those it names with a version are at another one in the table (`version_differences`) |
  | `cosmic_untranslated` | the COSMIC symbols that are not gene names of the table |
  | `cosmic_other_chromosome` | the Census symbols whose `GeneID` MANE places on another chromosome |
  | `cosmic_shared_names` | each name that two or more Census symbols share after translation |

### Rebuild the set

Run the two steps from the root of a clone, with the builder committed and unchanged. The 2015 hg19 table is an LFS file, so fetch it first ([Builds](<https://rhshah.github.io/iAnnotateSV/1.9/guides/builds/index.md>)). `CACHE` is a folder outside the repository, for the downloads.

```bash
python scripts/build_reference_set.py fetch --pins scripts/pins/refseq-2026-12.json --cache CACHE  # (1)!
python scripts/build_reference_set.py build --name refseq-2026-12 \
    --pins scripts/pins/refseq-2026-12.json --cache CACHE \
    --table-2015 hg19=iAnnotateSV/data/references/hg19.sv.table.txt \
                 hg38=iAnnotateSV/data/references/hg38.sv.table.txt \
    --kinase-table iAnnotateSV/data/profiles/msk/kinase_domains_hg19_genomic.tsv \
    --census iAnnotateSV/data/cosmic/cancer_gene_census.tsv \
    --fusion-counts iAnnotateSV/data/cosmic/cosmic_fusion_counts.tsv \
    --out iAnnotateSV/data/reference_sets  # (2)!
```

1. Downloads each pinned file that `CACHE` lacks, checks its sha256 and records the download in `CACHE/fetch.json`. Run it by hand: in this project, each file not downloaded before needs the owner's OK.
2. Reads only `CACHE` and the files given. It writes the folder `refseq-2026-12/` and prints the build report.
3. The build stops when a cached file's sha256 differs from its pin, when the builder differs from its last commit, and when an input path is not a file of the repository. `set.json` names each input by its path there.
4. It also stops, with one line per problem, in each of these cases:

   - A row fails the checks of its structure.
   - A row has the accession, chromosome, strand, exon starts and ends and coding bounds of a 2015 row, but not its `txStart`, `txEnd`, `exonCount` and `exonFrames`. The gene name is not compared.
   - A required transcript is not in the table.
   - On hg38, a MANE Select transcript is not in the UCSC source table.
   - A COSMIC symbol takes different names on the two builds.
5. The same inputs give the same lists and COSMIC files byte for byte, and the same tables once decompressed. The `.gz` tables are the same bytes only with the same zlib: another zlib can compress them differently, which changes their sha256 in `set.json`. `set.json` also records the download dates and the server's Last-Modified from your `fetch`, and the builder's commit.
6. A Python without a certificate store, such as one that uv installed on macOS, fails `fetch` with `CERTIFICATE_VERIFY_FAILED`. Set `SSL_CERT_FILE` to a CA bundle. Do not turn certificate verification off.

## The manifests

A manifest is a JSON file. A run reads the manifest of its profile and of that profile's set at the start.

`set.json` has these fields:

| Field | Value |
| --- | --- |
| `format` | `1` |
| `name` | the folder name |
| `description` | one sentence |
| `builds` | one object per build. Each holds the paths `table`, `kinase_fallback_list`, `cosmic_census` and `cosmic_fusion_counts`, and in a built set `default_list`; `sha256`, the sha256 of each of those files; and `sources`, empty in `refseq-2015`. |
| `built_by` | in a built set only: the builder script and its commit |
| `counts` | in a built set only: the build report, per build |

A built set is one with `built_by`, such as `refseq-2026-12`. It must have `counts` and a `default_list` for each build; another set has none of the three.

`profile.json` has these fields:

| Field | Value |
| --- | --- |
| `format` | `1` |
| `name` | the folder name |
| `description` | one sentence |
| `reference_set` | the name of a set |
| `transcript_list` | a path; `"reference-set"` for the set's default list of the build; or `null` for no list |
| `wording` | `null` for no MSK wording, or an object: `rules`, which is `"msk"`; the paths `transcripts`, `hotspots`, `tumour_suppressors`, `kinase_domains_cds` and `oncokb_fallback_fusions`; and `sha256`, the sha256 of each of those five files |

- Each path is relative to `iAnnotateSV/data/`. When the environment variable `IANNOTATESV_DATA_DIR` is set and holds the file, the run reads that copy.
- A profile with `"reference-set"` on a set without a default list stops the run; the message says to give a list with `-c`.
- Another key, a missing key, a `format` other than `1`, or a file that is not JSON stops the run. The message names the manifest, as in `iAnnotateSV: manifest PATH: unknown key KEY`.
- A file that a manifest names and the run reads must exist, or the run stops: `iAnnotateSV: manifest PATH: FIELD names FILE, which does not exist`. A Git LFS pointer file stops it too (D12).
- The run checks the wording files at the start. It checks the set's files for its own build only, and only those it reads.
- `--profile` takes only the names of the shipped profiles. The manifests are package data, not user files.
- `scripts/check_data.py` checks every manifest before a release: each names files that exist, with the sha256 that it gives.

The `msk-legacy` manifest, as the package holds it:

```json
{
  "format": 1,
  "name": "msk-legacy",
  "description": "The 2015 tables, the MSK list of sv_annotator with cv6 winning, and the MSK wording (sv_annotator parity).",
  "reference_set": "refseq-2015",
  "transcript_list": "profiles/msk/canonical_transcripts.tsv",
  "wording": {
    "rules": "msk",
    "transcripts": "profiles/msk/canonical_transcripts.tsv",
    "hotspots": "profiles/msk/hotspots.txt",
    "tumour_suppressors": "profiles/msk/tumour_suppressors.txt",
    "kinase_domains_cds": "profiles/msk/kinase_domains_cds.tsv",
    "oncokb_fallback_fusions": "profiles/msk/oncokb_fusions_2019-01.tsv",
    "sha256": {
      "transcripts": "ede643d2c143353c6bfb620c9bbfbcb66424b12b59a185a3555e2d7736abb98c",
      "hotspots": "39a5a5501578f3712efbb84a51cf5bd809b01ea8930430d090900d99afd35a8d",
      "tumour_suppressors": "e7fe09eb7a595bb9c0fcd5387ff53f41d3cb1a355d443d8f02de13d87e906ef7",
      "kinase_domains_cds": "8c8addd7833e75a0085f93096304acb3dcfaaa72c4f45cf62160f1257eddff1d",
      "oncokb_fallback_fusions": "b00cd56e2971b264e79c25bf4035c5604c25467b2ac57f2549592a9531a27c56"
    }
  }
}
```

## The run-start log

At the start of a run, the log names the profile, the set and each file that the run reads from them, with its sha256. Each line is at INFO level. The profile and the set come first. Then come the lines of the table, the transcript list, the kinase fallback list, the COSMIC files and the wording files, in that order: a `reads` line for a file from the profile or the set, or the line of the flag that replaced it.

| Line | When |
| --- | --- |
| `iAnnotateSV: profile NAME: MANIFEST` | always |
| `iAnnotateSV: reference set NAME: MANIFEST` | always |
| `iAnnotateSV: reads FIELD PATH, sha256 HEX` | for each file that the run reads from the profile or the set |
| `iAnnotateSV: -rf replaces the set's table: PATH` | with `-rf` |
| `iAnnotateSV: -c replaces the profile's transcript list: PATH` | with `-c` |
| `iAnnotateSV: -a drops the profile's transcript list` | with `-a`, no `-c`, and a profile that has a list |
| `iAnnotateSV: -cc replaces the set's cosmic_census: PATH` | with `-cc` |
| `iAnnotateSV: -cct replaces the set's cosmic_fusion_counts: PATH` | with `-cct` |

`FIELD` is `table`, `transcript_list`, `default_list`, `kinase_fallback_list`, `cosmic_census`, `cosmic_fusion_counts` or `wording.NAME`. With `--profile default`, the list's line is `reads default_list`. The run reads, and logs:

- the set's table, unless `-rf` gives one. With the MSK wording and an `-rf` table that lacks one of the kinase transcripts (an Ensembl table), the kinase-domain step reads the set's table too, with no line in this log;
- the profile's transcript list (for `default`, the set's default list), unless `-c` or `-a` is given;
- the kinase fallback list, when the run has a transcript list;
- the COSMIC files, unless `--no-external` is given or `-cc` and `-cct` replace them;
- the profile's wording files, when it has the MSK wording.

A file from the package whose sha256 differs from its manifest gets one warning, and the run goes on: `iAnnotateSV: PATH differs from its manifest MANIFEST: sha256 ACTUAL, expected EXPECTED`. A file read from `IANNOTATESV_DATA_DIR` is logged with its sha256, but not compared.

## The fit check

Once a run has read the transcript table and the lists, and before it annotates the first SV, the fit check compares the lists with the table. It reports the names that the table does not have. Each line starts with `iAnnotateSV: fit check, LABEL:`.

| `LABEL` | It checks | The rest of the line |
| --- | --- | --- |
| `transcript list`, `kinase fallback list` | each listed gene's transcript | `N of TOTAL listed transcripts are not in this table: NAMES; CONSEQUENCE` |
| the same | each listed gene whose transcript the table has under another gene name | `N listed genes have another name in this table: NAMES; the list does not reach them` |
| `panel`, `hotspots`, `tumour suppressors`, `fallback fusions`, `kinase domains` | the gene names of the MSK wording | `N of TOTAL genes are not gene names in this table: NAMES` |
| `kinase domains`, `breakpoint file` | the transcripts of the MSK kinase domains, and of a breakpoint transcript file | `N of TOTAL transcripts are not in this table: NAMES` |

- `CONSEQUENCE` is `their genes fall back to the lowest zone` for the transcript list, and `their genes get no kinase domain` for the kinase fallback list.
- Transcripts are compared without their versions (D7).
- A kind with nothing to report writes no line. A misfit never stops the run.

Only your own files get a warning. A file in the package's `data` folder is shipped, also when `-c` or `-rf` names it, by an absolute or a relative path. A file in `IANNOTATESV_DATA_DIR` that you give with `-c` or `-rf` is your own.

- With `-rf` and a table of your own, every kind is a warning, except the transcripts of the MSK kinase domains.
- With `-c` and a list of your own, the transcript list or the breakpoint file is a warning.
- Every other line is at INFO level. It gives the count, with `(names at DEBUG)` in place of the names; on the two lines of a list, `; CONSEQUENCE` or `; the list does not reach them` follows it. These are the known misfits of the shipped files, so a run on shipped files only writes no fit-check warning.
- The transcripts of the MSK kinase domains are always at INFO level. The run places a domain whose transcript the table lacks on the set's table ([Kinase domains](<https://rhshah.github.io/iAnnotateSV/1.9/guides/msk-profile/index.md#kinase-domains>)).
- A warning names the first 10 in sorted order, then `...` if there are more. After each line, a DEBUG line in the log file names all of them.

The [first run](<https://rhshah.github.io/iAnnotateSV/1.9/get-started/first-run/index.md>) gives `-c` the shipped cv6 list on hg19. Its fit check logs this line at INFO level, and the DEBUG line after it names the two genes, `C15orf55 (NUTM1 here)` and `MYCL1 (MYCL here)`:

```text
iAnnotateSV: fit check, transcript list: 2 listed genes have another name in this table (names at DEBUG); the list does not reach them
```

To reach such a gene, list it under the name that the table uses.
