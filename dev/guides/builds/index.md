# Builds

`-r` names the genome build: `hg19`, `hg38` or `hg18`. Another value stops the run, with exit status 1. The build picks the transcript table and the repeat, DGV, UniProt and cytoband files. Only hg19 has all of them.

Without `-rf`, the transcript table is the one that the profile's reference set names for the build. Every profile uses the set `refseq-2015`, whose tables are the RefSeq tables below ([Reference sets](<https://rhshah.github.io/iAnnotateSV/dev/reference/reference-sets/index.md>)).

| Data | File in `data/` | In a clone |
| --- | --- | --- |
| Transcript table | `references/hg19.sv.table.txt` | LFS |
| Repeat file | `repeat_region/hg19_repeatRegion.npz` | LFS |
| DGV file | `database_of_genomic_variants/hg19_DGv_Annotation.tsv` | LFS |
| UniProt file, read with a transcript list | `UcscUniprotdomainInfo/hg19.uniprot.spAnnot.table.txt` | LFS |
| Cytoband file | `cytoband/cytoband_hg19.tsv` | plain git |

- Every external column can be filled.
- Chromosomes can be written with or without `chr`, as `12` or `chr12`. Before 1.6.0, `chr` left the repeat and DGV columns empty (D15, [Input](<https://rhshah.github.io/iAnnotateSV/dev/reference/input/index.md#columns>)).

In a clone, fetch the four LFS files:

```bash
git lfs pull --include "iAnnotateSV/data/references/hg19.sv.table.txt,iAnnotateSV/data/repeat_region/*,iAnnotateSV/data/database_of_genomic_variants/*,iAnnotateSV/data/UcscUniprotdomainInfo/*"
```

| Data | File in `data/` | In a clone |
| --- | --- | --- |
| Transcript table | `references/hg38.sv.table.txt` | plain git |
| Ensembl transcript table, for `--rna` with `-rf` | `references/ensembl_hg38.sv.table.txt.gz` | LFS |
| Cytoband file | `cytoband/cytoband_hg38.tsv` | plain git |
| Repeat, DGV and UniProt files | none |  |

- The repeat and DGV columns are empty, and with a transcript list the kinase-domain columns are empty. The run logs one warning for each missing file. hg38 gets these files in roadmap L4.
- The COSMIC columns are filled: they do not depend on the build.
- `cytoband1` and `cytoband2` are filled. The MSK profile places its kinase domains on hg38, so its `Note` can say whether a fusion keeps a kinase domain ([MSK profile and OncoKB](<https://rhshah.github.io/iAnnotateSV/dev/guides/msk-profile/index.md#kinase-domains>)).
- The Ensembl table has Ensembl ids without a version, such as `ENST00000318522`. Use it for RNA fusions ([RNA fusions](<https://rhshah.github.io/iAnnotateSV/dev/guides/rna/index.md>)).

In a clone, `-r hg38` needs no LFS file. For the Ensembl table, fetch one file:

```bash
git lfs pull --include "iAnnotateSV/data/references/ensembl_hg38.sv.table.txt.gz"
```

| Data | File in `data/` | In a clone |
| --- | --- | --- |
| Transcript table | `references/hg18.sv.table.txt` | plain git |
| Repeat, DGV, UniProt and cytoband files | none |  |

- The repeat and DGV columns are empty, and with a transcript list the kinase-domain columns are empty, as on hg38.
- `cytoband1` and `cytoband2` are empty, and the run logs one warning.
- In a clone, `-r hg18` needs no LFS file.

## Files that every build uses

These files are in plain git, so a clone has them without an LFS download:

- the COSMIC files, `cosmic/cancer_gene_census.tsv` and `cosmic/cosmic_fusion_counts.tsv`;
- the transcript lists in `canonicalInfo/`;
- the profiles in `profiles/`, with the MSK wording's files in `profiles/msk/`;
- the reference set's manifest, `reference_sets/refseq-2015/set.json`;
- the test SVs in `test/`.

A pip or Docker install holds every file of every build. [Data files](<https://rhshah.github.io/iAnnotateSV/dev/reference/data/index.md>) gives the source and version of each file.

> [!WARNING]
>
> Never run a full `git lfs pull`. Fetch only the files of your build with `git lfs pull --include`. A file that is still a pointer stops the run with an error that names it (D12).
