# External annotations

A run adds 10 columns from repeat, DGV and COSMIC files after `fusion`, before the appended columns. With a transcript list, from the profile or `-c`, it also adds two kinase-domain columns from a UniProt file, right after `site1` and `site2`.

## Sources

| Columns | Source file in `data/` | Option | Matched by |
| --- | --- | --- | --- |
| `repName-repClass-repFamily:-site1`, `-site2` | `repeat_region/BUILD_repeatRegion.npz` | `-rr` | Chromosome and position: the repeats that contain each breakpoint. |
| `DGv_Name-DGv_VarType-site1`, `-site2` | `database_of_genomic_variants/BUILD_DGv_Annotation.tsv` | `-dgv` | Chromosome and position: the DGV entries that contain each breakpoint. |
| `CC_Chr_Band`, `CC_Tumour_Types(Somatic)`, `CC_Cancer_Syndrome`, `CC_Mutation_Type`, `CC_Translocation_Partner` | `cosmic/cancer_gene_census.tsv` (COSMIC Cancer Gene Census) | `-cc` | Gene name: `gene1` and `gene2` against the Census symbol. |
| `Cosmic_Fusion_Counts` | `cosmic/cosmic_fusion_counts.tsv` (COSMIC fusion counts) | `-cct` | Gene pair: `gene1` and `gene2`, in either order. |
| `kinase_domain1`, `kinase_domain2` (with a transcript list) | `UcscUniprotdomainInfo/BUILD.uniprot.spAnnot.table.txt` | `-u` | A transcript and its UniProt protein-kinase domain. With a gene list, the transcript is the gene's in that list, else in the reference set's kinase fallback list, so it can differ from `transcript1` or `transcript2`. |

- `BUILD` is the value of `-r`. Only hg19 has repeat, DGV and UniProt files, so on hg18 and hg38 those columns are empty ([Builds](<https://rhshah.github.io/iAnnotateSV/1.9/guides/builds/index.md>)).
- The COSMIC files are the same for every build of a set. The reference set names them ([Reference sets](<https://rhshah.github.io/iAnnotateSV/1.9/reference/reference-sets/index.md>)): the two paths above are those of `refseq-2015`, and `refseq-2026-12` has its own pair, with the gene names of its tables.
- Each option names another file in place of the bundled one. The run stops when the file is missing or is a Git LFS pointer; until 2.0.0 the old hg19 repeat path is an exception ([see below](<#repeat-file-formats>)).
- A malformed file also stops the run, with a message that names the file. The entry on faster runs in the [Changelog](<https://rhshah.github.io/iAnnotateSV/1.9/changelog/index.md>) lists what counts as malformed.
- A repeat file needs no header line. Its first line is a header, and is skipped, when it has fewer than three fields or its start or end (the second and third fields) is not an integer, as in `chrom  start  end`. Otherwise it is a repeat and is checked like every other line. Before 1.6.2 the first line was always skipped, so the first repeat of the hg19 file, AluSp at chr1:16,777,161-16,777,470, was never reported (D13).
- Repeat and DGV files have 0-based starts, as in UCSC's tables, and 1-based ends ([Coordinates](<https://rhshah.github.io/iAnnotateSV/1.9/concepts/coordinates/index.md#repeat-and-dgv-starts>)).
- A DGV file has the chromosome in its first field, whatever its header says, and a header line naming `chromStart`, `chromEnd`, `name` and `varType`. A header without those names gets UCSC's positions for them, with a warning.
- The repeat and DGV lookups drop a `chr` prefix, so input written with `chr7` or `7` gets the same hits. Before 1.6.0, `chr` left these columns empty (D15, [Input](<https://rhshah.github.io/iAnnotateSV/1.9/reference/input/index.md#columns>)).

[External columns](<https://rhshah.github.io/iAnnotateSV/1.9/reference/output/index.md#external-columns>) gives the meaning of each column, with examples. [Data files](<https://rhshah.github.io/iAnnotateSV/1.9/reference/data/index.md>) gives the source and version of each file.

## Repeat file formats

`-rr` takes a text file of six tab-separated fields (`chrom start end repName score strand`) or its compact `.npz` form, which the bundled hg19 file uses. A path that ends in `.npz` is read as that form. `ResourceIntervals.py` converts between the two:

```bash
python "$pkg/ResourceIntervals.py" to-text repeat "$pkg/data/repeat_region/hg19_repeatRegion.npz" hg19_repeats.tsv  # (1)!
python "$pkg/ResourceIntervals.py" to-npz repeat my_repeats.tsv my_repeats.npz
```

1. `$pkg` is the package folder ([Install](<https://rhshah.github.io/iAnnotateSV/1.9/get-started/install/index.md#call-the-command-line>)).

`-dgv` (`-d` in `AddExternalAnnotations.py`) takes a `.npz` too, made with `to-npz dgv`.

The default `-rr` file name ends in `.npz`. So a `repeat_region/BUILD_repeatRegion.tsv` of your own in `IANNOTATESV_DATA_DIR` is not read by default: convert it to `BUILD_repeatRegion.npz` in the same folder, or pass it with `-rr`.

Until 2.0.0, the old path still works: when you give a path to a `hg19_repeatRegion.tsv` that does not exist and `hg19_repeatRegion.npz` is beside it, the run reads the `.npz` and logs one warning.

## Kinase domains

With a transcript list, from the profile or `-c`, the run adds `kinase_domain1` after `site1` and `kinase_domain2` after `site2`. They say whether each partner of a fusion keeps its kinase domain: `Kinase Domain Included`, `Partial Kinase Domain Included` or `Kinase Domain Not Included`. The kinase step also reads the reference set's kinase fallback list, for a gene that a gene list does not name: `canonicalInfo/canonical_transcripts.txt` in `refseq-2015`, and the MANE Select list in `refseq-2026-12`. Without a list, the two columns are absent.

- Only a row whose `fusion` names partners in braces, `{A:B}`, can get a value. Every other row, a row with `fusion` `-` included, gets two empty cells.
- These columns are not the kinase sentence of the MSK profile's `Note`. The profile places its own kinase domains on the build in use, with or without a list ([Kinase domains](<https://rhshah.github.io/iAnnotateSV/1.9/guides/msk-profile/index.md#kinase-domains>)).

## Skip them

`--no-external` skips the repeat, DGV, COSMIC and kinase-domain annotations. The run writes `PREFIX_functional.txt` and its log only. With a transcript list, the two kinase-domain columns are present and empty.

## Add them later

`AddExternalAnnotations.py` adds the 10 external columns to a `_functional.txt` file. `iAnnotateSV.py` runs it as its last step; you can run it on its own, for example on the output of a `--no-external` run:

```bash
python "$pkg/AddExternalAnnotations.py" \
    -r "$pkg/data/repeat_region/hg19_repeatRegion.npz" \
    -d "$pkg/data/database_of_genomic_variants/hg19_DGv_Annotation.tsv" \
    -c "$pkg/data/cosmic/cancer_gene_census.tsv" \
    -cct "$pkg/data/cosmic/cosmic_fusion_counts.tsv" \
    -s out/cv6_functional.txt \
    -ofp cv6_Annotated \
    -o out
```

- Its options differ from those of `iAnnotateSV.py`: here `-r` is the repeat file, `-d` the DGV file and `-c` the Census file. All seven options are required.
- It writes `out/cv6_Annotated.txt`, `.xlsx` and `.json`. On the first-run output, `cv6_Annotated.txt` equals the golden `tests/fixtures/golden/hg19_cv6_annotated.tsv`.
- `--missing-ok` reads a missing repeat or DGV file as empty. `iAnnotateSV.py` passes it, so a build without those files still runs.
- It does not add the kinase-domain columns: `iAnnotateSV.py` adds those with a transcript list.

[AddExternalAnnotations.py](<https://rhshah.github.io/iAnnotateSV/1.9/reference/cli/index.md#addexternalannotationspy>) lists every option.
