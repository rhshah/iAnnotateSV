# Output

The files a run writes, and every column of them in order, with its meaning and an example from the goldens.

## Files

With `-ofp PREFIX -o DIR`, a run writes these files:

| File | Holds |
| --- | --- |
| `DIR/PREFIX_functional.txt` | The functional columns: the gene, transcript and site of each breakpoint, and the `fusion` text. Tab-separated. |
| `DIR/PREFIX_Annotated.txt` | The functional columns, then the 10 external columns. Tab-separated. |
| `DIR/PREFIX_Annotated.xlsx` | The same table as `PREFIX_Annotated.txt`, on the sheet `Annotated_SVs`. |
| `DIR/PREFIX_Annotated.json` | The same table as `PREFIX_Annotated.txt`, as JSON. |
| `DIR/PREFIX_iAnnotateSV.log` | The log of the run. |

With `--no-external`, the run writes `PREFIX_functional.txt` and the log only ([External annotations](<https://rhshah.github.io/iAnnotateSV/stable/guides/external/index.md#skip-them>)). With `-c` as well, the two kinase-domain columns are present and empty.

## Functional columns

`PREFIX_functional.txt` has 13 columns without `-c` and 15 with `-c`. `PREFIX_Annotated.txt` starts with the same columns. The column "With" says when a column is present.

| Column | With | Meaning | Example |
| --- | --- | --- | --- |
| `chr1` | always | The chromosome of breakpoint 1, as the input writes it. | `12` |
| `pos1` | always | The position of breakpoint 1, 1-based. | `12026474` |
| `str1` | always | The [read strand](<https://rhshah.github.io/iAnnotateSV/stable/concepts/strands/index.md#read-strands>) at breakpoint 1: `0` top (plus, reference), `1` bottom (minus). | `0` |
| `chr2` | always | The chromosome of breakpoint 2, as the input writes it. | `12` |
| `pos2` | always | The position of breakpoint 2, 1-based. | `12027168` |
| `str2` | always | The read strand at breakpoint 2. | `1` |
| `gene1` | always | The gene of the transcript chosen for breakpoint 1. An intergenic breakpoint names the gene of the nearest transcript. | `EWSR1` |
| `transcript1` | always | The transcript chosen for breakpoint 1. Auto mode picks it ([Transcripts](<https://rhshah.github.io/iAnnotateSV/stable/guides/transcripts/index.md>)). With `-c`, it is the listed transcript when that one covers the breakpoint, and otherwise the transcript with the lowest [zone code](<https://rhshah.github.io/iAnnotateSV/stable/concepts/sites-and-zones/index.md#zones>). | `NM_001163285` |
| `site1` | always | Where breakpoint 1 falls on the transcript: exon, intron, UTR or intergenic (`IGR`), with the transcript strand, the exon number and the [distance](<https://rhshah.github.io/iAnnotateSV/stable/concepts/sites-and-zones/index.md#distances>). Every form is in [Site text](<https://rhshah.github.io/iAnnotateSV/stable/concepts/sites-and-zones/index.md#site-text>). | `Intron of EWSR1(+):131bp after exon 10` |
| `kinase_domain1` | `-c` only | Whether gene 1 keeps its kinase domain: `Kinase Domain Included`, `Partial Kinase Domain Included` or `Kinase Domain Not Included`. Empty unless the SV is a fusion with partners in braces and the transcript has a UniProt protein-kinase domain. With a gene list, this transcript is the gene's in the `-c` list, else in `canonical_transcripts.txt`, so it can differ from `transcript1` or `transcript2`. | `Partial Kinase Domain Included` |
| `gene2` | always | The gene of the transcript chosen for breakpoint 2. | `ERG` |
| `transcript2` | always | The transcript chosen for breakpoint 2. | `NM_001243429` |
| `site2` | always | Where breakpoint 2 falls on the transcript. | `Intron of ERG(-):394bp after exon 4` |
| `kinase_domain2` | `-c` only | Whether gene 2 keeps its kinase domain, as `kinase_domain1`. | `Kinase Domain Included` |
| `fusion` | always | What the SV does to the genes: a protein or transcript fusion with its frame and its partners in braces, 5′ gene first; a deletion, duplication or inversion within one gene; `Antisense Fusion`; or `-`. See [Fusions and frame](<https://rhshah.github.io/iAnnotateSV/stable/concepts/fusions-and-frame/index.md>). | `Protein Fusion: in frame  {EWSR1:ERG}` |

A breakpoint that cannot be annotated, such as one on chromosome `MT`, has `-` as its gene, transcript and site. Its row's `fusion` is then `-` (D6).

## External columns

`PREFIX_Annotated.txt` adds these 10 columns after the functional ones: 23 columns without `-c`, 25 with `-c`.

| Column | With | Meaning | Example |
| --- | --- | --- | --- |
| `Cosmic_Fusion_Counts` | always | The count of the gene pair, in either order, in `data/cosmic/cosmic_fusion_counts.tsv`. Empty when the pair is not listed. | `6` |
| `repName-repClass-repFamily:-site1` | always | The repeats that contain breakpoint 1, from the repeat file. | `MIRc-480-+` |
| `repName-repClass-repFamily:-site2` | always | The repeats that contain breakpoint 2. | `AluSx-2175-+` |
| `CC_Chr_Band` | always | The chromosome band of each gene in the COSMIC Cancer Gene Census. | `site1:7q34<=>site2:7q34` |
| `CC_Tumour_Types(Somatic)` | always | The Census tumour types with somatic mutations in each gene. | `site1:breast` |
| `CC_Cancer_Syndrome` | always | The Census cancer syndrome of each gene. | `site2:juvenile polyposis` |
| `CC_Mutation_Type` | always | The Census mutation types of each gene. | `site1:T<=>site2:T` |
| `CC_Translocation_Partner` | always | The Census translocation partners of each gene. | `site2:"AKAP9, KIAA1549"` |
| `DGv_Name-DGv_VarType-site1` | always | The DGV entries that contain breakpoint 1, as name and variant type. | `nsv871610-Gain<=>nsv832203-Loss` |
| `DGv_Name-DGv_VarType-site2` | always | The DGV entries that contain breakpoint 2. | `esv28734-Loss` |

- The repeat columns are named `repName-repClass-repFamily`, but they hold the repeat file's `repName-score-strand`, as in `AluSx-2175-+`. This is kept as is; it is not a defect.
- A cell with several hits joins them with `<=>`.
- A Census cell has one entry for each breakpoint whose gene is in the Census, marked `site1:` or `site2:`.
- The repeat reader skips the first row of the hg19 repeat file, so the first repeat of that file is never reported (D13, open until roadmap L3).

> [!WARNING]
>
> Only hg19 has repeat, DGV and UniProt files. On hg18 and hg38 the repeat and DGV columns, and with `-c` the kinase-domain columns, are present and empty. The run logs one warning for each missing file ([Builds](<https://rhshah.github.io/iAnnotateSV/stable/guides/builds/index.md>)). On hg19 the repeat and DGV columns are also empty when the input writes chromosomes with `chr` ([Input](<https://rhshah.github.io/iAnnotateSV/stable/reference/input/index.md#columns>)).

## Examples

The first three rows of `tests/fixtures/golden/hg19_auto_functional.tsv`, the golden output for `iAnnotateSV/data/test/bigTestData.txt` in auto mode:

| `gene1` | `site1` | `gene2` | `site2` | `fusion` |
| --- | --- | --- | --- | --- |
| ETV6 | Intron of ETV6(+):4Kb after exon 5 | ETV6 | Intron of ETV6(+):4Kb after exon 5 | Deletion within intron |
| PIK3CD | Intron of PIK3CD(+):86bp after exon 19 | PIK3CD | Intron of PIK3CD(+):87bp after exon 20 | Antisense Fusion |
| SDHC | Intron of SDHC(+):953bp before exon 4 | SDHC | Intron of SDHC(+):123bp before exon 4 | \- |

The same three SVs in `tests/fixtures/golden/hg19_auto_annotated.tsv`, with five of the external columns:

| `repName-repClass-repFamily:-site1` | `repName-repClass-repFamily:-site2` | `CC_Chr_Band` | `CC_Mutation_Type` | `DGv_Name-DGv_VarType-site1` |
| --- | --- | --- | --- | --- |
|  | AluSx-2175-+ | site1:12p13 \<=\>site2:12p13 | site1:T\<=\>site2:T | nsv832331-Loss\<=\>nsv516796-Loss\<=\>esv2554143-Deletion\<=\>esv2354690-Deletion\<=\>nsv512255-Loss\<=\>esv2745562-Deletion\<=\>nsv826257-Loss\<=\>nsv826256-Loss |
|  |  |  |  | nsv871610-Gain\<=\>nsv832203-Loss |
|  | AluSx-863-+ | site1:1q21 \<=\>site2:1q21 | site1:"Mis, N, F"\<=\>site2:"Mis, N, F" |  |

## For agents

The output rule says where new columns go and which cells may change. It is in [`output-contract.md`](<https://github.com/rhshah/iAnnotateSV/blob/develop/.agents/rules/output-contract.md>).
