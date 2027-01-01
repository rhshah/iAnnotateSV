# Output

The files a run writes, and every column of them in order, with its meaning and an example from the goldens.

## Files

With `-ofp PREFIX -o DIR`, a run writes these files:

| File | Holds |
| --- | --- |
| `DIR/PREFIX_functional.txt` | The functional columns: the gene, transcript and site of each breakpoint, the `fusion` text, then the appended columns. Tab-separated. |
| `DIR/PREFIX_Annotated.txt` | The functional columns up to `fusion`, then the 10 external columns, then the appended columns. Tab-separated. |
| `DIR/PREFIX_Annotated.xlsx` | The same table as `PREFIX_Annotated.txt`, on the sheet `Annotated_SVs`. |
| `DIR/PREFIX_Annotated.json` | The same table as `PREFIX_Annotated.txt`, as JSON. |
| `DIR/PREFIX_iAnnotateSV.log` | The log of the run. |

With `--no-external`, the run writes `PREFIX_functional.txt` and the log only ([External annotations](<https://rhshah.github.io/iAnnotateSV/dev/guides/external/index.md#skip-them>)). With a transcript list as well, the two kinase-domain columns are present and empty.

## Functional columns

`PREFIX_functional.txt` has 26 columns without a transcript list and 28 with one, from the profile or `-c`. The last 13 are the appended columns, from `svtype` on. `PREFIX_Annotated.txt` starts with the columns up to `fusion` and ends with the appended ones.

The column "With" says when a column is present: `always`, or `-c only`. `-c only` means with a transcript list, from the profile or `-c` ([Profiles](<https://rhshah.github.io/iAnnotateSV/dev/guides/profiles/index.md>)). `--profile legacy` (or `none`) and `--profile default` leave out the last four columns, the MSK profile's `Note`, `Annotation`, `Position` and `oncokb_sv_type`: `PREFIX_functional.txt` then has 22 columns, 24 with a list. `default` has a list unless `-a` drops it.

| Column | With | Meaning | Example |
| --- | --- | --- | --- |
| `chr1` | always | The chromosome of breakpoint 1, as the input writes it. | `12` |
| `pos1` | always | The position of breakpoint 1, 1-based. | `12026474` |
| `str1` | always | The [read strand](<https://rhshah.github.io/iAnnotateSV/dev/concepts/strands/index.md#read-strands>) at breakpoint 1: `0` top (plus, reference), `1` bottom (minus). | `0` |
| `chr2` | always | The chromosome of breakpoint 2, as the input writes it. | `12` |
| `pos2` | always | The position of breakpoint 2, 1-based. | `12027168` |
| `str2` | always | The read strand at breakpoint 2. | `1` |
| `gene1` | always | The gene of the transcript chosen for breakpoint 1. An intergenic breakpoint names the gene of the nearest transcript. | `EWSR1` |
| `transcript1` | always | The transcript chosen for breakpoint 1. Auto mode picks the one with the lowest [zone code](<https://rhshah.github.io/iAnnotateSV/dev/concepts/sites-and-zones/index.md#zones>), then the nearest site ([Auto mode](<https://rhshah.github.io/iAnnotateSV/dev/guides/transcripts/index.md#auto-mode>)). With a transcript list, it is the listed transcript when that one covers the breakpoint, and otherwise the transcript with the lowest zone code. | `NM_001163285` |
| `site1` | always | Where breakpoint 1 falls on the transcript: exon, intron, UTR, promoter or intergenic (`IGR`), with the transcript strand, the exon number and the [distance](<https://rhshah.github.io/iAnnotateSV/dev/concepts/sites-and-zones/index.md#distances>). Every form is in [Site text](<https://rhshah.github.io/iAnnotateSV/dev/concepts/sites-and-zones/index.md#site-text>). | `Intron of EWSR1(+):131bp after exon 10` |
| `kinase_domain1` | `-c` only | Whether gene 1 keeps its kinase domain: `Kinase Domain Included`, `Partial Kinase Domain Included` or `Kinase Domain Not Included`. Empty unless the SV is a fusion with partners in braces and the transcript has a UniProt protein-kinase domain. With a gene list, this transcript is the gene's in that list, else in the reference set's [kinase fallback list](<https://rhshah.github.io/iAnnotateSV/dev/reference/reference-sets/index.md>), so it can differ from `transcript1` or `transcript2`. | `Partial Kinase Domain Included` |
| `gene2` | always | The gene of the transcript chosen for breakpoint 2. | `ERG` |
| `transcript2` | always | The transcript chosen for breakpoint 2. | `NM_001243429` |
| `site2` | always | Where breakpoint 2 falls on the transcript. | `Intron of ERG(-):394bp after exon 4` |
| `kinase_domain2` | `-c` only | Whether gene 2 keeps its kinase domain, as `kinase_domain1`. | `Kinase Domain Included` |
| `fusion` | always | What the SV does to the genes: a protein or transcript fusion with its frame and its partners in braces, 5′ gene first; a deletion, duplication or inversion within one gene; `Antisense Fusion`; or `-`. Between two genes, a promoter on the side that keeps the gene's 5′ end is no partner ([A promoter on the 5′ side](<https://rhshah.github.io/iAnnotateSV/dev/concepts/fusions-and-frame/index.md#promoter-on-the-5-side>), D19). See [Fusions and frame](<https://rhshah.github.io/iAnnotateSV/dev/concepts/fusions-and-frame/index.md>). | `Protein Fusion: in frame  {EWSR1:ERG}` |
| `svtype` | always | The SV type: `DELETION`, `DUPLICATION`, `INVERSION` or `TRANSLOCATION`. It is the SV table's `SV_Type` or `svtype` value when that is a known type ([Input](<https://rhshah.github.io/iAnnotateSV/dev/reference/input/index.md#rules>)), and otherwise inferred from the chromosomes and the read strands. | `TRANSLOCATION` |
| `cdna1` | always | The HGVS c. position of breakpoint 1 on `transcript1`. A UTR, non-coding, intergenic or out-of-transcript breakpoint is written `chrN:g.POS`, as `chr1:g.247249102`. | `c.1042+131` |
| `cdna2` | always | The HGVS c. position of breakpoint 2 on `transcript2`. | `c.316+394` |
| `cytoband1` | always | The cytoband of breakpoint 1: arm and band. Empty when no single band holds the breakpoint, and on hg18, which has no cytoband file. | `q12.2` |
| `cytoband2` | always | The cytoband of breakpoint 2. | `q22.2` |
| `oncokb_known_fusion` | always | `True` or `False`: whether OncoKB knows the queried SV (its `variantExist`). Empty without an OncoKB answer ([OncoKB token](<https://rhshah.github.io/iAnnotateSV/dev/guides/msk-profile/index.md#give-an-oncokb-token>)). | empty: the goldens are made without a token |
| `oncokb_oncogenic` | always | OncoKB's oncogenic call, such as `Oncogenic`, `Likely Oncogenic` or `Unknown`. Empty without an answer, and when the text holds a character other than a letter, digit, space, underscore or hyphen: such a text could run as a formula in the XLSX. The run logs one warning for these. | empty |
| `oncokb_highest_level` | always | OncoKB's highest sensitive level, such as `LEVEL_1`. Empty when OncoKB gives none, without an answer, and under the character rule of `oncokb_oncogenic`. | empty |
| `oncokb_source` | always | `live` when OncoKB answered the row's query. Otherwise `fallback-2019-01` with the MSK wording (`msk`, `msk-legacy`), which then reads the known fusions from the bundled OncoKB list of January 2019, and empty without it (`legacy` or `none`, and `default`). | `fallback-2019-01` |
| `Note` | always | The MSK profile's note, in sv\_annotator's wording. It starts with `Note:`. Not written with `--profile legacy` (or `none`) or `default`. | `Note: The EWSR1 - ERG fusion involves EWSR1 exons 1 - 10 and ERG exons 5 - 9. The fusion is predicted to be in frame.` |
| `Annotation` | always | The MSK profile's annotation: the genes with their transcripts, then the c. positions, or the karyotype for a translocation. Not written with `--profile legacy` (or `none`) or `default`. | `EWSR1 (NM_001163285) - ERG (NM_001243429) fusion: t(21;22)(q22.2;q12.2)(chr21:g.39775034::chr22:g.29688289)` |
| `Position` | always | The MSK profile's position: the exons or introns at the breakpoints. Not written with `--profile legacy` (or `none`) or `default`. | `EWSR1 exon 10 to ERG exon 5` |
| `oncokb_sv_type` | always | `FUSION` for a known fusion, `vIII`, `CTD` or `KDD` for those EGFR alterations, else empty. Not written with `--profile legacy` (or `none`) or `default`. | `FUSION` |

A breakpoint that cannot be annotated, such as one on chromosome `MT`, has `-` as its gene, transcript and site. Its row's `fusion` is then `-` (D6), and its 13 appended cells are empty.

The run computes the appended columns on the transcript that it chose for each site. The four profile columns are empty, with one warning, for an SV that sv\_annotator's rules cannot word. [MSK profile and OncoKB](<https://rhshah.github.io/iAnnotateSV/dev/guides/msk-profile/index.md>) explains these columns, the OncoKB token and the profile.

## External columns

`PREFIX_Annotated.txt` puts these 10 columns after `fusion` and before the appended columns: 36 columns without a transcript list and 38 with one; with `--profile legacy` (or `none`) or `default`, 32 and 34.

| Column | With | Meaning | Example |
| --- | --- | --- | --- |
| `Cosmic_Fusion_Counts` | always | The count of the gene pair, in either order, in the fusion counts file of the reference set, or the `-cct` file. Empty when the pair is not listed. | `6` |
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

> [!WARNING]
>
> Only hg19 has repeat, DGV and UniProt files. On hg18 and hg38 the repeat and DGV columns, and with a transcript list the kinase-domain columns, are present and empty. The run logs one warning for each missing file ([Builds](<https://rhshah.github.io/iAnnotateSV/dev/guides/builds/index.md>)).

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
