# RNA fusions

Annotate fusion calls from RNA, such as those of STAR-Fusion or Arriba, on the Ensembl hg38 transcripts.

[![Two exon edges and the fusion RNA. EML4 is on the plus strand: breakpoint 2:42295516 is the last base of exon 13, before the intron that leads to exon 14. With --rna its site text is Junction of EML4(+): after exon 13; without --rna it is Exon 13 of EML4(+). ALK is on the minus strand: breakpoint 2:29223528 is the highest base of exon 20, which is its first base along the transcript, after the intron that comes from exon 19. With --rna its site text is Junction of ALK(-): before exon 20; without --rna it is Exon 20 of ALK(-). Below, the fusion RNA joins EML4 exon 13 to ALK exon 20, and the fusion column reads Protein Fusion: in frame {EML4:ALK}.](<https://rhshah.github.io/iAnnotateSV/1.9/assets/figures/rna-edge.svg>)](<https://rhshah.github.io/iAnnotateSV/1.9/assets/figures/rna-edge.svg>)

An RNA fusion call names the last base of the 5′ exon and the first base of the 3′ exon. With `--rna`, both are junctions, and the fusion takes the frame of the introns next to them.

## Write the SV table

An RNA caller reports each breakpoint on the edge of an exon:

- the 5′ partner's breakpoint is the last base of its exon, along the transcript;
- the 3′ partner's breakpoint is the first base of its exon, along the transcript.

On a `-` gene, the first base along the transcript is the highest position of the exon. So the ALK breakpoint above is the end of exon 20 on the chromosome, not its start.

Write the read strands as [RNA fusions](<https://rhshah.github.io/iAnnotateSV/1.9/concepts/strands/index.md#rna-fusions>) says: the 5′ partner matches its transcript strand and the 3′ partner does not. For EML4 (`+`, 5′) and ALK (`-`, 3′), both are `0`. The header and the EML4 to ALK row of the test file `tests/fixtures/rna_ids.sv.txt`:

```text
chr1    pos1    str1    chr2    pos2    str2    id1 id2
2   42295516    0   2   29223528    0   fusion_1A   fusion_1B
```

`id1` and `id2` are optional. They name the breakpoints for a breakpoint transcript file (next section).

## Run

```bash
python "$pkg/iAnnotateSV.py" --rna --no-external -r hg38 -rf "$pkg/data/references/ensembl_hg38.sv.table.txt.gz" -i fusions.txt -c transcripts.txt -ofp rna -o out  # (1)!
```

1. `$pkg` is the package folder ([Install](<https://rhshah.github.io/iAnnotateSV/1.9/get-started/install/index.md#call-the-command-line>)). Each option:

   - `--rna` describes a breakpoint on an exon edge that faces an intron as a [junction](<https://rhshah.github.io/iAnnotateSV/1.9/reference/glossary/index.md#junction>).
   - `--no-external` skips the repeat, DGV, COSMIC and kinase-domain annotations.
   - `-r hg38` names the build, and `-rf` the Ensembl hg38 transcript table that the package holds. Its ids are Ensembl ids without a version, such as `ENST00000318522`.
   - `-c transcripts.txt` is a breakpoint transcript file: one transcript per breakpoint id ([Transcripts](<https://rhshah.github.io/iAnnotateSV/1.9/guides/transcripts/index.md#one-transcript-per-breakpoint>)).

`transcripts.txt` for the SV above, the first lines of `tests/fixtures/rna_ids.transcripts.txt`:

```text
gene    transcript  id
EML4    ENST00000318522.14  fusion_1A
ALK ENST00000389048 fusion_1B
```

The run writes `rna_functional.txt` and `rna_iAnnotateSV.log`. `rna_functional.txt` ends with the 13 appended columns, the MSK profile's included ([MSK profile and OncoKB](<https://rhshah.github.io/iAnnotateSV/1.9/guides/msk-profile/index.md>)).

The tests check the site and fusion texts of this SV on three Ensembl hg38 transcripts, in `tests/fixtures/ensembl_hg38_mini.sv.table.txt`. In their case tables, the column `rna` is `1` for a run with `--rna` and `0` for a run without it. The rows of `tests/cases/sites.tsv`:

```text
chrom   pos rna match   expected    intron  why
2   42166352    0   exact   IGR: 3Kb before EML4(+)     D17: -d + 1 bases upstream of a + transcript
2   29921587    0   exact   Promoter of ALK(-):1bp from tx start        D17: upstream of a - transcript
```

The rows of `tests/cases/fusions.tsv`:

```text
chrom1  pos1    str1    chrom2  pos2    str2    rna expected    why
2   42295516    0   2   29223528    0   1   Protein Fusion: in frame  {EML4:ALK}    D2
2   29921587    1   2   42295517    1   0   -   D19: an ALK(-) promoter with str 1 (5' side) is no fusion partner
```

With `--rna`, both breakpoints are junctions, and the fusion is `in frame`. Without `--rna`, they are in the exons, and the fusion is `mid-exon`.

## Choose a profile

The Ensembl table has Ensembl ids, and the MSK list names RefSeq transcripts. So give an RNA run on this table a profile without a list ([Profiles](<https://rhshah.github.io/iAnnotateSV/1.9/guides/profiles/index.md>)):

| Columns | Profile |
| --- | --- |
| The gene, site and fact columns, without the MSK wording | `--profile legacy` |
| The MSK wording as well, as in 1.7.0's default run | `--profile msk-legacy -a`; the default, `--profile msk`, gives the same output |

- `-a` drops the list of `msk-legacy`. With `-c`, as in the run above, `-a` is ignored with one warning: leave it out.
- `--profile msk-legacy` without `-a` or `-c` reads the MSK list. The next section says what that does.

## Without `-c`

Without `-c` and without a profile's list, the run picks the transcript of each breakpoint: the lowest zone, then the nearest site ([Transcript pick](<https://rhshah.github.io/iAnnotateSV/1.9/reference/glossary/index.md#transcript-pick>)). So a junction comes before an intron of another transcript. An EML4 to ALK call on the Ensembl table, run without `-c`, names `ENST00000318522` and `ENST00000389048`. With the MSK wording, it gets its MSK columns.

- The MSK columns need no `-c` in an RNA run.
- With the MSK list, `data/profiles/msk/canonical_transcripts.tsv`, given with `-c` or read by `--profile msk-legacy`, a breakpoint in a gene the list names falls back to the transcript with the lowest zone, and the run logs one warning for each such breakpoint (a breakpoint in no listed gene takes that transcript without one). The list names RefSeq transcripts, which the Ensembl table lacks. The fit check counts them too: at INFO level with the list and the table from the package, and as a warning when the list or the table is your own ([The fit check](<https://rhshah.github.io/iAnnotateSV/1.9/reference/reference-sets/index.md#the-fit-check>)).
- An SV whose two coding breakpoints fall on two transcripts of one gene gets empty MSK columns, and the run logs one warning. To choose its transcripts, give `-c` Ensembl ids, as a gene list or a breakpoint transcript file.

Where genes on both strands cover a breakpoint in their bodies, `--rna` lets the read strands narrow its transcripts, with `-c` too ([RNA fusions](<https://rhshah.github.io/iAnnotateSV/1.9/concepts/strands/index.md#rna-fusions>)).

> [!WARNING]
>
> The Ensembl table lists many transcripts per gene. The transcript that auto mode picks can differ from the transcript of the call, and the site and fusion texts then describe that other transcript. Give a breakpoint transcript file for RNA calls when the transcript matters.

## Junctions

- A junction is in zone 2, the intron zone, and takes the frame of the intron next to it. So two junctions give a frame, as two intron breakpoints do ([Fusions and frame](<https://rhshah.github.io/iAnnotateSV/1.9/concepts/fusions-and-frame/index.md#frame>)).
- The edge of a UTR exon keeps its UTR text.
- The outer edges of the first and the last exon face no intron, so they are never junctions.
- Without `--rna`, a breakpoint on an exon edge is in the exon, and a fusion with it is `mid-exon`.

[RNA junctions](<https://rhshah.github.io/iAnnotateSV/1.9/concepts/sites-and-zones/index.md#rna-junctions>) gives the rule.

## Without `--no-external`

Without `--no-external`, an hg38 run also writes `rna_Annotated.txt`, `.xlsx` and `.json`. hg38 has no repeat, DGV or UniProt file, so these columns are present and empty:

- `repName-repClass-repFamily:-site1` and `-site2`;
- `DGv_Name-DGv_VarType-site1` and `-site2`;
- with a transcript list, `kinase_domain1` and `kinase_domain2`.

The COSMIC columns do not depend on the build: they are matched by gene name, so they are filled on hg38 too. The run logs one warning for each missing file ([Builds](<https://rhshah.github.io/iAnnotateSV/1.9/guides/builds/index.md>)). hg38 gets these files in roadmap L4.

The appended columns do not need those files. hg38 has a cytoband file, so `cytoband1` and `cytoband2` are filled. The MSK profile places its kinase domains from the RefSeq table of the build, so an EML4 to ALK call on the Ensembl table gets its `Note`, `Annotation` and `Position` ([Kinase domains](<https://rhshah.github.io/iAnnotateSV/1.9/guides/msk-profile/index.md#kinase-domains>)).
