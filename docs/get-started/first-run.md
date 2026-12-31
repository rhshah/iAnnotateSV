# First run

Annotate the 30 test SVs that the package holds, then read one row of the output.

## Run

The release workflow runs this command in the Docker image as its smoke test:

=== "pip"

    ```bash
    pkg=$(python -c "import os, iAnnotateSV; print(os.path.dirname(iAnnotateSV.__file__))")
    mkdir -p out  # (1)!
    python "$pkg/iAnnotateSV.py" \
        -r hg19 \
        -i "$pkg/data/test/testData.txt" \
        -c "$pkg/data/canonicalInfo/canonical_transcripts_cv6.txt" \
        -ofp cv6 \
        -o out
    ```

    1. The output folder must exist: the run opens its log file there first.

=== "Docker"

    ```bash
    mkdir -p out
    docker run --rm -v "$PWD/out":/out ghcr.io/rhshah/iannotatesv:latest sh -c \
      'pkg=$(python -c "import os,iAnnotateSV;print(os.path.dirname(iAnnotateSV.__file__))") &&
       python "$pkg/iAnnotateSV.py" -r hg19 -i "$pkg/data/test/testData.txt" \
         -c "$pkg/data/canonicalInfo/canonical_transcripts_cv6.txt" -ofp cv6 -o /out'
    ```

    `-v "$PWD/out":/out` mounts the folder `out` as `/out` in the container, so the files stay after the run.

=== "Source"

    ```bash
    mkdir -p out
    poetry run python iAnnotateSV/iAnnotateSV.py -r hg19 -i iAnnotateSV/data/test/testData.txt \
        -c iAnnotateSV/data/canonicalInfo/canonical_transcripts_cv6.txt -ofp cv6 -o out
    ```

    Fetch the four hg19 LFS files first ([Install](install.md)).

The options:

| Option | Value | Meaning |
|---|---|---|
| `-r` | `hg19` | The build. It picks the transcript table and the repeat, DGV and UniProt files ([Builds](../guides/builds.md)). |
| `-i` | `data/test/testData.txt` | The SV table: 30 SVs, two breakpoints per row ([Input](../reference/input.md)). |
| `-c` | `canonical_transcripts_cv6.txt` | The cv6 list: the transcript to use for each listed gene ([Transcripts](../guides/transcripts.md)). |
| `-ofp` | `cv6` | The prefix of each output file name. |
| `-o` | `out` | The output folder. It must exist. |

The release workflow then checks that `cv6_Annotated.txt` equals the golden
`tests/fixtures/golden/hg19_cv6_annotated.tsv`. Without an OncoKB token, your run gives the same file, and its log
has one warning that the OncoKB columns are empty ([Without a token](../guides/msk-profile.md#without-a-token)). The
fit check adds no warning. At INFO level, it counts two genes of the cv6 list that the hg19 table calls by other names
([The fit check](../reference/reference-sets.md#the-fit-check)).

!!! warning

    A data file that is a Git LFS pointer, not data, stops the run (D12). The error names the file and the command
    that fetches it, as in `git lfs pull --include "iAnnotateSV/data/references/hg19.sv.table.txt"`. A pip or Docker
    install holds the data, so this happens only in a clone ([LFS pointer file](../reference/glossary.md#lfs-pointer-file)).

## Files

<figure markdown>
```mermaid
flowchart TB
  accTitle: The files of the first run
  accDescr: The run writes cv6_iAnnotateSV.log first. After the last SV it writes cv6_functional.txt. The external step reads it back and writes cv6_Annotated.txt, cv6_Annotated.xlsx and cv6_Annotated.json.
  run["iAnnotateSV.py"]:::breakpoint
  log[/"cv6_iAnnotateSV.log<br/>the log"/]
  functional[/"cv6_functional.txt<br/>28 columns"/]
  external["AddExternalAnnotations"]
  annotated[/"cv6_Annotated.txt, .xlsx<br/>and .json, 38 columns"/]
  run --> log
  run --> functional
  functional --> external
  external --> annotated
  classDef breakpoint fill:#e76975,stroke:#e76975,color:#ffffff
```
<figcaption>The five files in <code>out/</code>. With <code>-c</code>, the functional file has 28 columns and the
annotated files 38.</figcaption>
</figure>

| File | Holds |
|---|---|
| `cv6_functional.txt` | For each breakpoint, the gene, the transcript, the site and the kinase domain; for each SV, the `fusion` text; then the 13 appended columns. |
| `cv6_Annotated.txt` | The same columns, with the 10 external columns before the appended ones. |
| `cv6_Annotated.xlsx` | The same table, on the sheet `Annotated_SVs`. |
| `cv6_Annotated.json` | The same table, as JSON. |
| `cv6_iAnnotateSV.log` | The log of the run. |

[Output](../reference/output.md) lists every column.

## Read one row

Row 30 of `cv6_functional.txt`, with its gene, transcript, site and fusion columns:

<!-- docs_sync:begin example-first-run -->
| `gene1` | `transcript1` | `site1` | `gene2` | `transcript2` | `site2` | `fusion` |
|---|---|---|---|---|---|---|
| EWSR1 | NM_013986 | Intron of EWSR1(+):131bp after exon 11 | ERG | NM_004449 | Intron of ERG(-):394bp after exon 6 | Protein Fusion: in frame  \{EWSR1:ERG\} |
<!-- docs_sync:end example-first-run -->

- `gene1` and `transcript1`: breakpoint 1 is in EWSR1. The cv6 list gives the transcript `NM_013986`
  ([Transcripts](../guides/transcripts.md)).
- `site1`: `Intron of EWSR1(+):131bp after exon 11`. The breakpoint is in the intron after exon 11, 131 bases after
  the exon. `(+)` is the transcript strand ([Sites and zones](../concepts/sites-and-zones.md#site-text),
  [Strands](../concepts/strands.md#transcript-strands)).
- `site2`: `Intron of ERG(-):394bp after exon 6`. ERG is on the minus strand, so exon numbers and `after` follow the
  transcript, not the chromosome.
- `fusion`: `Protein Fusion: in frame  {EWSR1:ERG}`. Both breakpoints are in introns of different genes, and the two
  introns have the same frame. EWSR1 is the 5′ partner, so it comes first
  ([Fusions and frame](../concepts/fusions-and-frame.md)).

The same row of `cv6_Annotated.txt` adds the external columns. `Cosmic_Fusion_Counts` is the count that the COSMIC
fusion counts file gives for the two genes ([External annotations](../guides/external.md)):

<!-- docs_sync:begin example-first-run-external -->
| `gene1` | `gene2` | `Cosmic_Fusion_Counts` |
|---|---|---|
| EWSR1 | ERG | 121 |
<!-- docs_sync:end example-first-run-external -->

The row ends with the 13 appended columns: its SV type, the c. position and cytoband of each breakpoint, its OncoKB
status, and the MSK profile's `Note`, `Annotation`, `Position` and `oncokb_sv_type`
([MSK profile and OncoKB](../guides/msk-profile.md)).
