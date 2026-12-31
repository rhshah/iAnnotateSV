# DNA SVs

Annotate the SVs that a DNA caller reports, on hg19 with a transcript list.

## Write the SV table

Write one SV per row, tab-separated, with a header line. The header and the first row of
`data/test/bigTestData.txt` in the package:

```text
--8<-- "iAnnotateSV/data/test/bigTestData.txt:1:2"
```

- Positions are 1-based. Chromosomes can be written with or without `chr` ([Input](../reference/input.md#columns)).
- `str1` and `str2` are [read strands](../reference/glossary.md#read-strand): `0` top (plus, reference), `1`
  bottom (minus). They decide which gene is the 5′ partner of a fusion
  ([Strands](../concepts/strands.md)).

## Run

```bash
python "$pkg/iAnnotateSV.py" -r hg19 -i svs.txt -c "$pkg/data/canonicalInfo/canonical_transcripts_cv6.txt" -ofp sample -o out  # (1)!
```

1. `$pkg` is the package folder ([Install](../get-started/install.md#call-the-command-line)). The folder `out` must
   exist.

The options of a DNA run:

| Option | Default | Meaning |
|---|---|---|
| `-r` | required | The build: `hg19`, `hg38` or `hg18` ([Builds](builds.md)). |
| `-i` | required | The SV table. |
| `-ofp` | required | The prefix of each output file name. |
| `-o` | required | The output folder. It must exist: the run opens its log file there first. |
| `-c` | the profile's list | A transcript list. It replaces the profile's list. Without a list, the run picks the transcript of each breakpoint: the lowest zone, then the nearest site ([Transcripts](transcripts.md)). |
| `-rf` | the reference set's table: `data/references/BUILD.sv.table.txt` | Another transcript table ([Reference sets](../reference/reference-sets.md)). |
| `-d` | `3000` | The promoter length: the bases upstream of each transcript's transcription start that count as its promoter. `0` turns promoters off ([Promoter](../reference/glossary.md#promoter-region)). |
| `--profile` | `msk` | The profile: `msk` (no list, the MSK wording), `msk-legacy` (sv_annotator's list and the MSK wording) or `legacy` (no list, no MSK wording); `none` is `legacy` ([Profiles](profiles.md)). |
| `--oncokb-token` | `ONCOKB_TOKEN` | The OncoKB token. Without one, the OncoKB columns are empty ([Give an OncoKB token](msk-profile.md#give-an-oncokb-token)). |
| `-v` | off | Logs a message for each step. Its help text says `[default]`, but it is off unless given. |

[Command line](../reference/cli.md) lists every option.

## Variants of the run

=== "Auto mode"

    ```bash
    python "$pkg/iAnnotateSV.py" -r hg19 -i svs.txt -ofp sample -o out  # (1)!
    ```

    1. No `-c`, and the default profile, `msk`, has no list: the run picks the transcript of each breakpoint itself.
       `sample_functional.txt` has 26 columns: the kinase-domain columns are absent.

=== "Own transcript list"

    ```bash
    python "$pkg/iAnnotateSV.py" -r hg19 -i svs.txt -c my_transcripts.txt -ofp sample -o out  # (1)!
    ```

    1. A gene list or a breakpoint transcript file ([Transcripts](transcripts.md)). The run stops when the file is
       malformed.

=== "Functional columns only"

    ```bash
    python "$pkg/iAnnotateSV.py" -r hg19 -i svs.txt -c "$pkg/data/canonicalInfo/canonical_transcripts_cv6.txt" -ofp sample -o out --no-external  # (1)!
    ```

    1. Skips the repeat, DGV, COSMIC and kinase-domain annotations. The run writes `sample_functional.txt` and its
       log only ([External annotations](external.md#skip-them)).

=== "sv_annotator's transcripts"

    ```bash
    python "$pkg/iAnnotateSV.py" -r hg19 -i svs.txt --profile msk-legacy -ofp sample -o out  # (1)!
    ```

    1. The profile `msk-legacy` reads sv_annotator's transcript list, so that the MSK columns use sv_annotator's
       transcripts ([Match sv_annotator](msk-profile.md#match-sv_annotator)).

## Read the output

`sample_functional.txt` has the gene, transcript and site of each breakpoint, and the `fusion` text of each SV.
Then come 13 appended columns: the SV type, c. positions, cytobands and OncoKB status, and the MSK profile's report
wording ([MSK profile and OncoKB](msk-profile.md)). `sample_Annotated.txt` puts the 10 external columns before the
appended ones. [First run](../get-started/first-run.md#read-one-row) reads one
row; [Output](../reference/output.md) lists every column.
