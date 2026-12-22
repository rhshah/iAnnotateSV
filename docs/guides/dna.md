# DNA SVs

Annotate the SVs that a DNA caller reports, on hg19 with a transcript list.

## Write the SV table

Write one SV per row, tab-separated, with a header line:

```text
chr1	pos1	str1	chr2	pos2	str2
12	12026474	0	12	12027168	1
```

This is the first row of `data/test/bigTestData.txt` in the package.

- Positions are 1-based. Write chromosomes without `chr` on hg19 ([Input](../reference/input.md#columns)).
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
| `-c` | none: auto mode | A transcript list. Without it, the run takes the first transcript that covers each breakpoint ([Transcripts](transcripts.md)). |
| `-rf` | `data/references/BUILD.sv.table.txt` | Another transcript table. |
| `-d` | `3000` | Has no effect: the promoter extension is switched off ([Promoter region](../reference/glossary.md#promoter-region)). |
| `-v` | off | Logs a message for each step. Its help text says `[default]`, but it is off unless given. |

[Command line](../reference/cli.md) lists every option.

## Variants of the run

=== "Auto mode"

    ```bash
    python "$pkg/iAnnotateSV.py" -r hg19 -i svs.txt -ofp sample -o out  # (1)!
    ```

    1. No `-c`: the run takes the first transcript that covers each breakpoint. `sample_functional.txt` has 13
       columns: the kinase-domain columns are absent.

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

## Read the output

`sample_functional.txt` has the gene, transcript and site of each breakpoint, and the `fusion` text of each SV.
`sample_Annotated.txt` adds the 10 external columns. [First run](../get-started/first-run.md#read-one-row) reads one
row; [Output](../reference/output.md) lists every column.
