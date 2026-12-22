# DNA SVs

Annotate the SVs that a DNA caller reports, on hg19 with a transcript list.

## Write the SV table

Write one SV per row, tab-separated, with a header line. The header and the first row of `data/test/bigTestData.txt` in the package:

```text
chr1    pos1    str1    chr2    pos2    str2
12  12026474    0   12  12027168    1
```

- Positions are 1-based. Write chromosomes without `chr` on hg19 ([Input](<https://rhshah.github.io/iAnnotateSV/stable/reference/input/index.md#columns>)).
- `str1` and `str2` are [read strands](<https://rhshah.github.io/iAnnotateSV/stable/reference/glossary/index.md#read-strand>): `0` top (plus, reference), `1` bottom (minus). They decide which gene is the 5′ partner of a fusion ([Strands](<https://rhshah.github.io/iAnnotateSV/stable/concepts/strands/index.md>)).

## Run

```bash
python "$pkg/iAnnotateSV.py" -r hg19 -i svs.txt -c "$pkg/data/canonicalInfo/canonical_transcripts_cv6.txt" -ofp sample -o out  # (1)!
```

1. `$pkg` is the package folder ([Install](<https://rhshah.github.io/iAnnotateSV/stable/get-started/install/index.md#call-the-command-line>)). The folder `out` must exist.

The options of a DNA run:

| Option | Default | Meaning |
| --- | --- | --- |
| `-r` | required | The build: `hg19`, `hg38` or `hg18` ([Builds](<https://rhshah.github.io/iAnnotateSV/stable/guides/builds/index.md>)). |
| `-i` | required | The SV table. |
| `-ofp` | required | The prefix of each output file name. |
| `-o` | required | The output folder. It must exist: the run opens its log file there first. |
| `-c` | none: auto mode | A transcript list. Without it, the run takes the first transcript that covers each breakpoint ([Transcripts](<https://rhshah.github.io/iAnnotateSV/stable/guides/transcripts/index.md>)). |
| `-rf` | `data/references/BUILD.sv.table.txt` | Another transcript table. |
| `-d` | `3000` | Has no effect: the promoter extension is switched off ([Promoter region](<https://rhshah.github.io/iAnnotateSV/stable/reference/glossary/index.md#promoter-region>)). |
| `-v` | off | Logs a message for each step. Its help text says `[default]`, but it is off unless given. |

[Command line](<https://rhshah.github.io/iAnnotateSV/stable/reference/cli/index.md>) lists every option.

## Variants of the run

```bash
python "$pkg/iAnnotateSV.py" -r hg19 -i svs.txt -ofp sample -o out  # (1)!
```

1. No `-c`: the run takes the first transcript that covers each breakpoint. `sample_functional.txt` has 13 columns: the kinase-domain columns are absent.

```bash
python "$pkg/iAnnotateSV.py" -r hg19 -i svs.txt -c my_transcripts.txt -ofp sample -o out  # (1)!
```

1. A gene list or a breakpoint transcript file ([Transcripts](<https://rhshah.github.io/iAnnotateSV/stable/guides/transcripts/index.md>)). The run stops when the file is malformed.

```bash
python "$pkg/iAnnotateSV.py" -r hg19 -i svs.txt -c "$pkg/data/canonicalInfo/canonical_transcripts_cv6.txt" -ofp sample -o out --no-external  # (1)!
```

1. Skips the repeat, DGV, COSMIC and kinase-domain annotations. The run writes `sample_functional.txt` and its log only ([External annotations](<https://rhshah.github.io/iAnnotateSV/stable/guides/external/index.md#skip-them>)).

## Read the output

`sample_functional.txt` has the gene, transcript and site of each breakpoint, and the `fusion` text of each SV. `sample_Annotated.txt` adds the 10 external columns. [First run](<https://rhshah.github.io/iAnnotateSV/stable/get-started/first-run/index.md#read-one-row>) reads one row; [Output](<https://rhshah.github.io/iAnnotateSV/stable/reference/output/index.md>) lists every column.
