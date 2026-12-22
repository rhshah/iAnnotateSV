# Input

The SV file that `-i` reads: a tab-separated table with one structural variant per row, given as two breakpoints.

## Columns

| Column | Meaning |
| --- | --- |
| `chr1` | The chromosome of breakpoint 1, without `chr`: `7`, not `chr7`. |
| `pos1` | The position of breakpoint 1, 1-based: the first base of the chromosome is 1. |
| `str1` | The read strand at breakpoint 1: `0` for top (plus, reference), `1` for bottom (minus). |
| `chr2` | The chromosome of breakpoint 2, without `chr`. |
| `pos2` | The position of breakpoint 2, 1-based. |
| `str2` | The read strand at breakpoint 2: `0` or `1`. |

> [!WARNING]
>
> Write chromosomes without `chr`. On hg19, a `chr` prefix (`chr7`) leaves the repeat and DGV columns empty in every row, and the run still exits 0. This is a defect: the repeat and DGV readers drop `chr` from the chromosome names of their files, but the lookup uses the input value as written. The DGV lookup logs one warning for each breakpoint it misses. The gene, transcript, site and fusion columns are the same with or without `chr`. On hg18 and hg38 the repeat and DGV columns are empty in any case: those builds have no repeat or DGV file ([Builds](<https://rhshah.github.io/iAnnotateSV/stable/guides/builds/index.md>)).

## Rules

- The first line is the header. The run reads the six columns by name, so their order in the file is free.
- The output repeats the six columns as the input writes them. It does not copy any other column.
- `id1` and `id2` are read only with a `-c` file that has an `id` column ([Command line](<https://rhshah.github.io/iAnnotateSV/stable/reference/cli/index.md#notes>), [Transcripts](<https://rhshah.github.io/iAnnotateSV/stable/guides/transcripts/index.md#one-transcript-per-breakpoint>)). They name the breakpoints in that file.
- `str1` and `str2` are read strands ([Strands](<https://rhshah.github.io/iAnnotateSV/stable/concepts/strands/index.md#read-strands>)). A read strand is not a transcript strand: a transcript strand is `+` or `-`, and the site text shows it, as in `Intron of ETV6(+)`.
- The run annotates the chromosomes `1` to `22`, `X` and `Y`. A breakpoint on another chromosome, such as `MT`, or on a chromosome with no transcript in the reference, gets `-` as its gene, transcript and site. The row's `fusion` is then `-` (D6).

## Example

The first three rows of `tests/fixtures/golden/hg19_auto_functional.tsv`, the golden output for the bundled SVs in `iAnnotateSV/data/test/bigTestData.txt`. Its first six columns repeat the input.

| `chr1` | `pos1` | `str1` | `chr2` | `pos2` | `str2` |
| --- | --- | --- | --- | --- | --- |
| 12 | 12026474 | 0 | 12 | 12027168 | 1 |
| 1 | 9782750 | 0 | 1 | 9783437 | 0 |
| 1 | 161309431 | 1 | 1 | 161310261 | 1 |
