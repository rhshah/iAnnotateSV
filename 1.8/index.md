# iAnnotateSV

iAnnotateSV annotates structural variants (SVs) with genes, transcripts, sites, fusions and frame.

```
flowchart TB
  accTitle: What a run reads and writes
  accDescr: The SV table and the data of the build go into iAnnotateSV.py, and with a token the run asks OncoKB. The data are the transcript table, an optional transcript list from the profile or -c, the cytobands, the MSK profile, and the repeat, DGV, COSMIC and UniProt files. The run finds the gene, transcript and site of each breakpoint and the fusion text of each SV, appends the fact and MSK profile columns, and writes PREFIX_functional.txt. The external step adds 10 columns and writes PREFIX_Annotated.txt, .xlsx and .json.
  sv[/"SV table"/]
  data[/"Data of the build:<br/>transcripts, cytobands, MSK profile,<br/>repeat, DGV, COSMIC, UniProt"/]
  oncokb(["OncoKB, with a token"])
  run["iAnnotateSV.py"]:::breakpoint
  functional[/"PREFIX_functional.txt"/]
  annotated[/"PREFIX_Annotated.txt<br/>.xlsx and .json"/]
  sv --> run
  data --> run
  oncokb --> run
  run --> functional
  functional -->|"10 external columns"| annotated
  classDef breakpoint fill:#e76975,stroke:#e76975,color:#ffffff
```

What a run reads and writes. Files are parallelograms. The data of the build are the transcript table (`-r`, `-rf`), the transcript list (the profile's or `-c`, optional), the cytobands, the MSK profile and the repeat, DGV, COSMIC and UniProt files. `PREFIX` is the value of `-ofp`.

## What you give

- An SV table: one structural variant per row, as two breakpoints, `chr1 pos1 str1 chr2 pos2 str2` ([Input](<https://rhshah.github.io/iAnnotateSV/1.8/reference/input/index.md>)).
- A build: `-r hg19`, `hg38` or `hg18`. The build picks the transcript table and the data files that the package holds ([Builds](<https://rhshah.github.io/iAnnotateSV/1.8/guides/builds/index.md>)).
- Optionally, a transcript list: give one with `-c`, such as the bundled cv6 list, or run a profile that has one ([Transcripts](<https://rhshah.github.io/iAnnotateSV/1.8/guides/transcripts/index.md>), [Profiles](<https://rhshah.github.io/iAnnotateSV/1.8/guides/profiles/index.md>)).
- Optionally, an OncoKB token ([MSK profile and OncoKB](<https://rhshah.github.io/iAnnotateSV/1.8/guides/msk-profile/index.md#give-an-oncokb-token>)).

## What you get

- `PREFIX_functional.txt`: for each breakpoint, the gene, the transcript and the site; for each SV, the `fusion` text. Then 13 appended columns: the SV type, c. positions, cytobands, OncoKB status and the MSK profile's report wording ([MSK profile and OncoKB](<https://rhshah.github.io/iAnnotateSV/1.8/guides/msk-profile/index.md>)).
- `PREFIX_Annotated.txt`, `.xlsx` and `.json`: the same columns, with 10 columns from the repeat, DGV and COSMIC files before the appended ones ([External annotations](<https://rhshah.github.io/iAnnotateSV/1.8/guides/external/index.md>)).

[Output](<https://rhshah.github.io/iAnnotateSV/1.8/reference/output/index.md>) lists every column.

## Example

Rows 41 and 43 of `tests/fixtures/golden/hg19_auto_functional.tsv`, the golden output of the bundled test SVs:

| `gene1` | `site1` | `gene2` | `site2` | `fusion` |
| --- | --- | --- | --- | --- |
| EWSR1 | Intron of EWSR1(+):131bp after exon 10 | ERG | Intron of ERG(-):394bp after exon 4 | Protein Fusion: in frame {EWSR1:ERG} |
| RET | Intron of RET(+):164bp before exon 18 | RET | Intron of RET(+):464bp after exon 18 | Deletion of 1 exon : out of frame |

- **EWSR1 and ERG.** Both breakpoints are in introns, and the two introns have the same frame. The SV joins EWSR1 to ERG in frame.
- **RET.** Both breakpoints are in RET, one before exon 18 and one after it. The SV deletes exon 18, and the frames of the two introns differ.

[How to read a row](<https://rhshah.github.io/iAnnotateSV/1.8/get-started/first-run/index.md#read-one-row>) explains each column.

## Find your way

- **Get started**

  ---

  Install iAnnotateSV, then annotate the bundled test SVs.
- **Guides**

  ---

  DNA SVs, RNA fusions, transcript lists, external annotations, the MSK profile and builds.
- **How it works**

  ---

  The run flow, coordinates, sites and zones, strands, fusions and frame.
- **Reference**

  ---

  The command line, the input and output files, the data files, the Python API and the glossary.
- **Development**

  ---

  Set up a clone, branches, tests, releases and writing docs.
- **Changelog**

  ---

  What changed in each release.
