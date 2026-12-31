# iAnnotateSV

iAnnotateSV annotates structural variants (SVs) with genes, transcripts, sites, fusions and frame.

<figure markdown>
```mermaid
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
<figcaption>What a run reads and writes. Files are parallelograms. The data of the build are the transcript table
(<code>-r</code>, <code>-rf</code>), the transcript list (the profile's or <code>-c</code>, optional), the cytobands,
the MSK profile and the repeat, DGV, COSMIC and UniProt files. <code>PREFIX</code> is the value of
<code>-ofp</code>.</figcaption>
</figure>

## What you give

- An SV table: one structural variant per row, as two breakpoints, `chr1 pos1 str1 chr2 pos2 str2`
  ([Input](reference/input.md)).
- A build: `-r hg19`, `hg38` or `hg18`. The build picks the transcript table and the data files that the package
  holds ([Builds](guides/builds.md)).
- Optionally, a transcript list: give one with `-c`, such as the bundled cv6 list, or run a profile that has one
  ([Transcripts](guides/transcripts.md), [Profiles](guides/profiles.md)).
- Optionally, an OncoKB token ([MSK profile and OncoKB](guides/msk-profile.md#give-an-oncokb-token)).

## What you get

- `PREFIX_functional.txt`: for each breakpoint, the gene, the transcript and the site; for each SV, the `fusion`
  text. Then 13 appended columns: the SV type, c. positions, cytobands, OncoKB status and the MSK profile's report
  wording ([MSK profile and OncoKB](guides/msk-profile.md)).
- `PREFIX_Annotated.txt`, `.xlsx` and `.json`: the same columns, with 10 columns from the repeat, DGV and COSMIC
  files before the appended ones ([External annotations](guides/external.md)).

[Output](reference/output.md) lists every column.

## Example

Rows 41 and 43 of `tests/fixtures/golden/hg19_auto_functional.tsv`, the golden output of the bundled test SVs:

<!-- docs_sync:begin example-home -->
| `gene1` | `site1` | `gene2` | `site2` | `fusion` |
|---|---|---|---|---|
| EWSR1 | Intron of EWSR1(+):131bp after exon 10 | ERG | Intron of ERG(-):394bp after exon 4 | Protein Fusion: in frame  \{EWSR1:ERG\} |
| RET | Intron of RET(+):164bp before exon 18 | RET | Intron of RET(+):464bp after exon 18 | Deletion of 1 exon : out of frame |
<!-- docs_sync:end example-home -->

- **EWSR1 and ERG.** Both breakpoints are in introns, and the two introns have the same frame. The SV joins EWSR1
  to ERG in frame.
- **RET.** Both breakpoints are in RET, one before exon 18 and one after it. The SV deletes exon 18, and the frames
  of the two introns differ.

[How to read a row](get-started/first-run.md#read-one-row) explains each column.

## Find your way

<div class="grid cards" markdown>

-   :lucide-play:{ .lg .middle } __Get started__

    ---

    Install iAnnotateSV, then annotate the bundled test SVs.

    [:lucide-arrow-right: Get started](get-started/index.md)

-   :lucide-map:{ .lg .middle } __Guides__

    ---

    DNA SVs, RNA fusions, transcript lists, external annotations, the MSK profile and builds.

    [:lucide-arrow-right: Guides](guides/index.md)

-   :lucide-workflow:{ .lg .middle } __How it works__

    ---

    The run flow, coordinates, sites and zones, strands, fusions and frame.

    [:lucide-arrow-right: How it works](concepts/index.md)

-   :lucide-book-open:{ .lg .middle } __Reference__

    ---

    The command line, the input and output files, the data files, the Python API and the glossary.

    [:lucide-arrow-right: Reference](reference/index.md)

-   :lucide-wrench:{ .lg .middle } __Development__

    ---

    Set up a clone, branches, tests, releases and writing docs.

    [:lucide-arrow-right: Development](development/index.md)

-   :lucide-history:{ .lg .middle } __Changelog__

    ---

    What changed in each release.

    [:lucide-arrow-right: Changelog](changelog.md)

</div>
