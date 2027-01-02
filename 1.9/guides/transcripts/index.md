# Transcripts

The run describes each breakpoint on one transcript. It picks that transcript in auto mode, or from a transcript list: a file given with `-c`, or the profile's list ([Profiles](<https://rhshah.github.io/iAnnotateSV/1.9/guides/profiles/index.md>)).

## How the run picks

With `--rna`, where genes on both strands cover a breakpoint in their bodies, the read strands first narrow the transcripts that the pick sees ([RNA fusions](<https://rhshah.github.io/iAnnotateSV/1.9/concepts/strands/index.md#rna-fusions>)).

```
flowchart TB
  accTitle: How the run picks the transcript of a breakpoint
  accDescr: Without a transcript list, the run takes the covering transcript with the lowest zone code, then the nearest site, then the first in the table. With a breakpoint transcript file, it takes the transcript listed for the breakpoint id when that transcript covers the breakpoint. With a gene list, it takes the one transcript listed for the gene when it covers the breakpoint. In every other case it takes the covering transcript with the lowest zone code.
  bp(["Breakpoint and the<br/>transcripts that cover it"]):::breakpoint
  mode{"Transcript list?"}
  auto["Lowest zone code,<br/>then nearest site"]
  id{"Its id is listed and<br/>the transcript covers it?"}
  gene{"Its gene lists one transcript<br/>and that transcript covers it?"}
  listed["The listed transcript"]:::exon
  lowest["The covering transcript<br/>with the lowest zone code"]
  bp --> mode
  mode -->|"none: auto mode"| auto
  mode -->|"breakpoint file"| id
  mode -->|"gene list"| gene
  id -->|"yes"| listed
  id -->|"no"| lowest
  gene -->|"yes"| listed
  gene -->|"no"| lowest
  classDef breakpoint fill:#e76975,stroke:#e76975,color:#ffffff
  classDef exon fill:#3054d8,stroke:#3054d8,color:#ffffff
```

The pick for one breakpoint. The zone codes are 1 exon, 2 intron, 3 3′-UTR, 4 5′-UTR and 5 promoter, so the lowest code prefers an exon.

- A transcript covers a breakpoint when the breakpoint lies in the transcript or in its [promoter](<https://rhshah.github.io/iAnnotateSV/1.9/concepts/sites-and-zones/index.md#promoters>), the `-d` bases upstream of its transcription start.
- The lowest [zone code](<https://rhshah.github.io/iAnnotateSV/1.9/concepts/sites-and-zones/index.md#zones>) prefers an exon, then an intron, then a 3′-UTR, then a 5′-UTR, then a promoter. With a list, among transcripts with the same code, the first one in the table wins.
- A breakpoint outside every transcript and every promoter is [intergenic](<https://rhshah.github.io/iAnnotateSV/1.9/reference/glossary/index.md#intergenic>): its site names the nearest transcript, with or without a list.

## Auto mode

Without a transcript list, the run is in auto mode: with `--profile msk`, the default, or `legacy`, and no `-c`; or with `-a` ([Profiles](<https://rhshah.github.io/iAnnotateSV/1.9/guides/profiles/index.md#override-the-profile>)). For each breakpoint, it takes the covering transcript with the lowest zone code, then the one with the smallest distance in that zone, then the first in the table ([Transcript pick](<https://rhshah.github.io/iAnnotateSV/1.9/reference/glossary/index.md#transcript-pick>)). An exon has no distance, so among exon hits the first in the table wins.

- Each breakpoint is picked on its own. So the two coding breakpoints of an SV within one gene can fall on two transcripts of that gene. The MSK profile columns of that SV are then empty, with one warning ([MSK profile and OncoKB](<https://rhshah.github.io/iAnnotateSV/1.9/guides/msk-profile/index.md#match-sv_annotator>)).
- From 1.3.0 to 1.5.0, the distance rule failed on pandas 2, and every breakpoint took the first covering transcript in the table (D16). In `data/test/bigTestData.txt`, 13 of the 132 SVs now name another transcript. Runs with a list do not change.

The same SV gives different transcripts in the two goldens. Without `-c`, row 41 of `tests/fixtures/golden/hg19_auto_functional.tsv`:

| `gene1` | `transcript1` | `site1` |
| --- | --- | --- |
| EWSR1 | NM\_001163285 | Intron of EWSR1(+):131bp after exon 10 |

With the cv6 list, row 30 of `tests/fixtures/golden/hg19_cv6_functional.tsv`:

| `gene1` | `transcript1` | `site1` |
| --- | --- | --- |
| EWSR1 | NM\_013986 | Intron of EWSR1(+):131bp after exon 11 |

All four EWSR1 transcripts that cover breakpoint 1 put it in an intron, 131 bases after an exon. On that tie, auto mode takes the first of them in the table, `NM_001163285`. The cv6 list names `NM_013986`.

Give `-c` when the transcript matters, as it does for a report.

## A gene list

A gene list names the transcript of each gene. Give one with `-c`, or run `--profile msk-legacy`, whose list is `data/profiles/msk/canonical_transcripts.tsv`, or `--profile default`, whose list is the [MANE Select list of its reference set](<https://rhshah.github.io/iAnnotateSV/1.9/reference/reference-sets/index.md#refseq-2026-12>). The other bundled lists are in `data/canonicalInfo/` of the package:

| File | Lists |
| --- | --- |
| `canonical_transcripts_cv6.txt` | The cv6 list, the one the first run and the goldens use. |
| `canonical_transcripts_cv5.txt` | The cv5 list. |
| `canonical_transcripts.txt` | A transcript for every gene. With `refseq-2015`, the kinase-domain step reads it for a gene that the list does not name ([Reference sets](<https://rhshah.github.io/iAnnotateSV/1.9/reference/reference-sets/index.md#refseq-2015>)). |

The format, as `helper.ReadTranscriptFile` reads it, in the first lines of `canonical_transcripts_cv6.txt`:

```text
Gene    Transcripts
ABL1    NM_005157
ACVR1   NM_001111067
```

- One gene per line, tab-separated: the gene name, then its transcript.
- Spaces around each cell are trimmed.
- A gene listed twice keeps its first row, and the run logs one warning that names every such gene. The transcript pick and the kinase-domain step read the list the same way. Before 1.8.0, the pick kept the last row, and a padded cell never matched (D22).
- A list whose first line has a column named `Reported_Transcript`, as the MSK list has, gives the run only its second column, whatever its name (`Transcripts` in the MSK list). So the transcript goes in the second column.
- The first line is read as a line of the list too. Its header must not have a column named `id`, or the file is read as a breakpoint transcript file.
- A gene with more than one transcript on its line gets the covering transcript with the lowest zone code, as an unlisted gene does.
- A listed transcript that does not cover the breakpoint gets the lowest zone code too, and the run logs a warning that names it.
- A breakpoint that two listed genes cover takes the first of them in the table that has an exon, intron or UTR hit. A listed gene whose only hit is a promoter is taken only when no candidate has such a hit (D17).
- Within the chosen gene, its listed transcript wins over every other candidate, even where the breakpoint is in the listed transcript's promoter. With cv6, hg19 position 11:2163205 is `Promoter of IGF2(-):851bp from tx start`, where 1.5.0 gave a 3′-UTR of INS-IGF2.

`-a` drops the profile's list, so `--profile msk-legacy -a` runs in auto mode. With `-c`, `-a` is ignored, and the log has one warning ([The `-a` flag](<https://rhshah.github.io/iAnnotateSV/1.9/guides/profiles/index.md#the-a-flag>)).

## One transcript per breakpoint

A breakpoint transcript file names the transcript of each breakpoint by an id. Use it when two calls on one gene need different transcripts, as RNA calls often do ([RNA fusions](<https://rhshah.github.io/iAnnotateSV/1.9/guides/rna/index.md>)). The first lines of the test file `tests/fixtures/rna_ids.transcripts.txt`:

```text
gene    transcript  id
EML4    ENST00000318522.14  fusion_1A
ALK ENST00000389048 fusion_1B
```

- The file has the columns `gene`, `transcript` and `id`, in any order and any case.
- The SV table then needs the columns `id1` and `id2`, which name the two breakpoints of each row ([Input](<https://rhshah.github.io/iAnnotateSV/1.9/reference/input/index.md#rules>)).
- Ids are read as text: `001` and `1` are different ids.
- A breakpoint whose id the file does not list, or whose listed transcript does not cover it, gets the covering transcript with the lowest zone code. The run logs a warning that names the id or the transcript.

## Ids and versions

A listed transcript matches with or without its version: `ENST00000318522.14` in the file matches `ENST00000318522` in the table, and `NM_004333.4` matches `NM_004333` (D7). The output writes the id as the transcript table has it.

## A file the run refuses

Since 1.4.0, the run stops before it annotates anything when the `-c` file is malformed:

| Problem | Message |
| --- | --- |
| The file is missing. | `iAnnotateSV: -c file not found: PATH` |
| The file has an `id` column but no `gene` or `transcript` column. | `iAnnotateSV: breakpoint transcript file needs gene, transcript and id columns: PATH` |
| The file lists an id more than once. | `iAnnotateSV: breakpoint transcript file lists ids more than once: IDS: PATH` |
| The file has an `id` column, and the SV table has no `id1` or `id2` column. | `iAnnotateSV: breakpoint transcript file given but the SV file has no id1/id2 columns` |

The last message goes to the log, and the run exits with status 1.
