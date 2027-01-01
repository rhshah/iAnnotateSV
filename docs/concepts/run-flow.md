# Run flow

The steps of one run, from the SV file to the output files, and what each step writes.

<figure markdown>
```mermaid
flowchart TB
  accTitle: The steps of one run
  accDescr: main resolves the profile, then reads the transcript table and the SV file. For each breakpoint, AnnotateEachBreakpoint finds the transcripts that hold it in their body or promoter, and their zones. Without a transcript list, FindATranscript describes the one with the lowest zone, then the nearest site; with a list, from -c or the profile, FindAllTranscripts describes each and FindCT picks one. PredictFunctionForSV writes the fusion text, and with a list AnnotationForKinaseDomain adds two columns. AnnotateFactsAndProfile appends the fact and MSK profile columns. main writes PREFIX_functional.txt; unless --no-external is given, AddExternalAnnotations adds ten columns before the appended ones and writes the PREFIX_Annotated files.
  sv[/"SV file, -i"/]
  ref[/"Transcript table: -rf, or the set's for -r<br/>ToOneBased: starts + 1<br/>ExtendPromoterRegion: + promoter"/]
  zones["AnnotateEachBreakpoint<br/>transcripts that hold the position, zone of each"]:::breakpoint
  mode{"Transcript list?"}
  auto["FindATranscript<br/>lowest zone, nearest site, describe_site"]:::breakpoint
  listed["FindAllTranscripts: describe_site on each<br/>FindCT: the listed transcript, else the lowest zone"]:::breakpoint
  fusion["PredictFunctionForSV<br/>fusion text of the pair"]
  kinase["AnnotationForKinaseDomain<br/>kinase_domain1, kinase_domain2"]
  facts["AnnotateFactsAndProfile<br/>fact, OncoKB and MSK columns"]
  functional[/"PREFIX_functional.txt"/]
  external["AddExternalAnnotations<br/>repeat, COSMIC and DGV columns"]
  annotated[/"PREFIX_Annotated.txt, .xlsx, .json"/]
  sv --> zones
  ref --> zones
  zones --> mode
  mode -->|"no"| auto
  mode -->|"yes"| listed
  auto --> fusion
  listed --> fusion
  fusion -->|"without a list"| facts
  fusion -->|"with a list"| kinase
  kinase --> facts
  facts --> functional
  functional -->|"without --no-external"| external
  external --> annotated
  classDef breakpoint fill:#e76975,stroke:#e76975,color:#ffffff
```
<figcaption>The steps of a run. The steps in the breakpoint colour run once for each breakpoint, twice for each SV
row. Files are parallelograms. The log, <code>PREFIX_iAnnotateSV.log</code>, is opened first and is not
shown.</figcaption>
</figure>

`main` resolves the profile, then reads the transcript table and the SV file. For each SV row it annotates the two
breakpoints in the same way: it finds the transcripts that hold the position, gives each a zone, picks one transcript
and writes its site text.
`PredictFunctionForSV` then writes the `fusion` text of the pair. `AnnotateFactsAndProfile` appends the fact columns
and the MSK profile's columns, and `main` writes `PREFIX_functional.txt`. `AddExternalAnnotations` adds ten columns
before the appended ones and writes the three `PREFIX_Annotated` files, unless the run has `--no-external`.

## Before the first SV

1. `main` parses the options. A run that passes `-p` stops here, before it writes anything: plotting was removed in
   1.5.0. So does a run whose `--oncokb-url` does not start with `https://`, or whose `-d` is negative or not a whole
   number.
2. It opens the log, `DIR/PREFIX_iAnnotateSV.log`.
3. It checks every data path given on the command line: `-rf`, `-rr`, `-dgv`, `-cc`, `-cct`, `-u` and `-c`. A
   missing file stops the run with `iAnnotateSV: <option> file not found: <path>`. A Git LFS pointer file is refused.
   Until 2.0.0 the old hg19 repeat path is an exception ([Repeat file formats](../guides/external.md#repeat-file-formats)).
4. It reads the manifest of the profile that `--profile` names, `msk` by default, and the profile's MSK wording when
   it has one. A broken manifest, or a wording file that does not exist, stops the run
   ([The manifests](../reference/reference-sets.md#the-manifests)). It takes the OncoKB token from `--oncokb-token`,
   else `ONCOKB_TOKEN`, and logs one warning when there is none. It never logs the token.
5. A build other than `hg18`, `hg19` or `hg38` stops the run, with exit status 1.
6. It resolves the files that come from the profile: the transcript table, the transcript list, the kinase fallback
   list and the COSMIC files. A flag wins, else the profile or its reference set
   ([Override the profile](../guides/profiles.md#override-the-profile)). The log names the profile, the set, each
   file it reads from them with its sha256, and each flag's file without one
   ([The run-start log](../reference/reference-sets.md#the-run-start-log)). A profile with the
   MSK wording and no list logs one warning
   ([The warning about auto mode](../guides/profiles.md#the-warning-about-auto-mode)).
7. It fills each repeat, DGV and UniProt path that is not given with the package file of the build that `-r` names.
   A missing default file logs one warning, and its columns are written empty. The UniProt warning needs a transcript
   list. With `--no-external`, there are no such warnings. A build with no cytoband file, hg18, logs one warning.
8. It reads the transcript table and adds 1 to every start with `helper.ToOneBased`
   ([Coordinates](coordinates.md#genepred-starts)).
9. It calls `helper.ExtendPromoterRegion`. The function sets each transcript's span, `geneStart` to `geneEnd`, to the
   transcript plus its promoter: the `-d` bases upstream of the transcription start, before `txStart` on `+` and
   after `txEnd` on `-`. `-d 0` adds none ([Promoters](sites-and-zones.md#promoters)).
   `main` then builds the transcript index from these spans, so the index holds the promoter-extended bounds.
10. It reads the SV file ([Input](../reference/input.md)).

## Each breakpoint

`processSV` first reads the transcript list, when the run has one, and runs the fit check
([The fit check](../reference/reference-sets.md#the-fit-check)). Then it annotates the two breakpoints of each row,
one after the other.

1. `AnnotateEachBreakpoint` keeps the transcripts whose span, `geneStart` to `geneEnd`, holds the position, and gives
   each a zone ([Zones](sites-and-zones.md#zones)).
    - With `--rna`, it takes the rows that `pairByStrand` keeps instead, where the read strands narrow them
      ([RNA fusions](strands.md#rna-fusions)).
    - A position that no transcript or promoter holds is intergenic. Its site text names the nearest transcript
      ([Intergenic](sites-and-zones.md#intergenic)).
    - A chromosome outside `1` to `22`, `X` and `Y`, or a chromosome with no transcript, cannot be annotated. The
      breakpoint gets `-` as its gene, transcript and site (D6).
2. One transcript is picked:
    - Without a list (auto mode), `FindATranscript` takes the transcript with the lowest zone code, then the smallest
      distance in that zone, then the first in the table, and describes it. From 1.3.0 to 1.5.0 the distance rule
      failed on pandas 2, and the first transcript was taken (D16).
    - With a list, `FindAllTranscripts` describes every transcript that holds the position. `FindCT` then picks the
      transcript that the list names for the breakpoint id or for the gene. When the list names none that holds the
      position, it picks the transcript with the lowest zone code ([Transcripts](../guides/transcripts.md),
      [Command line](../reference/cli.md#notes)).
3. `describe_site` writes the site text, the intron number and the intron frame of the transcript
   ([Site text](sites-and-zones.md#site-text)). It also returns the label of the transcript's row in the table.
   With a list, `FindCT` returns the label of the row it picked, from its `rowList`.

## The pair

- `processSV` asks, for each breakpoint, whether another transcript of its gene, on the same chromosome and strand,
  holds it in its body (`geneBodyHolds`). It passes the answers to `PredictFunctionForSV` as `isoformBody1` and
  `isoformBody2`. They matter only for a promoter site
  ([A promoter on the 5′ side](fusions-and-frame.md#promoter-on-the-5-side)).
- `PredictFunctionForSV` turns the two annotated breakpoints into the `fusion` text
  ([Fusions and frame](fusions-and-frame.md)). A row with a `-` breakpoint gets `-`.
- With a list, `AnnotationForKinaseDomain.run` adds `kinase_domain1` and `kinase_domain2`. With `--no-external` as
  well, the two columns are present and empty.
- `AnnotateFactsAndProfile.run` appends the 9 fact columns and, for a profile with the MSK wording, the 4 MSK profile
  columns. It reads each site's transcript by the row label that step 3 returned, so the facts and the wording
  describe the same row as `site1` and `site2`. With a token, one OncoKB lookup covers the whole run
  ([MSK profile and OncoKB](../guides/msk-profile.md)).

## Files

| Step | Writes |
|---|---|
| `main`, first | `PREFIX_iAnnotateSV.log` |
| `main`, after the last SV | `PREFIX_functional.txt`: 13 columns, 15 with a transcript list, then the 13 appended columns (9 with `--profile legacy` or `default`) |
| `AddExternalAnnotations.main` | `PREFIX_Annotated.txt`, `PREFIX_Annotated.xlsx` and `PREFIX_Annotated.json`: 23 columns, 25 with a transcript list, then the same appended columns |

`AddExternalAnnotations.main` reads `PREFIX_functional.txt` back and adds the repeat, COSMIC and DGV columns, before
the appended ones.
`--no-external` skips this step ([External annotations](../guides/external.md#skip-them)).
[Output](../reference/output.md) lists every column.

## Example

The same SV, an EWSR1 to ERG fusion, is in both hg19 goldens. The auto golden comes from a run without `-c`. The
cv6 golden comes from a run with `-c iAnnotateSV/data/canonicalInfo/canonical_transcripts_cv6.txt`
(`scripts/regen_golden.sh`). Rows count from the first row under the header.

Without `-c`, row 41 of `tests/fixtures/golden/hg19_auto_functional.tsv`:

<!-- docs_sync:begin example-pick-auto -->
| `transcript1` | `site1` | `transcript2` | `site2` | `fusion` |
|---|---|---|---|---|
| NM_001163285 | Intron of EWSR1(+):131bp after exon 10 | NM_001243429 | Intron of ERG(-):394bp after exon 4 | Protein Fusion: in frame  \{EWSR1:ERG\} |
<!-- docs_sync:end example-pick-auto -->

With the cv6 list, row 30 of `tests/fixtures/golden/hg19_cv6_functional.tsv`:

<!-- docs_sync:begin example-pick-cv6 -->
| `transcript1` | `site1` | `transcript2` | `site2` | `fusion` |
|---|---|---|---|---|
| NM_013986 | Intron of EWSR1(+):131bp after exon 11 | NM_004449 | Intron of ERG(-):394bp after exon 6 | Protein Fusion: in frame  \{EWSR1:ERG\} |
<!-- docs_sync:end example-pick-cv6 -->

- Four EWSR1 transcripts hold the first breakpoint. In all four it is in an intron, 131 bases after an exon. On that
  tie, auto mode takes the first of them in the table, `NM_001163285`. The cv6 list names `NM_013986`.
- The two transcripts number their exons differently, so the site text says `exon 10` in one run and `exon 11` in
  the other. The distance, `131bp`, is the same.
- The `fusion` text is the same in both runs.

## In the code

The steps in the API reference: [`main`][iAnnotateSV.main],
[`read_manifest`][Profile.read_manifest], [`resolve`][ReferenceSet.resolve], [`fit_check`][ReferenceSet.fit_check],
[`processSV`][iAnnotateSV.processSV], [`AnnotateEachBreakpoint`][AnnotateEachBreakpoint.AnnotateEachBreakpoint],
[`FindATranscript`][FindTranscript.FindATranscript], [`FindAllTranscripts`][FindTranscript.FindAllTranscripts],
[`FindCT`][FindCanonicalTranscript.FindCT], [`describe_site`][SiteDescription.describe_site],
[`PredictFunctionForSV`][PredictFunction.PredictFunctionForSV],
[`AnnotationForKinaseDomain.run`][AnnotationForKinaseDomain.run],
[`AnnotateFactsAndProfile.run`][AnnotateFactsAndProfile.run],
[`AddExternalAnnotations.main`][AddExternalAnnotations.main].
