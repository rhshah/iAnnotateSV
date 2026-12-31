# Architecture: run flow and what each step writes

Source of truth: `iAnnotateSV/iAnnotateSV.py`. Modules import each other by flat name (`import helper as hp`)
until the library refactor (spec D11, roadmap L1); do not add package-relative imports before then.
For people: `docs/concepts/run-flow.md`.

## Run flow

1. `main` (`iAnnotateSV.py`) parses the CLI, opens `<outDir>/<prefix>_iAnnotateSV.log`, checks the given paths,
   reads the profile (step 7), and on hg18, hg19 or hg38 takes the table, the transcript list, the kinase fallback
   list and the two COSMIC files from `ReferenceSet.resolve` (a flag wins, else the profile or its reference set); any
   other build stops with exit status 1. It fills every other unset data path with its default (through
   `helper.DataPath`, see `data-and-lfs.md`), reads the reference table with
   `helper.ReadFile` (then `helper.ToOneBased`), and calls `helper.ExtendPromoterRegion(refDF, args.distance)`.
   That sets `geneStart`-`geneEnd` to the transcript plus its promoter, the `-d` bases upstream of the transcription
   start (before `txStart` on `+`, after `txEnd` on `-`; D17, fixed in 1.6.0: until then it copied
   `txStart`/`txEnd`, so `-d` had no effect and zone 5 never occurred). `-d` is a whole number of bases, 0 or more
   (0: no promoters); anything else stops the run at parsing. `main` then builds `txIndex`, a per-chromosome index
   of the `geneStart`-`geneEnd` spans (`IntervalIndex.from_table`), once per run.
2. `main` reads the SV file and calls `processSV(svDF, refDF, txIndex, args, profile, resolved)`. `processSV` reads the
   transcript list, if any, and with a gene list the kinase fallback list, then runs `ReferenceSet.fit_check` (the
   listed transcripts and genes the table lacks: a WARNING for a `-c` list or an `-rf` table of the user's own, else
   INFO, the names at DEBUG; a file under the package's data folder counts as shipped, `helper.InPackageData`). For
   every SV row it annotates both breakpoints through `annotateBreakpoint` (one path for both modes), then predicts the
   pair's effect.
3. `AnnotateEachBreakpoint.AnnotateEachBreakpoint(chrom, pos, strand, refDF, txIndex, autoSelect)` finds through
   `txIndex` every transcript whose `geneStart`-`geneEnd` (the transcript or its promoter) holds the position and
   assigns each a zone (`coordinates-and-sites.md`). A chromosome outside `chr1-22, X, Y` raises `ChrError`; a position
   with no transcript is the intergenic branch (an `IGR:` row), which raises `IntergenicError` only when the chromosome
   has no transcripts at all (`models.py`).
   `annotateBreakpoint` catches both, with or without a transcript list: that breakpoint's fields and the row's
   fusion are `-`.
4. Transcript choice:
   - without a transcript list (auto): `FindTranscript.FindATranscript` picks one candidate: the lowest zone (exon <
     intron < 3'-UTR < 5'-UTR < promoter, as `FindCT`'s fallback below), then the smallest `d` in that zone, then the
     first in reference order (D16; from 1.3.0 to 1.5.0 pandas 2 made it always the first candidate). Each breakpoint is
     picked on its own, so the two breakpoints of an intragenic SV can name two isoforms of the gene (the MSK columns
     then stay empty, `output-contract.md`);
   - with a transcript list (`-c`, or the profile's: `--profile msk-legacy`): `FindTranscript.FindAllTranscripts`
     returns every candidate and `FindCanonicalTranscript.FindCT` picks the one listed for the gene, else the lowest
     zone. The gene is the first gene the list names among the candidates with an exon, intron or UTR hit (zone 1-4), in
     reference order; a listed gene whose only hits are promoters is chosen only when no candidate has such a hit (D17).
     Within the chosen gene its listed transcript wins over every other candidate, even where its hit is its promoter
     (hg19 11:2163205 with cv6: IGF2's promoter, where 1.5.0, without promoter candidates, gave INS-IGF2's 3'-UTR). A
     transcript name on several rows takes its lowest-zone row (`FindCanonicalTranscript.ListedIndex`).
     `helper.ReadCanonicalFile` reads the list (a gene list through `helper.ReadTranscriptFile`, the one loader, which
     trims cells and keeps a gene's first row with one warning; D22): a header with an `id` column (any case) makes it a
     breakpoint file (`{id: (gene, transcript)}`, ids as strings), which must also have `gene` and `transcript` columns
     and list each id once (else exit with a message naming the file and the ids); the SV file then needs `id1`/`id2`
     columns (else exit with a message). `processSV` passes the breakpoint's entry as `bkpTx`; `FindCT` takes the
     candidate whose transcript equals it, before the gene rule. An id not in the file, or a transcript that does not
     overlap the breakpoint, falls back to the gene rule with an empty list, so the lowest zone; a warning names the id
     or the transcript. Both lookups, and the kinase step's (step 6), compare transcript ids after `helper.StripVersion`
     removes a trailing `.N` version from both sides (D7). D7 (the `msk-target` regex substring match on gene and
     numeric-only ids) is avoided by this port: exact match apart from the version, string ids.
   Both describe each transcript with `SiteDescription.describe_site` (site text, intron number and frame).
5. `PredictFunction.PredictFunctionForSV(ann1S, ann2S, isoformBody1=False, isoformBody2=False)` turns the two
   annotated breakpoints into the `fusion` text. A site counts as part of its transcript except in zone 0 or 3 and,
   between two genes, a promoter on the side whose read keeps the gene's 5' end where no transcript of that gene on
   the same chromosome and strand holds the breakpoint in its body. `processSV` computes the two flags for that last
   case with `geneBodyHolds` (D19; `coordinates-and-sites.md`, "Strand and frame").
6. With a transcript list only, `AnnotationForKinaseDomain.run` adds `kinase_domain1` and `kinase_domain2` using
   the UniProt table and two gene lists (the transcript list, then the set's kinase fallback list,
   `canonicalInfo/canonical_transcripts.txt` for refseq-2015); the listed transcript and the reference names are
   compared without their `.N` version (D7). Only a row whose `fusion` names an `{A:B}` pair can get kinase values;
   every other row, fusion `-` included (D19), gets two empty cells. In breakpoint mode (`bkpMode=True`, set by
   `processSV`) it reads neither list: each row's own `transcript1`/`transcript2` is used, and `-` or empty gives an
   empty cell.
7. `processSV` then calls `AnnotateFactsAndProfile.run`, which appends the fact columns and, with a profile that has
   the MSK wording (`msk`, `msk-legacy`), the MSK profile columns (`OutputColumns.FACT`, `OutputColumns.PROFILE`;
   values in `output-contract.md`). For each site it takes the reference row the site was described on, by the label
   `annotateBreakpoint` returns last (`SiteAnnotation.row`, through `FindCT`'s `rowList` with a list; for an
   intergenic site, the nearest transcript's
   row), never by name: some references hold two overlapping rows of one name. So the facts and the wording use the
   same row as `site1` and `site2` (spec section 4, which removes S1). Per row: `SiteFacts.sv_type` (the SV file's own type when it has
   an `SV_Type` column, else an `svtype` one, and the value is known; else from the read strands, as ints; one
   warning per run counts the SVs whose value is empty or unknown), `SiteFacts.breakpoint_cdna`,
   `Cytoband.band_or_empty`; then one `OncoKB.annotate` call for the whole run over the unique queries; then, with the
   MSK wording, `MskReport.place_kinase_domains` once (each kinase gene's domain placed from the kinase table's own
   transcript on the loaded reference, or, for a transcript it lacks, on the reference set's table for the build,
   read only then), `MskReport.make_breakpoint` for each site (no transcript model for an intergenic one; the gene's
   placed kinase domain whatever its transcript), `MskReport.known_fusion` (OncoKB's answer, else the profile's January
   2019 list) and `MskReport.report`. A row with a `-` site gets every appended column empty. `main` stops before it
   writes anything when `--oncokb-url` is not `https://` (the message quotes neither the URL nor the token). After
   the path check it reads the profile's manifest and wording (`--profile`, default `msk`; `Profile.read_manifest`,
   `Profile.load_wording`; a broken manifest stops the run), takes the token from `--oncokb-token`, else
   `ONCOKB_TOKEN`, and the endpoint from `--oncokb-url`, and logs a warning that the OncoKB columns are empty when
   there is no token (never the token or the URL). `ReferenceSet.resolve` then logs the profile, the set, each file
   it gives the run with its sha256 and each flag that replaced one; a package file whose sha256 differs from its
   manifest gets a warning, and a set without the run's build stops the run. A profile with the MSK wording and no
   list warns once that the MSK columns use auto-selected transcripts (`pass -c PATH`, naming
   `profiles/msk/canonical_transcripts.tsv`; `drop -a` when `-a` dropped the profile's list); `-c` with `-a` warns
   that `-a` is ignored. Like the other default files, one warning when the build has no cytoband file (hg18).
8. `main` writes `<prefix>_functional.txt`, then calls `AddExternalAnnotations.main`, which reads that file back,
   adds the ten external columns (`AnnotateForRepeatRegion`, `AnnotateForCosmic`, `AnnotateForDGv`) before the
   appended ones and writes `<prefix>_Annotated.txt`, `<prefix>_Annotated.xlsx` and `<prefix>_Annotated.json`.
9. Plotting (`-p`) was removed in 1.5.0: `main` stops a run that passes `-p` right after parsing, before it writes
   anything (DEC-032).

## Files written per run (`-ofp PREFIX -o DIR`)

| Step | File |
|---|---|
| `main` | `PREFIX_iAnnotateSV.log` |
| `main` | `PREFIX_functional.txt` (13 columns, 15 with a transcript list, then the 9 fact columns and, with the MSK wording, 4 more) |
| `AddExternalAnnotations` | `PREFIX_Annotated.txt`, `.xlsx`, `.json` (23 columns, 25 with a transcript list, then the same appended columns) |

Column lists: `output-contract.md`. Defects still open in this flow, never to be treated as intended behaviour: D11.
Fixed in 1.6.2: D13 (`AnnotateForRepeatRegion.FirstLineIsHeader`: a repeat file's first line is data unless it is a
header), D20 and D21 (`ReadRepeatFile` and `ReadDGvFile` add 1 to each 0-based start). Fixed in 1.4.0: D6
(`annotateBreakpoint`, so a breakpoint on an unsupported chromosome or on one with no transcripts is a `-` row in both modes), D1 and D8 (`SiteDescription.describe_site`), D3 and D9
(`helper.ToOneBased` at load, intron loop bound), D4 (UTR distance measured from `cdsEnd` for `+` 3'-UTR and `-`
5'-UTR), D5 (`AnnotateEachBreakpoint._nearest_transcript`), D2 (`--rna` makes `annotateBreakpoint` call
`AnnotateEachBreakpoint(..., rnaJunction=True)`) and D10 (`-rf` is honoured; the missing-file rules below).

`main` options added in 1.4.0: `--rna` (exon-edge breakpoints become junctions) and `--no-external` (skips
`AddExternalAnnotations`, so no `_Annotated.txt`, `.xlsx` or `.json`; with a transcript list the kinase columns stay
present and empty). Every data path given on the command line (`-rf -rr -dgv -cc -cct -u -c`) is checked once before
annotating: a missing file exits with `iAnnotateSV: <option> file not found: <path>`, a Git LFS pointer is
refused as `DataPath` refuses it. A missing default file (no hg38 repeat, DGV or UniProt file, no hg18 cytoband file) logs one
warning from `main` and its columns are written empty; the readers stay silent.
`AddExternalAnnotations.main` run on its own checks its given `-r -d -c -cct -s` paths the same way;
`iAnnotateSV.main` calls it with `--missing-ok`, which lets a missing `-r` or `-d` read as empty.
