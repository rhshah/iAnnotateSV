# SV annotation: iAnnotateSV fixes, sv_annotator merge, speed and a hostable API — findings and strategy

Date: 2026-12-03, revised 2026-12-19 (new order agreed; Genome Nexus moved to later and optional), 2026-12-20 (phase 0 added; data distribution and hg38 parity decided; D12, D13 added) and 2026-12-22 (D15, D16 added).
Covers: iAnnotateSV (`develop`, `msk-target`, `feature/try_polars`), andurill/sv_annotator, and Genome Nexus as a later consumer.

Plans that implement this, in order:
0. `docs/superpowers/plans/2026-12-20-iannotatesv-phase0-harness-tests-release.md`: agent rules, lean tests, golden baseline, LFS-aware CI, a release that ships its data (release 1.3.1).
1. `docs/superpowers/plans/2026-12-03-iannotatesv-breakpoint-fixes.md`: breakpoint fixes and RNA mode (release 1.4.0).
2. `docs/superpowers/plans/2026-12-19-iannotatesv-sv-annotator-merge.md`: sv_annotator merged in, MSK profile on by default (release 1.6.0).
3. `docs/superpowers/plans/2026-12-19-iannotatesv-roadmap-library-annotations-api.md`: library and speed, hg38 data parity and the per-build split, polars trial, new annotations, hostable API, cohort check. Each phase gets its own step-level plan before it starts.

Deferred: `docs/superpowers/plans/2026-12-03-genome-nexus-sv-native-port.md` (see §5).

## 1. Where the code is today

| Branch / repo | State |
|---|---|
| iAnnotateSV `master` / `develop` | Same code (1.3.0, pandas). Works for DNA. Carries every defect in §2 except D7. Not importable as a library and its installed command is broken (D11). |
| `msk-target` | RNA fork of `master`: transcript set per breakpoint (`id1`/`id2` + `gene transcript id` file), Ensembl hg38 table (`ensembl_hg38.sv.table.txt.gz`), external annotations and kinase domain removed. Fixes D6. Adds D7. |
| `feature/try_polars` | One commit, partial polars rewrite. Does not run: every row of `testpolars_functional.txt` is `-`. Causes: `idxList` holds chromosome names instead of row numbers; `ReadFile` strips `#` from column names but `FindTranscript` reads `"#name"`; `coordData.with_columns` overwrites whole columns instead of one row; `polars` and `rich` are not in `pyproject.toml`. Fixes the D5 arithmetic and the D9 loop bound. Still has D1. Changes `bp2str`'s `globals()` check to `locals()`, which would switch every distance from 0 to 2 decimals (`500bp` → `500.00bp`). |
| `feature/index_fix_py2`, `feature/index_fix_py3` | Small `AnnotationForKinaseDomain.py` index fixes, not merged, and `index_fix_py3` must not be: its new `isinstance(transcriptIdx, int)` check rejects the `numpy.int64` that pandas returns for an index (checked with pandas 2.3.3, numpy 2.0.0), so every kinase-domain lookup would return nothing. Its other changes alter no behaviour. |
| CI and release | `python-package.yml` pulls all LFS data on every push and pull request to `master` and runs flake8 only; `iAnnotateSV/test/test_iAnnotateSVs.py` uses nose and never runs. `python-publish.yml` and `docker-publish.yml` check out without LFS (D12). The `Dockerfile` copies the whole repo, `.git` included, into the build. |
| andurill/sv_annotator | MIT licence (copyright 2019 GowthamJ). Python 2, GRCh37 only, last commit July 2020. Reads iCallSV/iAnnotateSV output and **re-parses the description text** (`Intron of PCGF3(+):1Kb after exon 9`, `{EML4:ALK}`) to get exon and intron numbers. Picks its own transcript per gene from `REFERENCE_refseq_canonical_transcripts.txt` (18,238 genes; versioned `Lookup_Transcript`, unversioned `Reported_Transcript`, `IsPanel`), independent of the transcript iAnnotateSV chose. c. positions come from a 1 bp deletion at each breakpoint run through VEP v86 (`/dmp/...` paths) or the Ensembl GRCh37 REST API; a UTR result (`c.-`, `c.*`) counts as non-coding and falls back to `chrN:g.pos`. Output: `Annotation`, `Note`, `Position`, `oncokb_sv_type`. MSK policy is in code: no output unless one gene is on the panel and coding; IMPACT tumour-suppressor and hotspot lists; a static OncoKB fusion list (January 2019); hg19 kinase-domain coordinates for IMPACT genes; Archer nomination text; CDKN2A, ERG (NM_004449) and EGFR vIII/CTD/KDD notes. Test oracle: `test/test_data_with_results.xlsx`, 157 SVs with expected `Notes`, `Position`, `Annotation` (7 have no expected output). |
| Bundled data | Everything under `iAnnotateSV/data/` is in Git LFS, 92.3 MB compressed. The large files are hg19-only: repeat regions 178 MB, DGV 74 MB, UniProt domains 27 MB, transcript table 14 MB (uncompressed); hg38 has only its transcript table. Transcript tables `hg19.sv.table.txt` and `hg38.sv.table.txt` carry unversioned ids (`NM_032291`). DGV annotation (`AnnotateForDGv.py`, hg19 only) reports any DGV entry that contains a breakpoint, with no SV-type match, overlap size or frequency; the DGV file is UCSC's 22-column format, read with the repeat reader, and only 5 of its columns are used. COSMIC files (`CosmicConsensus_transFeb2014.tsv`, `cancer_gene_census.tsv`, `cosmic_fusion_counts.tsv`) are from 2014-era releases, when COSMIC was free for academic research; they stay, with their versions recorded in a data README. |
| genome-nexus | Java 8, Spring Boot 2.2.1, MongoDB. No SV code. Its transcript data lacks chromosome, transcript/CDS bounds and exon frames. A later consumer of the API (§5). |

Update 2026-12-20 (phase 0): only the four hg19 files listed in `.gitattributes` are in LFS; DGV is 7.7 MB with five columns; see `.agents/rules/data-and-lfs.md`.

## 2. Confirmed defects

D1–D6 confirmed on 2026-12-03 by running the `msk-target` code (same breakpoint logic as `develop`) against `ensembl_hg38.sv.table.txt` with EML4 `ENST00000318522` (+) and ALK `ENST00000389048` (−).

| ID | Defect | Where | Evidence |
|---|---|---|---|
| D1 | Automatic transcript selection (no `-c`) reports **every intron→intron fusion and every intragenic exon deletion/duplication as "in frame"**. The frame is read from the zone column. | `FindTranscript.FindATranscript`: `f = queryDF.loc[idxMin]['c']` | EML4 intron 14 + ALK intron 19: auto → `in frame`; with `-c` → `out of frame` (correct). All 22 EML4 introns return frame `2` in auto mode. Fixed in plan 1 (1.4.0). |
| D2 | RNA breakpoints on exon edges (how STAR-Fusion and Arriba report them) are classed as exonic: fusion becomes `Protein Fusion: mid-exon`, no frame call. | `AnnotateEachBreakpoint` exon test | EML4 42295516 / ALK 29223528 → `mid-exon`; the same pair 1 bp into the introns → `in frame`. Fixed in plan 1 (1.4.0) in part: with `--rna`, an edge of a coding exon that faces an intron is a junction; without `--rna` nothing changes, and UTR-exon edges and the outer edges of the first and last exon keep their old text. |
| D3 | Off-by-one at every **start** coordinate. genePred `txStart`, `cdsStart`, `exonStarts` are 0-based; input positions are 1-based; they are compared directly. | `AnnotateEachBreakpoint` | 42301240 (last intron base before EML4 exon 14, 1-based) → `Exon 14 of EML4(+)`. Also in sv_annotator's oracle: `Intron of ETV1(-):547bp after exon 4` where VEP gives `c.181+548`. Fixed in plan 1 (1.4.0). |
| D4 | UTR distances use `cdsStart` where `cdsEnd` is needed (+ strand 3′-UTR, − strand 5′-UTR). | `AnnotateEachBreakpoint` UTR block | EML4 100 bp past stop → `161Kb after coding stop`; ALK 100 bp before start → `728Kb before coding start`. Fixed in plan 1 (1.4.0). |
| D5 | Intergenic: "after" distance is `abs(txEnd + position)` (never matches); "before" uses `abs(txStart − position)` even for genes upstream of the breakpoint; the "after" text prints `distBefore`. Fixing only the arithmetic exposes `Series.idxmin(axis=1)`, which raises `ValueError` on pandas 2. | `AnnotateEachBreakpoint` IGR block | 500 bp downstream of EML4 → `IGR: 164Kb before EML4(+)`. Fixed in plan 1 (1.4.0). |
| D6 | With `-c`, any breakpoint that raises `IntergenicError` or `ChrError` crashes the run: Python 3 unbinds `b1`/`b2` at the end of `except ... as b1`, so `any([b1, b2])` raises `NameError`. | `iAnnotateSV.processSV` | Fixed on `msk-target` (commit f2afdff) with error flags; not on `develop`. Fixed in plan 1 (1.4.0), with and without `-c`. |
| D7 | `msk-target` transcript lookup: `ctDict['gene'].str.contains(gene)` is a regex substring match; `ctDict.query(f'id == {id}')` only works for numeric ids; the transcript is not checked against the gene. | `msk-target` `FindCanonicalTranscript.FindCT` | Read from code. Fixed in plan 1 (1.4.0). |
| D8 | `FindAllTranscripts` typos: `d1 = row.loc['d']` and `d1 = row.loc['d2']` in the `else` branches (should assign `d` and `d2`). Latent: stale values. | `FindTranscript.FindAllTranscripts` | Read from code. Fixed in plan 1 (1.4.0). |
| D9 | Intron loop runs `k` to `exonCount − 1` and reads `exonStarts[k+1]`. | `AnnotateEachBreakpoint` | Read from code; fixed on `try_polars`. Fixed in plan 1 (1.4.0). |
| D10 | `-rf/--refFile` crashes: `refFile` is only assigned when `-rf` is absent, then `hp.ReadFile(refFile)` raises `NameError`. hg38 runs also lack `hg38_repeatRegion.tsv`, `hg38_DGv_Annotation.tsv` and an hg38 UniProt table: the repeat file's `open` raises `FileNotFoundError`, and a missing UniProt file with `-c` calls `sys.exit(1)`. Plan 1 makes those columns empty with one warning; roadmap L4 adds the hg38 data. | `iAnnotateSV.main`, `AddExternalAnnotations`, `AnnotationForKinaseDomain.run` | Read from code; `msk-target` added `refFile = args.refFile`. Fixed in plan 1 (1.4.0); the hg38 data is still roadmap L4. |
| D11 | Not usable as a library: modules import each other as top-level names (`import helper as hp`), which works only when `iAnnotateSV/` itself is on `sys.path`; the `igv` command in `pyproject.toml` points to `iAnnotateSV.iAnnotateSV:app`, which does not exist. | `iAnnotateSV/*.py`, `pyproject.toml` | Read from code. |
| D12 | The 1.3.0 wheel and image ship Git LFS pointer files instead of the data, so an installed iAnnotateSV cannot read its own reference files. The release workflows check out without LFS. | `python-publish.yml`, `docker-publish.yml` | `hg19.sv.table.txt` in the 1.3.0 wheel begins `version https://git-lfs.github.com/spec/v1`. Fixed in phase 0 (1.3.1). |
| D13 | The repeat reader skips the first line as a header, but `hg19_repeatRegion.tsv` has none, so its first repeat (`1 16777160 16777470 AluSp 2147 +`) is never reported. | `AnnotateForRepeatRegion.ReadRepeatFile` | Read from code and file. Fixed in roadmap L3. |
| D15 | Input written with a `chr` prefix (`chr7`, not `7`) silently empties the repeat and DGV columns, and the run exits 0. The readers key their dictionaries without `chr`; the lookups use the chromosome as written, so a prefixed name never matches. Each DGV miss logs one warning per breakpoint; a repeat miss logs only at info. | `AnnotateForRepeatRegion.AnnotateRepeatRegion`, `AnnotateForDGv.AnnotateDGv` | `testData.txt` (30 SVs) on the hg19 slices, plain vs `chr`-prefixed: non-empty repeat site1/site2 12/15 vs 0/0, DGV 30/28 vs 0/0, with 60 extra DGV warnings; every other column identical. Fixed in plan 2 (1.6.0): the repeat and DGV lookups strip `chr` through `helper.StripChr`, as the cytoband and MSK kinase-domain lookups do. |
| D16 | Auto mode (no `-c`) describes every breakpoint that overlaps two or more transcripts on the first of them in the reference table. Its smallest-`d` pick calls `Series.idxmin(axis=1)`, which pandas 2 rejects; the `ValueError` is caught and the first candidate taken. pandas 0.24 (1.2.1) ignored `axis` and skipped exons (an exon has no `d`), so the pick ran until 1.3.0 moved to pandas 2. | `FindTranscript.FindATranscript` | pandas 2.2.2: `idxmin(axis=1)` raises on every breakpoint with two or more candidates. `bigTestData.txt` in auto mode (the `hg19_auto` golden): 13 of 132 SVs move to another transcript, for example PTPRD NM_001171025 intron 10 → NM_002839 intron 24 and BCL2L11 NM_001204109 3′-UTR → NM_138621 exon 4. The pre-1.3.0 rule would let a UTR hit beat an exon hit: on the full Ensembl hg38 table, EML4 42295516 (DNA) becomes `5'-UTR of EML4(+):37Kb before coding start` on the non-coding ENST00000406175. Fixed in plan 2 (1.6.0): the lowest zone (exon < intron < 3′-UTR < 5′-UTR < promoter, as `FindCT`'s fallback with `-c`), then the smallest `d` in that zone, then the first candidate; a value that is not a number reads as missing, so the pick never raises. `-c` runs do not change. Each breakpoint is picked on its own, so an SV whose coding breakpoints in one gene land on two of its transcripts (rows 67, 68 and 70 of the `hg19_auto` golden) gets empty MSK columns with one warning (`MskReport`), and the facts read the reference row the site was described on (`SiteAnnotation.row`), not the first row of its name. |
| D17 | `-d/--distance` has no effect and the promoter zone (5) never occurs: `helper.ExtendPromoterRegion` computes `distance` and then copies `txStart`/`txEnd` into `geneStart`/`geneEnd`, so a transcript "overlaps" a breakpoint only within `txStart`-`txEnd` and the zone-5 branches of `AnnotateEachBreakpoint` are unreachable. The first commit (4f4555a) extended both ends; a later strand-aware version had the minus side wrong; afef3da (2017-07-13) switched it off. The zone-5 branches also treated both flanks as promoter. | `helper.ExtendPromoterRegion`, `AnnotateEachBreakpoint` | Mini table: `-d` 0, 3000 and 100000 give the same `IGR: 100bp before EML4(+)` 100 bp upstream of EML4 (+) and `IGR: 1bp after ALK(-)` 1 bp upstream of ALK (-); no golden row has `Promoter of`. Fixed in plan 2 (1.6.0), owner option A: the promoter is the `-d` bases (default 3000) upstream of the transcription start, by strand (`txStart - d` to `txStart - 1` on `+`, `txEnd + 1` to `txEnd + d` on `-`), its distance is from the TSS, the downstream flank is never a promoter, `-d 0` turns promoters off and a negative or fractional `-d` is a usage error. With `-c`, `FindCT`'s gene rule takes the first listed gene among the candidates with an exon, intron or UTR hit, in reference order, and a listed gene whose only hits are promoters only when no candidate has such a hit (oracle row 33); within the chosen gene its listed transcript wins even at its promoter, also over another gene's exon, intron or UTR (hg19 11:2163205 with cv6: `Promoter of IGF2(-):851bp`, where 1.5.0 gave INS-IGF2's 3'-UTR); a transcript name on several rows takes its lowest-zone row; a breakpoint file's transcript applies first. The `hg19_auto` golden: 5 of 132 SVs move from `IGR` to `Promoter of` (C1orf229, SNAR-E), two of them from fusion `-` to `Transcript Fusion {SNAR-E:CASP8}` (D19 puts them back to `-`); the cv6 golden does not change. sv_annotator's promoter text came from both flanks and measured from `txStart`, so 1.6.0's site text differs on oracle rows 31, 37, 70 and 92 (`output-contract.md`). |
| D18 | On a `-` transcript the intron number of an intron site is one higher than its number along the transcript: `describe_site` takes the transcript number of the lower genomic flanking exon, which on `-` is the exon after the intron, so intron i (between exons i and i + 1) comes out as i + 1. The number is not an output column and the site text is right. `PredictFunction` uses it for the "within intron" test and the exon count of an intragenic SV, where the shift cancels whenever both breakpoints sit on `-` transcripts. `coordinates-and-sites.md` already said intron numbers are counted along the transcript. | `SiteDescription.describe_site` | Mini table: `Intron of ALK(-):1bp before exon 20` (2:29223529) gives intron number 20 and `Intron of ALK(-):1bp after exon 20` (2:29223341) 21, where `SiteFacts.exon_intron` gives 19 and 20; the `--rna` junction `Junction of ALK(-): before exon 20` (2:29223528) gives 20 for the intron it faces, 19. Fixed in plan 2 (1.6.0): the smaller of the two flanking exon numbers on either strand, so a junction has the number of the intron it faces. `PredictFunction`'s `abs(intronnum2 - intronnum1)` stays the number of exons between two introns of one transcript and is not changed. No golden row changes; the fusion text can change only for an intragenic SV whose two intron breakpoints land on transcripts of opposite strands that share a gene name (341 gene names in the hg19 table have transcripts on both strands). The MSK columns count introns themselves (`SiteFacts.exon_intron`) and never read this number. |
| D19 | With promoter sites back (D17), the fusion text counts a promoter (zone 5) as part of its transcript on either side: `txactive = zone > 0 and zone != 3`. On the side whose read keeps the gene's 5' end (`strandmatch`: a `+` transcript with read strand 0, a `-` one with 1), a promoter breakpoint keeps only DNA upstream of the TSS, and the gene's TSS and exons go to the other piece, so that gene cannot give this junction a transcript; between two genes it still produced `Transcript Fusion {A:B}`, `Antisense Fusion` or a `Protein Fusion`, as sv_annotator's iAnnotateSV did. | `PredictFunction.PredictFunctionForSV` | Mini table: an EML4(+) promoter (str 0) with an ALK(-) intron (str 0) gave `Transcript Fusion {EML4:ALK}`, an ALK(-) promoter (str 1) with an EML4(+) intron (str 1) `Transcript Fusion {ALK:EML4}`, and an EML4 promoter (str 0) with an ALK intron (str 1) `Antisense Fusion`. The `hg19_auto` golden after D17: the two SNAR-E(-) promoter rows (str1 1) read `Transcript Fusion {SNAR-E:CASP8}`. Fixed in plan 2 (1.6.0), owner-approved rule: between two genes a promoter counts as part of its transcript only on the side that is not `strandmatch` (the 3' partner, as in a TERT promoter swap); within one gene it still counts, so a deletion from a gene's promoter into its intron stays `Deletion within transcript`; zones 1-4 do not change. The `hg19_auto` golden: the two SNAR-E rows go back to `-`, no other row changes; the cv6 golden does not change. Oracle rows 44 and 57 (RTP5 and ABL1 promoters on the 5' side) go from sv_annotator's `Protein Fusion: mid-exon  {RTP5:PDCD1}` and `Transcript Fusion {ABL1:BCR}` to `-`; rows 70 and 72 (one gene) and 92 (TERT on the 3' side) do not change. Note, Annotation and Position do not change (the MSK wording reads the fusion text only when both breakpoints are coding); a live OncoKB query of such a row is sent as not a functional fusion. |

Not defects, kept as is: the repeat columns are named `repName-repClass-repFamily` but hold the file's `repName-score-strand` (for example `AluSp-2147-+`); non-coding transcripts (`cdsStart == cdsEnd`) are described as UTR; IGR "before/after" is genomic orientation. (`-d/--distance` having no effect was listed here until it became D17.)

sv_annotator issues the merge removes:

| ID | Issue |
|---|---|
| S1 | Two transcript choices: iAnnotateSV's per-site transcript and sv_annotator's per-gene canonical transcript can differ, so the Note's exons can come from a different transcript than `site1`. |
| S2 | It re-parses iAnnotateSV's text; the new RNA text `Junction of EML4(+): after exon 13` would break it. |
| S3 | VEP or the Ensembl REST API per breakpoint; neither works in a self-hosted service without them. |
| S4 | `get_notes` computes kinase status inside `map(...)`; in Python 3 `map` is lazy and the result is unused, so a direct port silently drops every kinase sentence. |
| S5 | GRCh37-only data: cytobands (NCBI ideogram), kinase-domain coordinates, `refFlat_summary.txt`. |
| S6 | EGFR vIII/CTD/KDD are found by a regex over the finished Note (`exons 2 - 7`). |

## 3. Decisions for the iAnnotateSV fixes

1. **Base the fixes on `develop`, not `feature/try_polars`.** The polars branch does not run and has no tests to show when it is right. Park it; try polars later against the golden tests this work creates.
2. **One codebase for DNA and RNA.** Fold `msk-target` into `develop` as options: `--rna` (exon-edge breakpoints are junctions), a breakpoint-level transcript file (detected by an `id` column), `--no-external` (skip repeat, DGV, COSMIC and kinase annotation), and ship `ensembl_hg38.sv.table.txt.gz`.
3. **Convert coordinates once at load.** `helper.ToOneBased` adds 1 to `txStart`, `cdsStart` and every `exonStarts` value, so every comparison is between 1-based closed intervals.
4. **RNA junction text.** In `--rna` mode an exon-edge breakpoint that has an intron on that side is described as `Junction of EML4(+): after exon 13` / `Junction of ALK(-): before exon 20`, keeps zone 2 (intron), and takes the frame of the adjacent intron, so `PredictFunction` calls the frame unchanged. Outer edges of the first and last exon are not junctions. DNA mode is unchanged.
5. **Intergenic.** The breakpoint is "before" the nearest transcript that starts after it, or "after" the nearest transcript that ends before it, whichever is closer; ties go to "before".
6. **Every behaviour change is visible.** A golden baseline is captured from `develop` before any fix (phase 0); each fix regenerates it and the commit pastes `scripts/golden_diff.py` output, naming the defect behind each changed row.
7. **Do not merge `feature/index_fix_py3`** (§1).

## 4. Strategy (agreed 2026-12-19)

### Order

0. Phase 0: agent rules and guards, a small test suite with a golden baseline of today's output, CI that does not download LFS on ordinary runs, and one release workflow whose wheel and image contain the data (phase 0 plan, release 1.3.1).
1. Fix iAnnotateSV and fold in RNA mode (plan 1, release 1.4.0).
2. Merge sv_annotator, with the MSK profile on by default (plan 2, release 1.6.0).
3. Library and speed: importable package (D11), one entry point, a benchmark, an interval index with compact repeat data, hg38 data parity with the per-build split, then the polars trial (roadmap phase L).
4. New annotations, population SV overlap and HGVS first (roadmap phase N).
5. Hostable API with VCF in and out, as a Docker image (roadmap phase A).
6. Cohort check on HPC, then switch pipelines (roadmap phase V).

Phase 0 comes first so every later change is measured against a golden baseline, and so 1.3.1 replaces packages that ship pointer files instead of data (D12). Polars comes after the merge so it is tried against complete golden outputs. New annotations come after the speed work so they are written once, on the final engine, and population overlap gets the interval index it needs. Genome Nexus comes last (§5).

### Three layers in one tool

1. **Core** (iAnnotateSV, fixed): each breakpoint's site and the event with its frame.
2. **Facts** (from sv_annotator, any build): SV type, c. position per breakpoint, cytoband, OncoKB status; later (phase N) HGVS, population overlap, genes spanned, kept protein domains, SO terms. Facts are computed on the transcript iAnnotateSV picked for that site, which removes S1.
3. **Profiles**: the MSK profile carries the canonical transcript list, the panel, hotspot and tumour-suppressor lists, kinase-domain ranges, the fallback OncoKB list and sv_annotator's wording rules. It is **on by default**; `--profile none` turns it off. Panel gating only leaves the profile columns empty; facts are always written.

### Output rule

With today's input format, `_functional.txt` keeps its 15 columns (13 without `-c`) and `_Annotated.txt` its 25 (23, the functional columns plus 10 external ones), with names, order and values unchanged, except where a listed defect fix applies (each changed golden row names its defect). New results go in new columns after all of them, in both files: facts first, then the profile columns, which keep sv_annotator's names (`Annotation`, `Note`, `Position`, `oncokb_sv_type`). New inputs have their own outputs: VCF in gives annotated VCF out; the API returns JSON.

### OncoKB

A live call with the host's own token (`ONCOKB_TOKEN`). Only gene names and SV type are sent. With no token or no network, the OncoKB columns stay empty with one warning, and only the MSK wording's "fusion"/"rearrangement" choice falls back to the bundled January 2019 list, so the profile columns stay stable on HPC. sv_annotator's override (a hotspot kinase gene that keeps its entire kinase domain counts as a known fusion) stays in the profile.

### Borrowed from other annotators

| What | Learned from | Phase |
|---|---|---|
| Population SV overlap: gnomAD-SV per build plus a local normals file; same type and ≥ 50% reciprocal overlap for deletions, duplications and inversions; both ends within a window for breakend pairs; reports best match, highest allele frequency, match count and a "common" flag; flags, never filters. The DGV column stays as it is. | AnnotSV, gnomAD-SV | N2 (first) |
| HGVS: versioned transcripts and chromosome accessions; per-breakpoint c./n./g.; whole-variant descriptions; junction notation for translocations and fusions. The ISCN-like `t(9;22)(q34.12;q11.23)(…)` stays in the MSK `Annotation` column. | HGVS recommendations, VEP, Mutalyzer/VariantValidator for checking | N1 (first) |
| Genes spanned by deletions, duplications and inversions (e.g. CDKN2A inside an MTAP–DMRTA1 deletion). | AnnotSV, GATK SVAnnotate | N3 |
| Protein domains kept by each partner (Pfam), generalising the kinase check; RNA read-through and paralog flags. | Arriba, AGFusion, STAR-Fusion | N4 |
| Sequence Ontology consequence terms; SV VCF in (`<DEL>`, `<DUP>`, `<INV>`, breakend pairs) and annotated VCF out. | VEP, SnpEff | N5, A |
| MANE Select as the transcript set when the MSK profile is off (GRCh38). | VEP | N1 |

Not taken: germline ACMG CNV scoring, dozens of annotation sources, and running as a VEP plugin.

### Data

Decided 2026-12-19 and 2026-12-20:

- **Data stays in the repo, in Git LFS.** The PyPI wheel and the GHCR image are both built from the repo and both carry the data; nothing is downloaded at run time. Release assets and Zenodo were considered and rejected.
- **LFS only where needed.** Only files of 1 MB or more are in LFS. Ordinary CI runs on small plain-git slices of the data and downloads no LFS; a full-assets check (when data changes) and the release are the only jobs that pull LFS, which keeps the free LFS bandwidth for them.
- **Size limit.** Every file in `dist/` is at most 90 MB (PyPI's default limit is 100 MB per file and 10 GB per project). Room is made without changing output: DGV slimmed to the 5 columns read (phase 0, 18.0 → 2.5 MB compressed) and the repeat file shipped in compact form (roadmap L3, 59.1 → 36.0 MB).
- **hg38 parity.** hg38 gets the same repeat, DGV and UniProt annotations as hg19 (roadmap L4).
- **Split per build only when the size check fails.** The large per-build files then move into `iannotatesv-data-hg19` and `iannotatesv-data-hg38` PyPI packages, built from the same repo and required by the code package. Adding the hg38 data is expected to trip the check.
- Reference tables gain transcript versions for HGVS (N1). The COSMIC files stay (see §1). MSK-internal data is never shipped.

## 5. Genome Nexus (later, optional)

Genome Nexus can call the hosted API the way it calls its separate VEP service. The API can offer a transcript set built from Genome Nexus's Ensembl release and canonical list, so SV and SNV annotations agree. A native Java port stays possible; its plan is kept but deferred.

## 6. Open questions

- Do HPC compute nodes reach the internet? If not, OncoKB columns are empty on HPC runs and the MSK wording uses the fallback list.
- Does the clinical pipeline run iAnnotateSV with `-c canonical_transcripts_cv6.txt`? The MSK profile's columns are computed on iAnnotateSV's chosen transcript, so they match sv_annotator only when the canonical list is used.
- Where `canonical_transcripts_cv6.txt` and sv_annotator's list disagree on a gene, which wins? Plan 2 Task 2 lists the genes; until decided, cv6 wins so existing columns do not change.
- Does the TARGET pipeline already move RNA breakpoints into introns before calling iAnnotateSV? If so, `--rna` changes nothing for it until it stops doing that.
- Which normal-sample SV call sets exist for a local normals file?
- Does gnomAD-SV's licence allow shipping a slimmed copy inside the PyPI package and the image (N2)?

Rough effort for one developer: phase 0 ≈ 1 week; plan 1 ≈ 1 week; plan 2 ≈ 2 weeks; phase L ≈ 1–2 weeks plus 1 for hg38 data and 1–2 for polars; phase N ≈ 3–4 weeks; phase A ≈ 2 weeks; phase V ≈ 2 weeks.
