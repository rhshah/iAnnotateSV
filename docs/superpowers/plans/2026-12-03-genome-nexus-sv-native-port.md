# Genome Nexus native SV annotation (DNA, RNA, sv_annotator facts) — Implementation Plan

> **Status (2026-12-19): deferred, not scheduled.** The agreed order is iAnnotateSV fixes → sv_annotator merge → library and speed → new annotations → hostable API (spec §4). Genome Nexus would first call the hosted API (spec §5). This native port is optional; if it is picked up, re-plan it against iAnnotateSV ≥ 1.5.0, where the MSK wording is a profile that stays outside Genome Nexus.

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Genome Nexus annotates structural variants natively (DNA breakpoints, RNA junctions, and the factual parts of sv_annotator) with results that match iAnnotateSV 1.4.0, proven by a shared conformance suite.

**Architecture:** Contract first (spec §4, option C). iAnnotateSV 1.4.0 is the reference. It exports versioned JSON conformance cases that carry their own transcript models, so Python and Java are compared on the same input regardless of data source. genome-nexus-importer adds the transcript fields the algorithm needs; genome-nexus adds a pure-Java SV core (tested without Mongo), a Mongo-backed transcript provider, an endpoint and enrichers. MSK clinical wording stays in a separate Python 3 formatter that reads Genome Nexus JSON.

**Tech Stack:** Python ≥ 3.10 (reference, importer); Java 1.8, Spring Boot 2.2.1.RELEASE, Spring Data MongoDB, JUnit 4 + Mockito (Genome Nexus conventions); Ensembl 111 for GRCh37 and GRCh38.

**Spec:** `docs/superpowers/specs/2026-12-03-sv-annotation-findings-and-strategy.md`. **Depends on:** `docs/superpowers/plans/2026-12-03-iannotatesv-breakpoint-fixes.md` merged and released as 1.4.0.

**Scope note:** Phase A (this repo) is written to step level. Phases B–F touch other repos and need the maintainers' agreement from Task A0. Each has the names, interfaces and tests fixed here; write a step-level plan for each phase before starting it.

## Global Constraints

- Genome Nexus: Java 1.8, Spring Boot 2.2.1.RELEASE, existing module layout (`model`, `component`, `persistence`, `service`, `web`). Only additive changes: no existing endpoint, field or collection changes meaning.
- All coordinates in cases, importer output and API are 1-based closed intervals.
- A transcript overlaps a breakpoint only within `txStart`–`txEnd` (iAnnotateSV's promoter extension is disabled), so zone 5 never occurs; keep the code for API compatibility.
- Conformance cases are the single source of truth for algorithm parity. iAnnotateSV CI and Genome Nexus CI both run every case; a case changes only in iAnnotateSV and reaches Genome Nexus through a pinned tag.
- Description and event strings in Genome Nexus are identical to iAnnotateSV 1.4.0 for the same transcript model (including `bp2str`'s 0-decimal output and the double space in `Protein Fusion: in frame  {A:B}`).
- Never in Genome Nexus: the Note sentences, Archer nomination text, IMPACT panel / hotspot / tumour-suppressor gene lists, CDKN2A and ERG special notes.
- Endpoint paths: `POST /annotation/structural-variant`, `GET /annotation/structural-variant/{chromosome1},{position1},{strand1},{chromosome2},{position2},{strand2}`.
- Clinical SV call files used for cohort validation stay on HPC; only aggregate diff tables come back.

## Review Focus

1. Ensembl exon phase vs genePred `exonFrames`: the two use different conventions, and a wrong conversion silently flips every frame call. Pinned by the parity test in Task B1.
2. A transcript id requested for a breakpoint that the transcript does not cover → warning and fallback, same as iAnnotateSV. Case set `unit/` must contain one (Task A1).
3. Breakpoints on chromosomes Genome Nexus has no transcripts for (`MT`, contigs) → a site with `description` `-` and event `-`, HTTP 200. Test in Task C3.
4. `isoformOverrideSource` changes the chosen transcript only where several overlap; RNA requests that name a transcript ignore it. Test in Task C3.
5. Batch POST with one bad item (missing position) → that item reports an error and the others are annotated. Test in Task C3.

---

## Phase A — Contract (this repo, after 1.4.0)

### Task A0: RFC on genome-nexus

- [ ] **Step 1:** Open an issue on genome-nexus/genome-nexus titled "RFC: native structural-variant annotation", linking the spec and pasting: the endpoint paths and JSON shapes from Task C1, the importer fields from Task B1, the conformance approach, and the list of what stays out of Genome Nexus.
- [ ] **Step 2:** Record the outcome (accepted / changes requested) at the top of this plan. Phases B–E start only after acceptance. If names change, update Global Constraints and Task C1 before continuing.

### Task A1: Conformance case format and exporter

**Files:**
- Create: `conformance/schema/sv-case.schema.json`, `conformance/README.md`
- Create: `scripts/export_conformance.py`
- Create: `conformance/cases/unit/*.json`, `conformance/cases/hg19_testData_gene/*.json`, `conformance/cases/hg19_bigTestData_auto/*.json`, `conformance/cases/ensembl_rna/*.json`
- Create: `tests/test_conformance.py`
- Modify: `iAnnotateSV/helper.py` (add `CaseTranscriptsToFrame`)

**Interfaces:**
- Produces the case format (JSON, one case per file):

```json
{
  "id": "eml4-alk-v1-rna-junction",
  "mode": "rna",
  "selection": "auto",
  "input": {"chromosome1": "2", "position1": 42295516, "strand1": 0,
            "chromosome2": "2", "position2": 29223528, "strand2": 0,
            "transcriptId1": null, "transcriptId2": null},
  "canonical": null,
  "transcripts": [{"transcriptId": "ENST00000318522", "hugoSymbol": "EML4", "chromosome": "2", "strand": "+",
                   "txStart": 42169353, "txEnd": 42332548, "cdsStart": 42169612, "cdsEnd": 42330207,
                   "exons": [{"start": 42169353, "end": 42169636, "frame": 0}]}],
  "expected": {"site1": {"hugoSymbol": "EML4", "transcriptId": "ENST00000318522",
                         "description": "Junction of EML4(+): after exon 13", "zone": 2,
                         "intronNumber": 13, "intronFrame": 1},
               "site2": {"...": "..."},
               "event": "Protein Fusion: in frame  {EML4:ALK}"}
}
```

  `mode` ∈ `dna|rna`; `selection` ∈ `auto|gene|breakpoint`; `canonical` is `{hugoSymbol: [transcriptId]}` for `gene`, else `null`; exons are in genomic order and `frame` is genePred `exonFrames` (−1 = non-coding); `intronFrame` is whatever iAnnotateSV produces. The values above are illustrative except the descriptions and event, which come from plan 1's tests.
- Produces: `helper.CaseTranscriptsToFrame(transcripts: list[dict]) -> pd.DataFrame`: builds a genePred-shaped, already-1-based frame (`attrs['one_based'] = True`) that `AnnotateEachBreakpoint` accepts.
- Produces: `scripts/export_conformance.py --ref PATH --sv PATH --mode dna|rna --selection auto|gene|breakpoint [--canonical PATH] --out DIR`. For each SV it stores the transcripts that overlap either breakpoint plus the nearest transcript before and after each breakpoint (enough to reproduce intergenic results), and the expected output from iAnnotateSV.

- [ ] **Step 1: Write the failing test**: `tests/test_conformance.py::test_case(case_path)`, parametrized over `conformance/cases/**/*.json`, rebuilds the reference with `CaseTranscriptsToFrame`, runs the same calls as `processSV`, and asserts `site1`, `site2` and `event` equal `expected`.
- [ ] **Step 2: Run** — Run: `python -m pytest tests/test_conformance.py -q` — Expected: error, no cases and no `CaseTranscriptsToFrame`.
- [ ] **Step 3: Write the schema, `CaseTranscriptsToFrame` and the exporter.**
- [ ] **Step 4: Export the four case sets:** `unit/` from every position used in plan 1's tests (DNA and RNA), `hg19_testData_gene/` (30 rows, `canonical_transcripts_cv6.txt`), `hg19_bigTestData_auto/` (133 rows), `ensembl_rna/` (EML4–ALK v1, v3, exon 14, plus the breakpoint-mode fixtures).
- [ ] **Step 5: Hand-check five cases** (one per region type and one RNA junction) against the transcript coordinates and note the check in `conformance/README.md`.
- [ ] **Step 6: Run** — Run: `python -m pytest tests -q` — Expected: all pass.
- [ ] **Step 7: Commit and tag** — `git add conformance scripts/export_conformance.py iAnnotateSV/helper.py tests/test_conformance.py && git commit -m "feat: SV conformance cases and exporter" && git tag conformance-v1`

### Task A2: sv_annotator facts as a reference module

**Files:**
- Create: `iAnnotateSV/SVFacts.py`
- Create: `iAnnotateSV/data/cytoband/hg19_cytoBand.txt`, `iAnnotateSV/data/cytoband/hg38_cytoBand.txt` (UCSC `cytoBand.txt`)
- Modify: `iAnnotateSV/iAnnotateSV.py` (`--facts` adds columns), `scripts/export_conformance.py` (adds `expected.facts`)
- Test: `tests/test_svfacts.py`, `tests/fixtures/sv_annotator_expected.tsv` (the `Annotation` and `Position` columns of sv_annotator's `test/test_data_with_results.xlsx`, saved as TSV)

**Interfaces:**
- Consumes: 1-based reference rows (plan 1 Task 3), site annotations (plan 1 Task 2).
- Produces, in `SVFacts`:
  - `hgvsc(tx: pd.Series, position: int) -> str | None`: `c.N` (coding exon), `c.N+d` / `c.N-d` (intron; nearer exon, `+` on a tie), `c.-N` (5′-UTR), `c.*N` (3′-UTR); `None` for non-coding transcripts.
  - `exons_involved(site1, site2, event: str) -> str`: `"EML4 exon 13 to ALK exon 20"` for fusions (last retained exon of the 5′ partner, first retained exon of the 3′ partner); `"exons 2 - 7"` for intragenic events.
  - `kinase_domain(tx: pd.Series, pfam: list[tuple[str, int, int]], position: int, keeps_upstream: bool) -> str`: `ENTIRE`, `PARTIAL`, `NONE` or `NOT_KINASE`, from Pfam `PF00069` / `PF07714` protein ranges mapped through the CDS.
  - `special_variant(gene: str, svtype: str, exons: str) -> str | None`: `EGFR_VIII` (deletion, exons 2–7), `EGFR_CTD` (not a duplication, exon 25 to 26/27/28), `EGFR_KDD` (duplication, exon 18 to 25/26), copied from sv_annotator `special_cases`.
  - `cytoband(chromosome: str, position: int, assembly: str) -> str` (for example `2p23.2`).
  - `sv_name(...) -> str`: the sv_annotator `Annotation` string (`EML4 (NM_019063) - ALK (NM_004304) fusion: …`), RefSeq ids when known.
- `--facts` output columns: `hgvsc1 hgvsc2 exons_involved kinase_domain1 kinase_domain2 special_variant cytoband1 cytoband2 sv_name`.

- [ ] **Step 1: Write the failing tests**: one per function on EML4/ALK positions from plan 1 (`hgvsc` exon, intron +/−, both UTRs; `exons_involved` for v1 = `"EML4 exon 13 to ALK exon 20"`; `kinase_domain` ALK 3′ partner retaining exon 20 onward = `ENTIRE`; `special_variant('EGFR', 'DELETION', 'exons 2 - 7') == 'EGFR_VIII'`; `cytoband('2', 29223528, 'hg38')` starts with `'2p23'`), and `test_matches_sv_annotator` comparing `sv_name` and `exons_involved` to `sv_annotator_expected.tsv` row by row on hg19.
- [ ] **Step 2: Run** — Run: `python -m pytest tests/test_svfacts.py -q` — Expected: `ModuleNotFoundError: SVFacts`.
- [ ] **Step 3: Implement `SVFacts` and `--facts`.** Rows that differ from sv_annotator because of D1–D10 are listed in the test as known differences with the defect id.
- [ ] **Step 4: Run** — Run: `python -m pytest tests -q` — Expected: all pass.
- [ ] **Step 5: Re-export cases with `expected.facts`, commit, tag `conformance-v2`.**

---

## Phase B — genome-nexus-importer

### Task B1: Transcript coordinates, exon frames and indexes

**Files:**
- Create: `scripts/transcript_coordinates.py`, `scripts/test_files/eml4_alk.genePred` (from `gtfToGenePred -genePredExt -geneNameAsName2` on the Ensembl 111 GTF lines of `ENST00000318522` and `ENST00000389048`)
- Modify: `scripts/transform_gff_to_tsv_for_exon_info_from_ensembl.py` (keep CDS `phase`), `scripts/add_domains_hugo_ccds_refseq_exon_info_uniprot_to_ensembl_transcript.py` (write the new fields), `scripts/import_mongo.sh` (indexes), `scripts/unit_test_transformations.py`
- Regenerate: `data/grch37_ensembl111/export/ensembl_biomart_transcripts.json.gz`, `data/grch38_ensembl111/export/ensembl_biomart_transcripts.json.gz`

**Interfaces:**
- Produces, per transcript document: `chromosome` (string, no `chr`), `strand` (`1`/`-1`), `tx_start`, `tx_end`, `cds_start`, `cds_end` (1-based; CDS fields `null` for non-coding), and `exons[].frame` (genePred convention, −1 non-coding).
- Produces indexes on `ensembl.biomart_transcripts`: `{chromosome: 1, tx_start: 1, tx_end: 1}` and `{chromosome: 1, tx_end: 1}`.

- [ ] **Tests:** `test_eml4_alk_coordinates` (EML4 GRCh38: `chromosome '2'`, `tx_start 42169353`, `tx_end 42332548`, `cds_start 42169612`, `cds_end 42330207`; take ALK values from the genePred fixture); `test_exon_frames_match_genepred` (both transcripts, every exon, against `eml4_alk.genePred` `exonFrames`); `test_noncoding_has_null_cds`. The frame conversion is whichever passes the parity test; record it in the function docstring.
- [ ] **Done when:** both exports are regenerated, the tests pass, and a fresh `gn-mongo` image with the indexes builds. Commit to a branch on a fork; PR to genome-nexus-importer referencing the RFC.

---

## Phase C — genome-nexus core

### Task C1: Model

**Files (module `model`, package `org.cbioportal.genome_nexus.model`):** create `StructuralVariantQuery.java`, `BreakpointAnnotation.java`, `StructuralVariantAnnotation.java`; modify `EnsemblTranscript.java` (`chromosome`, `strand`, `txStart`, `txEnd`, `cdsStart`, `cdsEnd`) and `Exon.java` (`frame`).

**Interfaces:**
- `StructuralVariantQuery`: `String id, chromosome1, chromosome2, transcriptId1, transcriptId2; Integer position1, strand1, position2, strand2`.
- `BreakpointAnnotation`: `String hugoSymbol, transcriptId, refseqTranscriptId, description, region, transcriptStrand, hgvsc, kinaseDomain, cytoband; Integer zone, intronNumber, intronFrame`. `region` ∈ `EXON, INTRON, JUNCTION, UTR5, UTR3, PROMOTER, INTERGENIC`; `zone` keeps iAnnotateSV's codes (0 IGR, 1 exon, 2 intron/junction, 3 3′-UTR, 4 5′-UTR, 5 promoter).
- `StructuralVariantAnnotation`: `StructuralVariantQuery query; BreakpointAnnotation site1, site2; String event, frame, fivePrimeGene, threePrimeGene, exonsInvolved, specialVariant, svName, errorMessage; OncokbAnnotation oncokb`. `frame` ∈ `IN_FRAME, OUT_OF_FRAME, MID_EXON, NOT_APPLICABLE`.
- [ ] **Tests:** JSON round-trip for each class with the existing `JsonToObjectMapper` test utilities; an `EnsemblTranscript` read from an importer document with the new fields.

### Task C2: Transcript provider

**Files (module `service`, package `org.cbioportal.genome_nexus.service.sv`):** create `TranscriptModel.java`, `ExonModel.java`, `TranscriptModelProvider.java`, `internal/MongoTranscriptModelProvider.java`; modify `persistence/.../internal/EnsemblRepositoryCustom.java` and `EnsemblRepositoryImpl.java`.

**Interfaces:**
- `TranscriptModel`: `transcriptId, hugoSymbol, chromosome, strand ("+"/"-"), txStart, txEnd, cdsStart, cdsEnd, List<ExonModel> exons` (genomic order), `refseqMrnaId`, `List<PfamDomainRange> pfamDomains`. `ExonModel`: `start, end, frame`.
- `TranscriptModelProvider`: `List<TranscriptModel> findOverlapping(String chromosome, int position)`, `TranscriptModel findNearestStartAfter(String chromosome, int position)`, `TranscriptModel findNearestEndBefore(String chromosome, int position)`, `TranscriptModel findById(String transcriptId)` (version suffix ignored).
- Repository additions: `List<EnsemblTranscript> findTranscriptsOverlapping(String chromosome, int position)`, `EnsemblTranscript findTranscriptWithNearestStartAfter(String chromosome, int position)`, `EnsemblTranscript findTranscriptWithNearestEndBefore(String chromosome, int position)`.
- [ ] **Tests:** `InMemoryTranscriptModelProvider` (test helper built from a case's `transcripts`) and `MongoTranscriptModelProvider` return the same results for the EML4/ALK positions from plan 1 (Mongo side via mocked `MongoTemplate`, following existing repository tests).

### Task C3: Algorithm, service and endpoint

**Files (package `...service.sv`):** create `BreakpointClassifier.java`, `SiteDescriber.java`, `IntergenicLocator.java`, `TranscriptSelector.java`, `EventPredictor.java`, `StructuralVariantAnnotationService.java`, `internal/StructuralVariantAnnotationServiceImpl.java`; **(module `web`):** `StructuralVariantAnnotationController.java`. **Tests:** `service/src/test/java/.../sv/ConformanceTest.java`, `service/src/test/resources/sv-conformance/` (copied by `scripts/sync_sv_conformance.sh <tag>`, tag pinned in `service/src/test/resources/sv-conformance/VERSION`), `web/src/test/java/.../web/StructuralVariantAnnotationIntegrationTest.java`.

**Interfaces (ports of plan 1's Python, same rules):**
- `BreakpointClassifier.classify(String chromosome, int position, List<TranscriptModel> overlapping, boolean rnaJunction) -> List<SiteCandidate>` (`AnnotateEachBreakpoint` with the junction rule).
- `SiteDescriber.describe(SiteCandidate c) -> BreakpointAnnotation` (`describe_site`).
- `IntergenicLocator.locate(String chromosome, int position, TranscriptModel startAfter, TranscriptModel endBefore) -> BreakpointAnnotation` (`_nearest_transcript`).
- `TranscriptSelector.select(List<SiteCandidate> candidates, String explicitTranscriptId, Set<String> canonicalIds) -> SiteCandidate`: explicit id first (warn and fall back if it does not cover), then canonical (from `isoformOverrideSource`), then lowest distance (`FindATranscript`).
- `EventPredictor.predict(BreakpointAnnotation s1, int strand1, BreakpointAnnotation s2, int strand2) -> EventPrediction` (`PredictFunctionForSV`; `EventPrediction`: `String event, frame, fivePrimeGene, threePrimeGene`).
- `StructuralVariantAnnotationService.annotate(List<StructuralVariantQuery> queries, String mode, String isoformOverrideSource, List<String> fields) -> List<StructuralVariantAnnotation>`.
- Controller: the two paths in Global Constraints; request params `mode` (`dna` default, `rna`), `isoformOverrideSource` (same default as `/annotation`), `fields`.
- [ ] **Tests:** `ConformanceTest` (JUnit 4 `Parameterized`) over every case with `InMemoryTranscriptModelProvider`; it must pass 100%. Integration tests for Review Focus 3, 4 and 5. One GET test for EML4–ALK v1 with `mode=rna` returning `site1.description == "Junction of EML4(+): after exon 13"`.

---

## Phase D — Enrichment (sv_annotator facts)

### Task D1: Facts in Genome Nexus

**Files (package `...service.sv`):** create `BreakpointHgvsc.java`, `ExonsInvolved.java`, `KinaseDomainRetention.java`, `SpecialVariantClassifier.java`, `CytobandLocator.java` (resources `web/src/main/resources/cytoband/{grch37,grch38}.txt`), `SvNameBuilder.java`. Same rules and outputs as Task A2's `SVFacts` functions; enabled with `fields=hgvsc,kinase_domain,cytoband` (exons involved, special variant and SV name always on).

- [ ] **Tests:** `ConformanceTest` also asserts `expected.facts` for cases exported with `conformance-v2`. A one-off script `scripts/check_hgvsc_against_vep.sh` annotates 100 breakpoints as 1 bp deletions through the existing `/annotation/genomic` endpoint and reports any HGVSc that disagrees with `BreakpointHgvsc`.

### Task D2: OncoKB structural-variant enrichment

**Files:** modify `service/.../OncokbService.java` and the OncoKB remote client (new call), create `service/.../enricher/StructuralVariantOncokbEnricher.java`.

- Calls OncoKB `annotate/structuralVariants` with gene A, gene B, the SV type (`DELETION`, `DUPLICATION`, `INVERSION`, `TRANSLOCATION`, `FUSION`), and whether the fusion is functional. Confirm parameter names against OncoKB's live API docs before coding. Uses the existing OncoKB token configuration; enabled with `fields=oncokb`. Replaces sv_annotator's static fusion list (`isKnownFusion`).
- [ ] **Tests:** mocked OncoKB responses for EML4–ALK (oncogenic fusion) and a non-functional rearrangement; missing token → `oncokb` absent, no error.

---

## Phase E — Cohort validation

### Task E1: Python vs Genome Nexus on real SV calls

- [ ] Run iAnnotateSV 1.4.0 (`--facts`) and a Genome Nexus instance on IMPACT (DNA), ACCESS (DNA) and TARGET (RNA, `--rna`) SV call sets as SLURM jobs (`auto-` job names), comparing every output field. Reading the call files needs the operator's approval under the HPC rules, as they sit outside the work folders.
- [ ] Bring back only an aggregate table: counts of matches and of each difference class (transcript choice from RefSeq vs Ensembl, canonical source, frame, description, facts). Every class is either fixed or explained in `conformance/README.md`; add a case for each fixed one.
- [ ] **Done when:** zero unexplained differences.

---

## Phase F — MSK formatter and consumers

### Task F1: sv_annotator v2 (Python 3, wording only)

- [ ] In a fork of andurill/sv_annotator (or a move under rhshah): Python 3; input is Genome Nexus `StructuralVariantAnnotation` JSON (or iAnnotateSV `--facts` output); output columns `Annotation`, `Note`, `Position`, `oncokb_sv_type` as today. Gene lists (IMPACT panel, hotspots, tumour suppressors) move from `main/constants.py` into versioned config files. No VEP call and no `/dmp` paths.
- [ ] **Test:** reproduce `test/test_data_with_results.xlsx`; differences allowed only where a D1–D10 fix applies, each listed.

### Task F2: Switch consumers

- [ ] Pipelines that call iAnnotateSV + sv_annotator move to Genome Nexus + sv_annotator v2. iAnnotateSV stays as the offline/HPC CLI and the conformance oracle; new behaviour lands there first, then in Genome Nexus through a new conformance tag.
