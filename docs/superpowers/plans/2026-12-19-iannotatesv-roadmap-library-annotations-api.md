# iAnnotateSV after 1.5.0: library and speed, hg38 data, new annotations, hostable API — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** iAnnotateSV becomes an installable library with one entry point, runs fast enough to serve requests, gives hg38 the same repeat, DGV and UniProt annotations as hg19, adds population SV overlap, HGVS and the other borrowed annotations, and ships as a self-hostable API that annotates SVs on the fly.

**Architecture:** One core library (`iAnnotateSV.annotate`) behind three front ends: the CLI (unchanged options), VCF in/out, and an HTTP service in the GHCR image. Reference tables and indexes load once per process. Data stays in this repo under Git LFS and ships inside the PyPI packages and the image; when the code wheel would pass 90 MB, the large files move into one data package per build, still built from this repo. Every phase keeps the output rule: existing columns unchanged, new results in new columns.

**Tech Stack:** Python ≥ 3.10, pandas, numpy; polars only if Task L5 adopts it; an HTTP framework chosen in phase A's plan after checking current docs (FastAPI is the proposal, for typed request models and generated OpenAPI docs); Docker.

**Spec:** `docs/superpowers/specs/2026-12-03-sv-annotation-findings-and-strategy.md` (§4 order, layers, output rule, borrowed annotations, data). **Depends on:** `docs/superpowers/plans/2026-12-19-iannotatesv-sv-annotator-merge.md` released as 1.5.0, on the harness, CI and release workflow from `docs/superpowers/plans/2026-12-20-iannotatesv-phase0-harness-tests-release.md`.

**Scope note:** This plan fixes each phase's names, interfaces, outputs and tests. Before a phase starts, write its step-level plan (same format as plans 1 and 2) and check any library, data source or standard it uses against current docs. Phases run in the order L → N → A → V; inside N, N1 and N2 come first. If the size check fails before Task L4, the per-build split from L4 moves to that release.

## Global Constraints

- Output rule (spec §4): with today's input format, the existing columns of `_functional.txt` and `_Annotated.txt` (the 1.3.0 columns and those added in 1.5.0) keep names, order and values; new columns are appended after all of them, in both files. Goldens change only through `scripts/regen_golden.sh`, and each change pastes `scripts/golden_diff.py` output.
- The CLI keeps every current option. The broken `igv` command is replaced by `iannotatesv`; `python -m iAnnotateSV` also works.
- Library entry point: `iAnnotateSV.annotate(svs: pd.DataFrame, config: iAnnotateSV.Config) -> pd.DataFrame`, returning exactly the CLI's output rows and columns. CLI, VCF and HTTP front ends call only this.
- `Config` holds: `build`, `mode` (`dna`/`rna`), `profile` (`msk` default/`none`), `canonical` (path or `None`), `external` (bool), `oncokb_token`, `data_dir`, `population` (list of sources), engine options.
- Data (decided 2026-12-19 and 2026-12-20): data files stay in this repo; files of 1 MB or more are in Git LFS; the PyPI packages and the GHCR image both carry the data; nothing is fetched at run time. Every `dist/` file is at most 90 MB (`scripts/check_data.py dist`). When that check fails, the large per-build files move into `iannotatesv-data-hg19` and `iannotatesv-data-hg38` (Task L4), which the code package requires. Data lookup order: `IANNOTATESV_DATA_DIR`, then the build's data package, then the code package's own `data/` folder. Missing optional data → the matching columns empty and one warning, never a crash (plan 1's missing-file rule).
- New data sources: confirm the licence allows redistribution inside a PyPI package and an image before adding the data; record source, version, date and licence in `iAnnotateSV/data/README.md`.
- Tests follow `.agents/rules/testing.md`. 31 test functions exist after 1.5.0 and the cap is 40, so each phase's plan prunes to make room or records a decision in `.agents/memory/decisions/` to raise the cap before it adds tests.
- The HTTP service never logs request bodies or tokens; the OncoKB token comes only from the server's environment.
- HPC work follows the HPC rules in `.agents/rules/security.md`: SLURM jobs named `auto-…`, nothing on the login node, clinical files read in place and only with the operator's approval, only aggregates come back. Operator folders, accounts and hosts come from the operator's local settings and never enter this repo.

## Review Focus

1. A request or file with 100k SVs → the CLI streams in chunks; the API rejects more than its configured limit (default 10,000 per request) with HTTP 413 and a message naming the limit. Tests in L2 and A2.
2. VCF breakend whose mate is missing, or a symbolic allele the reader does not support (`<CNV>`, `<INS>`) → that record gets an error status in the output, the rest are annotated. Test in A1.
3. After the split, a build's data package is not installed, or is older than the code expects → annotation for that build runs, the affected columns are empty, and `/v1/info` and the log name the missing package or file and the version found. Tests in L4 and A2.
4. `--profile none` on hg19 → MANE is GRCh38-only, so hg19 uses the shipped RefSeq table with automatic selection, and the log says so. Test in N1.
5. The polars engine differs from pandas on any golden row → polars is not adopted. Test in L5.

---

## Phase L — Library, speed and hg38 data

### Task L1: Importable package and one entry point (spec D11)

**Files:** modify every `iAnnotateSV/*.py` (package-relative imports), `pyproject.toml` (scripts `iannotatesv = "iAnnotateSV.cli:main"`; extras `plot = ["biopython", "reportlab", "pillow"]`), create `iAnnotateSV/cli.py`, `iAnnotateSV/__main__.py`, `iAnnotateSV/api.py` (`annotate`, `Config`); `iAnnotateSV/__init__.py` exports `annotate`, `Config`, `__version__`. `helper.DataPath` becomes `Config`'s data lookup.

- [ ] **Tests:** `test_install_in_clean_env` (build a wheel, install it into a fresh venv, run `iannotatesv --help` and `python -c "import iAnnotateSV; print(iAnnotateSV.__version__)"`); `test_annotate_matches_cli` (`annotate()` on `testData.txt` equals the CLI output frame for hg19 with `-c` cv6, MSK profile); `test_no_plot_extra` (with the extra absent, annotation works and `-p` gives a clear error). All goldens unchanged.

### Task L2: Benchmark

**Files:** create `scripts/make_benchmark_svs.py` (`--n`, `--seed`, `--build`; mixes exonic, intronic, UTR, intergenic and translocation breakpoints sampled from the reference table), `scripts/benchmark.py` (SVs per second and peak memory for 1k, 10k and 100k SVs, per engine), `docs/benchmarks.md`.

- [ ] **Tests:** `test_benchmark_inputs_reproducible` (same seed → same file); `test_chunked_cli` (a 25k-SV input processed in chunks gives the same output as one pass). Record the 1.5.0 baseline numbers in `docs/benchmarks.md` before L3. The 100k run is a script, not a test.

### Task L3: Interval index and compact repeat data (fixes D13)

**Files:** create `iAnnotateSV/IntervalIndex.py`, `scripts/compact_repeat.py`; modify `AnnotateEachBreakpoint.py`, `AnnotateForRepeatRegion.py`, `AnnotateForDGv.py`, `iAnnotateSV.py`, `.github/workflows/release.yml` (run `compact_repeat.py` before `poetry build`), `pyproject.toml` (the wheel ships the compact repeat file instead of the text file).

**Interfaces:**
- `IntervalIndex.build(starts, ends, payload) -> IntervalIndex` per chromosome, sorted arrays searched with binary search, built once per process; `.containing(chrom, pos) -> np.ndarray` (rows with `start <= pos <= end`); `.nearest_start_after(chrom, pos) -> int | None`; `.nearest_end_before(chrom, pos) -> int | None`. Used for transcripts (`AnnotateEachBreakpoint` and plan 1's `_nearest_transcript`), repeats and DGV.
- `scripts/compact_repeat.py IN OUT.npz`: the six repeat columns (all appear in the output, e.g. `AluSp-2147-+`) as sorted per-chromosome numpy arrays (start delta, length, name id, score, strand) plus the name list, written with `numpy.savez_compressed`. Measured on hg19: 36.0 MB compressed, against 59.1 MB for the text file. The repo keeps the text file in LFS; the release builds the compact one.
- The repeat reader accepts the `.npz` or a text file (`--repeatFile` still takes text). D13: the text reader skips the first line only when it is a header (first field not a chromosome name); today's hg19 file has no header, so its first row was never reported.

- [ ] **Tests:** `test_index_matches_scan` (for 10k random positions on the hg19 slices, `containing` equals the old full scan, for transcripts, repeats and DGV); `test_compact_repeat_round_trip` (text slice → `.npz` → the same matches); a `sites`-style row for the first hg19 repeat (`1:16777200`) gets `AluSp-2147-+` (D13). Goldens change only where D13 applies, shown with `golden_diff.py`; `docs/benchmarks.md` gains the L3 numbers; the release smoke test (`cmp` against the annotated golden) passes on the image built from the compact file.

### Task L4: hg38 data parity and per-build data packages

**Files:** create `scripts/build_hg38_repeat.py`, `scripts/build_hg38_dgv.py`, `scripts/build_hg38_uniprot.py`; add `iAnnotateSV/data/repeat_region/hg38_repeatRegion.tsv`, `iAnnotateSV/data/database_of_genomic_variants/hg38_DGv_Annotation.tsv`, `iAnnotateSV/data/UcscUniprotdomainInfo/hg38.uniprot.spAnnot.table.txt` (all LFS) and their `iAnnotateSV/data/README.md` entries; when the size check fails: create `packages/iannotatesv-data-hg19/` and `packages/iannotatesv-data-hg38/` and modify `pyproject.toml`, `.gitattributes`, `.github/workflows/release.yml`, `Dockerfile`, `scripts/check_data.py`.

**Data (sources to confirm in L4's plan, each built into the hg19 file's exact format and coordinate convention):**
- Repeats: UCSC hg38 RepeatMasker (`rmsk`: `genoName genoStart genoEnd repName swScore strand`). First compare 100 hg19 rows with UCSC hg19 `rmsk` to fix the start convention the hg19 file uses.
- DGV: the hg19 file's header matches UCSC's DGV track tables; confirm which hg19 table it came from (row count 202,430), take the same table on hg38, and slim it with `scripts/slim_dgv.py`.
- UniProt domains: the UCSC hg38 UniProt track's domain annotations, in the hg19 `spAnnot` columns (`#chrom chromStart chromEnd name … uniProtId pmids`).

**Per-build split (proposed here; L4's plan confirms the layout and the build backend's options):**
- Trigger: `check_data.py dist` fails the 90 MB limit (expected once hg38 data is added: about 107 MB in one wheel with the compact repeat, an estimate).
- Layout: `packages/iannotatesv-data-<build>/` holds a `pyproject.toml` and the package `iannotatesv_data_<build>/` with that build's large files, moved from `iAnnotateSV/data/` with `git mv` (they stay in LFS; `.gitattributes` paths follow). Small and build-independent files (canonical lists, COSMIC, profiles, cytobands) stay in the code package.
- Versions: each data package has its own date version (`YYYY.M.N`) and is released only when its data changes, from tags `data-hg19-…` / `data-hg38-…`; the code package requires `iannotatesv-data-hg19>=V` and `iannotatesv-data-hg38>=V`, and `iAnnotateSV/data_versions.py` states the minimum each build needs.
- Release: a code release no longer needs LFS (`lfs: false`); its smoke test installs the data packages from PyPI. A data release pulls only its own files (`git lfs pull --include "packages/iannotatesv-data-<build>/**"`), runs `check_data.py tree` and `dist` on them, and publishes. The GHCR image installs the code wheel and both data packages.

- [ ] **Tests:** `test_hg38_external_columns` (an hg38 run on hg38 slices fills repeat, DGV and kinase-domain columns for an EML4–ALK case, and no missing-file warning is logged); `test_data_lookup_order` (env folder, then data package, then own `data/`; a data package older than `data_versions.py` → that build's columns empty and one warning naming the package and both versions, Review Focus 3). Every `dist/` file passes `check_data.py dist`. Plan 1's `test_hg38_without_hg19_only_data` is removed (hg38 is no longer missing these files).

### Task L5: Polars trial

**Files:** branch `feature/polars-engine` from `develop` (not the old `feature/try_polars`); `iAnnotateSV/engine_polars.py`; `Config.engine` (`pandas` default, `polars`).

- [ ] **Adopt polars only if:** (a) `test_engines_identical` passes (every golden and the 100k benchmark file give identical output with both engines; `bp2str` keeps 0 decimals); (b) polars is at least 2× faster than L3 at 100k SVs; (c) the dependency is acceptable for the image. Otherwise record the numbers in `docs/benchmarks.md` and park the branch.

---

## Phase N — New annotations

New fact columns, appended in phase order. With `--profile none` they are still written. New data goes in `iAnnotateSV/data/<source>/<build>/`, or in the build's data package after Task L4's split.

### Task N1: Versioned transcripts, HGVS, MANE (first)

**Files:** create `scripts/build_versioned_tables.py` (hg19 and hg38 tables with versioned RefSeq ids, from UCSC's NCBI RefSeq table; confirm table name and columns first), `iAnnotateSV/data/accessions/{hg19,hg38}_chromosomes.tsv` (`chr9` → `NC_000009.11` on hg19, `NC_000009.12` on hg38), `scripts/build_mane.py` (MANE Select for GRCh38), `iAnnotateSV/Hgvs.py`.

**Interfaces:** `Hgvs.breakpoint(tx, chrom, pos, build) -> str` (versioned: `NM_005228.5:c.88+47015`, `n.` for non-coding, `NC_…:g.` outside transcripts); `Hgvs.variant(event, build) -> str` (deletion, duplication or inversion on the chromosome accession, `…:g.A_Bdel`); `Hgvs.transcript_variant(event) -> str | None` (when both ends are on one transcript, `…:c.X_Ydel`); `Hgvs.junction(event, build) -> str | None` (translocations and fusions, HGVS junction notation with `::`).
**Columns:** `hgvs1 hgvs2 hgvs_g hgvs_c hgvs_junction`.

- [ ] **First step of N1's plan:** read the current HGVS recommendations for deletions, duplications, inversions, translocations/junctions and RNA fusions; write the exact syntax with examples into N1's plan; generate 50 strings from the oracle and goldens, check them once with Mutalyzer or VariantValidator, and store the checked strings as a case table.
- [ ] **Tests:** `test_hgvs_cases` (all 50 rows match); `test_versions_present` (no unversioned NM_ in `hgvs1`/`hgvs2`); `test_profile_none_transcripts` (parametrized: hg38 uses MANE; hg19 uses automatic selection and logs it, Review Focus 4).

### Task N2: Population SV overlap (first)

**Files:** create `scripts/build_population_sv.py` (`--source gnomad-sv --build hg38|hg19`, and `--source local --input normals.tsv`; writes `id type chrom start end chrom2 pos2 af_max` to `iAnnotateSV/data/population/<build>/`, or the build's data package), `iAnnotateSV/PopulationSV.py`. Confirm the gnomAD-SV release, its builds and its licence in N2's plan. This data is expected to trip the size check if L4 has not split the data yet.

**Interfaces:** `PopulationSV.load(path) -> PopulationIndex`; `PopulationSV.match(sv: pd.Series, index, min_reciprocal: float = 0.5, bnd_window: int = 500) -> list[Match]` with `Match(id, type, af_max, overlap)`. Deletions, duplications and inversions match the same type with reciprocal overlap ≥ `min_reciprocal`; translocations and breakend pairs match when both ends fall within `bnd_window` bp (orientation checked when the source has it); insertions are skipped. Defaults are CLI options (`--pop-min-overlap`, `--pop-bnd-window`, `--pop-common-af`, default 0.01). A local normals file is the user's own and is never shipped.
**Columns:** `pop_sv_source pop_sv_best_id pop_sv_best_af pop_sv_matches pop_sv_common`, and `normals_best_id normals_matches` when a local normals file is given. The DGV columns stay as they are.

- [ ] **Tests:** one case table on a synthetic population file: reciprocal overlap 0.49 vs 0.50; window edges at `bnd_window` and `bnd_window + 1`; type mismatch never matches; best match is the highest overlap, ties to the higher frequency; `pop_sv_common` at AF 0.0099 vs 0.01. Missing population data → empty columns and one warning (Review Focus 3).

### Task N3: Genes spanned

**Files:** create `iAnnotateSV/GenesSpanned.py`.
**Interfaces:** `GenesSpanned.spanned(event, index, ref) -> tuple[list[str], list[str]]` (genes fully inside a deletion or duplication; genes cut by it). Inversions: genes cut at either end. Lists sorted by position, capped at 50 names with the total in a count column.
**Columns:** `genes_spanned genes_spanned_count genes_cut`.

- [ ] **Tests (case rows):** an hg19 deletion from MTAP to DMRTA1 lists CDKN2A and CDKN2B in `genes_spanned`; a translocation gives empty lists; a 60-gene deletion lists 50 names and count 60.

### Task N4: Protein domains kept, RNA flags

**Files:** create `scripts/build_pfam_cds.py` (Pfam ranges per transcript mapped to c. numbers; source chosen in N4's plan, e.g. Ensembl BioMart Pfam as used by genome-nexus-importer), `iAnnotateSV/Domains.py`, `iAnnotateSV/RnaFlags.py`.
**Interfaces:** `Domains.kept(bkp, side) -> list[tuple[str, str, str]]` (`(pfam_id, name, ENTIRE|PARTIAL)`), using the same retained-part rule as the MSK kinase check; `RnaFlags.readthrough(event, ref) -> bool` (same strand, adjacent genes, no gene between); `RnaFlags.paralogs(geneA, geneB) -> bool` (paralog list source chosen in N4's plan).
**Columns:** `domains_kept1 domains_kept2`; with `--rna` also `readthrough paralog_pair`.

- [ ] **Tests:** EML4–ALK v1 keeps ALK's protein kinase domain (PF07714) ENTIRE in `domains_kept2`; on the sv_annotator oracle, every MSK kinase sentence agrees with the kinase entry in `domains_kept1/2`; a deletion between two adjacent same-strand genes sets `readthrough`.

### Task N5: Sequence Ontology terms

**Files:** create `iAnnotateSV/SoTerms.py`.
**Interfaces:** `SoTerms.terms(event, sites, genes_spanned) -> list[str]`, using SO names such as `transcript_ablation`, `exon_loss_variant`, `gene_fusion`, `bidirectional_gene_fusion`, `feature_truncation`, `intron_variant`, `intergenic_variant` (confirm exact names and IDs in the Sequence Ontology before coding).
**Column:** `so_terms` (comma-separated).

- [ ] **Tests:** one case row per term from goldens and the oracle; an exon deletion inside one gene gives `exon_loss_variant`; EML4–ALK gives `gene_fusion`.

---

## Phase A — Hostable API

### Task A1: VCF in and out

**Files:** create `iAnnotateSV/vcf.py`.
**Interfaces:** `read_sv_vcf(path) -> pd.DataFrame` (symbolic `<DEL>`, `<DUP>`, `<INV>`; breakend pairs joined by `MATEID` or by ID; breakend bracket notation mapped to `str1`/`str2` with a documented four-row table); `write_annotated_vcf(vcf_in, annotated: pd.DataFrame, path)` (one INFO field `IASV`, pipe-separated, fields declared in the header). CLI: `-i` accepts `.vcf`/`.vcf.gz`; `-ofp` output is then VCF.

- [ ] **Tests:** each of the four breakend orientations maps to the expected strands (case rows); an unpaired breakend and a `<CNV>` record get an error status while the rest are annotated (Review Focus 2); a VCF of the goldens' SVs gives the same annotations as the TSV run.

### Task A2: HTTP service

**Files:** create `iAnnotateSV/server/` (app, request and response models, settings).
**Endpoints:**
- `POST /v1/annotate`: body `{build, mode, profile, svs: [{chr1, pos1, str1, chr2, pos2, str2, svtype?, transcript1?, transcript2?}]}` → `{version, data_versions, results: [row objects with the CLI's columns as fields]}`; more SVs than `MAX_SVS` (default 10,000) → 413.
- `GET /v1/annotate/{chr1}:{pos1}:{str1},{chr2}:{pos2}:{str2}?build=&mode=&profile=` → one result.
- `POST /v1/annotate/vcf` → annotated VCF.
- `GET /v1/info` → code version, data package versions per build (or the code package's own data before the split), missing data files, builds and profiles loaded, OncoKB on or off.
- `GET /healthz`.
References and indexes load once at start for the builds in settings; requests share them read-only.

- [ ] **Tests:** API result equals `annotate()` for the goldens; 413 above the limit; no request body or token in captured logs; `/v1/info` names a missing data file (Review Focus 3); 50 parallel requests give the same results as serial ones.

### Task A3: Server image and hosting guide

**Files:** modify `Dockerfile` (phase 0's two-stage build from the wheel: add the server extra and `docker/entrypoint.sh`), `.github/workflows/release.yml` (the smoke test also starts the server and checks `/healthz` and one EML4–ALK request); create `docker/entrypoint.sh`, `docs/hosting.md`.
- [ ] **Done when:** `docker run -p 8080:8080 -e ONCOKB_TOKEN=… ghcr.io/rhshah/iannotatesv:<version>` serves the API with all shipped data; an optional `-v <folder>:/data -e IANNOTATESV_DATA_DIR=/data` adds or overrides files (for example a local normals file); `docs/hosting.md` covers the token, data versions, request limits and the no-logging rule.

---

## Phase V — Cohort check and switch

### Task V1: Old vs new on real SV calls (HPC)

- [ ] As SLURM jobs that follow the HPC rules in `.agents/rules/security.md`, run iAnnotateSV 1.3.0 + sv_annotator and the new version on IMPACT (DNA), ACCESS (DNA) and TARGET (RNA, `--rna`) SV calls. Ask the operator before reading any clinical SV file. Bring back only aggregate tables: per column, counts of matches and of each difference class (spec S1–S6, D1–D13, OncoKB live vs 2019 list). Set up the phiward config before this task (phase 0 default).
- [ ] **Done when:** every difference class is fixed or explained in `docs/validation.md`, with a golden, case row or oracle row added for each fixed one.

### Task V2: Side by side with other annotators

- [ ] Run VEP or AnnotSV (DNA) and Arriba (RNA) next to iAnnotateSV on public truth sets (for example the SEQC2 HCC1395 somatic SV set and a commercial fusion reference standard). Record disagreements in `docs/validation.md` and open an issue for each real blind spot.

### Task V3: Switch pipelines

- [ ] Pipelines that call iAnnotateSV and then sv_annotator call iAnnotateSV ≥ 1.5 once. Genome Nexus may then call the hosted API (spec §5).

---

## Phase X — Low priority (owner, 2026-12-20)

No task here blocks any phase above. Each starts only when the owner asks for it.

### Task X1: Fusion peptides

Today `generate_fusion_peptides/` holds an R script (Helen Xie, added for 1.3.0). It reads IMPACT and ARCHER fusion calls, an hg19 RefSeq exon BED file kept next to it (`data/Ucsc_mRNA/hg19/ucsc_refseq_hg19_mrna.txt`) and an hg19 FASTA. It uses `bedtools getfasta` and Biostrings, and writes each fusion's DNA and peptide sequence around the breakpoint to an RDS file. It is not in the wheel or the image, no test or CI job runs it, and it covers hg19 and RefSeq only.

- [ ] Decide between two options and record the choice in `.agents/memory/decisions/`:
  - port it to Python on the library (Task L1), reusing the transcripts, exons and frame iAnnotateSV already computes, for hg19 and hg38, as an optional extra so the core keeps its dependencies;
  - move it, with its data, to its own repository.
- [ ] **Done when:** the choice is recorded. If ported, a golden of peptide sequences for the cv6 test input exists, and the output rule holds (any new columns go after all existing ones).

### Task X2: Hand-off to vFlank

vFlank (`github.com/rhshah/vFlank`, `vflank` on PyPI and GHCR) designs ddPCR assay sequences. `vflank fusion` reads an iCallSV/iAnnotateSV breakpoint table by column name: `chr1 pos1 str1 chr2 pos2 str2`, with `str` 0 = plus/reference and 1 = minus, plus optional name and sample columns. vFlank lists VCF input, including BND records, as planned. vFlank-webapp is out of scope.

- [ ] Keep those six columns and the strand convention as they are; the output rule already covers them. Add a case that runs `vflank fusion` on iAnnotateSV's output for the cv6 test input, outside the fast suite, since it needs vFlank and a reference.
- [ ] When Task A1 writes VCF, check that vFlank's planned BND input reads it, and note any gap in both repositories.
- [ ] **Done when:** the hand-off case passes and both repositories' docs name the columns and strand convention they share.

### Task X3: Read-based confidence for manual review

Added by the owner, 2026-12-21, when plotting was dropped (decision `2026-12-21-plotting-removed-in-1-5-0.md`): the plots were meant to help manual review, and a score from the reads would help more. targetSeqView (`github.com/Eitan177/targetSeqView`, R and Bioconductor, last developed around 2013) is the example: for each SV it takes the read pairs at both breakpoints from the BAM, realigns them to the junction sequence and to each reference locus alone, and scores how much more likely the SV is than no rearrangement; its review plots come from the same realignment.

- [ ] Decide where it runs and record the choice in `.agents/memory/decisions/`. It needs the BAM and iAnnotateSV reads only the breakpoint table, so it is a step next to the annotator (in the pipeline or a separate tool) that writes a confidence column, not part of `annotate`. Compare targetSeqView with current read-based SV genotypers before choosing.
- [ ] Any run on clinical BAMs is a new kind of HPC job: ask the owner first (`.agents/rules/security.md`, HPC).
- [ ] **Done when:** the choice is recorded. If built, the confidence column comes after all existing ones (output rule), and on SVs with known validation results the score separates validated from failed calls.
