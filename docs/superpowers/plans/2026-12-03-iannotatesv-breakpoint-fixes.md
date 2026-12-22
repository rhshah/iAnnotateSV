# iAnnotateSV breakpoint fixes and DNA/RNA unification — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Fix defects D1–D10 and fold the `msk-target` RNA mode into `develop`, so one iAnnotateSV 1.4.0 annotates DNA and RNA correctly, and an hg38 run no longer stops on the hg19-only repeat, DGV and UniProt files. It is the base for the sv_annotator merge (`docs/superpowers/plans/2026-12-19-iannotatesv-sv-annotator-merge.md`) and the later library, speed and API work (`docs/superpowers/plans/2026-12-19-iannotatesv-roadmap-library-annotations-api.md`).

**Architecture:** Work on a branch off `develop` after phase 0 has merged; phase 0 provides the test harness, the four goldens, the hg19 data slices, CI and the release workflow. Fix one defect per task; each task adds its cases as rows in two case tables, run on a three-transcript fixture table. Coordinates become 1-based closed intervals at load time. Site descriptions come from one shared builder. RNA support is a `--rna` flag plus a breakpoint-level transcript file, not a fork.

**Tech Stack:** Python ≥ 3.10, pandas 2.2.2, numpy 2.1.0, pytest.

**Spec:** `docs/superpowers/specs/2026-12-03-sv-annotation-findings-and-strategy.md` (defect IDs D1–D10 and decisions §3 are referenced below). **Depends on:** `docs/superpowers/plans/2026-12-20-iannotatesv-phase0-harness-tests-release.md` merged: `tests/support.py`, `ref_mini`, `helper.DataPath`, `scripts/regen_golden.sh`, `scripts/golden_diff.py`, `scripts/check_data.py`, `scripts/test_budget.py`.

## Global Constraints

- Python `^3.10`; pandas `2.2.2`; numpy `2.1.0` (as pinned in `pyproject.toml`). No new runtime dependencies.
- Input positions are 1-based. genePred `txStart`, `cdsStart`, `exonStarts` are 0-based; `txEnd`, `cdsEnd`, `exonEnds` are 1-based. After `helper.ToOneBased` every interval is 1-based closed.
- `_functional.txt` (15 columns with `-c`, 13 without) and `_Annotated.txt` (25 / 23) keep their columns and order. Values change only where a listed defect fix applies.
- Site description grammar does not change (`Exon N of G(s)`, `Intron of G(s):X after|before exon N`, `5'-UTR of …`, `3'-UTR of …`, `Promoter of …`, `IGR: X before|after G(s)`), except the new `Junction of G(s): after|before exon N`, produced only with `--rna`.
- `helper.bp2str` keeps its current output (0 decimal places: `500bp`, `78Kb`, `161Kb`).
- Modules keep their flat imports (`import helper as hp`); tests put `iAnnotateSV/` on `sys.path`.
- The four goldens change only through `scripts/regen_golden.sh`, which needs the four hg19 LFS files (`git lfs pull --include` as in phase 0 Task 3). Every commit that changes them pastes the `scripts/golden_diff.py` output and names the defect behind each changed row. A change in a functional golden repeats in the matching annotated golden; external columns change only in rows whose `gene1` or `gene2` changed.
- Tests follow `.agents/rules/testing.md`. Cases are rows in `tests/cases/sites.tsv` and `tests/cases/fusions.tsv` (format in Task 2). This plan adds 10 test functions; phase 0 has 4; the cap is 40.
- An hg38 run has no hg38 repeat, DGV or UniProt file until roadmap Task L4 adds them (decided 2026-12-20). Until then those columns are written empty and one warning names each missing file.
- Every file in `dist/` is at most 90 MB (`scripts/check_data.py dist`). If 1.4.0 fails that check, the per-build data split (roadmap Task L4) comes before this release.
- Branch: `fix/breakpoint-annotation` off `develop`; PR back to `develop`. `feature/try_polars`, `msk-target` and `feature/index_fix_py3` are neither modified nor merged (phase 0 says why for the last).
- Run tests with `python -m pytest tests -q` (data slices; no LFS needed). After regenerating goldens, also run `IANNOTATESV_TEST_DATA=full python -m pytest tests/test_golden.py -q`.

## Review Focus

1. Transcript ids with a version suffix (`ENST00000318522.14`) in a canonical or breakpoint file, against a table without versions → must still match. Test in Task 8.
2. `--rna` breakpoint on the outer edge of the first or last exon → not a junction, no `IndexError`. Rows in Task 6.
3. Chromosome spelled `chr2` vs `2`, and unsupported names (`MT`) → same result for the first pair; a `-` row, never a crash, for the second. Row in Task 3; test in Task 8.
4. Non-coding transcripts (`cdsStart == cdsEnd`) → described as UTR as before, no crash. Row in Task 3.
5. Missing gene name (`name2` is NaN) in the Ensembl table → description uses `nan`, no crash. Test in Task 5.

---

### Task 1: Test harness and golden baseline — moved

This is now phase 0 Task 3 (`tests/support.py`, `ref_mini`, the four goldens, the hg19 slices, `regen_golden.sh`, `golden_diff.py`). The kinase-domain index branch is not merged first; phase 0's Global Constraints say why.

---

### Task 2: One site-description builder (fixes D1, D8)

D1 has a user report (2026-12-20): a Tempo user running 1.2.1 without `-c` got intron-to-intron fusions called in frame. The owner chose to ship the fix in 1.4.0 rather than as a 1.3.2 hotfix; Task 9 holds the reply.

**Files:**
- Create: `iAnnotateSV/SiteDescription.py`
- Create: `tests/cases/sites.tsv`, `tests/cases/fusions.tsv`, `tests/test_sites.py`, `tests/test_fusions.py`
- Modify: `iAnnotateSV/FindTranscript.py` (`FindATranscript`, `FindAllTranscripts` delegate to the builder)
- Regenerate: the two `hg19_auto_*` goldens

**Interfaces:**
- Consumes: `support.annotate`, `support.site`, `support.fusion`, `ref_mini` (phase 0).
- Produces: `SiteDescription.SiteAnnotation` (NamedTuple: `gene: str, transcript: str, desc: str, zone: int, strand: str, intronnum: int | None, intronframe: int | None`); `SiteDescription.describe_site(coord: pd.Series, tx: pd.Series) -> SiteAnnotation`, where `coord` has columns `c d e d1 d2 e1 e2 f` and `tx` is one reference row. `FindATranscript` and `FindAllTranscripts` keep their signatures and return shapes (`FindAllTranscripts` still uses the string `"Null"` for missing `intronnum` / `intronframe`). `intronframe` is an `int` in both.
- Produces the case tables, tab-separated with a header:
  - `sites.tsv`: `chrom pos rna match expected why`. `rna` 1 passes `rnaJunction=True`; `match` is `exact` or `prefix`; `expected` is the site text, or `!IntergenicError` for an expected exception; `why` is a defect ID, or `guard` for a row that passes before the fix and protects behaviour.
  - `fusions.tsv`: `chrom1 pos1 str1 chrom2 pos2 str2 rna expected why`.
  - `tests/test_sites.py`: `test_site_cases` (each row on `ref_mini`, auto mode) and `test_list_mode_matches_auto` (for each row whose `expected` is not an exception, elements 2 onward of the auto-mode tuple equal the first entry of each list-mode list, reading `"Null"` as `None`). `tests/test_fusions.py`: `test_fusion_cases`.

- [ ] **Step 1: Add the rows and the three readers**

`sites.tsv`:
```
2	42295517	0	exact	Intron of EML4(+):1bp after exon 13	guard
2	29223529	0	exact	Intron of ALK(-):1bp before exon 20	guard
2	42301393	0	exact	Intron of EML4(+):1bp after exon 14	guard
```
`fusions.tsv`:
```
2	42301393	0	2	29223529	0	0	Protein Fusion: out of frame  {EML4:ALK}	D1
2	42295517	0	2	29223529	0	0	Protein Fusion: in frame  {EML4:ALK}	guard
```

- [ ] **Step 2: Run to verify** — Run: `python -m pytest tests/test_sites.py tests/test_fusions.py -q` — Expected: the D1 fusion row fails (`in frame` returned); `test_list_mode_matches_auto` fails on `intronframe`; the guard rows pass.
- [ ] **Step 3: Implement `describe_site`** in `iAnnotateSV/SiteDescription.py`: move the description, minus-strand exon renumbering and intron logic out of `FindATranscript` into it, with `intronframe = int(coord['f'])` for zone 2 (not `coord['c']`). Rewrite `FindATranscript` (keep its `idxMin` rule) and `FindAllTranscripts` (one call per row, which also removes the `d1 = row.loc['d']` / `d1 = row.loc['d2']` typos) to use it.
- [ ] **Step 4: Run** — Run: `python -m pytest tests -q` — Expected: all pass except `test_golden[hg19_auto]`.
- [ ] **Step 5: Regenerate goldens and review the diff** — Run: `bash scripts/regen_golden.sh && python scripts/golden_diff.py <(git show HEAD:tests/fixtures/golden/hg19_auto_functional.tsv) tests/fixtures/golden/hg19_auto_functional.tsv` — Expected: only the two `hg19_auto_*` goldens change, only in `fusion` (`in frame` → `out of frame` for intron–intron events). If a cv6 golden changes, stop and investigate.
- [ ] **Step 6: Run everything and commit**, pasting the `golden_diff.py` output in the commit body

```bash
python -m pytest tests -q
git add iAnnotateSV/SiteDescription.py iAnnotateSV/FindTranscript.py tests
git commit -m "fix: read intron frame from frame column in auto-select mode (D1, D8)"
```

---

### Task 3: 1-based coordinates at load (fixes D3, D9)

**Files:**
- Modify: `iAnnotateSV/helper.py` (add `ToOneBased`), `iAnnotateSV/iAnnotateSV.py` (call it after `ReadFile` of the reference), `iAnnotateSV/AnnotateEachBreakpoint.py` (intron loop bound), `tests/conftest.py` (`ref_mini` applies `ToOneBased`)
- Create: `tests/test_helper.py`
- Modify: `tests/cases/sites.tsv`
- Regenerate: all four goldens

**Interfaces:**
- Produces: `helper.ToOneBased(df: pd.DataFrame) -> pd.DataFrame`: returns a copy with `txStart + 1`, `cdsStart + 1`, each `exonStarts` value `+ 1` (keeping the trailing comma), and `df.attrs['one_based'] = True`; returns the input unchanged if that attr is already set. `AnnotationForKinaseDomain` reads its own copy of the reference file and is not changed. `VisualizeSV` receives the converted frame (a 1 bp shift in plots is accepted).

- [ ] **Step 1: Add the rows and the idempotence test**

`sites.tsv`:
```
2	42301241	0	exact	Exon 14 of EML4(+)	guard
2	42301240	0	exact	Intron of EML4(+):1bp before exon 14	D3
2	29223342	0	exact	Exon 20 of ALK(-)	guard
2	29223341	0	exact	Intron of ALK(-):1bp after exon 20	D3
2	42169353	0	exact	5'-UTR of EML4(+):259bp before coding start	D3
chr2	42301241	0	exact	Exon 14 of EML4(+)	guard: chr prefix
1	183000	0	prefix	5'-UTR of DDX11L17(+)	guard: non-coding
```
`tests/test_helper.py`:
```python
def test_to_one_based_is_idempotent():
    once = hp.ToOneBased(hp.ReadFile(MINI_TABLE))
    assert hp.ToOneBased(once).equals(once)
    assert once.loc[once['#name'] == 'ENST00000318522', 'txStart'].item() == 42169353
```

- [ ] **Step 2: Run to verify** — Run: `python -m pytest tests/test_sites.py tests/test_helper.py -q` — Expected: the three D3 rows fail (they get `Exon 14 of EML4(+)`, `Exon 20 of ALK(-)` and `258bp`); the idempotence test fails with `AttributeError`; the guard rows pass.
- [ ] **Step 3: Implement `ToOneBased`**, call it in `iAnnotateSV.main` before `ExtendPromoterRegion` (`refDF = hp.ToOneBased(hp.ReadFile(...))`, so `geneStart`/`geneEnd` are 1-based too), switch the `ref_mini` fixture to the same order, and change the intron loop to `for k in range(exonCount - 1)`.
- [ ] **Step 4: Run** — Run: `python -m pytest tests -q` — Expected: all pass except the goldens.
- [ ] **Step 5: Regenerate goldens and review** — Run: `bash scripts/regen_golden.sh` and `golden_diff.py` on each changed golden. Expected: changes limited to distances measured from exon, transcript or CDS starts (+1 bp; some `Kb` values round differently) and to breakpoints sitting exactly on a start, which move from exon to intron (or UTR to promoter/IGR). No other columns change.
- [ ] **Step 6: Run everything and commit**, pasting the changed rows

```bash
python -m pytest tests -q && IANNOTATESV_TEST_DATA=full python -m pytest tests/test_golden.py -q
git add iAnnotateSV tests
git commit -m "fix: convert genePred starts to 1-based at load (D3, D9)"
```

---

### Task 4: UTR distances (fixes D4)

**Files:**
- Modify: `iAnnotateSV/AnnotateEachBreakpoint.py` (UTR block: `d = position - cdsEnd` for + strand 3′-UTR and − strand 5′-UTR), `tests/cases/sites.tsv`
- Regenerate: the goldens

**Interfaces:**
- Consumes: `ref_mini` with `ToOneBased` (Task 3).

- [ ] **Step 1: Add the rows**
```
2	42330307	0	exact	3'-UTR of EML4(+):100bp after coding stop	D4
2	29920759	0	exact	5'-UTR of ALK(-):100bp before coding start	D4
2	42169512	0	exact	5'-UTR of EML4(+):100bp before coding start	guard
2	29193124	0	exact	3'-UTR of ALK(-):100bp after coding stop	guard
```
- [ ] **Step 2: Run to verify** — Run: `python -m pytest tests/test_sites.py -q` — Expected: the two D4 rows fail (`161Kb`, `728Kb`); the guard rows pass.
- [ ] **Step 3: Fix the two distance expressions.**
- [ ] **Step 4: Run** — Run: `python -m pytest tests -q` — Expected: all pass except the goldens.
- [ ] **Step 5: Regenerate goldens; only UTR distance text may change.** Run: `bash scripts/regen_golden.sh` and `golden_diff.py`.
- [ ] **Step 6: Commit** — `git commit -am "fix: measure + strand 3'-UTR and - strand 5'-UTR distance from cdsEnd (D4)"` (paste the changed rows).

---

### Task 5: Nearest gene for intergenic breakpoints (fixes D5)

**Files:**
- Modify: `iAnnotateSV/AnnotateEachBreakpoint.py` (replace the windowed `distBefore` / `distAfter` loop), `tests/cases/sites.tsv`, `tests/test_sites.py`
- Regenerate: the goldens

**Interfaces:**
- Produces: `AnnotateEachBreakpoint._nearest_transcript(chromRows: pd.DataFrame, position: int) -> tuple[int, str, int]` returning (row index in the reference, `'before'` or `'after'`, distance in bp). "before" candidates: rows with `txStart > position`, distance `txStart − position`. "after" candidates: rows with `txEnd < position`, distance `position − txEnd`. Smallest distance wins; a tie goes to "before". No `idxmin(axis=1)`. The caller builds `'IGR: ' + hp.bp2str(dist, 2) + ' ' + side + ' ' + str(gene) + '(' + str(strand) + ')'` with zone `0`, and still raises `IntergenicError` when the chromosome has no transcripts.

- [ ] **Step 1: Add the rows and the failure-mode test (Review Focus 5)**
```
2	42333048	0	exact	IGR: 500bp after EML4(+)	D5
2	42169253	0	exact	IGR: 100bp before EML4(+)	guard
2	30000000	0	exact	IGR: 78Kb after ALK(-)	D5
3	1000	0	exact	!IntergenicError	guard
```
```python
def test_missing_gene_name(ref_mini):
    ref = ref_mini.copy()
    ref.loc[ref['#name'] == 'ENST00000318522', 'name2'] = float('nan')
    assert site(ref, '2', 42333048).startswith('IGR: 500bp after ')
```
- [ ] **Step 2: Run to verify** — Run: `python -m pytest tests/test_sites.py -q` — Expected: the 42333048 row gets `IGR: 164Kb before EML4(+)`; the 30000000 row gets `IGR: 807Kb before ALK(-)`; `test_missing_gene_name` fails the same way as the first; the guard rows pass.
- [ ] **Step 3: Implement `_nearest_transcript` and use it.**
- [ ] **Step 4: Run** — Run: `python -m pytest tests -q` — Expected: all pass except the goldens.
- [ ] **Step 5: Regenerate goldens; only `IGR:` text may change.**
- [ ] **Step 6: Commit** — `git commit -am "fix: pick nearest upstream/downstream transcript for intergenic breakpoints (D5)"` (paste the changed rows).

---

### Task 6: RNA exon-junction classification (fixes D2)

**Files:**
- Modify: `iAnnotateSV/AnnotateEachBreakpoint.py` (new keyword `rnaJunction=False`; `coordData` gains column `j`, default `False`), `iAnnotateSV/SiteDescription.py` (junction text), `tests/cases/sites.tsv`, `tests/cases/fusions.tsv`

**Interfaces:**
- Consumes: `describe_site` (Task 2), `ToOneBased` (Task 3).
- Produces: `AnnotateEachBreakpoint(chromosome, position, strand, df, autoSelect, rnaJunction=False)`. When `rnaJunction` is true and the breakpoint sits on an exon edge that has an intron on that side, it is classified as that intron (`c = 2`, `j = True`). The rule (0-based genomic exon index `k`, 1-based coordinates):

```
position == exonEnds[k]   and k < exonCount-1  -> intron k:   d1 = 0, d2 = exonStarts[k+1]-position, e1 = k+1, e2 = k+2,
                                                              f = exonFrames[k+1] if '+' else exonFrames[k]
position == exonStarts[k] and k > 0            -> intron k-1: d1 = position-exonEnds[k-1], d2 = 0, e1 = k, e2 = k+1,
                                                              f = exonFrames[k] if '+' else exonFrames[k-1]
```

`describe_site` with `j` true returns `f"Junction of {gene}({strand}): {side} exon {N}"`, where `side`/`N` follow the existing intron rule (`d1 < d2` → + strand `after exon e1`, − strand `before exon e1`; otherwise + `before exon e2`, − `after exon e2`, with minus-strand renumbering). Zone stays 2 and `intronframe = f`, so `PredictFunction` needs no change. UTR and promoter checks run before the exon check, as today. `test_list_mode_matches_auto` covers list mode for the `rna = 1` rows.

- [ ] **Step 1: Add the rows**

`sites.tsv`:
```
2	42295516	1	exact	Junction of EML4(+): after exon 13	D2
2	29223528	1	exact	Junction of ALK(-): before exon 20	D2
2	42301241	1	exact	Junction of EML4(+): before exon 14	D2
2	42169353	1	prefix	5'-UTR of EML4(+)	guard: outer edge
2	42332548	1	prefix	3'-UTR of EML4(+)	guard: outer edge
2	42295516	0	exact	Exon 13 of EML4(+)	guard: DNA mode
```
`fusions.tsv`:
```
2	42295516	0	2	29223528	0	1	Protein Fusion: in frame  {EML4:ALK}	D2
2	42301392	0	2	29223528	0	1	Protein Fusion: out of frame  {EML4:ALK}	D2
2	42295516	0	2	29223528	0	0	Protein Fusion: mid-exon  {EML4:ALK}	guard: DNA mode
```
- [ ] **Step 2: Run to verify** — Run: `python -m pytest tests/test_sites.py tests/test_fusions.py -q` — Expected: every `rna = 1` row fails with `TypeError: unexpected keyword argument 'rnaJunction'`; the DNA-mode rows pass.
- [ ] **Step 3: Implement the junction rule and the junction text.**
- [ ] **Step 4: Run** — Run: `python -m pytest tests -q` — Expected: all pass; goldens unchanged (DNA mode).
- [ ] **Step 5: Commit** — `git commit -am "feat: classify exon-edge RNA breakpoints as junctions with frame (D2)"`

---

### Task 7: CLI options, RNA assets, and hg38 without hg19-only data (fixes D10)

**Files:**
- Modify: `iAnnotateSV/iAnnotateSV.py` (`-rf` honoured; new `--rna` and `--no-external` flags; `processSV` passes `rnaJunction=args.rna`; `--no-external` skips `AddExternalAnnotations` and `AnnotationForKinaseDomain.run`; the missing-file rules below)
- Modify: `iAnnotateSV/AnnotateForRepeatRegion.py`, `iAnnotateSV/AnnotateForDGv.py` (a missing file reads as `{}`), `iAnnotateSV/AnnotationForKinaseDomain.py` (a missing UniProt file gives empty kinase columns instead of `sys.exit(1)`)
- Modify: `.gitattributes` (add `iAnnotateSV/data/references/ensembl_hg38.sv.table.txt.gz filter=lfs diff=lfs merge=lfs -text`)
- Add: `iAnnotateSV/data/references/ensembl_hg38.sv.table.txt.gz` (from `msk-target`, stored through LFS)
- Modify: `README.rst`, `docs/README.md` (RNA section), `iAnnotateSV/data/README.md` (Ensembl table entry)
- Create: `tests/test_cli.py`, `tests/fixtures/rna_v1.sv.txt`

**Interfaces:**
- Consumes: `rnaJunction` (Task 6), `support.run_cli`, `helper.DataPath` (phase 0).
- Produces: CLI flags `--rna` (`dest='rna'`, store_true) and `--no-external` (`dest='noExternal'`, store_true). With `-rf`, `refFile = args.refFile`. Reference files ending `.gz` are read by `hp.ReadFile` unchanged (pandas infers compression).
- Produces the missing-file rules:
  - A path given on the command line (`-rf -rr -dgv -cc -cct -u -c`) that does not exist → exit with `iAnnotateSV: <option> file not found: <path>` before annotating.
  - A default path (from `DataPath`) that does not exist for this build → `main` logs one warning naming the file, and that source's columns are written empty: repeat → `repName-repClass-repFamily:-site1/2`; DGV → `DGv_Name-DGv_VarType-site1/2`; UniProt → `kinase_domain1/2`. Column names and order do not change.
  - `ReadRepeatFile` and `ReadDGvFile` return `{}` for a missing file, without logging. `AnnotationForKinaseDomain.run` with a missing UniProt file returns the frame with both kinase columns present and empty, without logging.

- [ ] **Step 1: Write the failing tests** (`tests/fixtures/rna_v1.sv.txt`: header `chr1 pos1 str1 chr2 pos2 str2`, row `2 42295516 0 2 29223528 0`, tab-separated)

```python
def test_rna_cli(tmp_path):
    run_cli(f"-r hg38 -rf {MINI_TABLE} -i {RNA_V1} -ofp t -o {tmp_path} --rna --no-external")
    out = read_tsv(tmp_path / 't_functional.txt')
    assert out.loc[0, 'site1'] == 'Junction of EML4(+): after exon 13'
    assert out.loc[0, 'fusion'] == 'Protein Fusion: in frame  {EML4:ALK}'
    assert not (tmp_path / 't_Annotated.txt').exists()

def test_hg38_without_hg19_only_data(tmp_path, caplog):
    run_cli(f"-r hg38 -rf {MINI_TABLE} -i {RNA_V1} -c {CV6} -ofp t -o {tmp_path}")
    out = read_tsv(tmp_path / 't_Annotated.txt')
    assert list(out.columns) == list(read_tsv(GOLDEN / 'hg19_cv6_annotated.tsv').columns)
    empty = ['kinase_domain1', 'kinase_domain2', 'repName-repClass-repFamily:-site1', 'repName-repClass-repFamily:-site2',
             'DGv_Name-DGv_VarType-site1', 'DGv_Name-DGv_VarType-site2']
    assert (out[empty] == '').all().all()
    warnings = [r.getMessage() for r in caplog.records if r.levelname == 'WARNING']
    for f in ['hg38_repeatRegion.tsv', 'hg38_DGv_Annotation.tsv', 'hg38.uniprot.spAnnot.table.txt']:
        assert sum(f in w for w in warnings) == 1
```

- [ ] **Step 2: Run to verify** — Run: `python -m pytest tests/test_cli.py -q` — Expected: an argparse error on `--rna`; the hg38 test stops with `NameError: name 'refFile' is not defined`, and once `-rf` works, on the missing hg38 repeat file.
- [ ] **Step 3: Implement the flags, the `-rf` fix and the missing-file rules; add the table** — add the `.gitattributes` line first, then `git show origin/msk-target:iAnnotateSV/data/references/ensembl_hg38.sv.table.txt.gz > iAnnotateSV/data/references/ensembl_hg38.sv.table.txt.gz && git add iAnnotateSV/data/references/ensembl_hg38.sv.table.txt.gz && git lfs ls-files | grep ensembl` (Expected: listed).
- [ ] **Step 4: Write the README "RNA fusions" section**:
  - Run with `--rna --no-external -r hg38 -rf iAnnotateSV/data/references/ensembl_hg38.sv.table.txt.gz`.
  - Positions are the exon-boundary bases, as STAR-Fusion and Arriba report them.
  - Strands: the 5′ partner has `str = 0` if its gene is on `+`, else `1`; the 3′ partner has `str = 1` if `+`, else `0`.
  - hg38 runs leave the repeat, DGV and kinase-domain columns empty, with a warning, until hg38 data is added (roadmap L4).
- [ ] **Step 5: Run** — Run: `python -m pytest tests -q` — Expected: all pass; goldens unchanged.
- [ ] **Step 6: Commit** — `git add -A iAnnotateSV tests .gitattributes README.rst docs/README.md && git commit -m "feat: --rna, --no-external, honour -rf, ship Ensembl hg38 table; hg38 runs without hg19-only data (D10)"`

---

### Task 8: Transcript per breakpoint (port of `msk-target`, fixes D6, D7)

**Files:**
- Modify: `iAnnotateSV/helper.py` (add `ReadCanonicalFile`), `iAnnotateSV/FindCanonicalTranscript.py` (`FindCT` gains `bkpTx`), `iAnnotateSV/iAnnotateSV.py` (`processSV`: error flags; `id1`/`id2` lookup)
- Create: `tests/test_canonical.py`, `tests/fixtures/rna_ids.sv.txt`, `tests/fixtures/rna_ids.transcripts.txt`
- Modify: `tests/test_cli.py`

**Interfaces:**
- Consumes: CLI flags (Task 7).
- Produces:
  - `helper.ReadCanonicalFile(path: str) -> tuple[str, dict]`: if the header has a column named `id` (case-insensitive) → `('breakpoint', {id: (gene, transcript)})` with ids read as strings; otherwise `('gene', ReadTranscriptFile(path))` (existing `{gene: [transcripts]}`).
  - `FindCT(geneList, transcriptList, siteList, zoneList, strandList, intronnumList, intronframeList, ctDict, bkpTx=None)`: when `bkpTx = (gene, transcript)`, pick the first index whose transcript equals `transcript` after stripping a `.N` version from both; if none, log a warning naming the transcript and fall back to the existing gene-mode rule (in breakpoint mode `ctDict` is `{}`, so that is the lowest-zone transcript).
  - `processSV` in breakpoint mode requires `id1` and `id2` columns, else exits with `iAnnotateSV: breakpoint transcript file given but the SV file has no id1/id2 columns`. An id missing from the file gives `bkpTx=None`. Exceptions set booleans `err1` / `err2`; no `except ... as b1` name is read later.

- [ ] **Step 1: Write the failing tests**

```python
def test_read_canonical_file(tmp_path):
    p = tmp_path / 'tx.txt'
    p.write_text('gene\ttranscript\tid\nEML4\tENST00000318522\tfusion_1A\n')
    assert hp.ReadCanonicalFile(str(p)) == ('breakpoint', {'fusion_1A': ('EML4', 'ENST00000318522')})
    mode, d = hp.ReadCanonicalFile(str(CV6))
    assert mode == 'gene' and d['ABL1'] == ['NM_005157']

@pytest.mark.parametrize('txs,zones,bkp_tx,expected,warned', [
    (['ENST00000111111', 'ENST00000318522'], [1, 2], ('EML4', 'ENST00000318522.14'), 'ENST00000318522', False),
    (['ENST00000318522'], [2], ('EML4', 'ENST00000999999'), 'ENST00000318522', True),
])
def test_find_ct_breakpoint_mode(txs, zones, bkp_tx, expected, warned, caplog):
    n = len(txs)
    out = fct.FindCT(['EML4'] * n, txs, ['s'] * n, zones, ['+'] * n, [13] * n, [1] * n, {}, bkpTx=bkp_tx)
    assert out[1] == expected and (bkp_tx[1] in caplog.text) == warned
```

In `tests/test_cli.py`:
```python
def test_unsupported_chromosome_gives_dash_row(tmp_path):
    run_cli(f"-r hg38 -rf {MINI_TABLE} -i {RNA_IDS} -c {RNA_IDS_TX} -ofp t -o {tmp_path} --rna --no-external")
    out = read_tsv(tmp_path / 't_functional.txt')
    assert out.loc[0, 'gene1'] == '-' and out.loc[0, 'fusion'] == '-'          # MT breakpoint
    assert out.loc[1, 'site1'] == 'Junction of EML4(+): after exon 13'        # id 'fusion_1A', versioned transcript
```

(`rna_ids.sv.txt`: header `chr1 pos1 str1 chr2 pos2 str2 id1 id2`; row 1 `MT 1000 0 2 29223528 0 mt_1 alk_1`; row 2 `2 42295516 0 2 29223528 0 fusion_1A fusion_1B`. `rna_ids.transcripts.txt`: header `gene transcript id`; `EML4 ENST00000318522.14 fusion_1A`, `ALK ENST00000389048 fusion_1B`, `ALK ENST00000389048 alk_1`.)

- [ ] **Step 2: Run to verify** — Run: `python -m pytest tests/test_canonical.py tests/test_cli.py -q` — Expected: `AttributeError: ... ReadCanonicalFile`; the CLI test raises `NameError` on `b1`.
- [ ] **Step 3: Implement `ReadCanonicalFile`, `bkpTx` and the `processSV` changes.**
- [ ] **Step 4: Run** — Run: `python -m pytest tests -q` — Expected: all pass; goldens unchanged.
- [ ] **Step 5: Commit** — `git commit -am "feat: transcript per breakpoint with string ids; no crash on unsupported chromosomes (D6, D7)"`

---

### Task 9: Release 1.4.0

**Files:**
- Modify: `iAnnotateSV/__init__.py` and `pyproject.toml` (`1.3.1` → `1.4.0`), `CHANGES.rst` (new `## v1.4.0` entry: one line per D1–D10 behaviour change, the new flags, hg38 runs without hg19-only data, a pointer to the spec)
- Modify: `.github/workflows/release.yml` (GHCR login), `Dockerfile` (source label), `pyproject.toml` and `poetry.lock` (dev group). Both come from the 1.3.1 release (decided 2026-12-20): its publish job failed at the GHCR login because the `RS_PAT` token had stopped working, and Poetry warns that `[tool.poetry.dev-dependencies]` will be removed.

- [ ] **Step 1: Prune** — delete any test that a row or a golden now covers. Run: `python -m pytest tests -q --junitxml=/tmp/r.xml && python scripts/test_budget.py --junit /tmp/r.xml` — Expected: at most 14 test functions, exit 0.
- [ ] **Step 2: Log in to GHCR with `GITHUB_TOKEN`** — in the `publish` job's `docker/login-action` step, `username: ${{ github.actor }}` and `password: ${{ secrets.GITHUB_TOKEN }}` (the job already has `packages: write`). In the `Dockerfile`, add `LABEL org.opencontainers.image.source="https://github.com/rhshah/iAnnotateSV"` so the package page links to the repo. No other workflow uses `RS_PAT`. Run: `grep -rn RS_PAT .github` — Expected: no output.
- [ ] **Step 3: Move the dev dependencies to a Poetry group** — rename `[tool.poetry.dev-dependencies]` to `[tool.poetry.group.dev.dependencies]` (same five entries), then run `poetry lock`; Poetry refuses the old lock after the rename. Run: `git diff poetry.lock | grep -E '^[-+]version = '; poetry check --lock` — Expected: the grep prints nothing (no package version moves), the lock check passes, and `poetry check` no longer prints the `dev-dependencies` warning. The other `[tool.poetry]` → `[project]` warnings stay out of scope.
- [ ] **Step 4: Bump versions and write the changelog entry.**
- [ ] **Step 5: Verify output and package** — with the four hg19 LFS files and the Ensembl table pulled, run: `python -m pytest tests -q && IANNOTATESV_TEST_DATA=full python -m pytest tests/test_golden.py -q && bash scripts/regen_golden.sh && git status --porcelain tests/fixtures/golden && poetry build && python scripts/check_data.py dist dist/*` — Expected: all pass; no golden changes; every dist file under 90 MB (the wheel about 86 MB, an estimate; 1.3.1's was 76.7 MB). If a file is over, stop: the per-build data split (roadmap L4) comes before this release (decided 2026-12-20).
- [ ] **Step 6: Commit and open the PR to `develop`** — stage the changed files by name (never `commit -a`), then `git commit -m "release: 1.4.0" && git push -u origin fix/breakpoint-annotation`; the PR body lists D1–D10, the golden diffs per task, and asks `msk-target` users to switch to `--rna` plus a breakpoint transcript file.

After merge: `release/1.4.0` → `master`. Before the tag, the owner grants this repository Write under "Manage Actions access" in the settings of the `ghcr.io/rhshah/iannotatesv` package: it was first pushed with a personal token and has no source label, so it does not inherit the repository's access, and `GITHUB_TOKEN` would be refused. Then run `release.yml` by hand on `master` with `publish` off, as for 1.3.1; that run does not reach the login, so the tag push is the first test of it. If the login still fails, fix the package access and rerun only the failed publish job; a code change would need a new tag. The owner pushes the tag `1.4.0`, and the release workflow publishes the image, then the wheel. Once 1.4.0 is out, the owner deletes the `RS_PAT` secret and revokes its token, and replies to the Tempo user who reported D1 (Task 2): the frame is fixed in 1.4.0; 1.3 and later need Python 3, while Tempo ran 1.2.1 on Python 2.7, so Tempo needs a Python 3 environment or the GHCR image to pick up the fix. Polars is tried later, in roadmap Task L5, on a fresh branch with these goldens as its acceptance check (note that `feature/try_polars` changes `bp2str` to `locals()`, which would switch every distance to 2 decimals).
