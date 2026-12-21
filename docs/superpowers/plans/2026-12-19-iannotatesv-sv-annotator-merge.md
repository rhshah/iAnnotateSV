# iAnnotateSV 1.5.0: sv_annotator merged in, MSK profile on by default — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** One iAnnotateSV run keeps every existing column of `_functional.txt` and `_Annotated.txt`, and appends new fact columns (SV type, c. positions, cytobands, OncoKB) and sv_annotator's `Note`, `Annotation`, `Position`, `oncokb_sv_type`, all computed on the transcript iAnnotateSV chose for each site, on hg19 and hg38, without VEP.

**Architecture:** Port andurill/sv_annotator (commit `de479f1`, MIT) into iAnnotateSV as two layers. Facts (`SiteFacts`, `Cytoband`, `OncoKB`) are build-independent and always written. The MSK profile (`Profile`, `MskReport`, data under `iAnnotateSV/data/profiles/msk/`) holds the gene lists, canonical transcripts, kinase ranges, fallback OncoKB list and the wording rules; it is on by default and `--profile none` turns it off. Exon and intron numbers come from the transcript model, never from parsing description text. Cases are rows in case tables; sv_annotator's own 157-SV spreadsheet is the oracle, with every difference classified.

**Tech Stack:** Python ≥ 3.10, pandas 2.2.2, numpy 2.1.0, pytest; stdlib `urllib.request` for OncoKB; openpyxl (already a dependency) only in a one-off script.

**Spec:** `docs/superpowers/specs/2026-12-03-sv-annotation-findings-and-strategy.md` (§2 S1–S6, §4 "Three layers", "Output rule", "OncoKB"). **Depends on:** phase 0 (`docs/superpowers/plans/2026-12-20-iannotatesv-phase0-harness-tests-release.md`) and plan 1 (`docs/superpowers/plans/2026-12-03-iannotatesv-breakpoint-fixes.md`, released as 1.4.0): `helper.ToOneBased`, `helper.DataPath`, `helper.ReadCanonicalFile`, `SiteDescription.describe_site`, the missing-file rule, `tests/support.py`, `tests/cases/`, `scripts/regen_golden.sh`, `scripts/golden_diff.py`, `scripts/check_data.py`, `scripts/test_budget.py`.

## Global Constraints

- Output rule (spec §4): `_functional.txt` keeps its 15 columns (13 without `-c`) and `_Annotated.txt` its 25 (23), with names, order and values unchanged. New columns go after all of them, in both files, in this order: `svtype cdna1 cdna2 cytoband1 cytoband2 oncokb_known_fusion oncokb_oncogenic oncokb_highest_level oncokb_source`, then, with the MSK profile, `Note Annotation Position oncokb_sv_type` (sv_annotator's names and order). The lists live in `iAnnotateSV/OutputColumns.py` (`FACT`, `PROFILE`).
- `--profile` defaults to `msk`; `--profile none` omits the four profile columns. Fact columns are always written.
- No VEP, no Ensembl REST. The only network call is OncoKB, and only when a token is set (`--oncokb-token` or env `ONCOKB_TOKEN`). The token is never logged. `scripts/regen_golden.sh` unsets `ONCOKB_TOKEN`, so goldens always use the fallback list.
- Wording is copied exactly from sv_annotator `main/notes.py` and `main/annotation.py` at `de479f1`, including the `Note: ` prefix of the Note column and the double space in `Protein Fusion: in frame  {A:B}`.
- Profile gating never drops a row and never raises: when sv_annotator would raise (genes not in panel, both breakpoints non-coding, missing cytoband, unknown transcript), the four profile columns are empty and one warning names the row.
- A build's data file that does not exist (the hg38 cytoband file before Task 7) follows plan 1's missing-file rule: its columns are empty and one warning names the file.
- Python 3 only. No `map`/`filter` for side effects (spec S4).
- sv_annotator's licence is kept as `licenses/sv_annotator-LICENSE.txt` and named in `docs/README.md`.
- Modules keep flat imports (`import SiteFacts as sf`), as in plan 1; the library refactor is roadmap Task L1.
- Data rules (phase 0): new data files go under `iAnnotateSV/data/`; a file under 1 MB is plain git; a file of 1 MB or more is stored gzipped if that brings it under 1 MB, otherwise it gets a path line in `.gitattributes` (LFS). Test-only data goes under `tests/fixtures/`, never in the package. Every new file gets an entry in `iAnnotateSV/data/README.md`.
- Tests follow `.agents/rules/testing.md`. This plan adds 17 test functions (14 exist after plan 1; the cap is 40); new cases are rows in `tests/cases/cdna.tsv`, `exon_intron.tsv`, `svtype.tsv`, `cytoband.tsv`, `msk_report.tsv`.
- Goldens change only through `scripts/regen_golden.sh`; each commit that changes them pastes the `scripts/golden_diff.py` output.
- Branch `feature/sv-annotator-merge` off `develop` after 1.4.0; PR to `develop`.

## Review Focus

1. Neither gene on the panel, or both breakpoints non-coding → profile columns empty, facts present, row kept. Test in Task 6.
2. Intergenic breakpoint whose gene is the nearest gene named in the IGR text (`IGR: 21Kb before ZNF710(+)`) → `cdna` is `chr15:g.90523585`, not a c. position. Row in Task 3.
3. Unsupported chromosome or a `-` site (plan 1's error rows) → fact and profile columns empty, no crash. Test in Task 6.
4. OncoKB returns an HTTP error part-way through a batch, or times out → OncoKB columns empty, `oncokb_source` = `fallback-2019-01` for the wording, one warning, run continues. Test in Task 5.
5. Translocation with chromosome X or Y, or with the lower-numbered chromosome second → partner order and `t(9;22)` order as sv_annotator. Row 6 in Task 4; the oracle run in Task 6.

---

### Task 1: sv_annotator data, oracle and licence

**Files:**
- Create: `scripts/export_sv_annotator_data.py`, `scripts/import_sv_annotator_oracle.py`
- Create: `iAnnotateSV/data/profiles/msk/` → `refseq_canonical_transcripts.tsv` (copy of `REFERENCE_refseq_canonical_transcripts.txt`), `hotspots.txt`, `tumour_suppressors.txt`, `kinase_domains_hg19_genomic.tsv`, `oncokb_fusions_2019-01.tsv`
- Create: `iAnnotateSV/data/cytoband/cytoband_hg19.tsv`
- Create: `tests/fixtures/sv_annotator/oracle.tsv`, `tests/fixtures/sv_annotator/refflat_summary_hg19.tsv` (rows of sv_annotator's `refFlat_summary.txt` for the transcripts the tests use; test-only)
- Create: `licenses/sv_annotator-LICENSE.txt`, `tests/test_profile_data.py`
- Modify: `iAnnotateSV/data/README.md` (entries for every new file: source, sv_annotator commit, licence note), `.github/workflows/full-assets.yml` (add `tests/fixtures/sv_annotator/oracle.tsv` to the slicer's `--svs` list)
- Regenerate: `tests/fixtures/slices/hg19/` (now also covering the oracle's breakpoints)

**Interfaces:**
- Produces: `export_sv_annotator_data.py SV_ANNOTATOR_DIR` reads `main/constants.py` with `ast` (never imports or runs it) and writes the files above. `#`-prefixed kinase genes (`#RPS6KA4`, `#LATS2`) are dropped and listed in `iAnnotateSV/data/README.md`. Cytoband rows: `chrom start end arm band`, from `ideogram_9606_GCF_000001305_13_850_V1`.
- Produces: `oracle.tsv` with columns `row svtype chr1 pos1 str1 chr2 pos2 str2 gene1 gene2 site1 site2 fusion note position annotation strands`, from `test/test_data_with_results.xlsx` (157 SVs). `strands` is `type` for deletions (`0 1`) and duplications (`1 0`); for inversions and translocations the script runs iAnnotateSV 1.4.0 (hg19, `-c` cv6) with both same-strand pairs, or all four pairs for translocations, and keeps the pair whose `fusion` equals the oracle's (`inferred`), or writes `none` with `str1`/`str2` empty when no pair matches. The slicer reads `chr1 pos1 chr2 pos2` by header name, so `oracle.tsv` is passed to `--svs` as is.

- [ ] **Step 1: Write the failing test** `tests/test_profile_data.py`:

```python
def test_imported_data():
    p = PROFILES / 'msk'
    canon = pd.read_csv(p / 'refseq_canonical_transcripts.tsv', sep='\t', dtype=str)
    assert len(canon) == 18238 and canon.set_index('Gene').loc['ABL1', 'Lookup_Transcript'] == 'NM_005157.4'
    assert 'ALK' in read_list(p / 'hotspots.txt')
    assert {'EML4:ALK', 'BCR:ABL1'} <= set(pd.read_csv(p / 'oncokb_fusions_2019-01.tsv', sep='\t')['fusion'])
    assert not pd.read_csv(p / 'kinase_domains_hg19_genomic.tsv', sep='\t')['HUGO'].str.startswith('#').any()
    o = pd.read_csv(ORACLE, sep='\t', dtype=str)
    r = o.set_index('row').loc['6']
    assert len(o) == 157 and set(o.strands) <= {'type', 'inferred', 'none'}
    assert (r.gene1, r.gene2, r.annotation) == ('BCR', 'ABL1',
        'BCR (NM_004327) - ABL1 (NM_005157) fusion: t(9;22)(q34.12;q11.23)(chr9:g.133729722::chr22:g.23632014)')
```

(`PROFILES`, `ORACLE`, `read_list` go in `tests/support.py`; `row` is the spreadsheet row number, so row 6 is BCR–ABL1.)

- [ ] **Step 2: Run** — Run: `python -m pytest tests/test_profile_data.py -q` — Expected: FAIL, files missing.
- [ ] **Step 3: Write both scripts and run them** against a clone of andurill/sv_annotator at `de479f1`; copy its `LICENSE`; update the data README; regenerate the slices with the oracle added to `--svs`. Run: `du -h iAnnotateSV/data/profiles/msk/* iAnnotateSV/data/cytoband/*` — Expected: every file under 1 MB, or handled by the data rule in Global Constraints.
- [ ] **Step 4: Run** — Run: `python -m pytest tests -q` — Expected: PASS; goldens unchanged. Record in the commit message how many oracle rows got `none`.
- [ ] **Step 5: Commit** — `git add scripts iAnnotateSV/data licenses tests .github && git commit -m "feat: import sv_annotator data and test oracle"`

### Task 2: MSK profile and one canonical list

**Files:**
- Create: `iAnnotateSV/Profile.py`, `iAnnotateSV/data/profiles/msk/canonical_transcripts.tsv`, `iAnnotateSV/data/profiles/msk/canonical_differences.tsv`, `scripts/build_msk_canonical.py`
- Create: `tests/test_profile.py`

**Interfaces:**
- Consumes: Task 1 files; `helper.ReadCanonicalFile` (plan 1).
- Produces: `canonical_transcripts.tsv` with header `Gene Transcripts Reported_Transcript IsPanel`: every gene of `refseq_canonical_transcripts.tsv`, `Transcripts` versioned. For a gene also in `canonical_transcripts_cv6.txt` whose unversioned id differs, cv6's transcript wins (existing columns do not change) and the gene goes in `canonical_differences.tsv` (`Gene cv6 sv_annotator`) for the open question in spec §6.
- Produces: `Profile.load_profile(name: str, build: str) -> Profile | None`; `None` for `'none'`; `ValueError` for an unknown name. `Profile` is a NamedTuple: `name: str, canonical: dict[str, tuple[str, str]]` (gene → (versioned transcript, reported transcript)), `panel: set[str], hotspots: set[str], tumour_suppressors: set[str], kinase_cds: pd.DataFrame, fallback_fusions: set[str]`.

- [ ] **Step 1: Write the failing tests**:

```python
@pytest.mark.parametrize('name,ok', [('msk', True), ('none', True), ('nope', False)])
def test_load_profile(name, ok):
    if not ok:
        with pytest.raises(ValueError):
            Profile.load_profile(name, 'hg19')
        return
    p = Profile.load_profile(name, 'hg19')
    if name == 'none':
        assert p is None
    else:
        assert p.canonical['ABL1'] == ('NM_005157.4', 'NM_005157')
        assert 'ALK' in p.hotspots and 'BCR:ABL1' in p.fallback_fusions and 'EGFR' in p.panel

def test_canonical_list():
    mode, d = hp.ReadCanonicalFile(str(PROFILES / 'msk' / 'canonical_transcripts.tsv'))
    assert mode == 'gene' and 'ABL1' in d
    diff = pd.read_csv(PROFILES / 'msk' / 'canonical_differences.tsv', sep='\t', dtype=str)
    p = Profile.load_profile('msk', 'hg19')
    assert all(p.canonical[g][1] == cv6 for g, cv6 in zip(diff.Gene, diff.cv6))
```

- [ ] **Step 2: Run** — Run: `python -m pytest tests/test_profile.py -q` — Expected: `ModuleNotFoundError: Profile`.
- [ ] **Step 3: Write `build_msk_canonical.py`, run it, implement `Profile`.** `kinase_cds` is filled in Task 3; until then an empty frame with columns `gene transcript cds_from cds_to`.
- [ ] **Step 4: Run** — Expected: PASS.
- [ ] **Step 5: Commit** — `feat: MSK profile loader and merged canonical list`

### Task 3: Site facts

**Files:**
- Create: `iAnnotateSV/SiteFacts.py`, `iAnnotateSV/Cytoband.py`, `scripts/kinase_to_cds.py`, `iAnnotateSV/data/profiles/msk/kinase_domains_cds.tsv`
- Create: `tests/test_site_facts.py`, `tests/cases/cdna.tsv`, `tests/cases/exon_intron.tsv`, `tests/cases/svtype.tsv`, `tests/cases/cytoband.tsv`, `tests/fixtures/hg19_refseq_facts.sv.table.txt` (rows of `hg19.sv.table.txt` for NM_019063, NM_004304, NM_005228, NM_002168, NM_001163147, NM_004327, NM_005157, and the CDKN2B-AS1 transcript)

**Interfaces:** (every `tx` is one row of a reference already passed through `helper.ToOneBased`)
- `SiteFacts.cds_position(tx, position: int) -> str | None`: HGVS c. of one base: `c.N` in a coding exon; `c.N+d` / `c.N-d` in an intron, counted from the nearer exon, `+` when both are equally near; `c.-N` / `c.*N` in UTR exons, and `c.-N+d` style in UTR introns; `None` outside `txStart`–`txEnd` or when `cdsStart == cdsEnd`.
- `SiteFacts.breakpoint_cdna(tx, chrom: str, position: int) -> str`: `cds_position` when it starts with `c.` but not `c.-` or `c.*`; otherwise `f"chr{chrom}:g.{position}"` (chrom without `chr`). This is sv_annotator's coding rule.
- `SiteFacts.exon_intron(tx, position: int) -> tuple[int | None, int | None]`: transcript-order (exon, intron): exon k contains the position, or intron k lies between transcript exons k and k+1; `(None, None)` outside the transcript.
- `SiteFacts.coding_bounds(tx) -> tuple[int, int, int]`: (last exon containing CDS in transcript order, CDS start, CDS end), genomic and 1-based, CDS start < CDS end. Replaces `refFlat_summary.txt` (`last_exon pos1 pos2`); the test pins the exact definition.
- `SiteFacts.genomic_from_cds(tx, n: int) -> int`: inverse of `c.N` for coding bases.
- `SiteFacts.sv_type(chr1, str1, chr2, str2, pos1, pos2, given: str | None) -> str`: `DELETION`, `DUPLICATION`, `INVERSION` or `TRANSLOCATION`. A `given` value (`DEL DUP INV TRA BND` or the full names, from an input column `SV_Type` or `svtype`) wins. Otherwise: different chromosomes → `TRANSLOCATION`; equal strands → `INVERSION`; after ordering the two breakpoints by position, `(0, 1)` → `DELETION`, `(1, 0)` → `DUPLICATION` (read direction 0 = plus, as documented in `docs/iAnnotateSV.rst`).
- `Cytoband.load(build: str) -> pd.DataFrame` (empty frame when the build's file is missing; the caller warns once); `Cytoband.band(bands, chrom: str, position: int) -> str` returns arm + band (`q34.12`); raises `Cytoband.MissingCytoBand` when no band or more than one band contains the position.
- `kinase_domains_cds.tsv` (`gene transcript cds_from cds_to`): `kinase_to_cds.py` converts each hg19 genomic kinase range to c. numbers on the hg19 model; `Profile.kinase_cds` reads it; at run time `genomic_from_cds` maps it onto the build in use (spec S5).
- Case tables, tab-separated with a header and a `why` column (oracle row number, `guard`, or the rule a row pins):
  - `cdna.tsv`: `tx chrom pos expected why` (`tx` is a transcript name, or `gene:NAME` to pick the fixture's transcript of that gene);
  - `exon_intron.tsv`: `tx pos exon intron why` (empty cell = `None`);
  - `svtype.tsv`: `chr1 str1 chr2 str2 pos1 pos2 given expected why`;
  - `cytoband.tsv`: `build chrom pos match expected why` (`match` is `exact` or `prefix`).

- [ ] **Step 1: Write the rows and the failing tests.** Expected values come from sv_annotator's oracle (rows 4, 79, 8, 18, 45).

`cdna.tsv`:
```
NM_019063	2	42493173	c.667+1302	oracle 4
NM_004304	2	29447038	c.3173-644	oracle 4
NM_005228	7	55134073	c.88+47015	oracle 79
NM_005228	7	55222656	c.889+811	oracle 79
NM_002168	15	90628575	c.1012	oracle 8
NM_001163147	7	14025715	c.181+548	oracle 18
gene:CDKN2B-AS1	9	22066617	chr9:g.22066617	non-coding falls back to g.
NM_002168	15	90523585	chr15:g.90523585	outside the transcript (Review Focus 2)
```
`exon_intron.tsv`:
```
NM_019063	42493173		5	oracle 4
NM_004304	29447038		19	oracle 4
NM_002168	90628575	8		oracle 8
```
`svtype.tsv`:
```
2	0	2	1	100	200		DELETION	rule
2	0	2	1	200	100		DUPLICATION	rule
2	1	2	1	100	200		INVERSION	rule
9	0	22	1	5	5		TRANSLOCATION	rule
2	0	2	1	100	200	INV	INVERSION	given wins
```
`cytoband.tsv`:
```
hg19	9	133729722	exact	q34.12	oracle 6
hg19	22	23632014	exact	q11.23	oracle 6
```
`tests/test_site_facts.py` (`facts_tx(name)` and `case_rows(name)` in `tests/support.py`; `facts_tx` returns the `ToOneBased` row of the fixture table):
```python
@pytest.mark.parametrize('r', case_rows('cdna'))
def test_cdna_cases(r):
    assert sf.breakpoint_cdna(facts_tx(r.tx), r.chrom, int(r.pos)) == r.expected

@pytest.mark.parametrize('r', case_rows('exon_intron'))
def test_exon_intron_cases(r):
    assert sf.exon_intron(facts_tx(r.tx), int(r.pos)) == (as_int(r.exon), as_int(r.intron))

@pytest.mark.parametrize('r', case_rows('svtype'))
def test_svtype_cases(r):
    assert sf.sv_type(r.chr1, int(r.str1), r.chr2, int(r.str2), int(r.pos1), int(r.pos2), r.given or None) == r.expected

@pytest.mark.parametrize('r', case_rows('cytoband'))
def test_cytoband_cases(r):
    got = Cytoband.band(Cytoband.load(r.build), r.chrom, int(r.pos))
    assert got == r.expected if r.match == 'exact' else got.startswith(r.expected)

def test_coding_bounds_match_refflat_summary():
    summary = refflat_summary_hg19()
    for tx in ['NM_019063', 'NM_004304', 'NM_005228', 'NM_002168', 'NM_004327', 'NM_005157']:
        last, start, end = sf.coding_bounds(facts_tx(tx))
        row = summary.loc[tx]
        assert (str(last), start, end) == (row.last_exon, int(row.pos1), int(row.pos2))

def test_kinase_round_trip_hg19():
    for r in kinase_rows_for(['ALK', 'ABL1', 'EGFR']):
        tx = facts_tx(r.transcript)
        assert {sf.genomic_from_cds(tx, r.cds_from), sf.genomic_from_cds(tx, r.cds_to)} == {r.start, r.end}
```

- [ ] **Step 2: Run** — Run: `python -m pytest tests/test_site_facts.py -q` — Expected: `ModuleNotFoundError: SiteFacts`.
- [ ] **Step 3: Implement `SiteFacts`, `Cytoband`, `kinase_to_cds.py`; generate `kinase_domains_cds.tsv`; make `Profile` read it.** If a c. value differs only because the hg19 table's model of that NM_ differs from the one VEP used, show the two exon lists in the PR and replace that row with another gene from the oracle; do not change the algorithm to fit.
- [ ] **Step 4: Run** — Run: `python -m pytest tests -q` — Expected: all pass.
- [ ] **Step 5: Commit** — `feat: c. positions, exon/intron numbers, cytobands and SV type`

### Task 4: MSK wording rules (port of sv_annotator)

**Files:**
- Create: `iAnnotateSV/MskReport.py`, `tests/test_msk_report.py`, `tests/cases/msk_report.tsv`

**Interfaces:**
- Consumes: `Profile` (Task 2); SiteFacts values (Task 3) through the dataclasses below.
- Produces, in `MskReport`:
  - `Breakpoint` dataclass: `chrom: str, pos: int, gene: str, transcript: str | None` (reported, unversioned), `strand: str, zone: int, exon: int | None, intron: int | None, cdna: str, cytoband: str, last_exon: int, cds_start: int, cds_end: int, kinase: tuple[int, int] | None` (genomic). `is_coding`, `is_panel`, `is_hotspot`, `is_tumour_suppressor`, `is_kinase` are derived from these and the profile exactly as `main/models.py` `bkp.expand`.
  - `Event` dataclass: `svtype: str, bkp1: Breakpoint, bkp2: Breakpoint, fusion: str` (iAnnotateSV's `fusion` column text), `known_fusion: bool`.
  - `report(event: Event, profile: Profile) -> tuple[str, str, str, str]` → `(Note, Annotation, Position, oncokb_sv_type)`; all four `''` when sv_annotator would raise.
  - `fusion_partners(fusion: str) -> tuple[str, str] | None` reads `{A:B}` from iAnnotateSV's own event text.
- Port rules: `main/models.py` `sv.expand` (intragenic, fusion, partner order), `main/annotation.py` (all), `main/notes.py` (all). Replace text parsing with fields: an exon site uses `exon`; an intron site (zone 2, including `Junction of …`) uses `intron`. In sv_annotator's `get_bkp_info` the retained exon depends only on the breakpoint type: type 1 → `intron + 1`, type 2 → `intron`, whether the text said "after" or "before"; variant sites are `(pos, stop)` for type 1 and `(start, pos)` for type 2. `firstexon` stays `"1"`. EGFR vIII/CTD/KDD use the exon numbers already computed, not a regex over the Note (spec S6), and must give the same text. Kinase status is computed in a plain loop (spec S4).
- `msk_report.tsv`: `row column match expected why`; `row` is an oracle row, `column` one of `note annotation position oncokb_sv_type`, `match` is `exact`, `contains` or `endswith`. `oracle_event(row)` in `tests/support.py` builds an `Event` from `oracle.tsv` and the hg19 fixture table, with `known_fusion` from the fallback list.

- [ ] **Step 1: Write the rows and the failing tests**

`msk_report.tsv`:
```
4	note	exact	Note: The EML4 - ALK fusion involves EML4 exons 1 - 5 and ALK exons 20 - 29. The fusion is predicted to be in frame and includes the kinase domain of ALK.	oracle; S4 kinase bug must not be ported
4	annotation	exact	EML4 (NM_019063) - ALK (NM_004304) fusion: c.667+1302:EML4_c.3173-644:ALKinv	oracle
4	position	exact	EML4 exon 5 to ALK exon 20	oracle
4	oncokb_sv_type	exact	FUSION	oracle
6	note	exact	Note: The BCR - ABL1 fusion involves BCR exons 1 - 13 and ABL1 exons 3 - 11. The fusion is predicted to be in frame and includes the kinase domain of ABL1.	oracle
6	annotation	exact	BCR (NM_004327) - ABL1 (NM_005157) fusion: t(9;22)(q34.12;q11.23)(chr9:g.133729722::chr22:g.23632014)	oracle; Review Focus 5
6	position	exact	BCR exon 13 to ABL1 exon 3	oracle
79	note	exact	Note: The EGFR rearrangement is a vIII alteration.	oracle; S6
79	annotation	exact	EGFR (NM_005228) rearrangement: c.88+47015_c.889+811del	oracle
79	position	exact	exons 2 - 7	oracle
79	oncokb_sv_type	exact	vIII	oracle
8	note	exact	Note: The IDH2 rearrangement is a deletion of exons 8 - 11. One of the breakpoints is within exon 8. Functional significance is undetermined.	oracle
8	annotation	exact	IDH2 (NM_002168) rearrangement: c.1012:IDH2_chr15:g.90523585del	oracle
8	oncokb_sv_type	exact		oracle (None in sv_annotator)
18	note	exact	Note: The ETV1 rearrangement is a deletion of exons 5 - 12. Functional significance is undetermined.	oracle
18	annotation	exact	ETV1 (NM_001163147) rearrangement: c.181+548:ETV1_chr7:g.6669540del	oracle
36	note	contains	nominated for further analysis using the Archer targeted RNAseq assay	hotspot kinase rearrangement
28	note	endswith	The structural variant involves the ERG non-canonical transcript (NM_004449).	ERG non-canonical
```
`tests/test_msk_report.py`:
```python
COLS = ['note', 'annotation', 'position', 'oncokb_sv_type']

@pytest.mark.parametrize('r', case_rows('msk_report'))
def test_msk_report_cases(r):
    got = MskReport.report(oracle_event(r.row), MSK)[COLS.index(r.column)]
    assert {'exact': got == r.expected, 'contains': r.expected in got, 'endswith': got.endswith(r.expected)}[r.match]

def test_gating_returns_empty():
    ev = oracle_event('8')
    ev.bkp1.gene = ev.bkp2.gene = 'NOT_A_GENE'
    assert MskReport.report(ev, MSK) == ('', '', '', '')
```

- [ ] **Step 2: Run** — Run: `python -m pytest tests/test_msk_report.py -q` — Expected: `ModuleNotFoundError: MskReport`.
- [ ] **Step 3: Port the rules into `MskReport.py`.**
- [ ] **Step 4: Run** — Expected: PASS. If row 4's note lacks "includes the kinase domain of ALK", the S4 bug was ported.
- [ ] **Step 5: Commit** — `feat: port sv_annotator wording as the MSK profile`

### Task 5: OncoKB, live with fallback

**Files:**
- Create: `iAnnotateSV/OncoKB.py`, `tests/fixtures/oncokb/structural_variants_response.json`, `tests/test_oncokb.py`

**Interfaces:**
- Produces: `OncoKB.annotate(queries: list[tuple[str, str, str, bool]], token: str | None, url: str = OncoKB.DEFAULT_URL, timeout: float = 30) -> dict[tuple[str, str, str, bool], OncoKB.Result]`. A query is `(geneA, geneB, svtype, functional_fusion)`; `functional_fusion` is true when the `fusion` text starts with `Protein Fusion` or `Transcript Fusion`. `Result` is a NamedTuple `known_fusion: bool, oncogenic: str, highest_level: str`. One batched POST per 100 queries. No token, a network error, a timeout or a non-200 reply → `{}` and one `logging.warning` that does not contain the token.
- Before writing code, read OncoKB's API docs for the structural-variant annotation endpoint (`/api/v1/annotate/structuralVariants`, batch POST): confirm the request fields, how the token is sent, and which response field says the exact fusion is curated (`known_fusion`). Save one real response for EML4–ALK and a non-curated pair as the fixture (gene names only, no patient data).
- Fills `oncokb_known_fusion`, `oncokb_oncogenic`, `oncokb_highest_level`, `oncokb_source` (`live`, `fallback-2019-01`, or empty with `--profile none` and no token). The MSK wording's `known_fusion` = the live `known_fusion` when present, else membership of `"{A}:{B}"` in `profile.fallback_fusions`; sv_annotator's override in `override_fusion` then applies.

- [ ] **Step 1: Write the failing tests** (these patch `urllib.request.urlopen`, the network boundary):

```python
def test_live_in_batches_of_100(monkeypatch):
    calls = serve(monkeypatch, FIXTURE)
    queries = [('EML4', 'ALK', 'INVERSION', True)] + [('A', f'B{i}', 'DELETION', False) for i in range(249)]
    r = OncoKB.annotate(queries, token='t')
    assert r[('EML4', 'ALK', 'INVERSION', True)].known_fusion is True and calls() == 3

@pytest.mark.parametrize('failure', ['no_token', 'http_503', 'timeout'])
def test_failure_gives_empty_result_and_hides_token(failure, monkeypatch, caplog):
    token = None if failure == 'no_token' else 'secret-token'
    make_failure(monkeypatch, failure)        # no_token: urlopen fails the test if called
    assert OncoKB.annotate([('EML4', 'ALK', 'INVERSION', True)], token=token) == {}
    assert len(caplog.records) == (0 if failure == 'no_token' else 1) and 'secret-token' not in caplog.text
```

- [ ] **Step 2: Run** — Expected: `ModuleNotFoundError: OncoKB`.
- [ ] **Step 3: Implement `OncoKB.py`.**
- [ ] **Step 4: Run** — Expected: PASS.
- [ ] **Step 5: Commit** — `feat: live OncoKB structural-variant lookup with fallback`

### Task 6: Wire into the run, oracle check, goldens

**Files:**
- Create: `iAnnotateSV/OutputColumns.py`, `tests/test_merge_cli.py`, `tests/test_sv_annotator_oracle.py`, `tests/fixtures/edge_svs.txt`, `tests/fixtures/sv_annotator/known_differences.tsv`
- Modify: `iAnnotateSV/iAnnotateSV.py` (`main`: `--profile`, `--oncokb-token`, `--oncokb-url`; `processSV`: fact and profile columns), `iAnnotateSV/AddExternalAnnotations.py` (column placement), `scripts/regen_golden.sh` (unsets `ONCOKB_TOKEN`), `tests/support.py` (`COLUMNS_1_3`)
- Regenerate: the four goldens (they gain the appended columns)

**Interfaces:**
- Consumes: Tasks 2–5; `processSV` from plan 1.
- Produces: `OutputColumns.FACT` and `OutputColumns.PROFILE` (the lists in Global Constraints). Per row, facts from the site's chosen transcript (`SiteFacts`, `Cytoband`), one `OncoKB.annotate` call per run over the unique queries, then `MskReport.report` when the profile is on. Rows with a `-` site or an error flag get empty fact and profile columns. With `--profile msk` and no `-c`, log once: the MSK columns use auto-selected transcripts; pass `-c iAnnotateSV/data/profiles/msk/canonical_transcripts.tsv` to match sv_annotator.
- `AddExternalAnnotations` writes its ten columns before every column named in `OutputColumns.FACT + OutputColumns.PROFILE`, so `_Annotated.txt` is the 1.3.0 columns, then the external columns, then the new ones.
- `COLUMNS_1_3` in `tests/support.py`: the 1.3.0 column names of both files, with and without `-c`, as listed in `.agents/rules/output-contract.md`.
- `known_differences.tsv` columns `row column class detail`; `class` ∈ `S1_TRANSCRIPT` (iAnnotateSV's transcript ≠ sv_annotator's, e.g. oracle row 45, CDKN2A), `TX_MODEL` (hg19 table model ≠ VEP's transcript version), `VEP_SHIFT` (VEP moved a deletion 3′), `FIXED:Dn` (a plan 1 defect fix changed the site), `NO_STRANDS` (oracle row with `strands == none`).

- [ ] **Step 1: Write the failing tests**:

```python
@pytest.mark.parametrize('profile', ['msk', 'none'])
def test_output_columns(profile, tmp_path):
    run_cli(f'-r hg19 -i {TEST_DATA} -c {CV6} -ofp t -o {tmp_path} --profile {profile}')
    new = oc.FACT + (oc.PROFILE if profile == 'msk' else [])
    for kind, f in [('functional', 't_functional.txt'), ('annotated', 't_Annotated.txt')]:
        assert list(read_tsv(tmp_path / f).columns) == COLUMNS_1_3[kind] + new

def test_error_rows_and_gating(tmp_path):
    run_cli(f'-r hg19 -i {EDGE_SVS} -ofp t -o {tmp_path}')     # MT row, non-panel pair, IGR + exon row
    out = read_tsv(tmp_path / 't_Annotated.txt')
    assert (out.loc[out.chr1 == 'MT', oc.FACT + oc.PROFILE] == '').all().all()
    non_panel = out.gene1 == 'NOT_PANEL_A'
    assert (out.loc[non_panel, 'Note'] == '').all() and (out.loc[non_panel, 'cdna1'] != '').all()

def test_oracle_differences_are_all_listed(tmp_path):
    got = run_oracle(tmp_path)        # oracle rows with strands != none; hg19 slices; -c MSK canonical list; no token
    mismatches = compare(got, ORACLE, columns=['note', 'position', 'annotation'])   # Note compared without 'Note: '
    assert mismatches == known_differences()
```

`EDGE_SVS` covers Review Focus 1–3 (`NOT_PANEL_A` stands for a real non-panel gene chosen when the fixture is written).

- [ ] **Step 2: Run** — Run: `python -m pytest tests/test_merge_cli.py tests/test_sv_annotator_oracle.py -q` — Expected: FAIL (no new columns).
- [ ] **Step 3: Implement the wiring.** Run the oracle test and classify every mismatch into `known_differences.tsv` (a mismatch that fits no class is a bug: fix it).
- [ ] **Step 4: Regenerate goldens and check that only columns were added** — Run: `bash scripts/regen_golden.sh && for g in tests/fixtures/golden/*.tsv; do python scripts/golden_diff.py <(git show HEAD:$g) $g; done` — Expected: only "added column" lines, for the new columns; no changed cell and no added or removed row.
- [ ] **Step 5: Run** — Run: `python -m pytest tests -q` — Expected: all pass.
- [ ] **Step 6: Commit** — `feat: write facts and MSK profile columns`; the message gives the count per difference class and pastes the `golden_diff.py` output.

### Task 6b: Remove plotting (`-p`)

Decision: `.agents/memory/decisions/2026-12-21-plotting-removed-in-1-5-0.md`. No output column changes; no golden moves.

**Files:**
- Delete: `iAnnotateSV/VisualizeSV.py`
- Modify: `iAnnotateSV/iAnnotateSV.py` (drop the `VisualizeSV` import, `plotSV` and its call; `-p/--plotSV` stays only to stop the run), `pyproject.toml`, `poetry.lock`, `requirements.txt`, `requirements-dev.txt`, `setup.py` (drop biopython, reportlab and Pillow), `.github/workflows/ci.yml` (drop the FreeType step and the `-std=gnu17` CFLAGS, which exist only for building reportlab on 3.12), `README.rst`, `docs/iAnnotateSV.rst`, `docs/README.md` (the requirements list, the `-p` usage line, the `VisualizeSV` section), `AGENTS.md` (layout line), `.agents/rules/architecture.md` (step 8 and the plots row), `CHANGES.rst` (under `## Unreleased`)
- Test: `tests/test_cli.py::test_rna_cli` gains one `-p` run (no new test function)

- [ ] **Step 1: Write the failing assertion.** In `test_rna_cli`: `with pytest.raises(SystemExit, match='-p/--plotSV was removed in 1.5.0'): run_cli(f"-r hg38 -rf {MINI_TABLE} -i {RNA_V1} -ofp p -o {tmp_path} -p")`.
- [ ] **Step 2: Run** — Run: `python -m pytest tests/test_cli.py -q` — Expected: FAIL (no `SystemExit`).
- [ ] **Step 3: Remove plotting** as listed. `main` checks `-p` right after parsing, before any file is read, and stops with `sys.exit("-p/--plotSV was removed in 1.5.0; see CHANGES.rst")`.
- [ ] **Step 4: Run** — Run: `python -m pytest tests -q --junitxml=/tmp/r.xml && python scripts/test_budget.py --junit /tmp/r.xml && poetry build && unzip -p dist/*.whl '*/METADATA' | grep -ciE '^Requires-Dist: (pillow|reportlab|biopython)'` — Expected: all pass; the budget passes; the count is 0. Lower `MAX_DUPLICATE_LINES` to the new measured count if it fell (the cap follows the baseline down).
- [ ] **Step 5: Commit** — `feat!: remove plotting (-p) and its dependencies`.

### Task 7: hg38 and release 1.5.0

**Files:**
- Create: `iAnnotateSV/data/cytoband/cytoband_hg38.tsv` (from UCSC hg38 `cytoBand.txt`, converted to 1-based `chrom start end arm band`), `tests/fixtures/hg38_refseq_eml4_alk.sv.table.txt` (NM_019063 and NM_004304 rows of `hg38.sv.table.txt`), `tests/test_hg38_facts.py`
- Modify: `tests/cases/cytoband.tsv`, `pyproject.toml` (version `1.5.0`; `include` covers `iAnnotateSV/data/profiles/**` and `iAnnotateSV/data/cytoband/*`), `iAnnotateSV/__init__.py`, `iAnnotateSV/data/README.md`, `docs/README.md` (profiles, fact columns, OncoKB token, sv_annotator credit and licence), `CHANGES.rst`

- [ ] **Step 1: Write the row and the failing test.** `cytoband.tsv`: `hg38	2	29223528	prefix	p23	hg38 ALK`. `tests/test_hg38_facts.py`:

```python
def test_hg38_msk(tmp_path):
    tx = hg38_tx('NM_004304')
    r = kinase_rows_for(['ALK'])[0]
    ends = [sf.genomic_from_cds(tx, r.cds_from), sf.genomic_from_cds(tx, r.cds_to)]
    assert all(29_100_000 < e < 29_300_000 and in_coding_exon(tx, e) for e in ends)
    run_cli(f'-r hg38 -rf {HG38_EML4_ALK} -i {RNA_V1} -ofp t -o {tmp_path} --rna')
    assert 'includes the kinase domain of ALK' in read_tsv(tmp_path / 't_Annotated.txt').loc[0, 'Note']
```

(`HG38_EML4_ALK`, `hg38_tx` and `in_coding_exon` go in `tests/support.py`.)

- [ ] **Step 2: Run** — Expected: FAIL, no hg38 cytoband file.
- [ ] **Step 3: Add the hg38 cytoband file and the version bump; update the READMEs and CHANGES** (list S1–S6 and the new columns; hg38 repeat, DGV and kinase-domain columns stay empty until roadmap Task L4).
- [ ] **Step 4: Prune** — delete any test that a case row, the oracle or a golden now covers. Run: `python -m pytest tests -q --junitxml=/tmp/r.xml && python scripts/test_budget.py --junit /tmp/r.xml` — Expected: all pass; at most 31 test functions; exit 0.
- [ ] **Step 5: Check the package** — Run: `poetry build && python scripts/check_data.py dist dist/* && unzip -l dist/*.whl | grep -cE 'data/(profiles/msk|cytoband)/'` — Expected: check passes (every file under 90 MB); the count equals the number of files under `iAnnotateSV/data/profiles/msk/` and `iAnnotateSV/data/cytoband/`.
- [ ] **Step 6: Commit and open the PR to `develop`** — `release: 1.5.0`.

After merge: `release/1.5.0` → `master`; the owner pushes the tag `1.5.0`, and the release workflow publishes the wheel and the image.
