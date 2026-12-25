# 1.6.1 interval index: implementation plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** make every per-breakpoint lookup and the output table cost the same at any table size and input size, with
every output byte unchanged, and ship it as 1.6.1.

**Architecture:** one new module, `iAnnotateSV/IntervalIndex.py`, holds a sorted per-chromosome index of a table's
intervals, built once per run. The transcript, repeat, DGV and UniProt lookups ask it for row numbers in table order;
the COSMIC files are read once per run; `processSV` collects its rows and builds the table once. The old scans are
deleted. pandas stays.

**Tech Stack:** Python 3.10-3.12, numpy 2.1.0 and pandas 2.2.2 (both pinned now; nothing new).

**Spec:** `docs/superpowers/specs/2026-12-24-speed-index-design.md` (the "spec"). Read its sections 4 to 7 before any
task.

## Global Constraints

- Branch `feature/speed-index` off `develop` once the spec's pull request has merged; one pull request into `develop`.
  The version is set later on `release/1.6.1` (`.agents/rules/git-flow.md`), not here.
- No new runtime dependency, no engine option, no cache on disk. The old scan code is deleted, not kept as a fallback
  (spec section 5).
- Output is byte-for-byte identical to 1.6.0 for every input, with and without `-c`, `-a`, `-d`, `--profile` and
  `--rna`: `_functional.txt`, `_Annotated.txt` and `_Annotated.json` compare equal with `cmp`; `.xlsx` files hold the
  same cell values. Every golden is unchanged (`scripts/regen_golden.sh` leaves `git status` clean).
- Order (spec goal 3): one output row per input row, in input order; a cell listing several hits lists them in file
  order; among tied candidates the first in table order wins. Every index method returns row numbers in ascending
  table order.
- The index converts no coordinate. The transcript index is built from `geneStart`/`geneEnd` after
  `helper.ToOneBased` and `helper.ExtendPromoterRegion(refDF, args.distance)`.
- Where code loops, branches or tests truth on row numbers, they are Python `int`s in a `list` (`.tolist()`), as today:
  `isinstance(x, int)` rejects `numpy.int64` (AGENTS.md), and an array has no single truth value.
- D13 stays: the repeat reader still skips the file's first line (the fix is 1.6.2).
- Every verbose log line fires in the same cases as in 1.6.0, with the same text.
- Performance budget, measured on one machine, one run at a time (spec goal 4): start-up (1 SV) no slower than 1.6.0
  (4.1 s auto, 4.9 s with `-c` cv6 when measured on 2026-12-24); peak memory at most 1.6.0's plus 25%; at least 10×
  faster at 1k and 10k SVs, auto and cv6; time per SV at 100k at most 1.5× the time per SV at 1k.
- Tests: rows in tables where they fit; at most 40 test functions (33 now; this plan adds 4); no name matching
  `(?i)(v\d|task|round|review|plan)`; the fast suite stays under 60 s (`scripts/test_budget.py`).
- Data: never `git lfs pull` (LFS bandwidth is nearly spent until 2027-01-01). This checkout's `iAnnotateSV/data`
  holds the full files; an old-code tree gets them with `IANNOTATESV_DATA_DIR`.
- Commits: stage files by name; never `git add -A`, `commit -a`, `--no-verify` or a hand edit under
  `tests/fixtures/golden/`. Commands below assume `export PATH="$PWD/.venv/bin:$PATH"` from the repo root.

## Review Focus

1. A breakpoint on an interval's first or last base, one base outside it, or on the longest interval of a chromosome:
   a hit or no hit exactly as the closed-interval scan decides. Test: `test_index_matches_scan` probes (Task 1).
2. A chromosome the table lacks (`MT`, an unplaced contig, a `chr`-prefixed name): an empty result, a `-` row or empty
   repeat and DGV cells, and the same log line as 1.6.0. Tests: Task 1 (absent chromosome), Task 3 (the edge rows),
   Task 4 (the log line).
3. Overlapping hits whose start order differs from their file order (repeats, DGV, a census gene listed twice): the
   cell lists them in file order. Tests: Tasks 4 and 5.
4. Duplicates and ties: the same SV twice, a bad row between good ones, two transcripts with the same coordinates,
   a transcript name on two chromosomes (kinase domains): input order kept, the first transcript in table order, the
   row on the breakpoint's chromosome. Tests: Tasks 2, 3 and 6.
5. An SV file with a header and no rows: 1.6.0 exits 0 and writes `_functional.txt` and `_Annotated.txt` as the same
   single header line (26 columns; the external step stops before adding its ten). Test: Task 3.

---

### Task 1: `IntervalIndex`

**Files:**
- Create: `iAnnotateSV/IntervalIndex.py`, `tests/test_index.py`
- Modify: `docs/reference/api.md` (`::: IntervalIndex` after `::: helper`), `AGENTS.md` (Layout: add
  `IntervalIndex.py` (sorted interval lookups) after `helper.py`)

**Interfaces:**
- Produces, in `iAnnotateSV/IntervalIndex.py`:
  - `class IntervalIndex`, `IntervalIndex(chroms, starts, ends)`: three aligned array-likes, one entry per table row;
    row `i` is position `i`. Starts and ends are stored as `int64`.
  - `IntervalIndex.from_table(table, chrom, start, end) -> IntervalIndex` (classmethod): from three columns of a
    DataFrame; raises `ValueError` naming the problem when `table.index` is not 0..n-1.
  - `rows(chrom) -> numpy.ndarray`: every row on `chrom`, ascending.
  - `containing(chrom, pos) -> numpy.ndarray`: rows with `start <= pos <= end`, ascending.
  - `within(chrom, lo, hi) -> numpy.ndarray`: rows with `lo <= start` and `end <= hi`, ascending.
  - `__eq__`: same chromosomes, starts and ends in the same row order (used by `test_dgv_formats_agree`).
  - A chromosome the table lacks gives an empty integer array from all three lookups.

- [ ] **Step 1: Write the failing test** in `tests/test_index.py`

```python
import numpy as np
import pandas as pd
import pytest

from support import SLICES
from IntervalIndex import IntervalIndex

TABLES = [  # (file under the hg19 slices, chromosome column, start column, end column, read_csv options)
    ("references/hg19.sv.table.txt", "chrom", "txStart", "txEnd", {}),
    ("repeat_region/hg19_repeatRegion.tsv", 0, 1, 2, {"header": None}),
    ("database_of_genomic_variants/hg19_DGv_Annotation.tsv", "chrom", "chromStart", "chromEnd", {}),
    ("UcscUniprotdomainInfo/hg19.uniprot.spAnnot.table.txt", "#chrom", "chromStart", "chromEnd", {}),
]


@pytest.mark.parametrize("path, chrom, start, end, options", TABLES)
def test_index_matches_scan(path, chrom, start, end, options):
    """Review Focus 1-2: the index returns the rows a full scan finds, in table order, for random positions, both ends
    of every 50th row and of the longest row, one base past each end, and a chromosome the table lacks."""
    table = pd.read_csv(SLICES / path, sep="\t", **options)
    index = IntervalIndex.from_table(table, chrom, start, end)
    chroms, starts, ends = (table[c].to_numpy() for c in (chrom, start, end))
    rng = np.random.default_rng(7)
    probes = list(zip(chroms, rng.integers(starts.min() - 10, ends.max() + 10, len(table)).tolist()))
    for i in list(range(0, len(table), 50)) + [int(np.argmax(ends - starts))]:
        probes += [(chroms[i], int(p)) for p in (starts[i] - 1, starts[i], ends[i], ends[i] + 1)]
    for c, p in probes + [("chrNone", 100), ("None", 100)]:
        on = chroms == c
        assert index.containing(c, p).tolist() == np.flatnonzero(on & (starts <= p) & (ends >= p)).tolist()
        assert index.within(c, p - 5000, p + 5000).tolist() == np.flatnonzero(
            on & (starts >= p - 5000) & (ends <= p + 5000)).tolist()
        assert index.rows(c).tolist() == np.flatnonzero(on).tolist()
    with pytest.raises(ValueError):
        IntervalIndex.from_table(table.iloc[1:], chrom, start, end)
```

- [ ] **Step 2: Run it and see it fail**

Run: `python -m pytest tests/test_index.py -q`
Expected: FAIL, `ModuleNotFoundError: No module named 'IntervalIndex'`.

- [ ] **Step 3: Implement `IntervalIndex` in `iAnnotateSV/IntervalIndex.py`**

Group rows by chromosome in one hashing pass (`pandas.factorize` or a dict), never a sort of the chromosome strings:
the repeat table has 5.3 million rows and start-up may not get slower. Per chromosome keep the row numbers in a
stable sort by start (`kind="stable"`), their starts and ends in that order, and the longest interval. `containing`:
`searchsorted` for starts in `[pos - longest, pos]`, keep `end >= pos`, sort the row numbers. `within`: starts in
`[lo, hi]`, keep `end <= hi`, sort. A module docstring and method docstrings (the API page renders them).

- [ ] **Step 4: Run the tests, then the docs gate**

Run: `python -m pytest tests/test_index.py -q && ruff check . && .venv-docs/bin/zensical build --strict`
Expected: `4 passed`, ruff clean, the build ends with no warning.

- [ ] **Step 5: Commit**

```bash
git add iAnnotateSV/IntervalIndex.py tests/test_index.py docs/reference/api.md AGENTS.md
git commit -m "feat: IntervalIndex, a sorted per-chromosome index of a table's intervals"
```

### Task 2: Transcripts through the index

**Files:**
- Modify: `iAnnotateSV/AnnotateEachBreakpoint.py`, `iAnnotateSV/iAnnotateSV.py`, `tests/support.py`,
  `tests/test_sites.py`, `.agents/rules/architecture.md` (steps 1 to 3: where the index is built and the new
  signatures)

**Interfaces:**
- Consumes: `IntervalIndex.from_table`, `IntervalIndex.containing`, `IntervalIndex.rows` (Task 1).
- Produces:
  - `AnnotateEachBreakpoint(chromosome, position, strand, df, txIndex, autoSelect, rnaJunction=False)`: `txIndex` is
    `IntervalIndex.from_table(df, 'chrom', 'geneStart', 'geneEnd')`; the return value is unchanged.
  - `annotateBreakpoint(chrom, pos, readStrand, refDF, txIndex, args, ctDict, bkpTx)` and
    `processSV(svDF, refDF, txIndex, args, profile)` in `iAnnotateSV.py`; `main` builds `txIndex` right after
    `ExtendPromoterRegion`.
  - `tests/support.annotate(ref, chrom, pos, auto=True, strand=0, **kw)` keeps its signature and builds the index
    from `ref` the same way `main` does.

- [ ] **Step 1: Write the test** in `tests/test_sites.py` (add `import pandas as pd` to its imports)

```python
def test_tied_transcripts_keep_table_order(ref_mini):
    """Review Focus 4: two transcripts with the same coordinates; the one first in table order is chosen."""
    alk = ref_mini[ref_mini["name2"] == "ALK"]
    twin = alk.assign(**{"#name": "TWIN"})
    for table, first in ((pd.concat([ref_mini, twin], ignore_index=True), alk["#name"].iloc[0]),
                         (pd.concat([twin, ref_mini], ignore_index=True), "TWIN")):
        assert annotate(table, "2", 29223529)[1] == first
```

(`2:29223529` is inside ALK; `tests/cases/sites.tsv` uses it.)

- [ ] **Step 2: Run it on the old scan**

Run: `python -m pytest tests/test_sites.py -q`
Expected: PASS: the test pins behaviour the index must keep.

- [ ] **Step 3: Use the index in `AnnotateEachBreakpoint`, and change `support.annotate` in the same step**

`support.annotate` passes `IntervalIndex.from_table(ref, "chrom", "geneStart", "geneEnd")` as the fifth argument.
(Changing it alone would not fail cleanly: the old function would take the index as `autoSelect`.) Candidates are `txIndex.containing(chromosome, position).tolist()`; the intergenic branch takes
`txIndex.rows(chromosome).tolist()` in place of `idxList` (same `IntergenicError` when it is empty, same
`_nearest_transcript(df.loc[...], position)`). The per-candidate zone code is unchanged. Thread `txIndex` through
`annotateBreakpoint` and `processSV`; `main` builds it with `IntervalIndex.from_table(NewRefDF, 'chrom', 'geneStart',
'geneEnd')`.

- [ ] **Step 4: Run the fast suite and the full goldens**

Run: `python -m pytest tests -q -m "not full" && IANNOTATESV_TEST_DATA=full python -m pytest tests/test_golden.py -q`
Expected: all pass, nothing failed.

- [ ] **Step 5: Commit**

```bash
git add iAnnotateSV/AnnotateEachBreakpoint.py iAnnotateSV/iAnnotateSV.py tests/support.py tests/test_sites.py .agents/rules/architecture.md
git commit -m "perf: find a breakpoint's transcripts through IntervalIndex"
```

### Task 3: Build the output table once

**Files:**
- Modify: `iAnnotateSV/iAnnotateSV.py` (`processSV`), `tests/test_merge_cli.py` (`test_error_rows_and_gating`)

**Interfaces:**
- Consumes: `processSV(svDF, refDF, txIndex, args, profile)` (Task 2).
- Produces: `processSV` returns the same table as 1.6.0: the 13 columns in today's order, `object` dtype, indexed by
  `svDF.index`.

- [ ] **Step 1: Add the order and empty-input checks** at the end of `test_error_rows_and_gating`, after its `caplog`
  counts (the second run logs its own messages), and name them in its docstring (Review Focus 2, 4 and 5)

```python
    given = read_tsv(EDGE_SVS)
    assert out[["chr1", "pos1", "chr2", "pos2"]].equals(given[["chr1", "pos1", "chr2", "pos2"]])
    empty = tmp_path / "empty.txt"
    empty.write_text("\t".join(["chr1", "pos1", "str1", "chr2", "pos2", "str2"]) + "\n")
    with pytest.raises(SystemExit) as stop:
        run_cli(f"-r hg19 -i {empty} -ofp e -o {tmp_path}")
    assert stop.value.code is None
    header = "\t".join(COLUMNS_1_3["functional", False] + oc.FACT + oc.PROFILE) + "\n"
    assert (tmp_path / "e_functional.txt").read_text() == (tmp_path / "e_Annotated.txt").read_text() == header
```

(`edge_svs.txt` already holds the cases: `MT` first, an unplaced contig between good rows, the same SV twice.)

- [ ] **Step 2: Run it on the current code**

Run: `python -m pytest tests/test_merge_cli.py -q`
Expected: PASS: it pins 1.6.0's behaviour before the table changes (checked by hand on 2026-12-25: a header-only
input exits 0 with both files holding the one 26-column header line).

- [ ] **Step 3: Collect the rows and build the table once**

`processSV` appends one list per SV and returns `pd.DataFrame(rows, index=svDF.index, columns=[...the 13 names...],
dtype=object)` before `kda.run` and `afp.run`, in place of `annDF.loc[count, [...]] = ...`. `dtype=object` keeps
Python `int`s and `str`s as 1.6.0 did (checked 2026-12-25 on pandas 2.2.2: same dtypes, same `to_csv` bytes).

- [ ] **Step 4: Run the fast suite and the full goldens**

Run: `python -m pytest tests -q -m "not full" && IANNOTATESV_TEST_DATA=full python -m pytest tests/test_golden.py -q`
Expected: all pass.

- [ ] **Step 5: Commit**

```bash
git add iAnnotateSV/iAnnotateSV.py tests/test_merge_cli.py
git commit -m "perf: build processSV's table once instead of one row at a time"
```

### Task 4: Repeats and DGV through the index

**Files:**
- Modify: `iAnnotateSV/AnnotateForRepeatRegion.py`, `iAnnotateSV/AnnotateForDGv.py`,
  `iAnnotateSV/AddExternalAnnotations.py`, `tests/test_dgv.py`
- Create: `tests/test_external.py`

**Interfaces:**
- Consumes: `IntervalIndex` and its `containing` and `rows` (Task 1).
- Produces:
  - `ReadRepeatFile(filename, verbose) -> (IntervalIndex, labels)`: chromosomes without `chr` (`helper.StripChr`),
    the file's start and end values; `labels[i]` is row `i`'s text, `'-'.join` of every field after the end column,
    exactly as 1.6.0 built it. The first line is still skipped (D13). A missing file gives an empty index.
  - `AnnotateRepeatRegion(verbose, count, sv, repeats) -> (list[str], list[str])`, `repeats` being
    `ReadRepeatFile`'s result.
  - `ReadDGvFile(filename, verbose) -> (IntervalIndex, labels)`: `labels[i]` is `name + '-' + varType`; columns found
    by `DgvColumnPositions` as now; blank lines skipped as now.
  - `AnnotateDGv(verbose, count, sv, dgv) -> (list[str], list[str])`.
- `AddExternalAnnotations.main`: its `else` branch is deleted. It cannot run (`-v` is `store_true` with
  `default=True`) and names an undefined `ccE`; the calls change in one place.

- [ ] **Step 1: Write the test** in `tests/test_external.py`

```python
import logging

import pandas as pd

import AnnotateForDGv as afd
import AnnotateForRepeatRegion as afr


def _sv(chr1, pos1, chr2, pos2):
    return pd.Series({"chr1": chr1, "pos1": pos1, "chr2": chr2, "pos2": pos2})


def test_external_lookups_keep_file_order(tmp_path, caplog):
    """Review Focus 2, 3 and 5: hits listed in file order even when their starts are not; the first repeat line
    skipped (D13, kept in 1.6.1); every field after the end column in the repeat label; chr prefixes ignored; the
    missing-chromosome log line."""
    rows = ["chr1\t140\t160\tSKIPPED\t1\t+\tz", "chr1\t100\t200\tAluY\t2626\t-\textra",
            "1\t50\t160\tL2a\t1422\t+\tmore", "chr2\t5\t9\tMIR\t300\t+\tx"]
    (tmp_path / "rr.tsv").write_text("\n".join(rows) + "\n")
    repeats = afr.ReadRepeatFile(str(tmp_path / "rr.tsv"), True)
    assert afr.AnnotateRepeatRegion(True, 0, _sv("1", 150, "chr2", 9), repeats) == (
        ["AluY-2626---extra", "L2a-1422-+-more"], ["MIR-300-+-x"])
    with caplog.at_level(logging.INFO):
        assert afr.AnnotateRepeatRegion(True, 0, _sv("1", 145, "3", 1), repeats) == (
            ["AluY-2626---extra", "L2a-1422-+-more"], [])
    assert "Chromosome 3 is not there in the repeat dictionary" in caplog.text
    dgv = ["chrom\tchromStart\tchromEnd\tname\tvarType", "1\t100\t300\tA\tGain", "1\t150\t160\tB\tLoss",
           "1\t90\t400\tC\tGain"]
    (tmp_path / "dgv.tsv").write_text("\n".join(dgv) + "\n")
    hits = afd.AnnotateDGv(False, 0, _sv("chr1", 155, "1", 400), afd.ReadDGvFile(str(tmp_path / "dgv.tsv"), False))
    assert hits == (["A-Gain", "B-Loss", "C-Gain"], ["C-Gain"])
```

- [ ] **Step 2: Run it on the current code**

Run: `python -m pytest tests/test_external.py tests/test_dgv.py -q`
Expected: PASS: the test pins 1.6.0's behaviour (the old readers return dicts, which the old functions accept).

- [ ] **Step 3: Read into an index; look up through it**

Repeat reader: pandas' C reader (`pd.read_csv`, `sep="\t"`, `header=None`, `skiprows=1`, `na_filter=False`), the
start and end columns as `int64` and every other column as `category`, so a label costs codes, not strings, and is
formatted only on a hit. That keeps start-up and memory within the budget (1.6.0 read the hg19 file in 2.9 s; the C
reader with dtypes took 2.0 s on 2026-12-24). *Ruling recorded here:* a repeat file whose lines have different numbers
of fields now stops the run with pandas' error, where 1.6.0 read it; the shipped files have six fields on every line
(checked 2026-12-25). DGV keeps its line reader (202,431 lines) and builds the index from its lists. Both
`Annotate…` functions log the missing-chromosome line when `rows(chrom)` is empty, as they do now when the chromosome
is not a dict key. `test_dgv_formats_agree` keeps `full == small` (tuples compare through `IntervalIndex.__eq__` and
the label lists).

- [ ] **Step 4: Run the fast suite, the full goldens, and time the repeat read**

Run: `python -m pytest tests -q -m "not full" && IANNOTATESV_TEST_DATA=full python -m pytest tests/test_golden.py -q`
Then: `python -c "import sys,time; sys.path.insert(0,'iAnnotateSV'); import AnnotateForRepeatRegion as a; t=time.time(); a.ReadRepeatFile('iAnnotateSV/data/repeat_region/hg19_repeatRegion.tsv', False); print(round(time.time()-t,1))"`
Expected: all pass; the read prints at most `2.9`.

- [ ] **Step 5: Commit**

```bash
git add iAnnotateSV/AnnotateForRepeatRegion.py iAnnotateSV/AnnotateForDGv.py iAnnotateSV/AddExternalAnnotations.py tests/test_external.py tests/test_dgv.py
git commit -m "perf: repeat and DGV lookups through IntervalIndex; drop the unreachable non-verbose branch"
```

### Task 5: COSMIC files read once

**Files:**
- Modify: `iAnnotateSV/AnnotateForCosmic.py`, `iAnnotateSV/AddExternalAnnotations.py`, `tests/test_external.py`

**Interfaces:**
- Produces:
  - `ReadCosmicCensusFile(filename) -> dict[str, list[tuple[int, list[str]]]]`: gene (field 0, as text) to
    (line number, fields) in file order; the header line skipped as now.
  - `AnnotateFromCosmicCensusFile(census, verbose, count, sv) -> list[str]`: the same entries in the same order as
    1.6.0: file order, and a line whose gene is both `gene1` and `gene2` gives its `site1:` entry, then its `site2:`
    entry. Fields 4, 7, 9, 12 and 13 are sliced on a hit, as now.
  - `ReadCosmicFusionCountsFile(filename) -> dict[str, tuple[int, object]]`: each `Gene1-Gene2` and `Gene2-Gene1`
    string to (row number, raw `Counts`) of the first row that forms it; read with the same `pd.read_csv` arguments as
    now.
  - `AnnotateFromCosmicFusionCountsFile(counts, verbose, count, sv) -> int | None`: of the SV's two strings
    (`gene1-gene2`, `gene2-gene1`), the one whose first row comes first; `int(Counts)` of that row, or `None`.
- `AddExternalAnnotations.main` reads both files once, before its loop.

- [ ] **Step 1: Add COSMIC assertions** to `test_external_lookups_keep_file_order` (`import AnnotateForCosmic as afc`
  at the top; docstring: a census gene listed twice, both genes the same, gene names that contain `-`)

```python
    census = ["Gene\tf1\tf2\tf3\tf4\tf5\tf6\tf7\tf8\tf9\tf10\tf11\tf12\tf13",
              "GENEA\t\t\t\t5q\t\t\tAML\t\t\t\t\tT\tGENEB",
              "GENEB\t\t\t\t7p\t\t\tALL\t\tX\t\t\tL\tGENEA",
              "GENEA\t\t\t\t5q\t\t\tMDS\t\t\t\t\tT\t"]
    (tmp_path / "cc.tsv").write_text("\n".join(census) + "\n")
    cc = afc.ReadCosmicCensusFile(str(tmp_path / "cc.tsv"))
    entry = lambda site, *f: "\t".join(f"{site}:{x}" if x else " " for x in f)
    assert afc.AnnotateFromCosmicCensusFile(cc, False, 0, pd.Series({"gene1": "GENEB", "gene2": "GENEA"})) == [
        entry("site2", "5q", "AML", "", "T", "GENEB"), entry("site1", "7p", "ALL", "X", "L", "GENEA"),
        entry("site2", "5q", "MDS", "", "T", "")]
    assert afc.AnnotateFromCosmicCensusFile(cc, False, 0, pd.Series({"gene1": "GENEA", "gene2": "GENEA"})) == [
        entry("site1", "5q", "AML", "", "T", "GENEB"), entry("site2", "5q", "AML", "", "T", "GENEB"),
        entry("site1", "5q", "MDS", "", "T", ""), entry("site2", "5q", "MDS", "", "T", "")]
    (tmp_path / "cct.tsv").write_text("Gene1\tGene2\tCounts\nX-1\tY\t3\nY\tX-1\t7\nA\tB\t2\nB\tA\t9\n")
    counts = afc.ReadCosmicFusionCountsFile(str(tmp_path / "cct.tsv"))
    for gene1, gene2, expected in (("Y", "X-1", 3), ("B", "A", 2), ("A", "C", None), ("X", "1-Y", 3)):
        sv = pd.Series({"gene1": gene1, "gene2": gene2})
        assert afc.AnnotateFromCosmicFusionCountsFile(counts, False, 0, sv) == expected
```

(The last case shows that gene pairs are compared as joined strings, as in 1.6.0: `X` with `1-Y` matches `X-1` with
`Y`.)

- [ ] **Step 2: Run it and see it fail**

Run: `python -m pytest tests/test_external.py -q`
Expected: FAIL, `AttributeError: module 'AnnotateForCosmic' has no attribute 'ReadCosmicCensusFile'`.

- [ ] **Step 3: Add the readers; change the two functions and their call in `AddExternalAnnotations.main`**

- [ ] **Step 4: Run the fast suite and the full goldens**

Run: `python -m pytest tests -q -m "not full" && IANNOTATESV_TEST_DATA=full python -m pytest tests/test_golden.py -q`
Expected: all pass.

- [ ] **Step 5: Commit**

```bash
git add iAnnotateSV/AnnotateForCosmic.py iAnnotateSV/AddExternalAnnotations.py tests/test_external.py
git commit -m "perf: read the COSMIC census and fusion counts once per run"
```

### Task 6: Kinase domains through the index

**Files:**
- Modify: `iAnnotateSV/AnnotationForKinaseDomain.py`
- Create: `tests/test_kinase.py`

**Interfaces:**
- Consumes: `IntervalIndex.from_table`, `IntervalIndex.within` (Task 1).
- Produces, in `AnnotationForKinaseDomain.py`:
  - `class KinaseLookup(NamedTuple)`: `names: dict[str, list[int]]` (transcript name, as `run` has already stripped
    it, to its row labels in table order), `domains: IntervalIndex` (UniProt rows on `#chrom`, `chromStart`,
    `chromEnd`), `isDomain: numpy.ndarray` (`annotationType == 'domain'`, one bool per UniProt row).
  - `kinaseLookup(refDF, upDF) -> KinaseLookup`, built once in `run`.
  - `processData(chrom, transcript, refDF, upDF, lookup) -> (list[int] | None, max_len, min_len)` and
    `getKinaseInfo(chrom, pos, gene, egene1, egene2, transcript, refDF, upDF, lookup) -> str | None`: the same values
    as 1.6.0. A name with several rows takes the first on `chrom` (none there: `(None, None, None)`); a name with one
    row takes it whatever its chromosome; the strand comes from the name's first row in the table.

- [ ] **Step 1: Write the failing test** in `tests/test_kinase.py`

```python
import pandas as pd

import AnnotationForKinaseDomain as kda

REF = pd.DataFrame({"name": ["NM_1", "NM_2", "NM_1"], "chrom": ["chrX", "chr1", "chrY"],
                    "strand": ["+", "-", "-"], "txStart": [100, 100, 5000], "txEnd": [1000, 1000, 9000]})
UP = pd.DataFrame({"#chrom": ["chrY", "chrY", "chrY", "chrX", "chrY"],
                   "chromStart": [5100, 5300, 8000, 200, 6000], "chromEnd": [5200, 5400, 9500, 300, 7000],
                   "annotationType": ["domain", "region", "domain", "domain", "domain"],
                   "name": ["Protein kinase", "Protein kinase", "Protein kinase", "Protein kinase", "Other"]})


def test_kinase_rows_by_chromosome():
    """Review Focus 4: a transcript name on two chromosomes uses the row on the breakpoint's chromosome; only domains
    inside that row's txStart-txEnd count, in table order; the strand comes from the name's first row."""
    lookup = kda.kinaseLookup(REF, UP)
    for chrom, name, expected in (("chrY", "NM_1", ([0, 4], 9000, 5000)), ("chrX", "NM_1", ([3], 1000, 100)),
                                  ("chr1", "NM_1", (None, None, None)), ("chr2", "NM_2", ([], 1000, 100)),
                                  ("chrY", "NM_9", (None, None, None))):
        assert kda.processData(chrom, name, REF, UP, lookup) == expected
    assert kda.getKinaseInfo("chrY", 5050, "G", "G", "H", "NM_1.3", REF, UP, lookup) == "Kinase Domain Not Included"
```

(With the chrY row's `-` strand the answer would be "Kinase Domain Included". The expected tuples are what 1.6.0's
`processData` returns for these tables, worked by hand from its code.)

- [ ] **Step 2: Run it and see it fail**

Run: `python -m pytest tests/test_kinase.py -q`
Expected: FAIL, `AttributeError: module 'AnnotationForKinaseDomain' has no attribute 'kinaseLookup'`.

- [ ] **Step 3: Implement `KinaseLookup`, `kinaseLookup`; change `processData`, `getKinaseInfo` and `run`**

Domain rows are `[i for i in lookup.domains.within(chrom, refTxSt, refTxEn).tolist() if lookup.isDomain[i]]`.

- [ ] **Step 4: Run the fast suite and the full goldens**

Run: `python -m pytest tests -q -m "not full" && IANNOTATESV_TEST_DATA=full python -m pytest tests/test_golden.py -q`
Expected: all pass (`hg19_cv6` exercises the kinase columns).

- [ ] **Step 5: Commit**

```bash
git add iAnnotateSV/AnnotationForKinaseDomain.py tests/test_kinase.py
git commit -m "perf: kinase domains through IntervalIndex and a name lookup built once"
```

### Task 7: Benchmark, old against new, and the records

**Files:**
- Create: `scripts/make_benchmark_svs.py`, `scripts/benchmark.py`, `docs/benchmarks.md`
- Modify: `mkdocs.yml` (nav, under Development: `- Benchmarks: benchmarks.md`), `CHANGES.md`

**Interfaces:**
- `scripts/make_benchmark_svs.py --n N --seed S --build hg19 -o OUT [--ref PATH]`: writes `chr1 pos1 str1 chr2 pos2
  str2` rows sampled from the reference table (default `helper.DataPath('references/<build>.sv.table.txt')`): exonic,
  intronic, UTR, intergenic and translocation breakpoints; the same arguments give the same bytes.
- `scripts/benchmark.py run --code DIR --input FILE --outdir DIR [--canonical FILE] [--label TEXT]`: runs
  `DIR/iAnnotateSV/iAnnotateSV.py -r hg19` as a subprocess with `IANNOTATESV_DATA_DIR` set to this checkout's
  `iAnnotateSV/data`, and prints one tab-separated line: label, SVs, mode (`auto` or `cv6`), seconds, peak MB (from
  `resource.getrusage(RUSAGE_CHILDREN).ru_maxrss`: bytes on macOS, KiB on Linux).
- `scripts/benchmark.py compare OLD_DIR NEW_DIR --prefix P`: one line per file, `same` or `differs`: byte comparison
  of `P_functional.txt`, `P_Annotated.txt` and `P_Annotated.json`, and cell values of `P_Annotated.xlsx`
  (`pd.read_excel(..., dtype=str, keep_default_na=False)`); exit 1 when any differs.

- [ ] **Step 1: Write the two scripts; check the input generator is reproducible**

Run (with `S` the session's scratch folder):
`python scripts/make_benchmark_svs.py --n 1000 --seed 1 --build hg19 -o $S/a.txt && python scripts/make_benchmark_svs.py --n 1000 --seed 1 --build hg19 -o $S/b.txt && cmp $S/a.txt $S/b.txt && ruff check scripts`
Expected: no output from `cmp`; ruff clean.

- [ ] **Step 2: Make the inputs and the 1.6.0 tree**

Inputs of 1k, 10k and 100k SVs (seeds 1, 2, 3). The old tree: `git archive 4ebd26c iAnnotateSV | tar -x -C $S/old`
(its LFS files are pointers, so `IANNOTATESV_DATA_DIR` is what gives it data).

- [ ] **Step 3: Run old and new at 1k and 10k, auto and cv6, in the background, one at a time**

Eight `benchmark.py run` lines (4 old, 4 new; cv6 is `iAnnotateSV/data/canonicalInfo/canonical_transcripts_cv6.txt`),
then four `benchmark.py compare` lines. The 10k old runs take about 1.5 hours each; nothing else heavy runs meanwhile.
Expected: every compare line says `same`; new is at least 10× faster than old at 1k and 10k in both modes.

- [ ] **Step 4: Run new at 100k (auto and cv6) and both versions at 1 SV (start-up)**

Expected: time per SV at 100k is at most 1.5× that at 1k; start-up no slower than 1.6.0's measured the same day; peak
memory at most 1.6.0's plus 25%. If the 100k time per SV grows, profile the run (`python -m cProfile -o OUT ...`),
fix the step whose cost per SV grows with the number of SVs under the same byte-identical rule, add its commit to
this task, and rerun Steps 3 and 4 for the changed code. A step that costs the same for every SV (the `.xlsx` writer,
the log lines) is recorded in `docs/benchmarks.md`, not fixed.

- [ ] **Step 5: Write `docs/benchmarks.md` and the CHANGES entry**

`docs/benchmarks.md`: the machine (CPU, memory, OS; no host name or user name), the commands, and one table: SVs ×
mode × version (1.6.0, 1.6.1) with seconds, seconds per SV and peak MB; the 1.6.0 100k figure projected from its 10k
time per SV and marked "projected". `CHANGES.md`, under `## Unreleased` at the end of the file (add the heading if it
is not there), one `RS:` line: what got faster, the 1k and 10k speed-ups, and "output unchanged".

Run: `python scripts/docs_sync.py --check && .venv-docs/bin/zensical build --strict`
Expected: exit 0; no warning.

- [ ] **Step 6: Commit**

```bash
git add scripts/make_benchmark_svs.py scripts/benchmark.py docs/benchmarks.md mkdocs.yml CHANGES.md
git commit -m "docs: benchmark 1.6.0 against 1.6.1 at 1k, 10k and 100k SVs"
```

### Task 8: Retire the spec and this plan; final gates

**Files:**
- Delete: `docs/superpowers/specs/2026-12-24-speed-index-design.md`,
  `docs/superpowers/plans/2026-12-25-iannotatesv-speed-index.md`
- Modify: every file `git grep -n speed-index` lists, except the decision record
  `.agents/memory/decisions/2026-12-25-index-not-polars-or-rust.md` (it names the spec as history)

- [ ] **Step 1: Reword the pointers.** The roadmap's L2 and L3 say "done in 1.6.1 (`docs/benchmarks.md`)"; the
  reference-sets spec's step 1 and R52 rows say the index shipped in 1.6.1 and its spec was deleted when done
  (`.agents/rules/docs.md`, "Specs and plans").

- [ ] **Step 2: Delete the two files and check nothing points at them**

Run: `git rm docs/superpowers/specs/2026-12-24-speed-index-design.md docs/superpowers/plans/2026-12-25-iannotatesv-speed-index.md && git grep -n 'speed-index' -- ':!.agents/memory/decisions'`
Expected: `git grep` prints nothing.

- [ ] **Step 3: Run every gate in AGENTS.md "Verifying your work"**

Run: `python -m pytest tests -q --junitxml=report.xml && python scripts/test_budget.py --junit report.xml && bash scripts/regen_golden.sh && git status --porcelain tests/fixtures/golden && ruff check . && python scripts/docs_sync.py --check && .venv-docs/bin/zensical build --strict`
Expected: "N passed" with nothing failed; the budget exits 0 with 37 test functions; `git status` prints nothing; ruff
clean; both docs gates exit 0 with no warning.

- [ ] **Step 4: Commit**

```bash
git add <each reworded file, by name>
git commit -m "docs: retire the 1.6.1 index spec and plan now that the work is done"
```

The pull request description pastes the four `compare` lines, the benchmark table and the gate output.
