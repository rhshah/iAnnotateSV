# 1.6.1: an interval index for the per-breakpoint lookups

Date: 2026-12-24. Status: approved by the owner on 2026-12-25. Nothing in it is built yet.
Base: `develop` at 4ebd26c (after #83).
Replaces: the "polars port" planned for 1.7.0 (reference-sets spec, R52 and section 18 step 1) and roadmap task L5.
Amends: roadmap tasks L2 (benchmark) and L3 (interval index and compact repeat data).

## 1. Why

A run spends almost all of its time looking up which table rows contain a position. For every breakpoint the code
reads every transcript on that chromosome through a pandas row, and checks every repeat on that chromosome after
splitting a stored text line. The cost grows with the size of the reference tables, not with the work a breakpoint
needs. Small runs pay for it too: 30 SVs take 17 s, and 1,000 take about 10 minutes. At that rate, 100,000 SVs (a
cohort, or the hosted API the roadmap plans) take most of a day.

The owner asked for the timing first ("if its not significant it might not be worth it"), then asked that any index
"maintain the input to output order". After seeing the numbers below: "I am leaning just towards index as it does
not make sense to port to polars or rust for couple of seconds."

## 2. What was measured (2026-12-24, hg19, the 1.6.0 code on `develop`, no OncoKB token)

Whole runs, random SVs (half the breakpoints inside a transcript):

| Input | Time | Peak memory |
|---|---|---|
| 1 SV (start-up) | 4.1 s; 4.9 s with `-c` cv6 | - |
| `testData.txt`, 30 SVs, `-c` cv6 | 17.2 s | 751 MB |
| 100 SVs | 36.3 s | 688 MB |
| 1,000 SVs | 603 s (overlapped another run for 90 s) | 658 MB |

Profiles of 300 SVs (cProfile; times inflated about 2× by the profiler):

| Step | Without `-c` | With `-c` cv6 |
|---|---|---|
| transcript scan (`AnnotateEachBreakpoint`): about 4,700 pandas row reads per breakpoint | 150 s (68%) | 137 s (44%) |
| repeat scan (`AnnotateRepeatRegion`): every repeat on the chromosome, line re-split each time | 56 s (26%) | 72 s (23%) |
| kinase domains (`AnnotationForKinaseDomain.processData`): every UniProt row on the chromosome, by pandas row, per fusion | - | 70 s (23%) |
| reading the repeat file once | 6 s | 16 s |
| COSMIC fusion counts, re-read with `read_csv` for every SV | 5 s | about 5 s |
| everything else: transcript choice, site text, frame, fusion text, facts, cytobands, DGV, output | about 4 s | about 8 s |

The time per SV did not grow with input size between 100 and 300 SVs (0.81 and 0.74 s per SV under the profiler).
The slower 1,000-SV run is not reproduced; the benchmark in section 7 measures it again.

Growing the output table one row at a time (`annDF.loc[count, ...] =`, 13 columns) does not show in these profiles,
but its cost per row grows with the rows already there, because each new row copies the table (pandas 2.2.2,
measured alone): 0.5 s in all for 1,000 rows, 4.8 s for 5,000, 33.4 s for 20,000. That projects to about 9 minutes for
100,000 rows, about a third of a 100k run once the lookups are indexed.

Lookup alone (a throwaway script on the real tables, its results checked against today's loops):

| Lookup, per breakpoint | Today's loop | numpy sorted index | polars `join_where` |
|---|---|---|---|
| transcripts, 1k breakpoints | about 0.25 s | 5 µs | 312 µs |
| transcripts, 100k breakpoints | same | 7 µs | 4 µs |
| repeats, 1k breakpoints | about 0.1 s | 18 µs | 1,500 µs |
| repeats, 100k breakpoints | same | 18 µs | 17 µs |

numpy and polars returned the same (breakpoint, table row) pairs in the same order at 1k, 10k and 100k. The numpy
index also matched today's loops on 100 sampled breakpoints.

Reading the 5.3-million-row repeat file: 2.9 s today, 2.0 s with pandas' C reader (`dtype` given), 0.9 s with
polars (measured under memory pressure, so the polars figure is only a rough guide).

## 3. Approaches

| Approach | What it buys | What it costs | Decision |
|---|---|---|---|
| **A. numpy sorted index, pandas kept** | lookups from about 0.25 s to about 10 µs; the rest of the code unchanged | one new module of about 80 lines; numpy is already a dependency | **chosen** |
| B. polars port (roadmap L5) | the same lookup speed at 100k breakpoints, slower at 1k; a faster CSV reader | a new dependency; every module rewritten; output must stay byte-identical across two dataframe libraries | not taken: no lookup gain over A |
| C. Rust core (PyO3 and maturin, as in krewlyzer and gbcms) | could cut the Python logic left after A, about 10 ms per SV (an estimate) | one wheel per platform, each carrying about 80 MB of data until roadmap L4 splits it; a Rust toolchain for contributors; site, frame, fusion and MSK wording rewritten byte-identical | not taken: A already removes the lookup cost, and compiled code buys little beyond it |

B and C stay recorded as measured and not worth it now, with these numbers, so the question is reopened only with new
evidence (for example, a 100k benchmark where the Python logic left after A dominates).

## 4. Goals

1. No step does work per breakpoint that grows with the size of a reference table, and no step does work per SV that
   grows with the number of SVs. The lookups use a sorted index built once per run; `processSV` collects its output
   rows and builds the table once, instead of growing it one row at a time.
2. Output is byte-for-byte identical to 1.6.0 for every input, with and without `-c`, `-a`, `-d`, `--profile`
   and `--rna`. Every golden is unchanged.
3. Order is kept, as today:
   - one output row per input row, in input order; rows that cannot be annotated (bad chromosome, no transcript on
     the chromosome) stay, with `-` fields;
   - a cell that lists several hits (repeats, DGV, COSMIC census, kinase domains) lists them in file order;
   - where candidates tie, the first one in table order wins (`FindTranscript`, `_nearest_transcript`,
     `idxmin`), so the index hands every caller its rows in ascending table order.
4. At 1,000 and 10,000 SVs a run is at least 10× faster than 1.6.0 on the same machine, with and without `-c` cv6.
   At 100,000 SVs the time per SV is at most 1.5× the time per SV at 1,000, so nothing left grows with input size.
   Start-up is no slower than 1.6.0. Peak memory is at most 1.6.0's plus 25%. If the 100k benchmark shows another
   step whose cost per SV grows with the number of SVs, 1.6.1 fixes it under the same byte-identical rule; a step
   that costs the same for every SV (the `.xlsx` writer, the log lines) is recorded, not fixed.
5. A benchmark (roadmap L2) records the 1.6.0 baseline and the 1.6.1 numbers at 1k, 10k and 100k SVs in
   `docs/benchmarks.md`.

## 5. Non-goals and anti-goals

Not in 1.6.1:

- The polars port and a Rust core (section 3).
- pandas 3. It needs Python 3.11 or newer and breaks one known line (`AddExternalAnnotations.py:117` fills the
  COSMIC counts column with `"-"`, then line 151 writes a number into it, which pandas 3 refuses). It gets its own
  release, right after this one (section 9).
- The compact repeat file (roadmap L3's `.npz`). It would save about 2 s of start-up. Shipping it in place of the
  text file means the release image no longer carries the text file, so CI's data step (`scripts/data_from_image.sh`)
  would go back to downloading 177 MB from Git LFS on every run. It moves to roadmap L4, which splits the data by
  build and has to handle that anyway. *Builder's call, recorded here.*
- The D13 fix (the repeat reader skips the file's first row, which is data). 1.6.1 keeps the skip so that its
  output check is absolute and the release has one cause. The fix is a one-line 1.6.2 patch with its own
  `golden_diff.py` output. *Builder's call, recorded here.*
- Chunked input and per-request limits (roadmap L2's `test_chunked_cli`, Review Focus 1). They belong to the API
  (phase A). 100k SVs fit in memory: the output table is about 100k rows of short strings.
- `geneBodyHolds` (a whole-table filter, only for promoter breakpoints; 0.1 s for 300 SVs). Its cost depends on the
  table, not on the number of SVs; the benchmark shows whether it matters at 100k.

Anti-goals (each would make the work a failure even if it is faster):

- Any change in any output file, including number formatting, whitespace and the order of rows or of values in a
  cell.
- Keeping the old scan next to the index. The scan code goes; no second code path, no engine option.
- A new runtime dependency, or a cache written to the user's disk.

## 6. Design

### 6.1 `iAnnotateSV/IntervalIndex.py`

One class, built once per run from three aligned arrays (chromosome, start, end), one entry per table row. For each
chromosome it keeps the row numbers sorted by start (a stable sort, so equal starts keep table order), the starts and
ends in that order, and the longest interval on that chromosome.

- `rows(chrom) -> numpy array`: every row number on `chrom`, ascending (today's `df[df['chrom'] == c].index`).
- `containing(chrom, pos) -> numpy array`: the row numbers with `start <= pos <= end`, ascending. Binary search for
  starts in `[pos - longest, pos]`, keep those with `end >= pos`, sort the row numbers.
- `within(chrom, lo, hi) -> numpy array`: the row numbers with `lo <= start` and `end <= hi`, ascending (for the
  kinase domains).
- A chromosome the table does not have returns an empty array.

Row numbers are positions in the table the index was built from. The transcript table keeps its default
0..n-1 index, so a position is also its label, as the code assumes today (`df.iloc[index]` with labels from
`df.index`). The index checks this when it is built.

Coordinates are taken as the caller holds them; the index converts nothing. Transcripts: `geneStart` and `geneEnd`
after `helper.ToOneBased` and `helper.ExtendPromoterRegion` with the run's `-d`, so the index is built after both.
Repeats and DGV: the file values, as today. Kinase domains: the values `processData` compares today.

### 6.2 Where it is used

| Lookup | Today | With the index | Must stay the same |
|---|---|---|---|
| transcripts containing a breakpoint (`AnnotateEachBreakpoint`) | filter the table by chromosome, then one `df.iloc` per transcript on it | `containing(chrom, pos)` on `geneStart`/`geneEnd` | `geneStart <= pos <= geneEnd`; candidates in table order; the per-candidate zone code unchanged |
| nearest transcript of an intergenic breakpoint | `_nearest_transcript(df.loc[idxList], pos)` | the same function, given `df.loc[rows(chrom)]` | uses `txStart`/`txEnd`; a tie goes to "before"; first in table order within a side; `IntergenicError` when the chromosome has no transcript |
| repeats (`AnnotateRepeatRegion`) | dict of tab-joined lines per chromosome, each split again per breakpoint | arrays of start and end per row, and the row's label, built once | `start <= pos <= end` on the file values; label `name-score-strand` byte-identical to today's `'-'.join(data[2:])`; hits joined as today; the first file row still skipped (D13, section 5) |
| DGV (`AnnotateDGv`) | list of tuples per chromosome, all checked | `containing` on the same values | label `name-varType`; file order |
| COSMIC census (`AnnotateFromCosmicCensusFile`) | file reopened for every SV | read once per run, rows grouped by gene | exact gene match; file order; a row matching both genes adds its `site1` entry, then its `site2` entry |
| COSMIC fusion counts (`AnnotateFromCosmicFusionCountsFile`) | `read_csv` for every SV | read once per run | the first row in file order whose `Gene1-Gene2` or `Gene2-Gene1` string matches either order of the SV's genes, compared as strings exactly as today (gene names can contain `-`) |
| output table (`processSV`) | `annDF.loc[count, ...] =` adds one row at a time | rows collected in input order, table built once | column names and order; the values and how they print (the columns today hold Python objects, so the builder keeps `object` columns or shows the files are identical) |
| kinase domains (`AnnotationForKinaseDomain.processData`, `-c` only) | name filters over the whole transcript table, then one `upDF.iloc` per UniProt row on the chromosome | name to row numbers built once; `within(chrom, txStart, txEnd)` on the UniProt rows | today's choice of transcript row when a name has several rows (first on the chromosome; a single row whatever its chromosome); `chromStart >= txStart and chromEnd <= txEnd` on the values compared today; `annotationType == 'domain'`; table order |

The verbose log lines ("Chromosome %s is not there in the repeat dictionary", and the like) keep firing in the same
cases.

The callers get the index through their arguments or the object that carries the table; how is left to the builder.
There is no fallback to the old scan when no index is given: tests that call these functions directly (for example
through `tests/support.py`) build an index the same way the program does.

### 6.3 What does not change

`processSV`'s loop over input rows, `FindTranscript`, `FindCanonicalTranscript`, `SiteDescription`, `PredictFunction`,
`AnnotateFactsAndProfile` and the writers. pandas stays at 2.2.2. The new code uses numpy arrays and no pandas
chained assignment, so it needs no change for pandas 3.

## 7. Checks

Before review, all of:

1. The gates in `AGENTS.md` ("Verifying your work"), including the full goldens with the LFS files: no golden
   changes.
2. **Old against new, once, pasted into the PR.** `scripts/make_benchmark_svs.py` makes inputs of 1k and 10k SVs
   (fixed seeds). Each runs on `develop` (1.6.0 code) and on the branch, with the full hg19 data, once without `-c`
   and once with `-c` cv6. For every pair, `cmp` on `_functional.txt`, `_Annotated.txt` and `_Annotated.json` prints
   nothing, and the `.xlsx` files hold the same cell values (the file itself carries a timestamp). The 10k runs on
   the old code take about 1.5 hours each; they run in the background, one at a time, with nothing else heavy running,
   so their times also serve as the 1.6.0 baseline.
3. **Tests, within the budget** (33 test functions now, cap 40):
   - `test_index_matches_scan`: for random positions on the hg19 slices, `containing` and `within` give the same rows,
     in the same order, as a plain numpy scan over the whole table (`np.flatnonzero((start <= pos) & (end >= pos))`),
     for transcripts, repeats, DGV and UniProt domains, including a chromosome the table lacks.
   - Order cases as rows in an existing case table or `tests/fixtures/edge_svs.txt`: the same SV twice, a row with a
     bad chromosome between good rows, and a breakpoint inside two transcripts with the same coordinates (the first in
     table order is chosen). If no table fits, one new function, named for the bug it catches.
4. **Benchmark** (roadmap L2): `scripts/make_benchmark_svs.py --n N --seed S --build hg19` (exonic, intronic, UTR,
   intergenic and translocation breakpoints sampled from the reference table; the same seed gives the same file) and
   `scripts/benchmark.py` (time and peak memory at 1k, 10k and 100k SVs, with and without `-c`). `docs/benchmarks.md`
   holds the 1.6.0 baseline and the 1.6.1 numbers. The 1.6.0 baseline is measured at 1k and 10k (the runs of check 2);
   its 100k figure is projected from the 10k time per SV and marked as projected, because measuring it would take
   about a day per mode. All runs are on one machine, one at a time; no HPC jobs. The 100k run is
   a script, not a test. Goal 4 is checked against these numbers. *Builder's call, recorded here.*

## 8. Release and records

- **1.6.1, a patch** (owner, 2026-12-25). It fixes how the code scales (a whole-table scan for every breakpoint, an
  output table that slows as it grows) and changes no output, adds no option and no dependency. A minor adds opt-in
  features, and this adds none. The releases after it:
  - 1.6.2: the D13 fix, a patch with its own golden diff;
  - 1.7.0: pandas 3 with Python 3.11 or newer (section 9), a minor: Python 3.10 users can no longer install it, while
    the defaults and every golden stay the same;
  - 1.8.0, 1.9.0 and 2.0.0: the reference-sets steps that R52 numbered 1.8.0, 1.9.0 and 2.0.0, unchanged.
- **Updated with this spec, in its pull request:**
  - the reference-sets spec: R52's table and section 18 step 1 name this index and the releases above, not the
    polars port; section 18 step 3 and the room-in-the-wheel paragraph point at roadmap L4 for the compact repeat file;
  - the roadmap: L2 and L3 as amended here (D13 and the compact file moved as section 5 says), L5 marked "measured
    and parked" with the section 2 numbers, Review Focus 5 replaced by goal 2's old-against-new check;
  - `.agents/memory/decisions/2026-12-25-index-not-polars-or-rust.md` (the decision, the owner's words, the numbers,
    what would reopen it).
- **Updated by the implementation:** `CHANGES.md` under `## Unreleased` (`git-flow.md`), `docs/benchmarks.md` in the
  docs site's navigation, and the deletion of this spec and its plan in the pull request that finishes the work
  (`.agents/rules/docs.md`, "Specs and plans", from #84).

## 9. Decided by the owner (2026-12-25)

- The pandas 3 move (pandas 3.1, which needs Python 3.11 or newer, so Python 3.10 is dropped; it reached its end of
  life on 2026-10-01) is its own release, right after this one, not part of 2.0.0. It goes through pandas 2.3 first,
  with the pandas 3 warnings turned on in the tests, and its check is the same: every golden identical.

## 10. Left to the builder

The class's internals, how the repeat labels are stored (raw strings, or codes formatted on a hit, as long as the
bytes match), the benchmark's breakpoint mix and the layout of `docs/benchmarks.md`, and how the old-against-new
runs are scripted.
