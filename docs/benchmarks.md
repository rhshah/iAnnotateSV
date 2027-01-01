# Benchmarks

Run time and peak memory of 1.6.0 and 1.6.1 on the same inputs. 1.6.1 looks up transcripts, repeats, DGV variants
and kinase domains through a sorted index, reads the COSMIC files once and builds the output table once. Its output is
unchanged.

## Machine

| Part | Value |
|---|---|
| CPU | Apple M2 Pro, 12 cores |
| Memory | 32 GB |
| OS | macOS 26.7.4 |
| Python, pandas, numpy | 3.10.12, 2.2.2, 2.1.0 |

## Results

Mode `auto` is a run without `-c`. Mode `cv6` is a run with `-c` and the cv6 list. Peak MB is the largest resident
memory of the run, in MiB.

| SVs | Mode | Version | Seconds | Seconds per SV | Peak MB |
|---:|---|---|---:|---:|---:|
| 1 | auto | 1.6.0 | 3.84 | - | 683 |
| 1 | auto | 1.6.1 | 2.98 | - | 779 |
| 1 | cv6 | 1.6.0 | 4.19 | - | 775 |
| 1 | cv6 | 1.6.1 | 3.39 | - | 756 |
| 1,000 | auto | 1.6.0 | 439.71 | 0.440 | 720 |
| 1,000 | auto | 1.6.1 | 11.39 | 0.0114 | 760 |
| 1,000 | cv6 | 1.6.0 | 526.09 | 0.526 | 810 |
| 1,000 | cv6 | 1.6.1 | 12.91 | 0.0129 | 833 |
| 10,000 | auto | 1.6.0 | 4120.77 | 0.412 | 1032 |
| 10,000 | auto | 1.6.1 | 112.69 | 0.0113 | 1112 |
| 10,000 | cv6 | 1.6.0 | 5411.02 | 0.541 | 995 |
| 10,000 | cv6 | 1.6.1 | 128.47 | 0.0128 | 1162 |
| 100,000 | auto | 1.6.0 (projected) | 41208 | 0.412 | - |
| 100,000 | auto | 1.6.1 | 984.85 | 0.0098 | 4043 |
| 100,000 | cv6 | 1.6.0 (projected) | 54110 | 0.541 | - |
| 100,000 | cv6 | 1.6.1 | 940.74 | 0.0094 | 4269 |

Each row gives the fastest time and the largest peak MB of that row's runs.
The 1.6.0 rows at 1,000 and 10,000 SVs are single runs; the 1.6.1 rows are the fastest of up to three runs.
Other jobs shared the machine during some runs, among them some 1.6.1 runs and the 1.6.0 cv6 run at 1,000 SVs.

The projected rows are not measured: each is 10 times the 1.6.0 time at 10,000 SVs, which holds the time per SV at
its 10,000 SV value.
There is no 1.6.0 peak memory at 100,000 SVs, because 1.6.0 was not run there. The 1.6.1 peaks at 100,000 SVs
(4043 and 4269 MB) are measured, not projected.

At 1,000 SVs, 1.6.1 is 39 times faster than 1.6.0 in auto mode and 41 times faster in cv6 mode. At 10,000 SVs, it is
37 and 42 times faster.

The two versions wrote the same output at 1,000 and 10,000 SVs, in both modes.

## Commands

Run them from the repo root, in the package environment, with the full data files. `$S` is an empty scratch folder.

Make the inputs. They are made-up SVs sampled from the hg19 transcript table: exonic, intronic, UTR, intergenic and
translocation breakpoints.

```bash
python scripts/make_benchmark_svs.py --n 1000 --seed 1 --build hg19 -o $S/sv1k.txt
python scripts/make_benchmark_svs.py --n 10000 --seed 2 --build hg19 -o $S/sv10k.txt
python scripts/make_benchmark_svs.py --n 100000 --seed 3 --build hg19 -o $S/sv100k.txt
head -2 $S/sv1k.txt > $S/sv1.txt
```

Get the 1.6.0 code. Both versions read the data of the current checkout, except the repeat file in the 1.6.0 run:
the checkout holds it as `.npz`, and 1.6.0 reads a `.tsv` from its own data folder. `to-text` writes that `.tsv` from
the checkout's `.npz`, the same bytes as the file 1.6.0 shipped. `GIT_LFS_SKIP_SMUDGE=1` keeps `git archive` from
downloading 1.6.0's copies of the LFS files, which the runs do not read.

```bash
mkdir $S/old
GIT_LFS_SKIP_SMUDGE=1 git archive 4ebd26c iAnnotateSV | tar -x -C $S/old
python iAnnotateSV/ResourceIntervals.py to-text repeat iAnnotateSV/data/repeat_region/hg19_repeatRegion.npz \
    $S/old/iAnnotateSV/data/repeat_region/hg19_repeatRegion.tsv
```

Time a run. `--code` is `$S/old` for 1.6.0 and `.` for 1.6.1. `INPUT` is `sv1`, `sv1k`, `sv10k` or `sv100k`. Runs go
one at a time, with no OncoKB token.

```bash
python scripts/benchmark.py run --code $S/old --input $S/INPUT.txt --outdir $S/old-INPUT-auto --label 1.6.0
python scripts/benchmark.py run --code $S/old --input $S/INPUT.txt --outdir $S/old-INPUT-cv6 --label 1.6.0 \
    --canonical iAnnotateSV/data/canonicalInfo/canonical_transcripts_cv6.txt
python scripts/benchmark.py run --code . --input $S/INPUT.txt --outdir $S/new-INPUT-auto --label 1.6.1
python scripts/benchmark.py run --code . --input $S/INPUT.txt --outdir $S/new-INPUT-cv6 --label 1.6.1 \
    --canonical iAnnotateSV/data/canonicalInfo/canonical_transcripts_cv6.txt
```

Compare the outputs of two runs.

```bash
python scripts/benchmark.py compare $S/old-INPUT-auto $S/new-INPUT-auto --prefix INPUT
python scripts/benchmark.py compare $S/old-INPUT-cv6 $S/new-INPUT-cv6 --prefix INPUT
```
