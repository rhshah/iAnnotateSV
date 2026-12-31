---
name: explain-sv
description: Trace how iAnnotateSV annotates one structural variant, step by step, using a one-row SV file, the verbose log, and support.annotate for a single breakpoint. Use to explain or debug one result.
---

# explain-sv

Goal: show why one SV got its `site1`, `site2` and `fusion`. Rules for reading the answer:
`.agents/rules/coordinates-and-sites.md` (zones, site text, strand, frame) and `architecture.md` (run flow).

## 1. Run the SV alone

Write a one-row SV file with the header `chr1 pos1 str1 chr2 pos2 str2` (tab-separated; positions 1-based, strands
0 or 1), for example into the scratch directory, then run the CLI with `-v`. Use only public coordinates; never a
patient identifier. Create the output folder first (`mkdir -p OUTDIR`), because the run opens its log file there
before anything else and fails if the folder is missing.

```
mkdir -p OUTDIR
IANNOTATESV_DATA_DIR=tests/fixtures/slices/hg19 python iAnnotateSV/iAnnotateSV.py -r hg19 -i one.txt -ofp one -o OUTDIR -v
```

Add `-c iAnnotateSV/data/canonicalInfo/canonical_transcripts_cv6.txt` to see the `-c` path (it adds the two kinase
columns). A coordinate outside the slices gives a wrong answer, not an error: rebuild the slices with
`scripts/make_test_slices.py` (adding your SV file to `--svs`), or use the full LFS data.

## 2. Read the log and the output

- `OUTDIR/one_iAnnotateSV.log` (also on the console): `iAnnotateSV: Processing Each Structural Variants...`, then
  `Adding External Annotations...`, then `AddExternalAnnotations: Processing chr1:pos1>chr2:pos2 (gene1, gene2)`.
  With a transcript list (`-c`, or `--profile msk-legacy`), `AnnotateForKinaseDomain: Checking Entry N`.
  `IntergenicError` or `ChrError` text means a breakpoint could not be resolved (a `-` row, with or without a list).
- `OUTDIR/one_functional.txt`: `site1`, `site2`, `fusion`. `one_Annotated.txt`: plus the 10 external columns.
- Decode `site1`: zone from the text (`Exon`, `Intron`, `3'-UTR`, `5'-UTR`, `Promoter`, `IGR`), then check it against
  the defect list before blaming data.

## 3. Annotate one breakpoint directly

`tests/support.py` provides `annotate(ref, chrom, pos, auto=True, strand=0, **kw)`, which builds an `IntervalIndex`
from `ref` (`IntervalIndex.from_table(ref, 'chrom', 'geneStart', 'geneEnd')`, as `main` does), calls
`AnnotateEachBreakpoint(chrom, pos, strand, ref, index, auto, **kw)` and returns
`(gene, transcript, site, zone, txstrand, intronnum, intronframe, row)` (`row`: the transcript's label in `ref`);
`site(...)` returns the site text only, and
`fusion(ref, chrom1, pos1, str1, chrom2, pos2, str2, **kw)` returns the fusion text for a pair. With the slices:

```
cd tests && IANNOTATESV_DATA_DIR=fixtures/slices/hg19 python - <<'PY'
import sys; sys.path.insert(0, '../iAnnotateSV')
import helper as hp, support as s
ref = hp.ExtendPromoterRegion(hp.ToOneBased(hp.ReadFile(hp.DataPath('references/hg19.sv.table.txt'))), 3000)
print(s.annotate(ref, 'chr7', 140488786))
PY
```

Pass `auto=False` to get the per-transcript lists that choosing from a transcript list works on. To see why a transcript
won, print the `coordData` columns in `AnnotateEachBreakpoint` (`c` zone, `d` distance, `d1`/`d2`, `e1`/`e2`, `f`
frame); do not leave the print in the code.
