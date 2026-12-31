---
name: golden-diff
description: Regenerate the iAnnotateSV golden outputs, show exactly which cells changed, and refuse to commit any change that has no defect ID or DEC ID. Use after any change that could move annotation output.
---

# golden-diff

Goldens are `tests/fixtures/golden/hg19_{cv6,auto}_{functional,annotated}.tsv`. They change only through
`scripts/regen_golden.sh` (rules: `.agents/rules/validation-gates.md`, `output-contract.md`).

1. Needs the four hg19 LFS files (`DataPath` stops the run otherwise). Fetch only those with
   `git lfs pull --include "<the four paths>"` (see `qa-check`); never a full `git lfs pull`.
2. Save the old goldens: `OLD=$(mktemp -d) && cp tests/fixtures/golden/*.tsv "$OLD"`
   (or use `git show HEAD:<path>` per file).
3. Regenerate: `bash scripts/regen_golden.sh`.
4. For each of the four files: `python scripts/golden_diff.py "$OLD"/<name>.tsv tests/fixtures/golden/<name>.tsv`.
   Output is one TSV line per changed cell (`chr1:pos1>chr2:pos2  column  old  new`), one line per added or removed
   row, `added column  NAME at POS` per added column (plus `NAME is not at the end` when it is not after every
   existing column; cells of added columns are not listed), `removed column  NAME at POS`, `moved column  NAME OLDPOS
   NEWPOS` for a column whose order changed, and `row KEY: N fields, header has M` for a short row. A moved column,
   a mid-table insert or a removed column breaks the output rule: stop unless a listed defect says so.
5. For **every line**, find its defect ID (the spec's section 2 table) or the decision it follows. Group the lines by ID.
   **Stop if any changed cell has no defect ID or DEC ID.** Do not commit; the code change is a bug or the ID is missing. Fix
   the code and start over; never edit a golden by hand.
6. Check the rules: a functional change repeats in the matching annotated golden; external columns change only in
   rows whose `gene1` or `gene2` changed; new columns are after all existing ones in both files.
7. Commit the regenerated goldens with the code change. The commit message pastes the `golden_diff.py` output and
   names the defect or decision behind every changed row.

Phase 0 itself must show no change at step 4 (the baseline was captured from unmodified `develop`).
