---
name: golden-diff
description: Regenerate the iAnnotateSV golden outputs and show exactly which cells changed. Use after any change that could move annotation output.
---

# golden-diff

Goldens are `tests/fixtures/golden/hg19_{cv6,auto,legacy,default}_{functional,annotated}.tsv`.

1. Save the old goldens: `OLD=$(mktemp -d) && cp tests/fixtures/golden/*.tsv "$OLD"`
   (or use `git show HEAD:<path>` per file).
2. Regenerate: `bash scripts/regen_golden.sh`.
3. For each of the eight files: `python scripts/golden_diff.py "$OLD"/<name>.tsv tests/fixtures/golden/<name>.tsv`.
4. Check the rules: a functional change repeats in the matching annotated golden; external columns change only in
   rows whose `gene1` or `gene2` changed; new columns are after all existing ones in both files.
5. Commit the regenerated goldens with the code change. Paste the `golden_diff.py` output indented under a line that
   names its defect ID or DEC ID; `.githooks/commit-msg` refuses a changed row the message does not name (DEC-048).
