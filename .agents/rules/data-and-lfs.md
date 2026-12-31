# Data and Git LFS

1. **Only data files of 1 MB or more are in LFS**, listed by path in `.gitattributes`. The list is
   exactly five paths: `iAnnotateSV/data/references/hg19.sv.table.txt`, `iAnnotateSV/data/repeat_region/**`,
   `iAnnotateSV/data/database_of_genomic_variants/**`, `iAnnotateSV/data/UcscUniprotdomainInfo/**`,
   `iAnnotateSV/data/references/ensembl_hg38.sv.table.txt.gz` (added in 1.4.0). A new data file of
   1 MB or more needs its own path line; the pre-commit hook blocks a large staged file that is not LFS.
   **Exceptions:** `references/hg18.sv.table.txt` and `references/hg38.sv.table.txt` (13-14 MB) are the only files of
   1 MB or more that stay plain git. They were never LFS objects, git history already holds them, and moving them
   would cost LFS bandwidth and push hg38 tests onto slices. The rule governs files that are added or changed, and
   the pre-commit hook enforces it on staged files; changing either table needs a new entry in
   `.agents/decisions.md` (DEC-014).
2. MSK-internal data is never shipped. A new data source needs its licence checked and recorded in
   `iAnnotateSV/data/README.md` first.
3. Agents do not tag, push or publish; the release steps are in `git-flow.md`.
