# Data stays in the repo, in Git LFS

- **Date:** 2026-12-19 (LFS narrowed 2026-12-20)
- **Decision:** Data files stay in this repo under Git LFS. The PyPI wheel and the GHCR image are both built from the
  repo and both carry the data; nothing is downloaded at run time. Only files of 1 MB or more are in LFS. Ordinary
  CI runs on plain-git slices and downloads no LFS; only the full-assets check (when data changes) and the release
  pull LFS.
- **Not taken:** release assets and Zenodo (rejected).
- **Why:** The 1.3.0 wheel and image shipped LFS pointer files instead of data (D12), so an installed iAnnotateSV
  could not read its own reference files.
- **Source:** spec section 4 "Data" and D12; phase 0 plan Global Constraints.
