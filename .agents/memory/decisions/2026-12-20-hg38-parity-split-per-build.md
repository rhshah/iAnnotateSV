# hg38 parity; split per build only when the size check fails

- **Date:** 2026-12-20
- **Decision:** hg38 gets the same repeat, DGV and UniProt annotations as hg19 (roadmap L4). The large per-build files
  move into `iannotatesv-data-hg19` and `iannotatesv-data-hg38` PyPI packages, built from the same repo and required
  by the code package, only when the size check fails (any file in `dist/` over 90,000,000 bytes). Adding the hg38
  data is expected to trip it. This does not happen in phase 0.
- **Room before then:** DGV slimmed to the 5 columns read (phase 0, 18.0 to 2.5 MB compressed); repeat file in
  compact form (roadmap L3, 59.1 to 36.0 MB).
- **Until L4:** an hg38 run writes the repeat, DGV and UniProt columns empty with one warning naming each missing
  file (plan 1).
- **Source:** spec section 4 "Data"; roadmap Global Constraints and Task L4.
