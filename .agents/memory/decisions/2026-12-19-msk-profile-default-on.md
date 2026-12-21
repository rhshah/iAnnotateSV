# MSK profile on by default

- **Date:** 2026-12-19
- **Decision:** The MSK profile is on by default; `--profile none` turns it off. Panel gating only leaves the
  profile columns empty; fact columns are always written.
- **Why:** Facts are computed on the transcript iAnnotateSV chose for each site (removes S1); the profile carries the
  canonical transcript list, panel, hotspot and tumour-suppressor lists, kinase-domain ranges, the fallback OncoKB
  list and sv_annotator's wording rules.
- **Source:** spec section 4 "Three layers in one tool"; plan 2 Global Constraints.
