# Order of work

- **Date:** 2026-12-19 (phase 0 added 2026-12-20)
- **Decision:** Phase 0 (agent rules, tests, golden baseline, LFS-aware CI, release 1.3.1), then fix iAnnotateSV and
  fold in RNA mode (plan 1, 1.4.0), then merge sv_annotator (plan 2, 1.5.0), then library and speed, then new
  annotations, then the hostable API, then the cohort check on HPC. Genome Nexus comes last and is optional.
- **Why:** Every later change is measured against a golden baseline. Polars comes after the merge so it is tried
  against complete golden outputs. New annotations come after the speed work so they are written once, on the final
  engine, and population overlap gets the interval index it needs.
- **Source:** spec section 4 "Order" and section 5.
- **Update 2026-12-21:** 1.5.0 removed plotting, so plan 2 ships as 1.6.0 (decision
  `2026-12-21-plotting-removed-in-1-5-0.md`). The order is unchanged.
