# Speed comes from a numpy interval index (1.6.1), not polars or Rust

- **Date:** 2026-12-25 (owner)
- **Decision:** the per-breakpoint lookups (transcripts, repeats, DGV, kinase domains) use a sorted numpy interval
  index built once per run, and the COSMIC files are read once per run. pandas stays. It ships as the patch 1.6.1:
  it fixes how the code scales and changes no output, option or dependency. Polars and a Rust core are not used.
  The design is `docs/superpowers/specs/2026-12-24-speed-index-design.md` until that spec is deleted when its work
  is done (`.agents/rules/docs.md`); the numbers below stay here.
- **Reason:** measured on 2026-12-24 (hg19, the 1.6.0 code):
  - 92 to 95% of a run's time went to whole-table scans per breakpoint: about 4,700 pandas row reads per breakpoint
    for transcripts, every repeat on the chromosome re-split per breakpoint, and with `-c` every UniProt row per
    fusion (about 1 s per fusion). 1,000 SVs took about 10 minutes.
  - Per breakpoint, the lookup took about 0.25 s (transcripts) and 0.1 s (repeats) today; 5 to 18 µs with a numpy
    index; 4 to 17 µs with polars `join_where` at 100k breakpoints but 312 to 1,500 µs at 1k. numpy and polars gave
    the same matches in the same order.
  - The owner: "I am leaning just towards index as it does not make sense to port to polars or rust for couple of
    seconds", then, on the version, "1.6.1 patch".
- **Not taken:**
  - Polars (roadmap L5): no lookup gain over the index, a new dependency, and every module rewritten with output that
    must stay byte-identical across two dataframe libraries.
  - A Rust core (PyO3 and maturin, as in krewlyzer and gbcms): after the index, about 10 ms of Python logic per SV
    is left (an estimate); Rust would need one wheel per platform, each carrying about 80 MB of data until roadmap L4
    splits it, a Rust toolchain for contributors, and site, frame, fusion and MSK wording rewritten byte-identical.
  - 1.7.0 as the version: a minor adds opt-in features, and the index adds none.
- **Reopen when:** the benchmark (`docs/benchmarks.md`) shows that the Python logic left after the index dominates at
  100k SVs and that a run at that size matters (the hosted API, cohort runs).
- **Amends:** the reference-sets spec's R52 (1.7.0 was the polars port; now 1.6.1 is the index and 1.7.0 the pandas 3
  move, owner 2026-12-25) and roadmap L5.
