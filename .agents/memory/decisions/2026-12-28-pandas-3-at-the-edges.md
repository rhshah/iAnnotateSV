# 1.7.0 moves to pandas 3 at the edges; the library API (roadmap L1) waits for 2.0.0

- **Date:** 2026-12-28 (owner)
- **Decision:** 1.7.0 moves to pandas 3.1.2 and numpy 2.4.6 on Python 3.11 or newer, with output unchanged (TSV byte
  for byte, JSON and XLSX the same values and types). The code changes only where pandas 3 breaks or where a cell is
  written into a typed column: the external step builds one list per column and assigns it once
  (`Cosmic_Fusion_Counts` as `object`, so a count stays a number), the appended fact columns are built from one list
  per row, the SV file is read once and the three outputs are written by one function, every read passes
  `keep_default_na` as a bool, and the repeat labels keep the file's text. It ships in two pull requests: the
  refactor on pandas 2.2.2, then the dependency move. The design was
  `docs/superpowers/specs/2026-12-28-pandas-3-design.md`, deleted with its plan in the second pull request
  (`.agents/rules/docs.md`); this record and git history keep what it decided.
- **Reason:**
  - pandas 3 refuses `keep_default_na='True'`, and with its string dtype a COSMIC count written cell by cell into a
    text column raises `TypeError`; writing the count as text would change the JSON (a number becomes a string).
  - Lists built first and assigned once write no cell into a typed column anywhere in the two steps, put each
    column's value in one place (where 2.0.0's separators change), and give per-SV values the shape a later
    `annotate()` returns.
  - An independent review narrowed the work: no fixed types on the SV reads, no change to the transcript pick, no
    reference-load rework.
  - The owner: "Yes lets do it meticulously and make sure to keep code hygiene".
- **Not taken:**
  - Patching the break where it is (write the count as text, or make only that column `object`): text changes the
    JSON; the `object` patch keeps the cell-by-cell writes that 2.0.0's separator change would rework anyway.
  - Roadmap L1 (an importable package with `annotate()`) now: profile and settings resolution change in 1.8.0 and the
    defaults and separators in 2.0.0, so an API published in 1.7.0 would break twice, and L1's in-memory pipeline
    carries output risk that should not ship with a dependency move. Roadmap L1 lists what it needs.
- **Reopen when:** 2.0.0 has shipped; L1 then starts from the pieces listed in the roadmap.
