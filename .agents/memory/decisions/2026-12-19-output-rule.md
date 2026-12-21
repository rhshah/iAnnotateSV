# Output rule

- **Date:** 2026-12-19
- **Decision:** With today's input format, `_functional.txt` keeps its 15 columns (13 without `-c`) and
  `_Annotated.txt` its 25 (23), with names, order and values unchanged, except where a listed defect fix applies
  (each changed golden row names its defect). New results go in new columns after all of them, in both files. New
  inputs have their own outputs (VCF in gives annotated VCF out; the API returns JSON).
- **Source:** spec section 4 "Output rule"; `.agents/rules/output-contract.md` lists the columns.
