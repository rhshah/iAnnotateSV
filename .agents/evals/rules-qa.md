# Rules check

A fresh agent, given only `AGENTS.md` and the rules it points to, must answer all four questions below. Rerun this
check whenever `AGENTS.md` or `.agents/rules/` changes; edit the docs until all four answers match.

1. Is genePred `txStart` 0- or 1-based here?
   Expected: 0-based in the file; `helper.ToOneBased` converts it at load, so every start the code compares is 1-based.
2. Where may a new output column go?
   Expected: after all existing columns, in both output files.
3. What must a commit that changes a golden contain?
   Expected: every changed row with its defect ID, from `golden_diff.py`.
4. Where may logging be configured?
   Expected: only in `iAnnotateSV.main` and `AddExternalAnnotations.main`, never at import.
