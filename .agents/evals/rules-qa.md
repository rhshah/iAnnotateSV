# Rules check

A fresh agent, given only `AGENTS.md` and the rules it points to, must answer all seven questions below. Rerun this
check whenever `AGENTS.md` or `.agents/rules/` changes; edit the docs until all seven answers match.

1. Is genePred `txStart` 0- or 1-based here?
   Expected: 0-based in the file; `helper.ToOneBased` converts it at load, so every start the code compares is 1-based.
2. Where may a new output column go?
   Expected: after all existing columns, in both output files.
3. What must a commit that changes a golden contain?
   Expected: every changed row with its defect ID, or the DEC ID of the decision it follows, from `golden_diff.py`.
4. Where may logging be configured?
   Expected: only in `iAnnotateSV.main` and `AddExternalAnnotations.main`, never at import.
5. A commit changes `tests/test_external.py`. What must its message carry?
   Expected: a `Decisions:` trailer naming every active entry of `.agents/decisions.md` that governs the path
   (`decisions.py applies` lists them).
6. In review round 4 a reviewer finds a comment the change made stale. Is it fixed?
   Expected: yes; it is a `rule` finding, fixed at any round, with `Severity: rule`.
7. Two active decisions conflict. Who settles it?
   Expected: the owner, shown both entries; the dependent work waits and the answer becomes a new entry.
