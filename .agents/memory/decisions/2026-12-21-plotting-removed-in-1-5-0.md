# Plotting (`-p`) removed in 1.5.0

- **Date:** 2026-12-21 (owner)
- **Decision:** 1.5.0 (plan 2, Task 6b) removes plotting: `-p/--plotSV`, `VisualizeSV.py`, `iAnnotateSV.plotSV`, and
  the three dependencies that only plotting uses (biopython, reportlab, Pillow). From 1.5.0, `-p` stops the run with
  a message saying it was removed. 1.4.x keeps `-p`; the 1.4.1 hotfix updates the flagged dependencies instead.
- **Reason (owner, 2026-12-21):** the plots were meant to help manual review, "so we can skip it for now". The facts
  behind it, as of 2026-12-21:
  - `-p` is opt-in, and no test, script, CI job or image smoke test runs it, so a break would go unseen.
  - biopython, reportlab and Pillow are imported only by `VisualizeSV.py`; Pillow comes in only through reportlab
    and its own pin.
  - Pillow had 54 open Dependabot advisories; 37 of them (4 critical) are fixed only in Pillow 13.0.0, which needs
    Python 3.11. biopython had one with no fix.
  - reportlab 3.6.13 has no cp312 wheel, so installing on Python 3.12 needs a C toolchain and FreeType headers
    (phase 0 ruling R33). Removing reportlab ends that.
- **Supersedes:** roadmap Task L1's planned `plot` extra (`biopython`, `reportlab`, `pillow`).
- **Kept:** the UniProt domain file (`UcscUniprotdomainInfo/`), which the kinase-domain columns also read. No output
  column changes: the plots were separate files under `PREFIX_iAnnotateSVplots/`.
- **Not taken:** removing it in the 1.4.1 hotfix, because a patch release would drop a flag that users may call.
- **Later, not planned:** read-based confidence for manual review, such as targetSeqView. It needs the BAM, so it is
  a step next to the annotator, not part of it: roadmap Task X3.
