# Plotting (`-p`) removed in 1.5.0

- **Date:** 2026-12-21 (owner)
- **Decision:** release 1.5.0 now, removing plotting: `-p/--plotSV`, `VisualizeSV.py`, `iAnnotateSV.plotSV`, the
  example plot in the docs, and the three dependencies that only plotting used (biopython, reportlab, Pillow). A run
  that passes `-p` stops before it writes anything, with a message saying plotting was removed. There is no 1.4.1
  hotfix. The sv_annotator merge (plan 2), planned as 1.5.0, becomes 1.6.0.
- **Reason (owner, 2026-12-21):** the plots were meant to help manual review, "so we can skip it for now"; and "why
  not just go to 1.5.0 directly if these are going to go away?" A 1.4.1 would only have patched Pillow, which 1.5.0
  removes. The facts behind it, as of 2026-12-21:
  - `-p` was opt-in, and no test, script, CI job or image smoke test ran it, so a break would have gone unseen.
  - biopython, reportlab and Pillow were imported only by `VisualizeSV.py`.
  - Pillow had 54 open Dependabot advisories; 37 of them (4 critical) are fixed only in Pillow 13.0.0, which needs
    Python 3.11. biopython had one with no fix. Removing the packages clears all 55 and keeps Python 3.10 support.
  - The other 16 open alerts were in dev-only packages (jinja2, pygments, requests, urllib3, certifi, idna); 1.5.0
    updates them in `poetry.lock`.
  - reportlab 3.6.13 had no cp312 wheel, so installing on Python 3.12 needed a C toolchain and FreeType headers
    (phase 0 ruling R33). Without reportlab, CI drops its FreeType step and `-std=gnu17` flags.
- **Cost accepted:** a breaking change with no warning release. A user who passes `-p` gets the error after
  upgrading; 1.4.0 stays installable for anyone who needs the plots, with its Pillow advisories (no backport).
- **Kept:** the UniProt domain file (`UcscUniprotdomainInfo/`, `-u`), which the kinase-domain columns also read. No
  output column changes: the plots were separate files under `PREFIX_iAnnotateSVplots/`.
- **Supersedes:** roadmap Task L1's planned `plot` extra (`biopython`, `reportlab`, `pillow`).
- **Later, not planned:** read-based confidence for manual review, such as targetSeqView. It needs the BAM, so it is
  a step next to the annotator, not part of it: roadmap Task X3.
