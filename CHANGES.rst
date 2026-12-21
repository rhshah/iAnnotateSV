## v0.0.2
RS:Added funtionality to visualize SV, though not clean, but a start.
## v0.0.3
RS:Added funtionality to add annotation of repeat regions, cosmic census and database of genomic variants (DGv)
## v0.0.4
RS:Added logging
## v0.0.6
RS:Addition of coloredlogs and some trivial bug fixes
## v1.0.3
RS:Added Functionality to use multiple tracks to annotate.
## v1.0.4
Minor Bug fixes
v1.0.5
Major Bug Fix:
Did not assign intron number properly in some cases and that might give wrong annotation
## v1.0.6
RS:Added functionality to get counts of events from Cosmic Fusion Export.
## v1.0.7
Updated to have no padding and proper transcript selection
## v1.0.8
Removing TIMM23B for proper annotation of RET-NCOA4
## v1.0.9
RS:Added functionality to kinase domain involvement in the annotation
## v1.2.0
RS:Bug fix for running auto selection mode and upgrading requirements
## v1.2.1
GJ:Bug fix for selection of transcript, error when MT chromosome. 
## v1.3.0
RS: Adding generate_fusion_peptides Utilities and update for python 3
## v1.3.1
RS:Bug fix release; annotation output is unchanged. The wheel and the Docker image now contain the reference data (1.3.0 shipped Git LFS pointer files instead of data), and the image is built from the wheel. The DGV file holds only the five columns read, DGV is read by a header-based reader, and --dgvFile still accepts full UCSC files. Importing the package no longer configures logging, so the run log <prefix>_iAnnotateSV.log is now written to the output folder (the import-time setup had silently disabled it). Passing -rf no longer fails with NameError.
