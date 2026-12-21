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
## v1.4.0
RS:Breakpoint annotation fixes (D1-D10 in docs/superpowers/specs/2026-12-03-sv-annotation-findings-and-strategy.md, section 2). Output values change, so the golden files moved. Frame: without -c (auto mode) the frame is now read from the intron's frame column; before, every intron-to-intron fusion and every intragenic exon deletion or duplication was reported as in frame (D1, D8). Intron and exon sites: genePred start coordinates are converted to 1-based once at load, so a breakpoint on the last intron base before an exon is no longer called exonic, and intron distances ("Intron of G(s):X after exon N") are 1 bp larger (D3, D9). UTR distances: 3'-UTR on the + strand and 5'-UTR on the - strand are measured from the coding stop or start on the correct side, so "after coding stop" and "before coding start" distances change (D4). Intergenic rows: the nearest gene before or after the breakpoint is chosen, with the right distance and text, and no crash on pandas 2 (D5). With -c, a breakpoint in an intergenic region or on an unsupported chromosome (for example MT) gives a "-" row instead of a crash (D6). The -rf option is honoured; before it raised NameError (D10). New flag --rna: a breakpoint on an exon edge with an intron on that side is described as "Junction of G(s): after|before exon N" and takes the frame of the adjacent intron; outer edges of the first and last exon are not junctions; without --rna nothing changes. New flag --no-external skips the repeat, DGV, COSMIC and kinase annotation and writes no _Annotated.txt, .xlsx or .json. New flag AddExternalAnnotations --missing-ok. With -c, the file may now be a breakpoint transcript file with the columns gene, transcript and id (id1 and id2 in the input table pick the row's transcripts); ids are read as text, and a transcript id with a version suffix matches a table without versions. The kinase domain columns use the breakpoint's own transcript in this mode. The Ensembl hg38 table (ensembl_hg38.sv.table.txt.gz) is shipped. An hg38 run no longer stops on the missing hg19-only repeat, DGV and UniProt files: those columns are written empty and one warning names each missing file. Every data path given on the command line is checked before annotating. Users of the msk-target branch should switch to --rna plus a breakpoint transcript file.
