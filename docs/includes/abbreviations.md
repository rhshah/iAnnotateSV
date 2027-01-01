*[SV]: Structural variant: a rearrangement described by two breakpoints
*[UTR]: Untranslated region: the part of an exon outside the coding sequence
*[CDS]: Coding sequence: from the coding start (cdsStart) to the coding stop (cdsEnd)
*[IGR]: Intergenic region: a breakpoint outside every transcript
*[HGVS]: Human Genome Variation Society: the standard names for sequence variants
*[MANE]: Matched Annotation from NCBI and EMBL-EBI: Select is one transcript per gene
*[DGV]: Database of Genomic Variants, read from a UCSC table
*[COSMIC]: Catalogue Of Somatic Mutations In Cancer: Cancer Gene Census and fusion counts
*[LFS]: Git Large File Storage: holds the data files of 1 MB or more
*[GHCR]: GitHub Container Registry: publishes the Docker image ghcr.io/rhshah/iannotatesv
*[D1]: Auto mode read the frame from the zone column: always in frame; fixed in 1.4.0
*[D2]: RNA exon-edge breakpoints were exonic, with no frame (now --rna); fixed in 1.4.0
*[D3]: Off-by-one at each genePred start (0-based) vs 1-based input; fixed in 1.4.0
*[D4]: Some UTR distances used cdsStart where cdsEnd is needed; fixed in 1.4.0
*[D5]: Wrong intergenic distances and text, and a crash on pandas 2; fixed in 1.4.0
*[D6]: An unsupported or transcript-free chromosome crashed the run; fixed in 1.4.0
*[D7]: Unsafe -c transcript lookup (regex substring, no gene check); fixed in 1.4.0
*[D8]: Typos in FindAllTranscripts left stale distance values; fixed in 1.4.0
*[D9]: The intron loop read exonStarts past the last exon; fixed in 1.4.0
*[D10]: -rf crashed, and hg38 runs stopped on missing hg19-only files; fixed in 1.4.0
*[D11]: Not usable as a library; the igv command has no target; open (roadmap L1)
*[D12]: The 1.3.0 wheel and image shipped LFS pointer files, not data; fixed in 1.3.1
*[D13]: The repeat reader dropped the first row of the hg19 repeat file; fixed in 1.6.2
*[D15]: A chr prefix in the input emptied the repeat and DGV columns; fixed in 1.6.0
*[D16]: Auto mode took the first transcript, not the nearest site; fixed in 1.6.0
*[D17]: -d had no effect, and no breakpoint was a promoter; fixed in 1.6.0
*[D18]: Intron numbers on minus-strand transcripts were one too high; fixed in 1.6.0
*[D19]: A promoter on the 5′ side counted as a fusion partner; fixed in 1.6.0
*[D22]: A list kept a repeated gene's last row; a padded cell failed; fixed in 1.8.0
*[D23]: --rna: read strands did not pick between genes on two strands; fixed in 1.9.0
