# Changelog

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

## v1.0.5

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

RS: Adding generate\_fusion\_peptides Utilities and update for python 3

## v1.3.1

RS:Bug fix release; annotation output is unchanged. The wheel and the Docker image now contain the reference data (1.3.0 shipped Git LFS pointer files instead of data), and the image is built from the wheel. The DGV file holds only the five columns read, DGV is read by a header-based reader, and --dgvFile still accepts full UCSC files. Importing the package no longer configures logging, so the run log `<prefix>_iAnnotateSV.log` is now written to the output folder (the import-time setup had silently disabled it). Passing -rf no longer fails with NameError.

## v1.4.0

RS:Breakpoint annotation fixes D1-D10, listed in docs/superpowers/specs/2026-12-03-sv-annotation-findings-and-strategy.md (section 2). Output values change, so the golden files moved; each changed golden row is named with its defect in its commit.

RS:Without -c (auto mode) the intron frame is read from the frame column; before, every intron-to-intron fusion and every intragenic exon deletion or duplication was reported as in frame (D1, D8).

RS:genePred start coordinates are converted to 1-based once at load (D3). A breakpoint on the base just left of an exon (in genomic coordinates) is no longer called exonic. Distances measured from a start grow by 1 bp: intron distances "X before exon N" on + transcripts and "X after exon N" on - transcripts (the only golden cells that moved), and 5'-UTR distances on + and 3'-UTR distances on - (measured from the coding start; the goldens' Kb-rounded values do not show it). "X after exon N" on + and "X before exon N" on - do not change. The intron loop no longer reads past the last exon (D9).

RS:3'-UTR distances on + transcripts and 5'-UTR distances on - transcripts are measured from the coding end, so their "after coding stop" and "before coding start" values change (D4).

RS:An intergenic breakpoint names the nearest transcript before or after it, with the right distance and text, as an "IGR:" row, and no longer crashes on pandas 2 (D5).

RS:A breakpoint on an unsupported chromosome (for example MT or a GL/KI contig) or on a chromosome with no transcripts gives a "-" row (gene, transcript, site and fusion "-") instead of stopping the run, with or without -c (D6).

RS:With -c and a breakpoint transcript file, the kinase domain columns use each breakpoint's own transcript; before, the kinase step read that file as a gene list and crashed (D6).

RS:-rf is honoured; before it raised NameError (D10).

RS:An hg38 run no longer stops on the missing hg19-only repeat, DGV and UniProt files: those columns are written empty and one warning names each missing file (D10).

RS:Every data path given on the command line (-rf -rr -dgv -cc -cct -u -c) is checked before annotating: a missing file stops the run with a message naming it, and a Git LFS pointer is refused. AddExternalAnnotations run on its own checks its paths the same way (D10).

RS:New flag --rna: a breakpoint on an exon edge with an intron on that side is described as "Junction of G(s): after|before exon N" and takes the frame of the adjacent intron; outer edges of the first and last exon are not junctions; without --rna nothing changes (D2).

RS:New flag --no-external: skips the repeat, DGV, COSMIC and kinase-domain annotations and writes only \_functional.txt (no \_Annotated.txt, .xlsx or .json); with -c the two kinase columns are still present and empty.

RS:New flag AddExternalAnnotations --missing-ok: a missing repeat or DGV file reads as empty; iAnnotateSV passes it, so a build without those files still runs.

RS:With -c, the file may be a breakpoint transcript file with the columns gene, transcript and id; the id1 and id2 columns of the SV table pick each breakpoint's transcript. Ids are read as text (001 and 1 stay different) and each id is listed once (else the run stops naming the ids); an id the file does not list, or a transcript that does not cover the breakpoint, falls back to the gene rule with a warning naming it (D7).

RS:A listed transcript id matches without its trailing version (.14) on both sides, in a breakpoint transcript file, in a gene-mode -c list and in the kinase step (D7).

RS:The Ensembl hg38 transcript table (references/ensembl\_hg38.sv.table.txt.gz, unversioned ENST ids) is shipped, for -rf with --rna.

RS:Users of the msk-target branch should switch to --rna plus a breakpoint transcript file.

## v1.5.0

RS:Plotting is removed: -p/--plotSV, the VisualizeSV module and the biopython, reportlab and Pillow dependencies. A run that passes -p stops with a message before writing anything; 1.4.0 is the last release that draws plots. The UniProt file (-u) is still read for the kinase-domain columns. Annotation output is unchanged.

RS:Installing on Python 3.12 no longer needs a C compiler or FreeType (reportlab 3.6.13 had no 3.12 wheel).

RS:poetry.lock updates the dev-only packages jinja2, pygments, requests, urllib3, certifi and idna to the versions their security advisories name.

RS:Each release gets a GitHub Release, with its CHANGES.md section as the notes.

## v1.6.0

RS:The docs are now a Zensical site on GitHub Pages (https://rhshah.github.io/iAnnotateSV/), versioned with mike (dev and stable). Read the Docs is retired.

RS:Sphinx and its files are removed (this also removes docutils, the subject of two Dependabot alerts). README.md replaces README.rst and docs/README.md.

RS:CHANGES.rst is now CHANGES.md.

RS:sv\_annotator is merged into iAnnotateSV, and one run writes both tools' results, on hg19 and hg38. S1: every fact and every word about a breakpoint is on the one transcript iAnnotateSV chose for its site. S2: exon and intron numbers, c. positions, coding bounds and kinase ranges come from the transcript model and fields, never from re-parsed site text. S3: no VEP and no Ensembl REST; the only network call is OncoKB, with a token. S4: kinase status is computed in a plain loop, so the kinase sentence is no longer lost in Python 3. S5: cytobands for hg38 as well as hg19, and kinase domains placed on the reference in use from c. numbers. S6: EGFR vIII, CTD and KDD come from the exon numbers, not from a search of the finished Note.

RS:New columns after all existing ones in \_functional.txt and \_Annotated.txt (existing columns unchanged): the facts svtype, cdna1, cdna2, cytoband1, cytoband2, oncokb\_known\_fusion, oncokb\_oncogenic, oncokb\_highest\_level, oncokb\_source, then the MSK profile's Note, Annotation, Position and oncokb\_sv\_type (module AnnotateFactsAndProfile). New options: --profile msk|none (default msk; none leaves out the four profile columns), --oncokb-token (else ONCOKB\_TOKEN) and --oncokb-url. Without a token the OncoKB columns are empty with one warning and the MSK wording reads the January 2019 list. The MSK kinase domains are placed on the build in use once per run, from the kinase table's own transcripts. Use -c iAnnotateSV/data/profiles/msk/canonical\_transcripts.tsv to match sv\_annotator; tests/fixtures/sv\_annotator/known\_differences.tsv lists every difference from its own output.

RS:New modules SiteFacts and Cytoband: for a breakpoint on a transcript, the HGVS c. position, computed from the transcript model (as a breakpoint's cDNA, a UTR, non-coding or out-of-transcript position is written chrN:g.POS), the exon or intron number, the coding bounds, the SV type of a breakpoint pair, and the hg19 cytoband. The MSK profile's kinase domains are now in c. numbers, data/profiles/msk/kinase\_domains\_cds.tsv (scripts/kinase\_to\_cds.py).

RS:New module MskReport: sv\_annotator's wording rules (main/models.py, main/annotation.py, main/notes.py at commit de479f1, MIT) ported to Python 3 as the MSK profile's Note, Annotation, Position and oncokb\_sv\_type for one SV, with the wording copied exactly. Where sv\_annotator raised (genes not on the panel, both breakpoints non-coding, no cytoband, no transcript model) the four values are empty and one warning names the SV.

RS:New module Profile loads the MSK profile; its one canonical transcript list, data/profiles/msk/canonical\_transcripts.tsv (scripts/build\_msk\_canonical.py), takes cv6's transcript where cv6 and sv\_annotator's list disagree (canonical\_differences.tsv lists those genes).

RS:Data imported from sv\_annotator (commit de479f1, MIT licence in licenses/sv\_annotator-LICENSE.txt): the MSK profile files under iAnnotateSV/data/profiles/msk/ (canonical RefSeq transcripts, hotspot and tumour-suppressor genes, hg19 kinase-domain ranges, the OncoKB fusion list of January 2019) and the hg19 cytobands in iAnnotateSV/data/cytoband/cytoband\_hg19.tsv. Its 157-SV test spreadsheet becomes the test oracle tests/fixtures/sv\_annotator/oracle.tsv. The test slices of the UniProt table now keep only the domain rows the kinase step reads.

RS:New module OncoKB: looks structural variants up in OncoKB (POST annotate/structuralVariants, 100 per request) with the token the host gives it; a failed request gives an empty result and one warning, and the token is never logged.

RS:hg38 cytobands, iAnnotateSV/data/cytoband/cytoband\_hg38.tsv, built from UCSC's cytoBand file by scripts/build\_hg38\_cytoband.py. On hg38 the repeat, DGV and kinase-domain external columns stay empty until roadmap Task L4. The wheel carries sv\_annotator's licence as iAnnotateSV/licenses/sv\_annotator-LICENSE.txt.

RS:The input's SV type is honoured: an SV file with an SV\_Type column (else an svtype column) holding DEL, DUP, INV, TRA, BND or the full names, any case, gives that type to the svtype column, the MSK wording and the OncoKB query; without the column, or for an empty or unknown value (one warning per run, naming the values), the type is inferred from the chromosomes and read strands as before.

RS:MSK kinase domains for Ensembl and RNA runs: when the reference in use lacks a kinase table transcript (an Ensembl -rf table, as in the --rna workflow), the domain is placed on the build's shipped RefSeq table (references/.sv.table.txt), so an EML4-ALK RNA fusion run gets its Note, Annotation and Position ("includes the kinase domain of ALK") instead of empty profile columns. Only when neither table places the domain are the profile columns empty, with a warning that says to pass -rf a table that has the transcript; a shipped table that is missing, or a Git LFS pointer in a clone without LFS, is skipped with one warning naming it instead of ending the run. The Note's opening words drop (ENST...) ids as they drop (NM\_...) ones.

RS:OncoKB: --oncokb-url accepts only https:// URLs (the token is never sent in clear text; the error quotes neither the URL nor the token), and an OncoKB oncogenic or highest-level value holding anything other than letters, digits, space, underscore or hyphen is written empty with one warning, so it cannot run as a formula in the XLSX. The docs page docs/guides/msk-profile.md and the security rule now list exactly what a query sends: the two gene names, the SV type, the functional-fusion flag and the query's index in its batch.

RS:Chromosomes written with a chr prefix (chr7 instead of 7) keep their repeat and DGV annotations; before, those four columns came out empty, with one DGV warning per breakpoint, and the run still exited 0 (D15). The repeat and DGV lookups now strip chr through helper.StripChr, as the cytoband and MSK kinase-domain lookups do, so input written either way gives the same output in every column but chr1 and chr2.

RS:Auto mode (no -c) picks each breakpoint's transcript by the lowest zone (exon, intron, 3'-UTR, 5'-UTR, promoter), then the nearest site in that zone, then the first in the reference table (D16). From 1.3.0 to 1.5.0 the nearest-site rule failed on pandas 2 and every breakpoint with two or more transcripts took the first one in the table, so outputs without -c can change: 13 of the 132 SVs in bigTestData.txt name another transcript. Runs with -c do not change. An EML4-ALK RNA run on the Ensembl table without -c now names ENST00000318522 and ENST00000389048 and gets its MSK columns. Because each breakpoint is picked on its own, an SV whose two coding breakpoints land on two transcripts of one gene (3 of those 132) gets empty Note, Annotation, Position and oncokb\_sv\_type, with one warning saying to pass -c, instead of a Note that describes two isoforms ("includes the kinase domain of AXL and does not include the kinase domain of AXL"); the fact columns read the reference row the site was described on, even where two rows share a transcript name.

RS:-d/--distance works again (D17): it is the promoter length, the bases upstream of each transcript's transcription start (before txStart on +, after txEnd on -; default 3000), so breakpoints there are described as "Promoter of GENE(s):X from tx start" (zone 5), with X the distance from the transcription start on both strands. From 2017 to 1.5.0 -d had no effect and no breakpoint was ever a promoter. The downstream flank (past a transcript's 3' end) is never a promoter; it stays intergenic or another transcript's site. -d 0 turns promoters off, and a negative or fractional -d stops the run with a usage error. A promoter is the last zone: without -c any exon, intron or UTR wins over another transcript's promoter, and with -c a gene whose only hits are promoters is taken only when no candidate gene has an exon, intron or UTR hit (the listed transcript of the chosen gene still wins, even at its promoter and over another gene's exon, intron or UTR: hg19 11:2163205 with cv6 lists IGF2 and is now "Promoter of IGF2(-):851bp from tx start", where 1.5.0 gave INS-IGF2's 3'-UTR; a -c breakpoint file's transcript applies first, before this gene rule, even where its hit is its promoter). Outputs can change: in the hg19 bigTestData run (with or without -c) 5 of 132 SVs move from IGR to Promoter of C1orf229 or SNAR-E, with their fusion text unchanged (D19); the testData (cv6) run does not change. Promoter text now differs from sv\_annotator's, whose iAnnotateSV called both flanks promoter and measured from txStart. Its oracle rows, run with -c the MSK list, compared on gene1, gene2, site1, site2, fusion, Note, Annotation and Position: row 31, site2 is "3'-UTR of PKD1(-):499bp after coding stop" (sv\_annotator "Promoter of TSC2(+):41Kb", past TSC2's 3' end), so gene2 and fusion (- here, "Deletion within transcript" there) differ too, site1 differs by 1 bp (D3), and gene1, Note, Annotation and Position match; row 37, site1 differs (TP53BP1 32bp here, 86Kb there), gene2 and site2 differ as before 1.6.0 (the -c gene rule names MAP1A, sv\_annotator RNU6-28P), and gene1, fusion, Note, Annotation and Position match; row 70, site2 differs (SOCS1 578bp here, 2Kb there), and gene1, gene2, site1, fusion, Note, Annotation and Position match; row 92, site1 differs (TERT 6bp here, 42Kb there) and site2 by 1 bp (D3), and gene1, gene2, fusion, Note, Annotation and Position match.

RS:Intron numbers follow the transcript on minus-strand genes too (D18): the intron number kept for an intron breakpoint (and for an --rna junction, the intron it faces) was one higher on a - transcript, intron 20 for "Intron of ALK(-):1bp before exon 20", which lies in intron 19. The number is not an output column and the site text was already right; the fusion text uses it only to tell a deletion, duplication or inversion within one intron from one of N exons, and there the error cancelled unless the two breakpoints fell in introns of transcripts of opposite strands that share a gene name: only then can the fusion text change. The goldens and the MSK columns (which count introns themselves) do not change.

RS:A promoter on the 5'-partner side is not part of a fusion unless another transcript of its gene holds the breakpoint in its body (D19): between two genes, a promoter breakpoint on the side whose read keeps the gene's 5' end (a + transcript with read strand 0, a - transcript with read strand 1) keeps only DNA upstream of that transcript, so where no other transcript of the gene (same chromosome and strand) has the breakpoint between its txStart and txEnd, that transcript's start and exons go to the other piece and the fusion column gives - for it instead of Transcript Fusion, Protein Fusion or Antisense Fusion. Where another transcript does, the side counts as before: that happens with -c or a breakpoint file, when the listed transcript has the breakpoint in its promoter and another transcript of the gene on the same chromosome and strand holds it in its body (without -c a body hit is picked before a promoter). The gene, transcript and site columns still describe the chosen transcript. A promoter on the other side (the 3' partner, as in a TERT promoter swap) and a promoter within one gene (a deletion from a gene's promoter into its intron stays Deletion within transcript) count as before. In the hg19 bigTestData run the two SNAR-E promoter rows keep fusion - (with D17 alone they read Transcript Fusion {SNAR-E:CASP8}); on sv\_annotator's oracle rows 44 and 57 (RTP5 and ABL1 promoters) the fusion is - where sv\_annotator wrote "Protein Fusion: mid-exon {RTP5:PDCD1}" and "Transcript Fusion {ABL1:BCR}". Note, Annotation and Position do not change; with an OncoKB token a row whose fusion this turns into - is queried as not a functional fusion, with gene1 and gene2 as its genes. With -c, its kinase\_domain1 and kinase\_domain2 are empty, as for any row with fusion - (oracle row 57: kinase\_domain2 was Kinase Domain Not Included).

## v1.6.1

RS:Faster runs: transcript, repeat, DGV and kinase-domain lookups go through a sorted index instead of scanning the whole table for each breakpoint, the COSMIC files are read once and the output table is built once. On 1,000 SVs a run is 39 times (without -c) and 41 times (with -c and the cv6 list) faster than 1.6.0, and on 10,000 SVs 37 and 42 times faster. Output is unchanged for valid files, and custom files that 1.6.0 read now stop the run with a message naming the file (out of range means outside -2^63 to 2^63 - 1): a -rr file with ragged lines, fewer than three columns, a non-integer or out-of-range coordinate, or a NUL byte; a -cct file without its Gene1, Gene2 or Counts column; a -u file without a needed column, with a non-numeric, fractional or out-of-range coordinate, or with a row whose chromStart is greater than its chromEnd; a -dgv file with an out-of-range coordinate; and a -rf table with a fractional or out-of-range coordinate. A -cct file with only its header line now gives empty counts, where 1.6.0 crashed. Measurements are in docs/benchmarks.md.

## v1.6.2

RS:The first repeat of the hg19 repeat file is now reported (D13): the repeat reader always skipped a file's first line as a header, but the bundled file has none, so AluSp at chr1:16,777,161-16,777,470 never appeared in the repName-repClass-repFamily columns. A -rr file's first line is now read as a repeat, unless it has fewer than three fields or its start or end (the second and third fields) is not an integer, as in a header line such as chrom, start, end; such a line is still skipped. Read as a repeat, the first line is checked like every other line, so a custom file whose first line is a malformed repeat (a different number of fields, or a start or end out of int64's range) stops the run with a message naming the file, where 1.6.1 skipped that line, and so does a file whose only line is a repeat that is not text. The goldens do not change: no SV in them falls in that repeat.

RS:A -rr file with fewer than three columns still stops the run with a message naming the file, now the one for start and end columns that cannot be read; the separate check that gave it its own message is gone, as it changed only the wording.

RS:A repeat no longer covers the base before it (D20): the starts in a -rr file are 0-based, as in UCSC's rmsk table that the bundled hg19 file comes from, but the reader used them as 1-based, so a breakpoint on the base just before a repeat got that repeat in the repName-repClass-repFamily columns. The reader now adds 1 to every start, as main does for the transcript table's starts. A custom -rr file must keep 0-based starts; one written with 1-based starts now misses the first base of each repeat. In the goldens two breakpoints lose a repeat: 22:29683881 (AluJr-905-+, in both) and 18:57571701 (L2c-186--, in the auto golden).

RS:A DGV entry no longer covers the base before it (D21): the starts in a -dgv file are 0-based, as in UCSC's DGV table that the bundled hg19 file is slimmed from (nsv467961 starts at 201285711 in the file and at 201,285,712 on GRCh37 in dbVar), but the reader used them as 1-based, so a breakpoint on the base just before an entry got that entry in the DGv\_Name-DGv\_VarType columns. The reader now adds 1 to every start. A custom -dgv file must keep 0-based starts; one written with 1-based starts now misses the first base of each entry. In the auto golden two breakpoints lose one DGV entry each: 12:12026485 (esv29239-Loss) and 3:162764901 (esv2726145-Deletion).

## v1.7.0

RS:Needs Python 3.11 or newer, and runs on pandas 3.1.2 and numpy 2.4.6 (from pandas 2.2.2 and numpy 2.1.0). Output is unchanged: the TSV and JSON files byte for byte, and the XLSX files cell for cell. A repeat label keeps the -rr file's text where pandas 3 would read a column as numbers or booleans (a score written 007, a column of TRUE and false). A -rr start or end from 2^63 to 2^64 - 1 still stops the run with a message naming the file; the reason in that message is now pandas' own.

RS:Log lines: each SV's progress line reads "Processing chr1:pos1\>chr2:pos2 (gene1, gene2)"; an input with no SV logs "File ... does not have any structural variants to annotate." with the module's prefix; the "Reading Structural Variant File" line is gone; and the DGV read's "Finished Reading" line gets the module's prefix. AddExternalAnnotations.py run on its own, on a file whose data rows each have one field more than its header (so pandas makes the first column the row index), now gives each row its own annotations, where every row sharing an index value got the last such row's; iAnnotateSV.py never writes such a file.

## v1.8.0

RS:A -c gene list is read once, for the transcript pick and the kinase step alike: each cell is trimmed of spaces, and a gene listed twice keeps its first row, with one warning naming the repeated genes. Before, the pick kept a repeated gene's last row and the kinase step its first, and a padded cell never matched (D22). A list without columns named Gene and Transcripts (a header such as gene, transcript, or none) stopped a run with a UniProt file in the kinase step (AttributeError), and is now annotated. The kinase step now takes a list's second column as the transcript, where it read the column named Transcripts. No golden changes.

RS:Profiles are manifests on a reference set, read at run start. Two new ones are opt-in: --profile legacy (the 2015 tables, no transcript list, no MSK wording: what --profile none gives) and --profile msk-legacy (--profile msk with sv\_annotator's list, profiles/msk/canonical\_transcripts.tsv: sv\_annotator parity). A run without --profile, --profile msk and --profile none give the same output as before; none is now another name for legacy. The 2015 tables form the reference set refseq-2015 and stay where they are.

RS:-a now does something: it drops the profile's transcript list, so --profile msk-legacy -a gives the default run's output. -c wins over -a, with one warning.

RS:At run start the log names the profile, the reference set and every file read from them, each with its sha256; a shipped file whose sha256 differs from its manifest gets one warning. A fit check compares the transcript lists and the MSK wording's gene lists with the table: a misfit in your own list passed with -c, or against your own table passed with -rf (a file in the package data counts as shipped), gets one warning per kind, with counts and up to 10 names; the known misfits of the shipped files are logged once, as counts at INFO, with the names at DEBUG. A misfit never stops the run.

RS:A build other than hg18, hg19 or hg38 now stops the run with "Please enter correct reference file version", exit status 1, with or without -v; before 1.8.0 a run without -v went on; with -rf and --no-external it wrote output, otherwise it crashed.

RS:An input with no SV now gets an \_Annotated file (TSV, JSON and XLSX) with all its columns and no row; it used to get a copy of the \_functional file without the ten external columns, so a later step that reads one of those columns by name failed on that sample. Such a run still ends with exit status 0 and the warning "File ... does not have any structural variants to annotate.", and the external step still reads no data file for it. Called from Python, AddExternalAnnotations.main now returns for such an input instead of exiting the process.

## Unreleased

RS:The hg19 repeat file now ships in a compact form, data/repeat\_region/hg19\_repeatRegion.npz, and it is the default -rr file; hg19\_repeatRegion.tsv is no longer in the package. The bundled files give the same output as before. Until 2.0.0, a -rr path (or AddExternalAnnotations.py -r) to a hg19\_repeatRegion.tsv that does not exist reads the hg19\_repeatRegion.npz beside it, with one warning.

RS:-rr and -dgv, and AddExternalAnnotations.py -r and -d, take a .npz file as well as the text form. iAnnotateSV/ResourceIntervals.py converts a repeat or DGV file both ways (to-npz and to-text); to-text gives the bundled hg19 repeat file's text back byte for byte.

RS:Your own repeat\_region/BUILD\_repeatRegion.tsv in IANNOTATESV\_DATA\_DIR, for any build (hg19, hg38 or hg18), is no longer read by default, as the default -rr file name now ends in .npz: an hg19 run reads the bundled file instead, and on hg38 and hg18 the repeat columns are empty, with the warning that the file does not exist for the build. Convert yours (ResourceIntervals.py to-npz repeat) to BUILD\_repeatRegion.npz in the same folder, or pass it with -rr.

RS:The hg19 repeat file saves about 23 MB in the wheel: its text took 59.1 MB of the 1.8.0 wheel, compressed, and its .npz takes about 36 MB. The new set refseq-2026-12 adds about 9 MB, compressed.

RS:With --rna, where genes on both strands cover a breakpoint between their txStart and txEnd, the read strands now pick the gene that can pair with the other breakpoint (D23, issue \#62); before, the strands played no part in the pick. A transcript the breakpoint file lists still wins, and runs without --rna do not change.

RS:--profile default is new, and opt-in until 2.0.0: the transcript tables of the new set refseq-2026-12, its MANE Select transcripts as the transcript list, and no MSK wording. The set has hg19 and hg38; on hg18 the run stops. A run without --profile, and --profile msk, msk-legacy, legacy and none, do not use the new set. In a clone, --profile default needs the set's table of the build from Git LFS.

RS:The new reference set refseq-2026-12 holds the NM\_ and NR\_ transcripts of UCSC's ncbiRefSeqCurated on chr1-22, X and Y for hg19 and hg38, with each transcript's versioned accession and MANE mark (MANE v1.5), a MANE Select list per build, and the COSMIC files with this set's gene names.

RS:scripts/build\_reference\_set.py builds a reference set: fetch downloads the pinned files and checks their sha256, and build writes the tables, the lists, the COSMIC files and set.json from them and from files of the repository.
