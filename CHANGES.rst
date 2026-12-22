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
RS:Breakpoint annotation fixes D1-D10, listed in docs/superpowers/specs/2026-12-03-sv-annotation-findings-and-strategy.md (section 2). Output values change, so the golden files moved; each changed golden row is named with its defect in its commit.
RS:Without -c (auto mode) the intron frame is read from the frame column; before, every intron-to-intron fusion and every intragenic exon deletion or duplication was reported as in frame (D1, D8).
RS:genePred start coordinates are converted to 1-based once at load (D3, D9). A breakpoint on the base just left of an exon (in genomic coordinates) is no longer called exonic. Distances measured from a start grow by 1 bp: intron distances "X before exon N" on + transcripts and "X after exon N" on - transcripts (the only golden cells that moved), and 5'-UTR distances on + and 3'-UTR distances on - (measured from the coding start; the goldens' Kb-rounded values do not show it). "X after exon N" on + and "X before exon N" on - do not change. The intron loop no longer reads past the last exon (D9).
RS:3'-UTR distances on + transcripts and 5'-UTR distances on - transcripts are measured from the coding end, so their "after coding stop" and "before coding start" values change (D4).
RS:An intergenic breakpoint names the nearest transcript before or after it, with the right distance and text, as an "IGR:" row, and no longer crashes on pandas 2 (D5).
RS:A breakpoint on an unsupported chromosome (for example MT or a GL/KI contig) or on a chromosome with no transcripts gives a "-" row (gene, transcript, site and fusion "-") instead of stopping the run, with or without -c (D6).
RS:With -c and a breakpoint transcript file, the kinase domain columns use each breakpoint's own transcript; before, the kinase step read that file as a gene list and crashed (D6).
RS:-rf is honoured; before it raised NameError (D10).
RS:An hg38 run no longer stops on the missing hg19-only repeat, DGV and UniProt files: those columns are written empty and one warning names each missing file (D10).
RS:Every data path given on the command line (-rf -rr -dgv -cc -cct -u -c) is checked before annotating: a missing file stops the run with a message naming it, and a Git LFS pointer is refused. AddExternalAnnotations run on its own checks its paths the same way (D10).
RS:New flag --rna: a breakpoint on an exon edge with an intron on that side is described as "Junction of G(s): after|before exon N" and takes the frame of the adjacent intron; outer edges of the first and last exon are not junctions; without --rna nothing changes (D2).
RS:New flag --no-external: skips the repeat, DGV, COSMIC and kinase-domain annotations and writes only _functional.txt (no _Annotated.txt, .xlsx or .json); with -c the two kinase columns are still present and empty.
RS:New flag AddExternalAnnotations --missing-ok: a missing repeat or DGV file reads as empty; iAnnotateSV passes it, so a build without those files still runs.
RS:With -c, the file may be a breakpoint transcript file with the columns gene, transcript and id; the id1 and id2 columns of the SV table pick each breakpoint's transcript. Ids are read as text (001 and 1 stay different) and each id is listed once (else the run stops naming the ids); an id the file does not list, or a transcript that does not cover the breakpoint, falls back to the gene rule with a warning naming it (D7).
RS:A listed transcript id matches without its trailing version (.14) on both sides, in a breakpoint transcript file, in a gene-mode -c list and in the kinase step (D7).
RS:The Ensembl hg38 transcript table (references/ensembl_hg38.sv.table.txt.gz, unversioned ENST ids) is shipped, for -rf with --rna.
RS:Users of the msk-target branch should switch to --rna plus a breakpoint transcript file.
## v1.5.0
RS:Plotting is removed: -p/--plotSV, the VisualizeSV module and the biopython, reportlab and Pillow dependencies. A run that passes -p stops with a message before writing anything; 1.4.0 is the last release that draws plots. The UniProt file (-u) is still read for the kinase-domain columns. Annotation output is unchanged.
RS:Installing on Python 3.12 no longer needs a C compiler or FreeType (reportlab 3.6.13 had no 3.12 wheel).
RS:poetry.lock updates the dev-only packages jinja2, pygments, requests, urllib3, certifi and idna to the versions their security advisories name.
RS:Each release gets a GitHub Release, with its CHANGES.rst section as the notes.
## Unreleased
RS:sv_annotator is merged into iAnnotateSV, and one run writes both tools' results, on hg19 and hg38. S1: every fact and every word about a breakpoint is on the one transcript iAnnotateSV chose for its site. S2: exon and intron numbers, c. positions, coding bounds and kinase ranges come from the transcript model and fields, never from re-parsed site text. S3: no VEP and no Ensembl REST; the only network call is OncoKB, with a token. S4: kinase status is computed in a plain loop, so the kinase sentence is no longer lost in Python 3. S5: cytobands for hg38 as well as hg19, and kinase domains placed on the reference in use from c. numbers. S6: EGFR vIII, CTD and KDD come from the exon numbers, not from a search of the finished Note.
RS:New columns after all existing ones in _functional.txt and _Annotated.txt (existing columns unchanged): the facts svtype, cdna1, cdna2, cytoband1, cytoband2, oncokb_known_fusion, oncokb_oncogenic, oncokb_highest_level, oncokb_source, then the MSK profile's Note, Annotation, Position and oncokb_sv_type (module AnnotateFactsAndProfile). New options: --profile msk|none (default msk; none leaves out the four profile columns), --oncokb-token (else ONCOKB_TOKEN) and --oncokb-url. Without a token the OncoKB columns are empty with one warning and the MSK wording reads the January 2019 list. The MSK kinase domains are placed on the build in use once per run, from the kinase table's own transcripts. Use -c iAnnotateSV/data/profiles/msk/canonical_transcripts.tsv to match sv_annotator; tests/fixtures/sv_annotator/known_differences.tsv lists every difference from its own output.
RS:New modules SiteFacts and Cytoband: for a breakpoint on a transcript, the HGVS c. position, computed from the transcript model (as a breakpoint's cDNA, a UTR, non-coding or out-of-transcript position is written chrN:g.POS), the exon or intron number, the coding bounds, the SV type of a breakpoint pair, and the hg19 cytoband. The MSK profile's kinase domains are now in c. numbers, data/profiles/msk/kinase_domains_cds.tsv (scripts/kinase_to_cds.py).
RS:New module MskReport: sv_annotator's wording rules (main/models.py, main/annotation.py, main/notes.py at commit de479f1, MIT) ported to Python 3 as the MSK profile's Note, Annotation, Position and oncokb_sv_type for one SV, with the wording copied exactly. Where sv_annotator raised (genes not on the panel, both breakpoints non-coding, no cytoband, no transcript model) the four values are empty and one warning names the SV.
RS:New module Profile loads the MSK profile; its one canonical transcript list, data/profiles/msk/canonical_transcripts.tsv (scripts/build_msk_canonical.py), takes cv6's transcript where cv6 and sv_annotator's list disagree (canonical_differences.tsv lists those genes).
RS:Data imported from sv_annotator (commit de479f1, MIT licence in licenses/sv_annotator-LICENSE.txt): the MSK profile files under iAnnotateSV/data/profiles/msk/ (canonical RefSeq transcripts, hotspot and tumour-suppressor genes, hg19 kinase-domain ranges, the OncoKB fusion list of January 2019) and the hg19 cytobands in iAnnotateSV/data/cytoband/cytoband_hg19.tsv. Its 157-SV test spreadsheet becomes the test oracle tests/fixtures/sv_annotator/oracle.tsv. The test slices of the UniProt table now keep only the domain rows the kinase step reads.
RS:New module OncoKB: looks structural variants up in OncoKB (POST annotate/structuralVariants, 100 per request) with the token the host gives it; a failed request gives an empty result and one warning, and the token is never logged.
RS:hg38 cytobands, iAnnotateSV/data/cytoband/cytoband_hg38.tsv, built from UCSC's cytoBand file by scripts/build_hg38_cytoband.py. On hg38 the repeat, DGV and kinase-domain external columns stay empty until roadmap Task L4. The wheel carries sv_annotator's licence as iAnnotateSV/licenses/sv_annotator-LICENSE.txt.
RS:The input's SV type is honoured: an SV file with an SV_Type column (else an svtype column) holding DEL, DUP, INV, TRA, BND or the full names, any case, gives that type to the svtype column, the MSK wording and the OncoKB query; without the column, or for an empty or unknown value (one warning per run, naming the values), the type is inferred from the chromosomes and read strands as before.
RS:MSK kinase domains for Ensembl and RNA runs: when the reference in use lacks a kinase table transcript (an Ensembl -rf table, as in the --rna workflow), the domain is placed on the build's shipped RefSeq table (references/<build>.sv.table.txt), so an EML4-ALK RNA fusion run gets its Note, Annotation and Position ("includes the kinase domain of ALK") instead of empty profile columns. Only when neither table places the domain are the profile columns empty, with a warning that says to pass -rf a table that has the transcript; a shipped table that is missing, or a Git LFS pointer in a clone without LFS, is skipped with one warning naming it instead of ending the run. The Note's opening words drop (ENST...) ids as they drop (NM_...) ones.
RS:OncoKB: --oncokb-url accepts only https:// URLs (the token is never sent in clear text; the error quotes neither the URL nor the token), and an OncoKB oncogenic or highest-level value holding anything other than letters, digits, space, underscore or hyphen is written empty with one warning, so it cannot run as a formula in the XLSX. The README and the security rule now list exactly what a query sends: the two gene names, the SV type, the functional-fusion flag and the query's index in its batch.
RS:Chromosomes written with a chr prefix (chr7 instead of 7) keep their repeat and DGV annotations; before, those four columns came out empty, with one DGV warning per breakpoint, and the run still exited 0 (D15). The repeat and DGV lookups now strip chr through helper.StripChr, as the cytoband and MSK kinase-domain lookups do, so input written either way gives the same output in every column but chr1 and chr2.
RS:Auto mode (no -c) picks each breakpoint's transcript by the lowest zone (exon, intron, 3'-UTR, 5'-UTR, promoter), then the nearest site in that zone, then the first in the reference table (D16). From 1.3.0 to 1.5.0 the nearest-site rule failed on pandas 2 and every breakpoint with two or more transcripts took the first one in the table, so outputs without -c can change: 13 of the 132 SVs in bigTestData.txt name another transcript. Runs with -c do not change. An EML4-ALK RNA run on the Ensembl table without -c now names ENST00000318522 and ENST00000389048 and gets its MSK columns. Because each breakpoint is picked on its own, an SV whose two coding breakpoints land on two transcripts of one gene (3 of those 132) gets empty Note, Annotation, Position and oncokb_sv_type, with one warning saying to pass -c, instead of a Note that describes two isoforms ("includes the kinase domain of AXL and does not include the kinase domain of AXL"); the fact columns read the reference row the site was described on, even where two rows share a transcript name.
