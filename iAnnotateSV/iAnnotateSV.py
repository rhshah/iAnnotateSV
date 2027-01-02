"""
Created on 25/11/2014.

@author: Ronak H Shah

"""

import argparse
import time
import pandas as pd
import helper as hp
import AnnotateEachBreakpoint as aeb
import PredictFunction as pf
import FindCanonicalTranscript as fct
import AddExternalAnnotations as aea
import AnnotationForKinaseDomain as kda
import AnnotateFactsAndProfile as afp
import Cytoband
import OncoKB
import Profile
import ReferenceSet
import ResourceIntervals
from IntervalIndex import IntervalIndex
from models import *
import os
import sys
import logging
import coloredlogs
logger = logging.getLogger(__name__)

'''
Driver function to drive the whole process
'''


def WarnIfMissing(path, used):
    """One warning for a default data file this build does not ship; its columns are written empty."""
    if used and not os.path.isfile(path):
        logger.warning("iAnnotateSV: %s does not exist for this build; its columns are written empty", path)


def promoterLength(text):
    """The -d value as a whole number of bases, 0 or more (D17); anything else stops the run with argparse's usage
    error, before anything is written."""
    if not text.isdigit():
        raise argparse.ArgumentTypeError("must be a whole number of bases, 0 or more: %r" % text)
    return int(text)


def main(command=None):

    parser = argparse.ArgumentParser(
        prog='iAnnotateSV.py',
        description='Annotate SV based on a specific human reference',
        usage='%(prog)s [options]')
    parser.add_argument(
        "-v",
        "--verbose",
        action="store_true",
        dest="verbose",
        help="make lots of noise [default]")
    parser.add_argument(
        "-r",
        "--refFileVersion",
        action="store",
        dest="refVersion",
        required=True,
        metavar='hg19',
        help="Which human reference file to be used, hg18,hg19 or hg38")
    parser.add_argument(
        "-rf",
        "--refFile",
        action="store",
        dest="refFile",
        required=False,
        metavar='hg19.sv.table.txt',
        help="Human reference file location to be used")
    parser.add_argument(
        "-ofp",
        "--outputFilePrefix",
        action="store",
        dest="outFilePrefix",
        required=True,
        metavar='test',
        help="Prefix for the output file")
    parser.add_argument(
        "-o",
        "--outputDir",
        action="store",
        dest="outDir",
        required=True,
        metavar='/somedir',
        help="Full Path to the output dir")
    parser.add_argument(
        "-i",
        "--svFile",
        action="store",
        dest="svFilename",
        required=True,
        metavar='svfile.txt',
        help="Location of the structural variants file to annotate")
    parser.add_argument(
        "-d",
        "--distance",
        action="store",
        dest="distance",
        type=promoterLength,
        default=3000,
        required=False,
        metavar='3000',
        help="Promoter length: the bases upstream of each transcript's transcription start (before txStart on +, "
             "after txEnd on -) that count as its promoter; 0 turns promoter sites off [%(default)s]")
    parser.add_argument(
        "-a",
        "--autoSelect",
        action="store_true",
        dest="dropList",
        default=False,
        help="Drop the profile's transcript list, so each breakpoint takes the auto pick; -c wins over it")
    parser.add_argument(
        "-c",
        "--canonicalTranscripts",
        action="store",
        dest="canonicalTranscripts",
        required=False,
        metavar='canonicalExons.txt',
        help="Location of canonical transcript list for each gene. Use only if you want the output for specific transcripts for each gene. A file with an id column lists one transcript per breakpoint instead (the SV file then needs id1 and id2 columns).")
    parser.add_argument(
        "-p",
        "--plotSV",
        action="store_true",
        dest="plotSV",
        help=argparse.SUPPRESS)  # plotting was removed in 1.5.0; main stops a run that still passes -p
    parser.add_argument(
        "-u",
        "--uniprotFile",
        action="store",
        dest="uniprot",
        required=False,
        metavar='uniprot.txt',
        help="Location of the UniProt protein-domain table, read for the kinase-domain columns (with a transcript "
             "list, from -c or the profile)")
    parser.add_argument(
        "-rr",
        "--repeatFile",
        action="store",
        dest="rrFilename",
        required=False,
        metavar='RepeatRegionFile',
        help="Repeat file: six tab-separated fields (chrom start end repName score strand), 0-based starts, "
             "or its .npz (iAnnotateSV/ResourceIntervals.py to-npz repeat)")
    parser.add_argument(
        "-dgv",
        "--dgvFile",
        action="store",
        dest="dgvFilename",
        required=False,
        metavar='DGvFile',
        help="DGV file: tab-separated, the chromosome in the first field and a header line naming chromStart, "
             "chromEnd, name and varType, 0-based starts, or its .npz (iAnnotateSV/ResourceIntervals.py to-npz dgv)")
    parser.add_argument(
        "-cc",
        "--cosmicConsensusFile",
        action="store",
        dest="ccFilename",
        required=False,
        metavar='CosmicConsensus.tsv',
        help="Location of the Cosmic Consensus TSV file")
    parser.add_argument(
        "-cct",
        "--cosmicCountsFile",
        action="store",
        dest="cctFilename",
        required=False,
        metavar='cosmic_fusion_counts.tsv',
        help="Location of the Cosmic Counts TSV file")
    parser.add_argument(
        "--rna",
        action="store_true",
        dest="rna",
        help="RNA breakpoints: a breakpoint on an exon boundary is reported as a junction (use with an Ensembl reference). "
             "Where genes on both strands cover a breakpoint in their bodies, the read strands narrow its transcripts to "
             "the gene that can pair")
    parser.add_argument(
        "--no-external",
        action="store_true",
        dest="noExternal",
        help="Skip the repeat, DGV, COSMIC and kinase-domain annotations; write only the _functional.txt file")
    parser.add_argument(
        "--profile",
        action="store",
        dest="profile",
        default="msk",
        choices=Profile.CHOICES,
        help="Profile: the reference set, transcript list and wording a run uses [msk]: msk (2015 tables, no list, MSK "
             "wording), msk-legacy (msk with sv_annotator's list), legacy (2015 tables, no list, no wording), default "
             "(refseq-2026-12 tables, MANE Select list, no wording); none is legacy")
    parser.add_argument(
        "--oncokb-token",
        action="store",
        dest="oncokbToken",
        metavar='TOKEN',
        help="OncoKB API token for the OncoKB columns [the ONCOKB_TOKEN environment variable]; never logged")
    parser.add_argument(
        "--oncokb-url",
        action="store",
        dest="oncokbUrl",
        default=OncoKB.DEFAULT_URL,
        metavar='URL',
        help="OncoKB structural-variant annotation endpoint, https only [%(default)s]")
    args = ""
    if(command is None):
        args = parser.parse_args()
    else:
        args = parser.parse_args(command.split())
    if args.plotSV:
        sys.exit("iAnnotateSV: -p/--plotSV was removed in 1.5.0; see CHANGES.md")
    try:
        OncoKB.check_url(args.oncokbUrl)
    except ValueError as error:  # the message never quotes the URL or the token
        sys.exit("iAnnotateSV: --oncokb-url: %s" % error)

    # Log to a file and to the console; this is the only place the package configures logging
    loggeroutput = args.outDir + "/" + args.outFilePrefix + "_iAnnotateSV.log"
    logging.basicConfig(
        filename=loggeroutput,
        filemode='w',
        format='%(asctime)s - %(name)s - %(levelname)s - %(message)s',
        datefmt='%m/%d/%Y %I:%M:%S %p',
        level=logging.DEBUG)

    coloredlogs.install(level='DEBUG')
    # 2.0.0 removes this bridge (spec R8)
    args.rrFilename = ResourceIntervals.BridgeRepeatPath(args.rrFilename)
    hp.CheckGivenPaths([
        ("-rf", args.refFile), ("-rr", args.rrFilename), ("-dgv", args.dgvFilename), ("-cc", args.ccFilename),
        ("-cct", args.cctFilename), ("-u", args.uniprot), ("-c", args.canonicalTranscripts)])
    # Here, so a broken install stops the run before any annotation
    manifest = Profile.read_manifest(args.profile)
    profile = Profile.load_wording(manifest)
    args.oncokbToken = args.oncokbToken or os.environ.get("ONCOKB_TOKEN")
    if not args.oncokbToken:
        logger.warning("iAnnotateSV: no OncoKB token (--oncokb-token or ONCOKB_TOKEN): the OncoKB columns are empty%s",
                       "; the MSK wording reads known fusions from the January 2019 list" if profile is not None else "")

    if(args.refVersion == 'hg18' or args.refVersion == 'hg19' or args.refVersion == 'hg38'):
        # The files the run reads: a flag wins, else the profile or its reference set; resolve logs where each comes from
        resolved = ReferenceSet.resolve(manifest, args.refVersion, args.refFile, args.canonicalTranscripts,
                                        args.dropList, args.ccFilename, args.cctFilename, external=not args.noExternal)
        args.refFile, args.canonicalTranscripts = resolved.table, resolved.transcript_list
        args.ccFilename, args.cctFilename = resolved.cosmic_census, resolved.cosmic_fusion_counts
        args.allCanonicalTranscriptsPath = resolved.kinase_fallback_list
        args.autoSelect = resolved.transcript_list is None
        if not args.rrFilename:
            args.rrFilename = hp.DataPath("repeat_region/" + args.refVersion + "_repeatRegion.npz")
            WarnIfMissing(args.rrFilename, not args.noExternal)
        if not args.dgvFilename:
            args.dgvFilename = hp.DataPath("database_of_genomic_variants/" + args.refVersion + "_DGv_Annotation.tsv")
            WarnIfMissing(args.dgvFilename, not args.noExternal)
        if not args.uniprot:
            args.uniprot = hp.DataPath("UcscUniprotdomainInfo/" + args.refVersion + ".uniprot.spAnnot.table.txt")
            WarnIfMissing(args.uniprot, args.canonicalTranscripts and not args.noExternal)
        WarnIfMissing(Cytoband.data_path(args.refVersion), True)
        rrPath = args.rrFilename
        dgvPath = args.dgvFilename
        ccPath = args.ccFilename
        cctPath = args.cctFilename
    else:
        sys.exit("iAnnotateSV: Please enter correct reference file version. Values can be: hg18 or hg19 or hg38")
    refDF = hp.ToOneBased(hp.ReadFile(args.refFile))
    NewRefDF = hp.ExtendPromoterRegion(refDF, args.distance)
    try:  # a transcript span (promoter included) that int64 cannot hold exactly stops the run; 1.6.0 compared it as is
        txIndex = IntervalIndex.from_table(NewRefDF, 'chrom', 'geneStart', 'geneEnd')
    except ValueError as error:
        raise SystemExit("iAnnotateSV: reference file has %s: %s" % (error, args.refFile))
    svDF = hp.ReadFile(args.svFilename, dtype={'id1': str, 'id2': str})
    annDF = processSV(svDF, NewRefDF, txIndex, args, profile, resolved)
    # Print to TSV file
    outFilePrefixPath = args.outDir + "/" + args.outFilePrefix + "_functional.txt"
    annDF.to_csv(outFilePrefixPath, sep='\t', index=False)
    # Add External Annotations
    if not args.noExternal:
        if args.verbose:
            logger.info("iAnnotateSV: Adding External Annotations...")
        makeCommandLineForAEA = "-r " + rrPath + " -d " + dgvPath + " -c " + ccPath + " -cct " + cctPath + " -s " + \
            outFilePrefixPath + " -ofp " + args.outFilePrefix + \
            "_Annotated" + " -o " + args.outDir + " --missing-ok"
        aea.main(makeCommandLineForAEA)

    if(args.verbose):
        logger.info("iAnnotateSV: Finished Running the Annotation Process!!!")


def pairByStrand(refDF, txIndex, site1, site2):
    """With --rna (D23): for each side (chrom, pos, readStrand, bkpTx), the table labels its pick may use, or None
    for no restriction, by the rule in the findings spec's D23 row and docs/concepts/strands.md ("RNA fusions")."""
    sides = []
    for chrom, pos, readStrand, bkpTx in (site1, site2):
        try:
            labels = aeb.Candidates(chrom, pos, txIndex)[1]
        except ChrError:
            labels = []
        rows = refDF.loc[labels]
        # A body hit has a strand state; a promoter-only row has none
        body = rows[(rows['txStart'] <= pos) & (rows['txEnd'] >= pos)]
        states = {label: pf.strandmatch(strand, readStrand) for label, strand in body['strand'].items()}
        named = [label for label, name in rows['#name'].items()
                 if bkpTx and fct.ListedIndex([name], bkpTx[1], [0]) is not None]
        offered = {state for label, state in states.items() if not named or label in named}
        sides.append((labels, states, named, offered))
    keeps = []
    for (labels, states, named, _), (*_, partner) in zip(sides, reversed(sides)):
        paired = {label for label, state in states.items() if (not state) in partner}
        if named or not paired or len(paired) == len(states):
            keeps.append(None)
        else:
            keeps.append([label for label in labels if label not in states or label in paired])
    return(keeps)


'''
Annotate one breakpoint, in both modes: auto picks the transcript; with a transcript list (from -c or the profile),
FindCT picks it from the candidates.
Returns (gene, transcript, site, zone, txstrand, intronnum, intronframe, row), `row` being the chosen transcript's
label in refDF (the nearest transcript's for an intergenic site), or None when the breakpoint cannot be annotated (a
chromosome outside chr1-22, X, Y, or one with no transcripts); its row then gets '-' fields and fusion '-' (D6).
`keep`, when not None, holds the only rows the pick may use (pairByStrand).
'''


def annotateBreakpoint(chrom, pos, readStrand, refDF, txIndex, args, ctDict, bkpTx, keep):
    try:
        found = aeb.AnnotateEachBreakpoint(chrom, pos, readStrand, refDF, txIndex, args.autoSelect, rnaJunction=args.rna,
                                           keep=keep)
    except (IntergenicError, ChrError) as e:
        logger.info("iAnnotateSV: " + str(e))
        return(None)
    if args.autoSelect:
        return(found)
    return(fct.FindCT(*found, ctDict, bkpTx=bkpTx))


'''
The (gene, transcript) that a breakpoint transcript file lists for this SV id; None without such a file. An id the
file does not list (a typo, or an NA read as 'nan') logs a warning naming it, and the gene rule picks the transcript.
'''


def breakpointTranscript(bkpDict, svId):
    if bkpDict is None:
        return(None)
    if str(svId) not in bkpDict:
        logger.warning("iAnnotateSV: breakpoint id %s is not in the breakpoint transcript file; the gene rule picks its transcript", svId)
    return(bkpDict.get(str(svId)))


'''
Whether a transcript of the gene of refDF row `label`, on the same chromosome and strand, holds `pos` between its
txStart and txEnd (not geneStart-geneEnd, which add the promoter): PredictFunctionForSV asks this where the chosen
transcript has the breakpoint only in its promoter (D19).
'''


def geneBodyHolds(refDF, label, pos):
    chosen = refDF.loc[label]
    sameGene = ((refDF['name2'] == chosen['name2']) & (refDF['chrom'] == chosen['chrom'])
                & (refDF['strand'] == chosen['strand']))
    return(bool((sameGene & (refDF['txStart'] <= pos) & (refDF['txEnd'] >= pos)).any()))


'''
Process Each Structural Variant: read the transcript list and the kinase fallback list, run the fit check
(ReferenceSet.fit_check), annotate both breakpoints (with --rna on the rows pairByStrand keeps), predict the fusion,
add the kinase columns with a list, then append the fact and profile columns (AnnotateFactsAndProfile.run) computed on
the transcript chosen for each site, with `profile` from Profile.load_wording and the SV file's own type column, SV_Type
(or else svtype), when it has one.
`resolved` is ReferenceSet.resolve's answer, whose paths main has copied into `args`.
'''


def processSV(svDF, refDF, txIndex, args, profile, resolved):
    if args.verbose:
        logger.info("iAnnotateSV: Processing Each Structural Variants...")
    # Read the transcript list (-c, or the profile's) when there is one
    ctDict, bkpDict, fallback = {}, None, {}
    if(args.canonicalTranscripts):
        ctMode, ctDict = hp.ReadCanonicalFile(args.canonicalTranscripts)
        if ctMode == 'breakpoint':
            # one transcript per breakpoint id; the gene rule then has no list (ctDict stays empty)
            bkpDict, ctDict = ctDict, {}
            if not {'id1', 'id2'} <= set(svDF.columns):
                logger.critical("iAnnotateSV: breakpoint transcript file given but the SV file has no id1/id2 columns")
                sys.exit(1)
        else:
            fallback = hp.ReadTranscriptFile(args.allCanonicalTranscriptsPath)
    # A -c list or -rf table from the package data is shipped, not the user's own (R17)
    user_list, user_table = (flag in resolved.flags and not hp.InPackageData(path)
                             for flag, path in (("-c", args.canonicalTranscripts), ("-rf", args.refFile)))
    ReferenceSet.fit_check(refDF, ctDict, bkpDict, fallback, profile, user_list, user_table)
    rows = []  # one per SV, in input order; the table is built once from them
    sites = {}  # row -> both annotateBreakpoint results, for the fact and profile columns
    for count, row in svDF.iterrows():
        chr1 = str(row.loc['chr1'])
        chr2 = str(row.loc['chr2'])
        pos1 = int(row.loc['pos1'])
        pos2 = int(row.loc['pos2'])
        str1 = int(row.loc['str1'])
        str2 = int(row.loc['str2'])
        bkpTx1 = breakpointTranscript(bkpDict, row.get('id1'))
        bkpTx2 = breakpointTranscript(bkpDict, row.get('id2'))
        keep1, keep2 = pairByStrand(refDF, txIndex, (chr1, pos1, str1, bkpTx1),
                                    (chr2, pos2, str2, bkpTx2)) if args.rna else (None, None)
        ann1 = annotateBreakpoint(chr1, pos1, str1, refDF, txIndex, args, ctDict, bkpTx1, keep1)
        ann2 = annotateBreakpoint(chr2, pos2, str2, refDF, txIndex, args, ctDict, bkpTx2, keep2)
        sites[count] = (ann1, ann2)
        (gene1, transcript1, site1, zone1, strand1, intronnum1, intronframe1) = (ann1 or ("-",)*7)[:7]
        (gene2, transcript2, site2, zone2, strand2, intronnum2, intronframe2) = (ann2 or ("-",)*7)[:7]
        fusionFunction = "-"
        if ann1 and ann2:
            ann1S = pd.Series([gene1, transcript1, site1, zone1, strand1, str1, intronnum1, intronframe1], index=['gene1', 'transcript1', 'site1', 'zone1', 'txstrand1', 'readstrand1', 'intronnum1', 'intronframe1'])
            ann2S = pd.Series([gene2, transcript2, site2, zone2, strand2, str2, intronnum2, intronframe2], index=['gene2', 'transcript2', 'site2', 'zone2', 'txstrand2', 'readstrand2', 'intronnum2', 'intronframe2'])
            fusionFunction = pf.PredictFunctionForSV(
                ann1S, ann2S, isoformBody1=zone1 == 5 and geneBodyHolds(refDF, ann1[7], pos1),
                isoformBody2=zone2 == 5 and geneBodyHolds(refDF, ann2[7], pos2))
        rows.append([chr1, pos1, str1, chr2, pos2, str2, gene1, transcript1, site1, gene2, transcript2, site2,
                     fusionFunction])
    annDF = pd.DataFrame(
        rows,
        index=svDF.index,
        columns=[
            'chr1',
            'pos1',
            'str1',
            'chr2',
            'pos2',
            'str2',
            'gene1',
            'transcript1',
            'site1',
            'gene2',
            'transcript2',
            'site2',
            'fusion'],
        dtype=object)
    if(args.canonicalTranscripts):
        annDF = kda.run(annDF, args.refFile, ctDict, fallback, None if args.noExternal else args.uniprot, args.verbose, bkpMode=bkpDict is not None)
    given = next((svDF[name] for name in ('SV_Type', 'svtype') if name in svDF.columns), None)
    return(afp.run(annDF, sites, refDF, args.refVersion, profile, args.oncokbToken, args.oncokbUrl, given,
                   set_table=resolved.set_table))


'''
Initializing the Driver function
'''

if __name__ == "__main__":
    start_time = time.time()
    main()
    end_time = time.time()
    logger.info("iAnnotateSV: Elapsed time was %g seconds",
                (end_time - start_time))
