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
import VisualizeSV as vsv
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
        default=3000,
        required=False,
        metavar='3000',
        help="Distance used to extend the promoter region")
    parser.add_argument(
        "-a",
        "--autoSelect",
        action="store_true",
        dest="autoSelect",
        default=True,
        help="Auto Select which transcript to be used[default]")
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
        help="Plot the structural variant in question")
    parser.add_argument(
        "-u",
        "--uniprotFile",
        action="store",
        dest="uniprot",
        required=False,
        metavar='uniprot.txt',
        help="Location of UniProt list contain information for protein domains. Use only if you want to plot the structural variant")
    parser.add_argument(
        "-rr",
        "--repeatFile",
        action="store",
        dest="rrFilename",
        required=False,
        metavar='RepeatRegionFile.tsv',
        help="Location of the Repeat Region Bed File")
    parser.add_argument(
        "-dgv",
        "--dgvFile",
        action="store",
        dest="dgvFilename",
        required=False,
        metavar='DGvFile.tsv',
        help="Location of the Database of Genomic Variants Bed File")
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
        help="RNA breakpoints: a breakpoint on an exon boundary is reported as a junction (use with an Ensembl reference)")
    parser.add_argument(
        "--no-external",
        action="store_true",
        dest="noExternal",
        help="Skip the repeat, DGV, COSMIC and kinase-domain annotations; write only the _functional.txt file")
    args = ""
    if(command is None):
        args = parser.parse_args()
    else:
        args = parser.parse_args(command.split())

    # Log to a file and to the console; this is the only place the package configures logging
    loggeroutput = args.outDir + "/" + args.outFilePrefix + "_iAnnotateSV.log"
    logging.basicConfig(
        filename=loggeroutput,
        filemode='w',
        format='%(asctime)s - %(name)s - %(levelname)s - %(message)s',
        datefmt='%m/%d/%Y %I:%M:%S %p',
        level=logging.DEBUG)

    coloredlogs.install(level='DEBUG')
    # Check if file for canonical transcript is given or not
    if(args.canonicalTranscripts):
        args.autoSelect = False
    
    hp.CheckGivenPaths([
        ("-rf", args.refFile), ("-rr", args.rrFilename), ("-dgv", args.dgvFilename), ("-cc", args.ccFilename),
        ("-cct", args.cctFilename), ("-u", args.uniprot), ("-c", args.canonicalTranscripts)])
    if(args.refVersion == 'hg18' or args.refVersion == 'hg19' or args.refVersion == 'hg38'):
        if not args.refFile:
            args.refFile = hp.DataPath("references/" + args.refVersion + ".sv.table.txt")
        if not args.rrFilename:
            args.rrFilename = hp.DataPath("repeat_region/" + args.refVersion + "_repeatRegion.tsv")
            WarnIfMissing(args.rrFilename, not args.noExternal)
        if not args.dgvFilename:
            args.dgvFilename = hp.DataPath("database_of_genomic_variants/" + args.refVersion + "_DGv_Annotation.tsv")
            WarnIfMissing(args.dgvFilename, not args.noExternal)
        if not args.ccFilename:
            args.ccFilename = hp.DataPath("cosmic/cancer_gene_census.tsv")
        if not args.cctFilename:
            args.cctFilename = hp.DataPath("cosmic/cosmic_fusion_counts.tsv")
        if not args.uniprot:
            args.uniprot = hp.DataPath("UcscUniprotdomainInfo/" + args.refVersion + ".uniprot.spAnnot.table.txt")
            WarnIfMissing(args.uniprot, args.canonicalTranscripts and not args.noExternal)
        rrPath = args.rrFilename
        dgvPath = args.dgvFilename
        ccPath = args.ccFilename
        cctPath = args.cctFilename
        uniprotPath = args.uniprot
        args.allCanonicalTranscriptsPath = hp.DataPath("canonicalInfo/canonical_transcripts.txt")
    else:
        if(args.verbose):
            logger.critical(
                "iAnnotateSV: Please enter correct reference file version. Values can be: hg18 or hg19 or hg38")
            sys.exit()
    refDF = hp.ToOneBased(hp.ReadFile(args.refFile))
    NewRefDF = hp.ExtendPromoterRegion(refDF, args.distance)
    svDF = hp.ReadFile(args.svFilename, dtype={'id1': str, 'id2': str})
    annDF = processSV(svDF, NewRefDF, args)
    plotDF = annDF.copy()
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
    # Plot if required
    if(args.plotSV):
        if args.verbose:
            logger.info("iAnnotateSV: Plotting Each Structural Variants")
        plotSV(plotDF, NewRefDF, uniprotPath, args)

    if(args.verbose):
        logger.info("iAnnotateSV: Finished Running the Annotation Process!!!")


'''
Process Each Structural Variant
'''


def processSV(svDF, refDF, args):
    if args.verbose:
        logger.info("iAnnotateSV: Processing Each Structural Variants...")
    # Read Canonical Transcript if the file is given in the cmdline
    ctDict, bkpDict = {}, None
    if(args.canonicalTranscripts):
        ctMode, ctDict = hp.ReadCanonicalFile(args.canonicalTranscripts)
        if ctMode == 'breakpoint':
            # one transcript per breakpoint id; the gene rule then has no list (ctDict stays empty)
            bkpDict, ctDict = ctDict, {}
            if not {'id1', 'id2'} <= set(svDF.columns):
                logger.critical("iAnnotateSV: breakpoint transcript file given but the SV file has no id1/id2 columns")
                sys.exit(1)
    annDF = pd.DataFrame(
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
            'fusion'])
    for count, row in svDF.iterrows():
        # print row
        chr1 = str(row.loc['chr1'])
        chr2 = str(row.loc['chr2'])
        pos1 = int(row.loc['pos1'])
        pos2 = int(row.loc['pos2'])
        str1 = int(row.loc['str1'])
        str2 = int(row.loc['str2'])
        if(args.autoSelect):
            (gene1, transcript1, site1, zone1, strand1, intronnum1,
             intronframe1) = aeb.AnnotateEachBreakpoint(chr1, pos1, str1, refDF, args.autoSelect, rnaJunction=args.rna)
            (gene2, transcript2, site2, zone2, strand2, intronnum2,
             intronframe2) = aeb.AnnotateEachBreakpoint(chr2, pos2, str2, refDF, args.autoSelect, rnaJunction=args.rna)
            ann1S = pd.Series([gene1, transcript1, site1, zone1, strand1, str1, intronnum1, intronframe1], index=[
                              'gene1', 'transcript1', 'site1', 'zone1', 'txstrand1', 'readstrand1', 'intronnum1', 'intronframe1'])
            ann2S = pd.Series([gene2, transcript2, site2, zone2, strand2, str2, intronnum2, intronframe2], index=[
                              'gene2', 'transcript2', 'site2', 'zone2', 'txstrand2', 'readstrand2', 'intronnum2', 'intronframe2'])
            fusionFunction = pf.PredictFunctionForSV(ann1S, ann2S)
            annDF.loc[
                count,
                ['chr1', 'pos1', 'str1', 'chr2', 'pos2', 'str2', 'gene1', 'transcript1', 'site1',
                 'gene2', 'transcript2', 'site2', 'fusion']] = [
                chr1, pos1, str1, chr2, pos2, str2, gene1, transcript1, site1, gene2, transcript2,
                site2, fusionFunction]
        else:
            bkpTx1 = bkpDict.get(str(row.loc['id1'])) if bkpDict else None
            bkpTx2 = bkpDict.get(str(row.loc['id2'])) if bkpDict else None
            err1 = err2 = False
            try:
                (gene1List, transcript1List, site1List, zone1List, strand1List, intronnum1List, intronframe1List) = aeb.AnnotateEachBreakpoint(chr1, pos1, str1, refDF, args.autoSelect, rnaJunction=args.rna)
                (gene1, transcript1, site1, zone1, strand1, intronnum1, intronframe1) = fct.FindCT(gene1List, transcript1List, site1List, zone1List, strand1List, intronnum1List, intronframe1List, ctDict, bkpTx=bkpTx1)
            except (IntergenicError, ChrError) as e:
                err1 = True
                logger.info("iAnnotateSV: " + str(e))
                (gene1, transcript1, site1, zone1, strand1, intronnum1, intronframe1) = ("-",)*7
            try:
                (gene2List, transcript2List, site2List, zone2List, strand2List, intronnum2List, intronframe2List) = aeb.AnnotateEachBreakpoint(chr2, pos2, str2, refDF, args.autoSelect, rnaJunction=args.rna)
                (gene2, transcript2, site2, zone2, strand2, intronnum2, intronframe2) = fct.FindCT(gene2List, transcript2List, site2List, zone2List, strand2List, intronnum2List, intronframe2List, ctDict, bkpTx=bkpTx2)
            except (IntergenicError, ChrError) as e:
                err2 = True
                logger.info("iAnnotateSV: " + str(e))
                (gene2, transcript2, site2, zone2, strand2, intronnum2, intronframe2) = ("-",)*7
            ann1S = pd.Series([gene1, transcript1, site1, zone1, strand1, str1, intronnum1, intronframe1], index=['gene1', 'transcript1', 'site1', 'zone1', 'txstrand1', 'readstrand1', 'intronnum1', 'intronframe1'])
            ann2S = pd.Series([gene2, transcript2, site2, zone2, strand2, str2, intronnum2, intronframe2], index=['gene2', 'transcript2', 'site2', 'zone2', 'txstrand2', 'readstrand2', 'intronnum2', 'intronframe2'])
            if not (err1 or err2):
                fusionFunction = pf.PredictFunctionForSV(ann1S, ann2S)
            else:
                fusionFunction = "-"
            annDF.loc[
                count,
                ['chr1', 'pos1', 'str1', 'chr2', 'pos2', 'str2', 'gene1', 'transcript1', 'site1',
                 'gene2', 'transcript2', 'site2', 'fusion']] = [
                chr1, pos1, str1, chr2, pos2, str2, gene1, transcript1, site1, gene2, transcript2,
                site2, fusionFunction]
    if(args.canonicalTranscripts):
        (svDF) = kda.run(annDF, args.refFile, args.canonicalTranscripts,
                        args.allCanonicalTranscriptsPath, None if args.noExternal else args.uniprot, args.verbose, bkpMode=bkpDict is not None)
        return(svDF)
    else:
        return(annDF)


'''
Plot Annotated Structural Variants
'''


def plotSV(svDF, refDF, uniprotPath, args):
    if args.verbose:
        logger.info(
            "iAnnotateSV: Will now try to plot Each Structural Variants")
    upDF = None
    if(os.path.isfile(uniprotPath)):
        upDF = hp.ReadFile(uniprotPath)
    else:
        if args.verbose:
            logger.critical(
                "iAnnotateSV: %s file does not exist!!, Please use it to plot structural variants",
                uniprotPath)
            sys.exit()

    vsv.VisualizeSV(svDF, refDF, upDF, args)


'''
Initializing the Driver function
'''

if __name__ == "__main__":
    start_time = time.time()
    main()
    end_time = time.time()
    logger.info("iAnnotateSV: Elapsed time was %g seconds",
                (end_time - start_time))
