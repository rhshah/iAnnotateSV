"""
Created on 12/23/2015.

@Ronak Shah

"""

import sys
import argparse
import pandas as pd
import time
import logging
import helper as hp
import AnnotateForRepeatRegion as afr
import AnnotateForCosmic as afc
import AnnotateForDGv as afd
import OutputColumns as oc
import coloredlogs
logger = logging.getLogger(__name__)

def main(command=None):
    parser = argparse.ArgumentParser(
        prog='AddExternalAnnotations.py',
        description='Add External Annotation to the Structural Variants',
        usage='%(prog)s [options]')
    parser.add_argument(
        "-r",
        "--repeatFile",
        action="store",
        dest="rrFilename",
        required=True,
        metavar='RepeatRegionFile.tsv',
        help="Location of the Repeat Region Bed File")
    parser.add_argument(
        "-d",
        "--dgvFile",
        action="store",
        dest="dgvFilename",
        required=True,
        metavar='DGvFile.tsv',
        help="Location of the Database of Genomic Variants Bed File")
    parser.add_argument(
        "-c",
        "--cosmicConsensusFile",
        action="store",
        dest="ccFilename",
        required=True,
        metavar='CosmicConsensus.tsv',
        help="Location of the Cosmic Consensus TSV file")
    parser.add_argument(
        "-cct",
        "--cosmicCountsFile",
        action="store",
        dest="cctFilename",
        required=True,
        metavar='cosmic_fusion_counts.tsv',
        help="Location of the Cosmic Counts TSV file")
    parser.add_argument(
        "--missing-ok",
        action="store_true",
        dest="missingOk",
        help="Read a missing -r or -d file as empty (iAnnotateSV passes this for a build without those files)")
    parser.add_argument(
        "-v",
        "--verbose",
        action="store_true",
        dest="verbose",
        default=True,
        help="make lots of noise [default]")
    parser.add_argument(
        "-s",
        "--svFile",
        action="store",
        dest="svFilename",
        required=True,
        metavar='SVfile.txt',
        help="Location of the structural variant file to be annotated")
    parser.add_argument(
        "-ofp",
        "--outputFilePrefix",
        action="store",
        dest="outFilePrefix",
        required=True,
        metavar='AnnotatedSV',
        help="Full path with prefix name for the output file")
    parser.add_argument(
        "-o",
        "--outputDir",
        action="store",
        dest="outDir",
        required=True,
        metavar='/somedir',
        help="Full Path to the output dir")
    args = ''
    if(command is None):
        args = parser.parse_args()
    else:
        args = parser.parse_args(command.split())
    coloredlogs.install(level='DEBUG')
    # The readers return nothing for a missing file, so a mistyped path must stop the run here
    hp.CheckGivenPaths([("-r", None if args.missingOk else args.rrFilename),
                        ("-d", None if args.missingOk else args.dgvFilename), ("-c", args.ccFilename),
                        ("-cct", args.cctFilename), ("-s", args.svFilename)])
    outFileTxt = args.outDir + "/" + args.outFilePrefix + ".txt"
    outFileExl = args.outDir + "/" + args.outFilePrefix + ".xlsx"
    outFileJson = args.outDir + "/" + args.outFilePrefix + ".json"
    if args.verbose:
        logger.info("iAnnotateSV::AddExternalAnnotations: Reading %s...", args.svFilename)
        data = ReadSVFile(args)
        logger.info("iAnnotateSV::AddExternalAnnotations: Finished Reading %s", args.svFilename)
        logger.info("iAnnotateSV::AddExternalAnnotations: Reading %s...", args.rrFilename)
        repeatRegionDict = afr.ReadRepeatFile(args.rrFilename, args.verbose)
        logger.info("iAnnotateSV::AddExternalAnnotations: Finished Reading %s", args.rrFilename)
        logger.info("iAnnotateSV::AddExternalAnnotations: Reading %s...", args.dgvFilename)
        dgvDict = afd.ReadDGvFile(args.dgvFilename, args.verbose)
        logger.info("Finished Reading %s", args.dgvFilename)
        data['Cosmic_Fusion_Counts'] = "-"
        data['repName-repClass-repFamily:-site1'] = "-"
        data['repName-repClass-repFamily:-site2'] = "-"
        data['CC_Chr_Band'] = "-"
        data['CC_Tumour_Types(Somatic)'] = "-"
        data['CC_Cancer_Syndrome'] = "-"
        data['CC_Mutation_Type'] = "-"
        data['CC_Translocation_Partner'] = "-"
        data['DGv_Name-DGv_VarType-site1'] = "-"
        data['DGv_Name-DGv_VarType-site2'] = "-"
        for count, row in data.iterrows():
            sv_chr1 = row.loc['chr1']
            sv_pos1 = row.loc['pos1']
            sv_chr2 = row.loc['chr2']
            sv_pos2 = row.loc['pos2']
            sv_gene1 = row.loc['gene1']
            sv_gene2 = row.loc['gene2']
            logger.info("iAnnotateSV::AddExternalAnnotations: Processing Record: %s\t%s\t%s\t%s\t%s\t%s", sv_chr1, sv_pos1, sv_chr2, sv_pos2, sv_gene1, sv_gene2)
            # Repeat Region Data
            (rr_loc1, rr_loc2) = afr.AnnotateRepeatRegion(
                args.verbose, count, row.copy(), repeatRegionDict)
            data.loc[count, 'repName-repClass-repFamily:-site1'] = "<=>".join(rr_loc1)
            data.loc[count, "repName-repClass-repFamily:-site2"] = "<=>".join(rr_loc2)
            # Cosmic Consensus Data
            cc_SV = afc.AnnotateFromCosmicCensusFile(args.ccFilename, args.verbose, count, row.copy())
            cct_SV = afc.AnnotateFromCosmicFusionCountsFile(args.cctFilename, args.verbose, count, row.copy())
            ccA, ccB, ccC, ccD, ccE = ([] for i in range(5))
            for cc in cc_SV:
                ccData = cc.split('\t')
                ccA.append(ccData[0])
                ccB.append(ccData[1])
                ccC.append(ccData[2])
                ccD.append(ccData[3])
                ccE.append(ccData[4])
            data.loc[count, 'Cosmic_Fusion_Counts'] = cct_SV
            data.loc[count, 'CC_Chr_Band'] = "<=>".join(ccA)
            data.loc[count, 'CC_Tumour_Types(Somatic)'] = "<=>".join(ccB)
            data.loc[count, 'CC_Cancer_Syndrome'] = "<=>".join(ccC)
            data.loc[count, 'CC_Mutation_Type'] = "<=>".join(ccD)
            data.loc[count, 'CC_Translocation_Partner'] = "<=>".join(ccE)
            # DGvData
            (dgv_loc1, dgv_loc2) = afd.AnnotateDGv(args.verbose, count, row.copy(), dgvDict)
            data.loc[count, 'DGv_Name-DGv_VarType-site1'] = "<=>".join(dgv_loc1)
            data.loc[count, 'DGv_Name-DGv_VarType-site2'] = "<=>".join(dgv_loc2)
    else:
        data = ReadSVFile(args)
        repeatRegionDict = afr.ReadRepeatFile(args.rrFilename, args.verbose)
        dgvDict = afd.ReadDGvFile(args.dgvFilename, args.verbose)
        for count, row in data.iterrows():
            (rr_loc1, rr_loc2) = afr.AnnotateRepeatRegion(
                args.verbose, count, row.copy(), repeatRegionDict)
            cc_SV = afc.AnnotateFromCosmicCensusFile(args.ccFilename, args.verbose, count, row.copy())
            cct_SV = afc.AnnotateFromCosmicFusionCountsFile(args.cctFilename, args.verbose, count, row.copy())
            (dgv_loc1, dgv_loc2) = afd.AnnotateDGv(args.verbose, count, row.copy(), dgvDict)
            data.loc[count, "repName-repClass-repFamily:-site1"] = "<=>".join(rr_loc1)
            data.loc[count, "repName-repClass-repFamily:-site2"] = "<=>".join(rr_loc2)
            ccA, ccB, ccC, ccD = ([] for i in range(4))
            for cc in cc_SV:
                ccData = cc.split('\t')
                ccA.append(ccData[0])
                ccB.append(ccData[1])
                ccC.append(ccData[2])
                ccD.append(ccData[3])
            data.loc[count, "Cosmic_Fusion_Counts"] = cct_SV
            data.loc[count, "CC_Chr_Band"] = "<=>".join(ccA)
            data.loc[count, "CC_Tumour_Types(Somatic)"] = "<=>".join(ccB)
            data.loc[count, "CC_Cancer_Syndrome"] = "<=>".join(ccC)
            data.loc[count, "CC_Mutation_Type"] = "<=>".join(ccD)
            data.loc[count, "CC_Translocation_Partner"] = "<=>".join(ccE)
            data.loc[count, "DGv_Name-DGv_VarType-site1"] = "<=>".join(dgv_loc1)
            data.loc[count, "DGv_Name-DGv_VarType-site2"] = "<=>".join(dgv_loc2)

    # The ten external columns go before the fact and profile columns, which stay last (spec section 4, output rule)
    appended = [column for column in oc.FACT + oc.PROFILE if column in data.columns]
    data = data[[column for column in data.columns if column not in appended] + appended]
    # Print to TSV file
    data.to_csv(outFileTxt, sep='\t', index=False)
    # Print to Json
    data.to_json(outFileJson)
    # Print to Excel
    data.to_excel(outFileExl, sheet_name='Annotated_SVs', index=False)


def ReadSVFile(args):
    if(args.verbose):
        logger.info("Reading Structural Variant File")
        count = len(open(args.svFilename).readlines())
        if(count > 1):
            data = pd.read_csv(args.svFilename, sep='\t', header=0, keep_default_na='True')
            return (data)
        else:
            if(args.verbose):
                logger.warning("File %s doesnot have any structural variants to annotate.", (args.svFilename))
            data = pd.read_csv(args.svFilename, sep='\t', header=0, keep_default_na='True')
            outFileTxt = args.outDir + "/" + args.outFilePrefix + ".txt"
            outFileExl = args.outDir + "/" + args.outFilePrefix + ".xlsx"
            outFileJson = args.outDir + "/" + args.outFilePrefix + ".json"
            # Print to TSV file
            data.to_csv(outFileTxt, sep='\t', index=False)
            # Print to Excel
            data.to_excel(outFileExl, sheet_name='Annotated_SVs', index=False)
            # Print to Json
            data.to_json(outFileJson)
            sys.exit()
   


if __name__ == "__main__":
    start_time = time.time()
    main()
    end_time = time.time()
    logger.info("iAnnotateSV::AddExternalAnnotations: Elapsed time was %g seconds", end_time - start_time)
