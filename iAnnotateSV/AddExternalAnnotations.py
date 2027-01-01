"""
Created on 12/23/2015.

@Ronak Shah

"""

import argparse
import pandas as pd
import time
import logging
import helper as hp
import AnnotateForRepeatRegion as afr
import AnnotateForCosmic as afc
import AnnotateForDGv as afd
import OutputColumns as oc
import ResourceIntervals
import coloredlogs
logger = logging.getLogger(__name__)
# The ten external columns, in output order
CENSUS = ['CC_Chr_Band', 'CC_Tumour_Types(Somatic)', 'CC_Cancer_Syndrome', 'CC_Mutation_Type', 'CC_Translocation_Partner']
EXTERNAL = ['Cosmic_Fusion_Counts', 'repName-repClass-repFamily:-site1', 'repName-repClass-repFamily:-site2', *CENSUS,
            'DGv_Name-DGv_VarType-site1', 'DGv_Name-DGv_VarType-site2']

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
        metavar='RepeatRegionFile',
        help="Repeat file: six tab-separated fields (chrom start end repName score strand), 0-based starts, "
             "or its .npz (iAnnotateSV/ResourceIntervals.py to-npz repeat)")
    parser.add_argument(
        "-d",
        "--dgvFile",
        action="store",
        dest="dgvFilename",
        required=True,
        metavar='DGvFile',
        help="DGV file: tab-separated, the chromosome in the first field and a header line naming chromStart, "
             "chromEnd, name and varType, 0-based starts, or its .npz (iAnnotateSV/ResourceIntervals.py to-npz dgv)")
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
    if(command is None):
        args = parser.parse_args()
    else:
        args = parser.parse_args(command.split())
    coloredlogs.install(level='DEBUG')
    # 2.0.0 removes this bridge (spec R8)
    args.rrFilename = ResourceIntervals.BridgeRepeatPath(args.rrFilename)
    # The readers return nothing for a missing file, so a mistyped path must stop the run here
    hp.CheckGivenPaths([("-r", None if args.missingOk else args.rrFilename),
                        ("-d", None if args.missingOk else args.dgvFilename), ("-c", args.ccFilename),
                        ("-cct", args.cctFilename), ("-s", args.svFilename)])
    logger.info("iAnnotateSV::AddExternalAnnotations: Reading %s...", args.svFilename)
    data = pd.read_csv(args.svFilename, sep='\t', header=0, keep_default_na=True)
    logger.info("iAnnotateSV::AddExternalAnnotations: Finished Reading %s", args.svFilename)
    if data.empty:
        # A header and no SV never fails the run (DEC-046): every column, no row, and no data file read
        logger.warning("iAnnotateSV::AddExternalAnnotations: File %s does not have any structural variants to annotate.",
                       args.svFilename)
        WriteOutputs(data.reindex(columns=[*data.columns, *EXTERNAL]), args)
        return
    logger.info("iAnnotateSV::AddExternalAnnotations: Reading %s...", args.rrFilename)
    repeats = afr.ReadRepeatFile(args.rrFilename, args.verbose)
    logger.info("iAnnotateSV::AddExternalAnnotations: Finished Reading %s", args.rrFilename)
    logger.info("iAnnotateSV::AddExternalAnnotations: Reading %s...", args.dgvFilename)
    dgv = afd.ReadDGvFile(args.dgvFilename, args.verbose)
    logger.info("iAnnotateSV::AddExternalAnnotations: Finished Reading %s", args.dgvFilename)
    census = afc.ReadCosmicCensusFile(args.ccFilename)
    fusionCounts = afc.ReadCosmicFusionCountsFile(args.cctFilename)
    # One list per external column, filled row by row and assigned once after the loop, in output order
    columns = {name: [] for name in EXTERNAL}
    for count, row in data.iterrows():
        logger.info("iAnnotateSV::AddExternalAnnotations: Processing %s (%s, %s)",
                    hp.SvName(row.loc['chr1'], row.loc['pos1'], row.loc['chr2'], row.loc['pos2']),
                    row.loc['gene1'], row.loc['gene2'])
        # The lookups only read the row
        (rr_loc1, rr_loc2) = afr.AnnotateRepeatRegion(args.verbose, count, row, repeats)
        columns['repName-repClass-repFamily:-site1'].append("<=>".join(rr_loc1))
        columns['repName-repClass-repFamily:-site2'].append("<=>".join(rr_loc2))
        # One census line per gene hit, its five fields tab separated
        census_fields = [cc.split('\t') for cc in afc.AnnotateFromCosmicCensusFile(census, args.verbose, count, row)]
        for field, name in enumerate(CENSUS):
            columns[name].append("<=>".join(fields[field] for fields in census_fields))
        columns['Cosmic_Fusion_Counts'].append(
            afc.AnnotateFromCosmicFusionCountsFile(fusionCounts, args.verbose, count, row))
        (dgv_loc1, dgv_loc2) = afd.AnnotateDGv(args.verbose, count, row, dgv)
        columns['DGv_Name-DGv_VarType-site1'].append("<=>".join(dgv_loc1))
        columns['DGv_Name-DGv_VarType-site2'].append("<=>".join(dgv_loc2))
    for name, values in columns.items():
        # A count is an int or None; a bare list of those becomes float64 and writes 12.0
        data[name] = pd.Series(values, index=data.index, dtype=object) if name == 'Cosmic_Fusion_Counts' else values
    WriteOutputs(data, args)


def WriteOutputs(data, args):
    # The ten external columns go before the fact and profile columns, which stay last (spec section 4, output rule)
    appended = [column for column in oc.FACT + oc.PROFILE if column in data.columns]
    data = data[[column for column in data.columns if column not in appended] + appended]
    prefix = args.outDir + "/" + args.outFilePrefix
    data.to_csv(prefix + ".txt", sep='\t', index=False)
    data.to_json(prefix + ".json")
    data.to_excel(prefix + ".xlsx", sheet_name='Annotated_SVs', index=False)


if __name__ == "__main__":
    start_time = time.time()
    main()
    end_time = time.time()
    logger.info("iAnnotateSV::AddExternalAnnotations: Elapsed time was %g seconds", end_time - start_time)
