'''
Created on 12/23/2015
@Ronak Shah

'''

import os
from collections import defaultdict
import logging
import helper as hp
logger = logging.getLogger(__name__)
# Names of the DGV columns that are read; the chromosome is always column 0.
DGV_COLUMNS = ("chromStart", "chromEnd", "name", "varType")
# Where those columns sit in the UCSC format, used when the header does not name them.
UCSC_POSITIONS = (1, 2, 3, 9)
def DgvColumnPositions(header):
    """Positions of DGV_COLUMNS in the header line, or the UCSC positions (with a warning) if one is missing."""
    names = header.rstrip('\n').split('\t')
    if all(column in names for column in DGV_COLUMNS):
        return tuple(names.index(column) for column in DGV_COLUMNS)
    logger.warning("iAnnotateSV::AnnotateForDGv: DGV header does not name %s; using columns %s",
                   ", ".join(DGV_COLUMNS), ", ".join(str(p) for p in UCSC_POSITIONS))
    return UCSC_POSITIONS
def ReadDGvFile(filename, verbose):
    """Return {chromosome without 'chr': [(chromStart, chromEnd, name, varType), ...]} in file order."""
    if(verbose):
        logger.info("iAnnotateSV::AnnotateForDGv: Reading & Storing DGV TSV file as dictionary")
    # Initialize dictionary of lists
    dataDict = defaultdict(list)
    if not os.path.isfile(filename):
        return dataDict
    with open(filename, 'r') as filecontent:
        start, end, name, varType = DgvColumnPositions(filecontent.readline())
        for line in filecontent:
            if not line.strip():
                continue
            data = line.rstrip('\n').split('\t')
            dataDict[hp.StripChr(data[0])].append((int(data[start]), int(data[end]), data[name], data[varType]))
    return dataDict

def AnnotateDGv (verbose, count, sv, dgvDict):
    if(verbose):
        logger.info("iAnnotateSV::AnnotateForDGv: Checking Entry %d in DGv data", count)
    # Initialize List to store DGV annotation
    list_svloc1 = []
    list_svloc2 = []
    # Read SV Data
    sv_chr1 = hp.StripChr(sv.loc['chr1'])
    sv_pos1 = int(sv.loc['pos1'])
    sv_chr2 = hp.StripChr(sv.loc['chr2'])
    sv_pos2 = int(sv.loc['pos2'])
    # Traverse through DGv Data Dict
    list_loc1 = dgvDict.get(sv_chr1, "None")  # Get the values for the chromosome
    if(list_loc1 != "None"):  # Check if there are no keys with a particular chromosome
        for dgv_pos1, dgv_pos2, dgv_name, dgv_type in list_loc1:  # For each location in all values check the overlap
            if (dgv_pos1 <= sv_pos1 <= dgv_pos2):
                list_svloc1.append(dgv_name + '-' + dgv_type)
    else:
        if(verbose):
            logger.warning("iAnnotateSV::AnnotateForDGv: Chromosome %s is not there in the DGv dictionary", sv_chr1)        
    list_loc2 = dgvDict.get(sv_chr2, "None")
    if(list_loc2 != "None"):
        for dgv_pos1, dgv_pos2, dgv_name, dgv_type in list_loc2:
            if (dgv_pos1 <= sv_pos2 <= dgv_pos2):
                list_svloc2.append(dgv_name + '-' + dgv_type)
    else:
        if(verbose):
            logger.warning("iAnnotateSV::AnnotateForDGv: Chromosome %s is not there in the DGv dictionary", sv_chr2)    
    return (list_svloc1, list_svloc2)
