'''
Created on 12/23/2015
@Ronak Shah

'''

import logging
import helper as hp
import ResourceIntervals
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
    """Return (IntervalIndex of the DGV rows, their Labels name-varType) through ResourceIntervals.Read, which adds 1 to
    every start (D21, fixed in 1.6.2); a missing file gives an empty index.
    """
    if(verbose):
        logger.info("iAnnotateSV::AnnotateForDGv: Reading & Storing DGV TSV file as dictionary")
    return ResourceIntervals.Read(filename, DgvColumns, "DGV file")


def DgvColumns(filename):
    """The values of a DGV file as written, as ResourceIntervals.FromColumns takes them: (chroms, starts, ends, labels),
    rows in file order, blank lines skipped. Columns are found by DgvColumnPositions; the labels are name and varType.
    """
    chroms, starts, ends, names, types = [], [], [], [], []
    with open(filename, 'r') as filecontent:
        start, end, name, varType = DgvColumnPositions(filecontent.readline())
        for line in filecontent:
            if not line.strip():
                continue
            data = line.rstrip('\n').split('\t')
            chroms.append(data[0])
            starts.append(int(data[start]))
            ends.append(int(data[end]))
            names.append(data[name])
            types.append(data[varType])
    return ResourceIntervals.Coded(chroms), starts, ends, [ResourceIntervals.Coded(names), ResourceIntervals.Coded(types)]


def AnnotateDGv(verbose, count, sv, dgv):
    """Labels of the DGV rows holding each breakpoint, in file order: (site1 labels, site2 labels)."""
    if(verbose):
        logger.info("iAnnotateSV::AnnotateForDGv: Checking Entry %d in DGv data", count)
    sites, absent = hp.BreakpointLabels(dgv, sv)
    if(verbose):
        for chrom in absent:
            logger.warning("iAnnotateSV::AnnotateForDGv: Chromosome %s is not there in the DGv dictionary", chrom)
    return sites
