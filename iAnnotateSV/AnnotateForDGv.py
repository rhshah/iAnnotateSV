'''
Created on 12/23/2015
@Ronak Shah

'''

import os
import logging
import helper as hp
from IntervalIndex import IntervalIndex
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
    """Return (IntervalIndex of the DGV rows, their labels name-varType), rows in file order, blank lines skipped.

    Columns are found by DgvColumnPositions; chromosomes lose 'chr'; a missing file gives an empty index. Starts are
    0-based in the file, as in UCSC's DGV tables, so each gets 1 added and every entry is 1-based closed, like the
    input positions; ends are the file's values. 1.6.1 and earlier used the starts as they were, so the base before
    each entry was reported inside it (D21, fixed in 1.6.2). A start (after the 1 is added) or end outside int64's
    range stops the run, where 1.6.0 compared the number as it was.
    """
    if(verbose):
        logger.info("iAnnotateSV::AnnotateForDGv: Reading & Storing DGV TSV file as dictionary")
    chroms, starts, ends, labels = [], [], [], []
    if os.path.isfile(filename):
        with open(filename, 'r') as filecontent:
            start, end, name, varType = DgvColumnPositions(filecontent.readline())
            for line in filecontent:
                if not line.strip():
                    continue
                data = line.rstrip('\n').split('\t')
                chroms.append(hp.StripChr(data[0]))
                starts.append(int(data[start]) + 1)
                ends.append(int(data[end]))
                labels.append(data[name] + '-' + data[varType])
    try:
        return IntervalIndex(chroms, starts, ends), labels
    except ValueError as error:
        raise SystemExit("iAnnotateSV: DGV file has %s: %s" % (error, filename))

def AnnotateDGv(verbose, count, sv, dgv):
    """Labels of the DGV rows holding each breakpoint, in file order: (site1 labels, site2 labels)."""
    if(verbose):
        logger.info("iAnnotateSV::AnnotateForDGv: Checking Entry %d in DGv data", count)
    sites, absent = hp.BreakpointLabels(dgv, sv)
    if(verbose):
        for chrom in absent:
            logger.warning("iAnnotateSV::AnnotateForDGv: Chromosome %s is not there in the DGv dictionary", chrom)
    return sites
