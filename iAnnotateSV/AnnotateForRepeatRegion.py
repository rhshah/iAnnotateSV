'''
Created on 12/23/2015
@Ronak Shah

'''

import csv
import os
import logging
import pandas as pd
import helper as hp
from IntervalIndex import IntervalIndex
logger = logging.getLogger(__name__)


class RepeatLabels:
    """Repeat labels by row: label i joins row i's fields after the end column with '-'.

    The fields are kept as category codes, so a label costs a few bytes until a hit asks for its text.
    """

    def __init__(self, columns):
        """`columns`: the label columns, as categorical Series in file column order."""
        self._columns = [(column.cat.codes.to_numpy(), column.cat.categories.tolist()) for column in columns]

    def __getitem__(self, row):
        return '-'.join(names[codes[row]] for codes, names in self._columns)


def ReadRepeatFile(filename, verbose):
    """Return (IntervalIndex of the repeats, their RepeatLabels); a missing file, or one with no line after the first,
    gives an empty index.

    Row i is the file's line i + 2, blank lines skipped: the first line is data but is skipped (D13, fixed in 1.6.2).
    Chromosomes lose 'chr'; starts and ends are the file's values. Where 1.6.0 split each line as it was, a file whose
    lines have different numbers of fields now stops the run, because pandas would pad a short line and cut a long one
    without a word; the check compares the file's tab count with the rows read, so short and long lines that miss and
    add the same number of fields in total get past it (the shipped files have six fields on every line).
    """
    if(verbose):
        logger.info("iAnnotateSV::AnnotateForRepeatRegion: Reading & Storing Repeat TSV file as dictionary")
    options = dict(sep='\t', header=None, skiprows=1, quoting=csv.QUOTE_NONE, na_filter=False)
    width = 0
    if os.path.isfile(filename):
        try:
            width = pd.read_csv(filename, nrows=1, dtype=str, **options).shape[1]
        except pd.errors.EmptyDataError:  # no line after the skipped first one
            pass
    if not width:
        return IntervalIndex([], [], []), RepeatLabels([])
    with open(filename) as handle:
        handle.readline()
        tabs = sum(block.count('\t') for block in iter(lambda: handle.read(1 << 20), ''))
    # Two passes, the bounds then the names: one pass over every column took the peak memory of reading the hg19
    # file from about 650 MB to 1 GB (pandas 2.2.2)
    bounds = pd.read_csv(filename, usecols=[1, 2], dtype='int64', **options)
    if tabs != len(bounds) * (width - 1):
        raise ValueError("iAnnotateSV: the repeat file %s has lines with different numbers of fields" % filename)
    names = pd.read_csv(filename, usecols=[0, *range(3, width)], dtype='category', **options)
    return (IntervalIndex(names[0].map(hp.StripChr), bounds[1], bounds[2]),
            RepeatLabels([names[column] for column in names.columns[1:]]))


def AnnotateRepeatRegion(verbose, count, sv, repeats):
    """Labels of the repeats holding each breakpoint, in file order: (site1 labels, site2 labels)."""
    if(verbose):
        logger.info("iAnnotateSV::AnnotateForRepeatRegion: Checking Entry %d in Repeat data", count)
    sites, absent = hp.BreakpointLabels(repeats, sv)
    if(verbose):
        for chrom in absent:
            logger.info("iAnnotateSV::AnnotateForRepeatRegion: Chromosome %s is not there in the repeat dictionary", chrom)
    return sites
