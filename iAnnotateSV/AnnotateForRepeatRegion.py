'''
Created on 12/23/2015
@Ronak Shah

'''

import csv
import io
import os
import logging
import numpy as np
import pandas as pd
import helper as hp
from IntervalIndex import IntervalIndex
logger = logging.getLogger(__name__)
READ_OPTIONS = dict(sep='\t', header=None, quoting=csv.QUOTE_NONE, na_filter=False)


class RepeatLabels:
    """Repeat labels by row: label i joins row i's fields after the end column with '-'.

    The fields are kept as category codes, so a label costs a few bytes until a hit asks for its text.
    """

    def __init__(self, columns):
        """`columns`: the label columns, as categorical Series in file column order."""
        self._columns = [(column.cat.codes.to_numpy(), column.cat.categories.tolist()) for column in columns]

    def __getitem__(self, row):
        return '-'.join(names[codes[row]] for codes, names in self._columns)


def DataLineTabs(filename):
    """Return (data lines, tab counts seen, first line's tabs) for a repeat file, read in 1 MB blocks. The data lines
    are the lines after the first that hold more than spaces, the lines pandas reads as rows; a line ends at \\n, \\r
    or \\r\\n. The tab counts hold at least the fewest and the most tabs on one data line, so one count means every
    line has it. The first line's tabs are None only for a file with no line; whether it is data is the caller's call.

    A NUL byte anywhere in the file stops the run: pandas would end the field at it.
    """
    lines, counts, first, tail = 0, set(), None, b''
    with open(filename, 'rb') as handle:
        while True:
            block = handle.read(1 << 20)
            chunk = tail + block
            if block:  # whole lines only; the rest waits for the next block
                cut = max(chunk.rfind(b'\n'), chunk.rfind(b'\r') if b'\r' in chunk else -1) + 1
                chunk, tail = chunk[:cut], chunk[cut:]
            elif chunk:  # a last line without a line end
                chunk += b'\n'
            if b'\0' in chunk:
                raise SystemExit("iAnnotateSV: repeat file has a NUL byte: %s" % filename)
            if chunk:
                if b'\r' in chunk:
                    chunk = chunk.replace(b'\r\n', b'\n').replace(b'\r', b'\n')
                chars = np.frombuffer(chunk, np.uint8)
                marks = chars[(chars == 9) | (chars == 10)]  # the tabs and line ends, in file order
                tabs = np.diff(np.flatnonzero(marks == 10), prepend=-1) - 1  # tabs on each line
                data = np.ones(len(tabs), bool)
                if first is None:  # the first line is counted apart, as it may be a header
                    data[0], first = False, int(tabs[0])
                maybe_blank = np.flatnonzero(data & (tabs == 0)).tolist()
                ends = np.flatnonzero(chars == 10) if maybe_blank else None
                for line in maybe_blank:  # pandas skips a line that is empty or holds only spaces
                    data[line] = bool(chunk[(ends[line - 1] + 1 if line else 0):ends[line]].strip(b' '))
                if data.any():
                    lines += int(data.sum())
                    counts.update({int(tabs[data].min()), int(tabs[data].max())})
            if not block:
                return lines, counts, first


def FirstLineIsHeader(filename):
    """True when pandas cannot read the start and end (the second and third fields) of the file's first line as int64,
    nor as integers of its own choosing, as for a header such as `chrom start end`, or a line with fewer than three
    fields (an empty or space-only line among them). A start or end from 2**63 to 2**64 - 1 is read as uint64, so its
    line is data and the full read stops on it, as on pandas 2. Bytes that are not text are replaced here, as only the
    start and end decide; the full read stops on them."""
    with open(filename, errors='replace') as handle:
        line = handle.readline()
    try:
        pd.read_csv(io.StringIO(line), usecols=[1, 2], dtype='int64', **READ_OPTIONS)
    except (ValueError, OverflowError):  # pandas' parse errors are ValueErrors too
        try:
            bounds = pd.read_csv(io.StringIO(line), usecols=[1, 2], **READ_OPTIONS)
        except ValueError:
            return True
        return not all(pd.api.types.is_integer_dtype(dtype) for dtype in bounds.dtypes)
    return False


def ReadRepeatFile(filename, verbose):
    """Return (IntervalIndex of the repeats, their RepeatLabels); a missing file, or one with no data line, gives an
    empty index.

    Rows follow the file's data lines in order. The first line is data unless it is a header (`FirstLineIsHeader`);
    1.6.1 and earlier always skipped it, and the bundled hg19 file has no header, so its first repeat was never reported
    (D13, fixed in 1.6.2). Lines that are empty or hold only spaces are skipped, as pandas skips them. Chromosomes lose
    'chr'. Starts are 0-based in the file, as in UCSC's `rmsk` table, so each gets 1 added and every repeat is 1-based
    closed, like the input positions; ends are the file's values. 1.6.1 and earlier used the starts as they were, so the
    base before each repeat was reported inside it (D20, fixed in 1.6.2).

    A file whose data lines have different numbers of fields stops the run, where 1.6.0 read each line as it was.
    A start or end that is missing or not an integer stops the run when the file is read, where 1.6.0 failed only when a
    breakpoint fell on that chromosome; pandas decides what is an integer, so 12.0 and 1e3 pass and 1_000 does not.
    A start or end outside int64's range, or a NUL byte anywhere in the file, stops the run too, where 1.6.0 compared
    the number as it was and kept the NUL in the field.
    """
    if(verbose):
        logger.info("iAnnotateSV::AnnotateForRepeatRegion: Reading & Storing Repeat TSV file as dictionary")
    lines, tabs, first = DataLineTabs(filename) if os.path.isfile(filename) else (0, set(), None)
    header = first is None or FirstLineIsHeader(filename)
    if not header:
        lines += 1
        tabs.add(first)
    if not lines:
        return IntervalIndex([], [], []), RepeatLabels([])
    if len(tabs) > 1:
        raise SystemExit("iAnnotateSV: repeat file has lines with different numbers of fields (%d to %d): %s"
                         % (min(tabs) + 1, max(tabs) + 1, filename))
    width = tabs.pop() + 1
    options = dict(skiprows=int(header), **READ_OPTIONS)
    # pandas reads a text handle, so lines end where 1.6.0's did: its own \r handling misreads some files. Up to three
    # reads: the bounds, then the labels as categories, then, alone and as text, any label column pandas 3.1 read as
    # numbers or booleans, so a label keeps the file's text (a score written 007, a column of TRUE). One read of every
    # column took the peak memory of reading the hg19 file from about 650 MB to 1 GB (pandas 2.2.2); every label
    # column read as text would take it from about 580 to 745 MB (pandas 3.1.2)
    try:
        with open(filename) as handle:
            bounds = pd.read_csv(handle, usecols=[1, 2], dtype='int64', **options)
    except UnicodeDecodeError as error:
        raise SystemExit("iAnnotateSV: repeat file could not be decoded as text (%s): %s" % (error, filename))
    except (ValueError, OverflowError) as error:  # pandas' error says what it could not read
        raise SystemExit("iAnnotateSV: repeat file's start and end columns could not be read as int64 (%s): %s"
                         % (error, filename))
    with open(filename) as handle:
        names = pd.read_csv(handle, usecols=[0, *range(3, width)], dtype='category', **options)
    inferred = [column for column in names.columns if not pd.api.types.is_string_dtype(names[column].cat.categories)]
    if inferred:
        with open(filename) as handle:
            text = pd.read_csv(handle, usecols=inferred, dtype=str, **options)
        for column in inferred:
            names[column] = text[column].astype('category')
    repeats = IntervalIndex(names[0].map(hp.StripChr), bounds[1] + 1, bounds[2])
    return repeats, RepeatLabels([names[column] for column in names.columns[1:]])


def AnnotateRepeatRegion(verbose, count, sv, repeats):
    """Labels of the repeats holding each breakpoint, in file order: (site1 labels, site2 labels)."""
    if(verbose):
        logger.info("iAnnotateSV::AnnotateForRepeatRegion: Checking Entry %d in Repeat data", count)
    sites, absent = hp.BreakpointLabels(repeats, sv)
    if(verbose):
        for chrom in absent:
            logger.info("iAnnotateSV::AnnotateForRepeatRegion: Chromosome %s is not there in the repeat dictionary", chrom)
    return sites
