"""The repeat and DGV files, read into an IntervalIndex and the label of each row (R82).

A file's parser returns its values as written, as FromColumns takes them; everything done to them after that (the
'chr' prefix, the +1 on starts, the index and the labels) is done here, once for both files.
"""

import os

import numpy as np
import pandas as pd

import helper as hp
from IntervalIndex import IntervalIndex, as_int64


def Coded(values):
    """`values`, one string per row, as (codes, names): row i holds names[codes[i]]."""
    column = pd.Categorical(values)
    return column.codes, column.categories.tolist()


class Labels:
    """Labels by row: label i joins row i's fields with '-'.

    Each field is kept as (codes, names), so a label costs a few bytes until a hit asks for its text.
    """

    def __init__(self, columns: list[tuple[np.ndarray, list[str]]]):
        """`columns`: the label fields, as (codes, names) pairs, in label order."""
        self._columns = columns

    def __getitem__(self, row: int) -> str:
        return '-'.join(names[codes[row]] for codes, names in self._columns)


def FromColumns(chroms, starts, ends, labels) -> tuple[IntervalIndex, Labels]:
    """The index and labels of an interval file from its values as written.

    `chroms` and each of `labels` are (codes, names) pairs; chromosome names lose 'chr'. `starts`, 0-based in the file,
    as in UCSC's tables, get 1 added, so every interval is 1-based closed, like the input positions (D20, D21); ends are
    the file's values. A start or end outside int64's range, or a start of int64's maximum, which the +1 would wrap,
    raises ValueError (`as_int64`'s message).
    """
    codes, names = chroms
    starts = as_int64(starts)
    as_int64([int(starts.max(initial=0)) + 1])  # as a Python int, so a start the +1 would wrap is refused (W-017)
    index = IntervalIndex(pd.Categorical.from_codes(codes, names).map(hp.StripChr), starts + 1, ends)
    return index, Labels(labels)


def Read(path: str, read_text, name: str) -> tuple[IntervalIndex, Labels]:
    """The index and labels of the interval file at `path`; a missing file gives an empty index.

    `read_text(path)` parses the file into FromColumns' arguments. A number FromColumns refuses stops the run with a
    message giving `name` and `path`.
    """
    if not os.path.isfile(path):
        return IntervalIndex([], [], []), Labels([])
    columns = read_text(path)
    try:
        return FromColumns(*columns)
    except ValueError as error:
        raise SystemExit("iAnnotateSV: %s has %s: %s" % (name, error, path))
