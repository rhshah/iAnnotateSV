"""A sorted per-chromosome index of a table's intervals, built once per run, so that a lookup does not scan the table.

Intervals are closed on both ends and no coordinate is converted. Every lookup returns row numbers (positions in the
table) in ascending order, so callers see hits in table order. Chromosome names are compared as given. A row with a
missing start or end (NaN, None) has no interval: no position lookup returns it, but `rows` still lists it. Every other
start and end must be a whole number in int64's range, or building the index raises ValueError (`as_int64`).
"""

import numpy as np
import pandas as pd

_EMPTY = np.empty(0, dtype=np.int64)
_EMPTY.flags.writeable = False
_ABSENT = (_EMPTY, _EMPTY, _EMPTY, _EMPTY, 0)  # the group of a chromosome the table lacks
_INT64_MAX = np.iinfo(np.int64).max
_FLOAT_LIMIT = 2.0 ** 63  # a float holds int64's range as -2**63 <= x < 2**63


def _whole_int64(value):
    """Whether one value (of an object array) is a whole number in int64's range; a string is not."""
    try:
        return int(value) == value and -_FLOAT_LIMIT <= int(value) < _FLOAT_LIMIT
    except (TypeError, ValueError, OverflowError):
        return False


def as_int64(values):
    """Return `values` as an int64 array, with no copy when they are int64 already.

    Raises `ValueError` naming the first value that is not a whole number in int64's range, where a plain cast would
    wrap a uint64 above 2**63 - 1 to a negative number, turn a float outside the range into a wrong one, cut a
    fraction, or raise OverflowError for a larger Python int. NaN is not a whole number.
    """
    array = np.asarray(values)
    kind = array.dtype.kind
    if kind in "ib":
        good = None
    elif kind == "u":
        good = array <= _INT64_MAX
    elif kind == "f":
        good = (array >= -_FLOAT_LIMIT) & (array < _FLOAT_LIMIT) & (np.trunc(array) == array)
    else:
        good = np.array([_whole_int64(value) for value in array.tolist()], dtype=bool)
    if good is not None and not good.all():
        raise ValueError("a start or end that is not a whole number in int64's range (%s)" % array[~good][0])
    return array.astype(np.int64, copy=False)


class IntervalIndex:
    """The rows of a table, grouped by chromosome and sorted by interval start."""

    def __init__(self, chroms, starts, ends):
        """Index one interval per table row; row `i` is position `i` of the three aligned array-likes.

        Raises `ValueError` (from `as_int64`) when a start or end that is not missing is not a whole number in int64's
        range.
        """
        codes, names = pd.factorize(pd.Series(chroms, copy=False))
        present = np.asarray(~(pd.isna(starts) | pd.isna(ends)))
        if not present.all():  # NaN has no int64: cast a placeholder, in rows that the sorted arrays leave out
            starts, ends = np.where(present, starts, 0), np.where(present, ends, 0)
        starts = as_int64(starts)
        ends = as_int64(ends)
        by_code = np.argsort(codes, kind="stable")
        by_code.flags.writeable = False  # `rows` hands out views of it
        bounds = np.searchsorted(codes[by_code], np.arange(len(names) + 1))
        # chromosome -> (all row numbers ascending; the rows with an interval sorted by start, their starts and their
        #                ends; the longest interval's end - start)
        self._groups = {}
        for name, first, last in zip(names.tolist(), bounds[:-1], bounds[1:]):
            ascending = by_code[first:last]
            rows = ascending[present[ascending]]
            rows = rows[np.argsort(starts[rows], kind="stable")]
            arrays = (ascending, rows, starts[rows], ends[rows])
            for array in arrays:
                array.flags.writeable = False
            self._groups[name] = (*arrays, int((ends[rows] - starts[rows]).max(initial=0)))

    @classmethod
    def from_table(cls, table, chrom, start, end):
        """Index the columns `chrom`, `start` and `end` of a DataFrame.

        Raises `ValueError` when the table's index is not 0..n-1, because a row number would then not be a row label.
        """
        if not table.index.equals(pd.RangeIndex(len(table))):
            raise ValueError("IntervalIndex needs a table indexed 0..n-1; call reset_index(drop=True) first")
        return cls(table[chrom], table[start], table[end])

    def rows(self, chrom):
        """Every row on `chrom`, with or without an interval, as a read-only array that the index holds (no copy per
        call)."""
        return self._groups.get(chrom, _ABSENT)[0]

    def containing(self, chrom, pos):
        """Rows on `chrom` with start <= `pos` <= end."""
        _, rows, starts, ends, longest = self._groups.get(chrom, _ABSENT)
        first = np.searchsorted(starts, pos - longest, side="left")
        last = np.searchsorted(starts, pos, side="right")
        return np.sort(rows[first:last][ends[first:last] >= pos])

    def within(self, chrom, lo, hi):
        """Rows on `chrom` that lie inside `lo`..`hi`: `lo` <= start and end <= `hi`."""
        _, rows, starts, ends, _ = self._groups.get(chrom, _ABSENT)
        first = np.searchsorted(starts, lo, side="left")
        last = np.searchsorted(starts, hi, side="right")
        return np.sort(rows[first:last][ends[first:last] <= hi])

    def __eq__(self, other):
        """Whether both index the same chromosomes, rows, starts and ends in the same row order.

        Rows whose chromosome is missing (NaN, which `pd.factorize` codes as -1) belong to no group and are not
        compared. Of a row with a missing start or end, only its number and chromosome are compared.
        """
        if not isinstance(other, IntervalIndex):
            return NotImplemented
        return self._groups.keys() == other._groups.keys() and all(
            all(np.array_equal(mine, theirs) for mine, theirs in zip(group, other._groups[name]))
            for name, group in self._groups.items())
