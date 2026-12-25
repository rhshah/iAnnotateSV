"""A sorted per-chromosome index of a table's intervals, built once per run, so that a lookup does not scan the table.

Intervals are closed on both ends and no coordinate is converted. Every lookup returns row numbers (positions in the
table) in ascending order, so callers see hits in table order. Chromosome names are compared as given.
"""

import numpy as np
import pandas as pd

_EMPTY = np.empty(0, dtype=np.int64)
_EMPTY.flags.writeable = False
_ABSENT = (_EMPTY, _EMPTY, _EMPTY, _EMPTY, 0)  # the group of a chromosome the table lacks


class IntervalIndex:
    """The rows of a table, grouped by chromosome and sorted by interval start."""

    def __init__(self, chroms, starts, ends):
        """Index one interval per table row; row `i` is position `i` of the three aligned array-likes."""
        codes, names = pd.factorize(pd.Series(chroms, copy=False))
        starts = np.asarray(starts, dtype=np.int64)
        ends = np.asarray(ends, dtype=np.int64)
        by_code = np.argsort(codes, kind="stable")
        by_code.flags.writeable = False  # `rows` hands out views of it
        bounds = np.searchsorted(codes[by_code], np.arange(len(names) + 1))
        # chromosome -> (row numbers ascending, row numbers sorted by start, their starts, their ends,
        #                the longest interval's end - start)
        self._groups = {}
        for name, first, last in zip(names.tolist(), bounds[:-1], bounds[1:]):
            ascending = by_code[first:last]
            rows = ascending[np.argsort(starts[ascending], kind="stable")]
            arrays = (ascending, rows, starts[rows], ends[rows])
            for array in arrays:
                array.flags.writeable = False
            self._groups[name] = (*arrays, int((ends[rows] - starts[rows]).max()))

    @classmethod
    def from_table(cls, table, chrom, start, end):
        """Index the columns `chrom`, `start` and `end` of a DataFrame.

        Raises `ValueError` when the table's index is not 0..n-1, because a row number would then not be a row label.
        """
        if not table.index.equals(pd.RangeIndex(len(table))):
            raise ValueError("IntervalIndex needs a table indexed 0..n-1; call reset_index(drop=True) first")
        return cls(table[chrom], table[start], table[end])

    def rows(self, chrom):
        """Every row on `chrom`, as a read-only array that the index holds (no copy per call)."""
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
        """Whether both index the same chromosomes, starts and ends in the same row order.

        Rows whose chromosome is missing (NaN, which `pd.factorize` codes as -1) belong to no group and are not
        compared.
        """
        if not isinstance(other, IntervalIndex):
            return NotImplemented
        return self._groups.keys() == other._groups.keys() and all(
            all(np.array_equal(mine, theirs) for mine, theirs in zip(group, other._groups[name]))
            for name, group in self._groups.items())
