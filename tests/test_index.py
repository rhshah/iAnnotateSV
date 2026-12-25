import numpy as np
import pandas as pd
import pytest

from support import SLICES
from IntervalIndex import IntervalIndex

TABLES = [  # (file under the hg19 slices, chromosome column, start column, end column, read_csv options)
    ("references/hg19.sv.table.txt", "chrom", "txStart", "txEnd", {}),
    ("repeat_region/hg19_repeatRegion.tsv", 0, 1, 2, {"header": None}),
    ("database_of_genomic_variants/hg19_DGv_Annotation.tsv", "chrom", "chromStart", "chromEnd", {}),
    ("UcscUniprotdomainInfo/hg19.uniprot.spAnnot.table.txt", "#chrom", "chromStart", "chromEnd", {}),
]


@pytest.mark.parametrize("path, chrom, start, end, options", TABLES)
def test_index_matches_scan(path, chrom, start, end, options):
    """The index returns the rows a full scan finds, in table order, for random positions, both ends
    of every 50th row and of the longest row, one base past each end, and a chromosome the table lacks. A row missing
    its start or end is in `rows` only. A start or end that int64 cannot hold exactly (a uint64 past its maximum, a
    float past its range or with a fraction, a larger Python int) raises ValueError instead of wrapping."""
    table = pd.read_csv(SLICES / path, sep="\t", **options)
    index = IntervalIndex.from_table(table, chrom, start, end)
    chroms, starts, ends = (table[c].to_numpy() for c in (chrom, start, end))
    rng = np.random.default_rng(7)
    probes = list(zip(chroms, rng.integers(starts.min() - 10, ends.max() + 10, len(table)).tolist()))
    for i in list(range(0, len(table), 50)) + [int(np.argmax(ends - starts))]:
        probes += [(chroms[i], int(p)) for p in (starts[i] - 1, starts[i], ends[i], ends[i] + 1)]
    for c, p in probes + [("chrNone", 100), ("None", 100)]:
        on = chroms == c
        assert index.containing(c, p).tolist() == np.flatnonzero(on & (starts <= p) & (ends >= p)).tolist()
        assert index.within(c, p - 5000, p + 5000).tolist() == np.flatnonzero(
            on & (starts >= p - 5000) & (ends <= p + 5000)).tolist()
        assert index.rows(c).tolist() == np.flatnonzero(on).tolist()
    with pytest.raises(ValueError):
        IntervalIndex.from_table(table.iloc[1:], chrom, start, end)
    holed = table.astype({start: float, end: float})
    holed.loc[0, start] = holed.loc[1, end] = np.nan
    index = IntervalIndex.from_table(holed, chrom, start, end)
    for i in (0, 1):
        on = np.flatnonzero(chroms == chroms[i]).tolist()
        assert index.rows(chroms[i]).tolist() == on
        assert index.within(chroms[i], -2**62, 2**62).tolist() == [r for r in on if r > 1]
        for p in (-2**62, starts[i], ends[i]):
            assert not {0, 1} & set(index.containing(chroms[i], p).tolist())
    for bad in (np.array([2**63], dtype=np.uint64), [2.0**63], [-1e19], [1.5], [2**64]):
        with pytest.raises(ValueError, match="int64's range"):
            IntervalIndex(["1"], [0], bad)
