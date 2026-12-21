import pytest

from support import CASES, case_kw, fusion, read_tsv

ROWS = read_tsv(CASES / 'fusions.tsv').to_dict('records')


@pytest.mark.parametrize('row', ROWS, ids=lambda r: f"{r['chrom1']}:{r['pos1']}>{r['chrom2']}:{r['pos2']}:{r['why']}")
def test_fusion_cases(ref_mini, row):
    """A pair of breakpoints gets the wrong fusion text, such as `in frame` for two introns whose frames differ
    (D1); one row of tests/cases/fusions.tsv each."""
    got = fusion(ref_mini, row['chrom1'], int(row['pos1']), int(row['str1']),
                 row['chrom2'], int(row['pos2']), int(row['str2']), **case_kw(row))
    assert got == row['expected']
