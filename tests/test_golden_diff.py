import sys

import pytest

from support import REPO

sys.path.insert(0, str(REPO / 'scripts'))
import golden_diff  # noqa: E402

HEADER = ['chr1', 'pos1', 'chr2', 'pos2', 'gene1', 'transcript1']
ROW = ['1', '100', '2', '200', 'TP53', 'NM_1']


def table(path, header, *rows):
    path.write_text('\n'.join('\t'.join(r) for r in (header,) + rows) + '\n')
    return str(path)


SWAP = ['chr1', 'pos1', 'chr2', 'pos2', 'transcript1', 'gene1']
CASES = [
    ('identical', HEADER, ROW, []),
    ('cell', HEADER, ROW[:4] + ['BRCA1', 'NM_1'], [('1:100>2:200', 'gene1', 'TP53', 'BRCA1')]),
    ('swap', SWAP, ROW[:4] + ['NM_1', 'TP53'], [('moved column', 'gene1 5 6')]),
    ('append', HEADER + ['NEW'], ROW + ['x'], [('added column', 'NEW at 7')]),
    ('insert', HEADER[:2] + ['NEW'] + HEADER[2:], ROW[:2] + ['x'] + ROW[2:],
     [('added column', 'NEW at 3'), ('added column', 'NEW is not at the end')]),
    ('short row', HEADER, ROW[:5], [('row 1:100>2:200: 5 fields, header has 6',)]),
]


@pytest.mark.parametrize('header, row, expected', [c[1:] for c in CASES], ids=[c[0] for c in CASES])
def test_golden_diff_reports(tmp_path, header, row, expected):
    """A column reorder or a mid-table insert must be reported: before, both passed the golden gate unseen."""
    old = table(tmp_path / 'old.tsv', HEADER, ROW)
    new = table(tmp_path / 'new.tsv', header, row)
    assert list(golden_diff.diff_lines(old, new)) == expected
