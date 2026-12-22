import sys

import pytest

from support import REPO

sys.path.insert(0, str(REPO / 'scripts'))
import docs_sync as ds  # noqa: E402

PAGE = ("x\n<!-- docs_sync:begin a -->\n| Column | With |\n|---|---|\n| `chr1` | always |\n"
        "| `kinase_domain1` | `-c` only |\n<!-- docs_sync:end a -->\n"
        "<!-- docs_sync:begin example-b -->\n| x |\n<!-- docs_sync:end example-b -->\n")


def test_check_reports_stale_or_missing_blocks():
    """Catches a sync check that passes because it found no block or compared nothing."""
    assert 'new' in ds.replace_block(PAGE, 'a', 'new')
    with pytest.raises(ValueError):
        ds.replace_block(PAGE, 'b', 'new')
    assert ds.block_problems('p', PAGE, {'example-b': '| x |'}) == []
    problems = ds.block_problems('p', PAGE, {'example-b': '| y |', 'a': 'help', 'c': 'help'})
    assert [line.split(' ', 3)[2] for line in problems] == ['example-b', 'a', 'c']  # stale table, stale help, missing
    rows = ds.table_rows(PAGE, 'a')
    assert rows == [('chr1', 'always'), ('kinase_domain1', '-c only')]
    assert ds.column_problems(rows, ['chr1', 'kinase_domain1'], ['chr1']) == []
    assert ds.column_problems(rows, ['kinase_domain1', 'chr1'], ['chr1'])            # order differs
    assert ds.column_problems(rows, ['chr1', 'kinase_domain1', 'site1'], ['chr1'])   # a column is missing
    assert ds.column_problems(rows, ['chr1', 'kinase_domain1'], ['chr1', 'pos1'])    # an always column is missing
