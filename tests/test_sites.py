import pytest

from support import CASES, annotate, case_kw, read_tsv
import models

ROWS = read_tsv(CASES / 'sites.tsv').to_dict('records')
DESCRIBED = [r for r in ROWS if not r['expected'].startswith('!')]


def case_id(row):
    return f"{row['chrom']}:{row['pos']}:{row['why']}"


@pytest.mark.parametrize('row', ROWS, ids=case_id)
def test_site_cases(ref_mini, row):
    """A breakpoint gets the wrong auto-mode site text, or does not raise its `!Name` exception (one row of
    tests/cases/sites.tsv each)."""
    if row['expected'].startswith('!'):
        with pytest.raises(getattr(models, row['expected'][1:])):
            annotate(ref_mini, row['chrom'], int(row['pos']), **case_kw(row))
        return
    desc = annotate(ref_mini, row['chrom'], int(row['pos']), **case_kw(row))[2]
    assert (desc[:len(row['expected'])] if row['match'] == 'prefix' else desc) == row['expected']


@pytest.mark.parametrize('row', DESCRIBED, ids=case_id)
def test_list_mode_matches_auto(ref_mini, row):
    """The `-c` list mode and auto mode disagree on a site (text, zone, strand, intron number or frame): each
    mode had its own copy of the code, and auto mode's copy read the frame from the zone column (D1)."""
    auto = annotate(ref_mini, row['chrom'], int(row['pos']), **case_kw(row))[2:]
    lists = annotate(ref_mini, row['chrom'], int(row['pos']), auto=False, **case_kw(row))[2:]
    assert auto == tuple(None if values[0] == 'Null' else values[0] for values in lists)
