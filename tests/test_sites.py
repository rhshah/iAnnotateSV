import pytest

from support import CASES, annotate, case_kw, read_tsv, site
import models

ROWS = read_tsv(CASES / 'sites.tsv').to_dict('records')
# Both modes share the intergenic branch, which returns scalars where list mode returns lists.
DESCRIBED = [r for r in ROWS if not r['expected'].startswith(('!', 'IGR:'))]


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
    """The `-c` list mode and auto mode disagree on a site (text, zone, strand, intron number or frame) of the
    reference row auto mode picks: each mode had its own copy of the code, and auto mode's copy read the frame from
    the zone column (D1)."""
    auto = annotate(ref_mini, row['chrom'], int(row['pos']), **case_kw(row))
    lists = annotate(ref_mini, row['chrom'], int(row['pos']), auto=False, **case_kw(row))
    i = lists[7].index(auto[7])
    assert auto[2:] == tuple(None if values[i] == 'Null' else values[i] for values in lists[2:])


def test_missing_gene_name(ref_mini):
    """A missing gene name (`name2` NaN, as in the Ensembl table) crashes site text building on the intergenic
    path (the nearest-gene text) or on the genic path (the exon or intron text)."""
    ref = ref_mini.copy()
    ref.loc[ref['#name'] == 'ENST00000318522', 'name2'] = float('nan')
    assert site(ref, '2', 42333048).startswith('IGR: 500bp after ')
    assert site(ref, '2', 42301241).endswith('of nan(+)')
