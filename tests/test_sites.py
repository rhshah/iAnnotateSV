import pandas as pd
import pytest

from support import CASES, annotate, as_int, case_kw, read_tsv, site
import models

ROWS = read_tsv(CASES / 'sites.tsv').to_dict('records')
# Both modes share the intergenic branch, which returns scalars where list mode returns lists.
DESCRIBED = [r for r in ROWS if not r['expected'].startswith(('!', 'IGR:'))]


def case_id(row):
    return f"{row['chrom']}:{row['pos']}:{row['why']}"


@pytest.mark.parametrize('row', ROWS, ids=case_id)
def test_site_cases(ref_mini, row):
    """A breakpoint gets the wrong auto-mode site text or intron number, or does not raise its `!Name` exception
    (one row of tests/cases/sites.tsv each). The intron number is counted along the transcript, so intron k lies
    between exons k and k + 1; on a `-` transcript it came out one higher (D18)."""
    if row['expected'].startswith('!'):
        with pytest.raises(getattr(models, row['expected'][1:])):
            annotate(ref_mini, row['chrom'], int(row['pos']), **case_kw(row))
        return
    ann = annotate(ref_mini, row['chrom'], int(row['pos']), **case_kw(row))
    assert (ann[2][:len(row['expected'])] if row['match'] == 'prefix' else ann[2]) == row['expected']
    assert ann[5] == as_int(row['intron'])


# 42264900 lies in two EML4 transcripts, so list mode returns two sites; 42301393's intron frame is 0, which a
# falsy check would write as Null. The other rows add no break here (testing.md rule 1).
@pytest.mark.parametrize('row', [r for r in DESCRIBED if r['pos'] in ('42264900', '42301393')], ids=case_id)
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


def test_tied_transcripts_keep_table_order(ref_mini):
    """Two transcripts with the same coordinates; the one first in table order is chosen."""
    alk = ref_mini[ref_mini["name2"] == "ALK"]
    twin = alk.assign(**{"#name": "TWIN"})
    assert annotate(pd.concat([twin, ref_mini], ignore_index=True), "2", 29223529)[1] == "TWIN"
