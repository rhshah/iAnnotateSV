import helper as hp
import pandas as pd
import pytest
from support import CV6, PROFILES

import Profile


@pytest.mark.parametrize('name,ok', [('msk', True), ('none', True), ('nope', False)])
def test_load_profile(name, ok):
    """A profile name that silently loads nothing (a typo read as `none`), or a profile with an empty or misread
    gene list, would only show as missing MSK wording."""
    if not ok:
        with pytest.raises(ValueError, match="unknown profile 'nope'"):
            Profile.load_profile(name)
        return
    p = Profile.load_profile(name)
    if name == 'none':
        assert p is None
    else:
        assert p.canonical['ABL1'] == ('NM_005157.4', 'NM_005157')
        assert 'ALK' in p.hotspots and 'BCR:ABL1' in p.fallback_fusions and 'EGFR' in p.panel
        assert p.kinase_cds.set_index('gene').loc['ALK', ['cds_from', 'cds_to']].tolist() == [3349, 4146]


def test_canonical_list():
    """The merged list read as a `-c` file must give one transcript per gene (the extra columns read as more
    transcripts would switch FindCT to the lowest zone) and cv6's transcript wherever the two lists differ."""
    mode, d = hp.ReadCanonicalFile(str(PROFILES / 'msk' / 'canonical_transcripts.tsv'))
    assert mode == 'gene' and d['ABL1'] == ['NM_005157.4']
    diff = pd.read_csv(PROFILES / 'msk' / 'canonical_differences.tsv', sep='\t', dtype=str)
    p = Profile.load_profile('msk')
    assert all(p.canonical[g][1] == cv6 and hp.StripVersion(d[g][0]) == cv6 for g, cv6 in zip(diff.Gene, diff.cv6))
    listed = pd.read_csv(CV6, sep=r'\s+', dtype=str)
    assert all(hp.StripVersion(p.canonical[g][0]) == hp.StripVersion(t)
               for g, t in zip(listed.Gene, listed.Transcripts) if g in p.canonical)
