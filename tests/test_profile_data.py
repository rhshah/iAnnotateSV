import pandas as pd

from support import ORACLE, PROFILES, read_list


def test_imported_data():
    """The data and oracle exported from sv_annotator are whole: a truncated or misparsed copy, a `#` kinase row
    left in, or oracle rows numbered off by one would only show later as wrong MSK wording."""
    p = PROFILES / 'msk'
    canon = pd.read_csv(p / 'refseq_canonical_transcripts.tsv', sep='\t', dtype=str)
    assert len(canon) == 18238 and canon.set_index('Gene').loc['ABL1', 'Lookup_Transcript'] == 'NM_005157.4'
    assert 'ALK' in read_list(p / 'hotspots.txt')
    assert {'EML4:ALK', 'BCR:ABL1'} <= set(pd.read_csv(p / 'oncokb_fusions_2019-01.tsv', sep='\t')['fusion'])
    assert not pd.read_csv(p / 'kinase_domains_hg19_genomic.tsv', sep='\t')['HUGO'].str.startswith('#').any()
    o = pd.read_csv(ORACLE, sep='\t', dtype=str)
    r = o.set_index('row').loc['6']
    assert len(o) == 157 and set(o.strands) <= {'type', 'inferred', 'none'}
    assert (r.gene1, r.gene2, r.annotation) == ('BCR', 'ABL1',
        'BCR (NM_004327) - ABL1 (NM_005157) fusion: t(9;22)(q34.12;q11.23)(chr9:g.133729722::chr22:g.23632014)')
