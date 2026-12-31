"""Canonical transcript files: gene mode and breakpoint mode, and the transcript pick."""
import pytest
from support import CV6

import FindCanonicalTranscript as fct
import helper as hp


def test_read_canonical_file(tmp_path, caplog):
    """Catches a breakpoint file read as a gene list (a crash in the kinase step), ids read as numbers so
    `001` and `1` collide (D7), a breakpoint file without a gene or transcript column failing with a bare KeyError,
    an id listed twice silently keeping its last transcript, and a gene list whose padded cells never match, or
    whose repeated gene silently keeps its last row (D22)."""
    p = tmp_path / 'tx.txt'
    p.write_text('gene\ttranscript\tid\nEML4\tENST00000318522\tfusion_1A\n')
    assert hp.ReadCanonicalFile(str(p)) == ('breakpoint', {'fusion_1A': ('EML4', 'ENST00000318522')})
    mode, d = hp.ReadCanonicalFile(str(CV6))
    assert mode == 'gene' and d['ABL1'] == ['NM_005157']
    p.write_text('id\tGene\tTranscripts\n1\tEML4\tENST00000318522\n')
    with pytest.raises(SystemExit, match='needs gene, transcript and id columns'):
        hp.ReadCanonicalFile(str(p))
    p.write_text('gene\ttranscript\tid\nA\tT1\t1\nB\tT2\t1\nC\tT3\t2\n')
    with pytest.raises(SystemExit, match='more than once: 1:'):
        hp.ReadCanonicalFile(str(p))
    p.write_text('Gene\tTranscripts\nABL1 \t NM_005157\nABL1\tNM_007313\n')
    assert hp.ReadCanonicalFile(str(p)) == ('gene', {'Gene': ['Transcripts'], 'ABL1': ['NM_005157']})
    assert [r.getMessage() for r in caplog.records if r.levelname == 'WARNING' and 'ABL1' in r.getMessage()] != []


# Oracle row 33's site 2: LRRC14's promoter (790 bp upstream) and RECQL4 exon 4, LRRC14 first in the hg19 table.
LRRC14_RECQL4 = ('LRRC14 RECQL4', ['NM_014665', 'NM_004260'], [5, 1])


@pytest.mark.parametrize('genes,txs,zones,ct_dict,bkp_tx,expected,warned', [
    ('EML4 EML4', ['ENST00000111111', 'ENST00000318522'], [1, 2], {}, ('EML4', 'ENST00000318522.14'),
     'ENST00000318522', ''),
    ('EML4', ['ENST00000318522'], [2], {}, ('EML4', 'ENST00000999999'), 'ENST00000318522', 'ENST00000999999'),
    pytest.param(*LRRC14_RECQL4, {'LRRC14': ['NM_014665']}, None, 'NM_004260', '',
                 id='D17: an unlisted gene exon over a listed gene promoter'),
    pytest.param('TP53BP1 TP53BP1', ['NM_005657', 'NM_001141980'], [4, 5], {'TP53BP1': ['NM_001141980']}, None,
                 'NM_001141980', '', id='D17: the listed transcript promoter over its own gene 5-UTR'),
    pytest.param('IKBKG G6PD IKBKG', ['NM_003639', 'NM_000402', 'NM_001099856'], [5, 2, 4],
                 {'IKBKG': ['NM_003639'], 'G6PD': ['NM_000402']}, None, 'NM_000402', '',
                 id='D17: genes in body-hit order, not first-row order (hg19 X:153773062)'),
    # hg19 X:120073000 hits two rows of CT47A1 NM_001080146 (multicopy), the promoter row first; the versions only
    # tell the two rows apart here.
    pytest.param('CT47A1 CT47A1', ['NM_001080146.1', 'NM_001080146.2'], [5, 3], {'CT47A1': ['NM_001080146']},
                 None, 'NM_001080146.2', '', id='D17: the same-name row with the body hit over its promoter row'),
])
def test_find_ct_listed_transcript(genes, txs, zones, ct_dict, bkp_tx, expected, warned, caplog):
    """Catches a versioned transcript id, in a breakpoint file or a gene list, that never matches a table without
    versions (D7, Review Focus 1), a transcript that does not overlap the breakpoint being dropped without a
    warning naming it, and promoter rows (D17) misleading the pick: a gene whose only hit is a promoter taken over
    another gene's exon, a gene put first by its promoter row, or a promoter row taken over a row of the same
    transcript name whose body holds the breakpoint."""
    n = len(txs)
    out = fct.FindCT(genes.split(), txs, ['s'] * n, zones, ['+'] * n, [13] * n, [1] * n, list(range(n)), ct_dict,
                     bkpTx=bkp_tx)
    assert out[1] == expected and warned in caplog.text and bool(caplog.records) == bool(warned)
