"""Canonical transcript files: gene mode and breakpoint mode, and the transcript pick."""
import pytest
from support import CV6

import FindCanonicalTranscript as fct
import helper as hp


def test_read_canonical_file(tmp_path):
    """Catches a breakpoint file read as a gene list (a crash in the kinase step), ids read as numbers so
    `001` and `1` collide (D7), a breakpoint file without a gene or transcript column failing with a bare KeyError,
    and an id listed twice silently keeping its last transcript."""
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


@pytest.mark.parametrize('txs,zones,ct_dict,bkp_tx,expected,warned', [
    (['ENST00000111111', 'ENST00000318522'], [1, 2], {}, ('EML4', 'ENST00000318522.14'), 'ENST00000318522', ''),
    (['ENST00000318522'], [2], {}, ('EML4', 'ENST00000999999'), 'ENST00000318522', 'ENST00000999999'),
    (['ENST00000111111', 'ENST00000318522'], [1, 2], {'EML4': ['ENST00000318522.14']}, None, 'ENST00000318522', ''),
])
def test_find_ct_listed_transcript(txs, zones, ct_dict, bkp_tx, expected, warned, caplog):
    """Catches a versioned transcript id, in a breakpoint file or a gene list, that never matches a table without
    versions (D7, Review Focus 1), and a transcript that does not overlap the breakpoint being dropped without a
    warning naming it."""
    n = len(txs)
    out = fct.FindCT(['EML4'] * n, txs, ['s'] * n, zones, ['+'] * n, [13] * n, [1] * n, list(range(n)), ct_dict,
                     bkpTx=bkp_tx)
    assert out[1] == expected and warned in caplog.text and bool(caplog.records) == bool(warned)
