import subprocess
import sys

import pandas as pd
import pytest

from support import DGV_UCSC, PACKAGE, REPO
import AnnotateForDGv as afd
import AnnotateForRepeatRegion as afr

# The hg19 repeat file's first line, then three rows that all hold 1:500, their starts out of order, headerless, LF.
REPEATS = (b"1\t16777160\t16777470\tAluSp\t2147\t+\n" b"chr1\t300\t900\tAluY\t2626\t-\n"
           b"1\t100\t800\tL2a\t007\t+\n" b"chr1\t200\t700\tMIR\t300\t+\n")


def _convert(command, kind, source, target):
    subprocess.run([sys.executable, PACKAGE / 'ResourceIntervals.py', command, kind, source, target], check=True)


def _slim_dgv(tmp_path):
    slim = tmp_path / 'slim.tsv'
    subprocess.run([sys.executable, REPO / 'scripts/slim_dgv.py', DGV_UCSC, slim], check=True)
    return slim


def _repeats_to_npz(tmp_path):
    (tmp_path / 'rr.tsv').write_bytes(REPEATS)
    _convert('to-npz', 'repeat', tmp_path / 'rr.tsv', tmp_path / 'rr.npz')
    return tmp_path / 'rr.tsv', tmp_path / 'rr.npz'


def dgv_ucsc_and_slim(tmp_path):
    full, small = afd.ReadDGvFile(str(DGV_UCSC), False), afd.ReadDGvFile(str(_slim_dgv(tmp_path)), False)
    assert full[0] == small[0]
    assert [full[1][i] for i in range(2)] == [small[1][i] for i in range(2)]
    sv = pd.Series({'chr1': '1', 'pos1': 201285800, 'chr2': '1', 'pos2': 1})
    assert afd.AnnotateDGv(False, 0, sv, full)[0] == ['nsv467961-Gain']


def repeat_text_and_npz(tmp_path):
    text, npz = (afr.ReadRepeatFile(str(path), False) for path in _repeats_to_npz(tmp_path))
    assert text[0] == npz[0]
    assert [text[1][i] for i in range(4)] == [npz[1][i] for i in range(4)]
    in_order = ['AluY-2626--', 'L2a-007-+', 'MIR-300-+']
    for repeats in (text, npz):
        for pos, hits in ((16777160, []), (16777161, ['AluSp-2147-+'])):
            sv = pd.Series({'chr1': '1', 'pos1': pos, 'chr2': '1', 'pos2': 500})
            assert afr.AnnotateRepeatRegion(False, 0, sv, repeats) == (hits, in_order)


def repeat_round_trip(tmp_path):
    _, npz = _repeats_to_npz(tmp_path)
    _convert('to-text', 'repeat', npz, tmp_path / 'back.tsv')
    assert (tmp_path / 'back.tsv').read_bytes() == REPEATS


def dgv_round_trip(tmp_path):
    _convert('to-npz', 'dgv', DGV_UCSC, tmp_path / 'dgv.npz')
    _convert('to-text', 'dgv', tmp_path / 'dgv.npz', tmp_path / 'back.tsv')
    assert (tmp_path / 'back.tsv').read_bytes() == _slim_dgv(tmp_path).read_bytes()


@pytest.mark.parametrize('check', [dgv_ucsc_and_slim, repeat_text_and_npz, repeat_round_trip, dgv_round_trip])
def test_interval_formats_agree(tmp_path, check):
    """A DGV file in the UCSC form or slimmed, and a repeat file as text or as `.npz`, read alike; the converter gives a
    `.npz` back as its text (R82)."""
    check(tmp_path)
