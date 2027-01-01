import subprocess
import sys

import pandas as pd

from support import DGV_UCSC, REPO
import AnnotateForDGv as afd


def test_dgv_formats_agree(tmp_path):
    slim = tmp_path / 'slim.tsv'
    subprocess.run([sys.executable, REPO / 'scripts/slim_dgv.py', DGV_UCSC, slim], check=True)
    full, small = afd.ReadDGvFile(str(DGV_UCSC), False), afd.ReadDGvFile(str(slim), False)
    assert full[0] == small[0]
    assert [full[1][i] for i in range(2)] == [small[1][i] for i in range(2)]
    sv = pd.Series({'chr1': '1', 'pos1': 201285800, 'chr2': '1', 'pos2': 1})
    assert afd.AnnotateDGv(False, 0, sv, full)[0] == ['nsv467961-Gain']
