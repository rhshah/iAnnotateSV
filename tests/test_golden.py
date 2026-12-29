import json

import pandas as pd
import pytest

from support import BIG_TEST_DATA, CV6, GOLDEN, TEST_DATA, read_tsv, run_cli, use_test_data


@pytest.mark.parametrize('name,svs,canonical', [
    ('hg19_cv6', TEST_DATA, CV6), ('hg19_auto', BIG_TEST_DATA, None)])
def test_golden(name, svs, canonical, tmp_path, monkeypatch):
    use_test_data(monkeypatch)
    c = f' -c {canonical}' if canonical else ''
    run_cli(f'-r hg19 -i {svs}{c} -ofp t -o {tmp_path}')
    for kind, out in [('functional', 't_functional.txt'), ('annotated', 't_Annotated.txt')]:
        pd.testing.assert_frame_equal(read_tsv(tmp_path / out), read_tsv(GOLDEN / f'{name}_{kind}.tsv'))
    counts = json.loads((tmp_path / 't_Annotated.json').read_text())['Cosmic_Fusion_Counts'].values()
    assert {type(count) for count in counts} == {int, type(None)}  # a count stays a JSON number, not text

