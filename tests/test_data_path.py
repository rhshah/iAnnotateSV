import pytest

import helper as hp


def test_lfs_pointer_is_refused(tmp_path, monkeypatch):
    p = tmp_path / 'references' / 'hg19.sv.table.txt'
    p.parent.mkdir()
    p.write_text('version https://git-lfs.github.com/spec/v1\noid sha256:00\nsize 1\n')
    monkeypatch.setenv('IANNOTATESV_DATA_DIR', str(tmp_path))
    with pytest.raises(RuntimeError, match='git lfs pull --include'):
        hp.DataPath('references/hg19.sv.table.txt')
