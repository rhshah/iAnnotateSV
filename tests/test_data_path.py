import pytest

import helper as hp


def test_lfs_pointer_is_refused(tmp_path, monkeypatch):
    """Catches an LFS pointer read as data (D12), and a package file that the install links to a file elsewhere no
    longer counting as package data (no sha256 compare, fit-check warnings on shipped lists)."""
    p = tmp_path / 'references' / 'hg19.sv.table.txt'
    p.parent.mkdir()
    p.write_text('version https://git-lfs.github.com/spec/v1\noid sha256:00\nsize 1\n')
    monkeypatch.setenv('IANNOTATESV_DATA_DIR', str(tmp_path))
    with pytest.raises(RuntimeError, match='git lfs pull --include'):
        hp.DataPath('references/hg19.sv.table.txt')
    linked = tmp_path / 'package' / 'list.tsv'
    linked.parent.mkdir()
    linked.symlink_to(p)
    monkeypatch.setattr(hp, 'PACKAGE_DATA', str(linked.parent))
    assert hp.InPackageData(str(linked))
