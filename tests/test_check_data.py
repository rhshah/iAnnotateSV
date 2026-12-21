import subprocess
import sys
import zipfile

import pytest

from support import REPO

POINTER = b'version https://git-lfs.github.com/spec/v1\noid sha256:' + b'0' * 64 + b'\nsize 9\n'


@pytest.mark.parametrize('member,content,max_bytes,ok', [
    ('iAnnotateSV/data/references/hg19.sv.table.txt', POINTER, 90_000_000, False),
    ('iAnnotateSV/data/references/hg19.sv.table.txt', b'#name\ttxStart\n', 100, False),
    ('iAnnotateSV/data/references/hg19.sv.table.txt', b'#name\ttxStart\n', 90_000_000, True),
])
def test_check_data_dist(member, content, max_bytes, ok, tmp_path):
    whl = tmp_path / 'x-1.0-py3-none-any.whl'
    with zipfile.ZipFile(whl, 'w') as z:
        z.writestr(member, content)
    (tmp_path / 'lfs.txt').write_text('')
    r = subprocess.run([sys.executable, REPO / 'scripts/check_data.py', 'dist', whl,
                        '--max-bytes', str(max_bytes), '--lfs-list', tmp_path / 'lfs.txt'])
    assert (r.returncode == 0) == ok
