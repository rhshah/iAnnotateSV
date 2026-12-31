import subprocess
import sys
import zipfile

import pytest

from support import REPO

POINTER = b'version https://git-lfs.github.com/spec/v1\noid sha256:' + b'0' * 64 + b'\nsize 9\n'


TABLE = 'iAnnotateSV/data/references/hg19.sv.table.txt'
SHA_X = '73cb3858a687a8494ca3323053016282f3dad39d42cf62ca4e79dda2aac7d9ac'  # sha256 of b'x\n'
SET = ('{"format": 1, "name": "s", "description": "", "builds": {"hg19": {"table": "t.txt", '
       '"kinase_fallback_list": "t.txt", "cosmic_census": "t.txt", "cosmic_fusion_counts": "t.txt", '
       '"sha256": {"table": "00", "kinase_fallback_list": "00", "cosmic_census": "00", '
       '"cosmic_fusion_counts": "00"}, "sources": []}}}')


def manifests(set_json=SET, transcript_list='null', wording='null'):
    """A set `s`, a profile on it and the file `t.txt` (`x`), as archive members."""
    profile = ('{"format": 1, "name": "p", "description": "", "reference_set": "s", '
               f'"transcript_list": {transcript_list}, "wording": {wording}}}')
    return {'iAnnotateSV/data/reference_sets/s/set.json': set_json.encode(),
            'iAnnotateSV/data/profiles/p/profile.json': profile.encode(), 'iAnnotateSV/data/t.txt': b'x\n'}


@pytest.mark.parametrize('members,max_bytes,ok', [
    ({TABLE: POINTER}, 90_000_000, False),
    ({TABLE: b'#name\ttxStart\n'}, 100, False),
    ({TABLE: b'#name\ttxStart\n'}, 90_000_000, True),
    pytest.param({'iAnnotateSV/data/profiles/legacy/profile.json':
                  b'{"format": 1, "name": "legacy", "description": "", "reference_set": "refseq-2015", '
                  b'"transcript_list": null, "wording": null}'}, 90_000_000, False, id='set-missing'),
    pytest.param(manifests(), 90_000_000, False, id='sha256-differs'),
    pytest.param(manifests(SET.replace('"00"', f'"{SHA_X}"')), 90_000_000, True, id='manifest-ok'),
    pytest.param(manifests(SET.replace('"00"', f'"{SHA_X}"'), transcript_list='"list.txt"'), 90_000_000, False,
                 id='list-missing'),
    pytest.param(manifests(SET.replace('"00"', f'"{SHA_X}"'),
                           wording='{"rules": "msk", "hotspots": "t.txt", "sha256": {"hotspots": "00"}}'),
                 90_000_000, False, id='wording-differs'),
])
def test_check_data_dist(members, max_bytes, ok, tmp_path):
    """Catches an archive with an LFS pointer, a file over the size cap, or a manifest naming a set, or a file, that
    the archive lacks or holds with other bytes (R60)."""
    whl = tmp_path / 'x-1.0-py3-none-any.whl'
    with zipfile.ZipFile(whl, 'w') as z:
        for member, content in members.items():
            z.writestr(member, content)
    (tmp_path / 'lfs.txt').write_text('')
    r = subprocess.run([sys.executable, REPO / 'scripts/check_data.py', 'dist', whl,
                        '--max-bytes', str(max_bytes), '--lfs-list', tmp_path / 'lfs.txt'])
    assert (r.returncode == 0) == ok
