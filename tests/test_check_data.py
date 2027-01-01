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


LEGACY = {'iAnnotateSV/data/profiles/legacy/profile.json':
          b'{"format": 1, "name": "legacy", "description": "", "reference_set": "refseq-2015", '
          b'"transcript_list": null, "wording": null}'}
NO_SET = 'names reference_sets/refseq-2015/set.json, which is missing'


def manifests(set_json=SET, transcript_list='null', wording='null'):
    """A set `s`, a profile on it and the file `t.txt` (`x`), as archive members."""
    profile = ('{"format": 1, "name": "p", "description": "", "reference_set": "s", '
               f'"transcript_list": {transcript_list}, "wording": {wording}}}')
    return {'iAnnotateSV/data/reference_sets/s/set.json': set_json.encode(),
            'iAnnotateSV/data/profiles/p/profile.json': profile.encode(), 'iAnnotateSV/data/t.txt': b'x\n'}


@pytest.mark.parametrize('mode,members,max_bytes,ok,message', [
    ('dist', {TABLE: POINTER}, 90_000_000, False, 'still an LFS pointer'),
    ('dist', {TABLE: b'#name\\ttxStart\\n'}, 100, False, 'over the limit of 100'),
    ('dist', {TABLE: b'#name\\ttxStart\\n'}, 90_000_000, True, ', 0 problems'),
    pytest.param('dist', LEGACY, 90_000_000, False, NO_SET, id='set-missing'),
    pytest.param('dist', manifests(), 90_000_000, False, 'sets/s/set.json: t.txt: sha256 differs', id='sha256-differs'),
    pytest.param('dist', manifests(SET.replace('"00"', f'"{SHA_X}"')), 90_000_000, True, ', 0 problems',
                 id='manifest-ok'),
    pytest.param('dist', manifests(SET.replace('"00"', f'"{SHA_X}"'), transcript_list='"list.txt"'), 90_000_000,
                 False, 'names list.txt, which is missing', id='list-missing'),
    pytest.param('dist', manifests(SET.replace('"00"', f'"{SHA_X}"'),
                                   wording='{"rules": "msk", "hotspots": "t.txt", "sha256": {"hotspots": "00"}}'),
                 90_000_000, False, 'profiles/p/profile.json: t.txt: sha256 differs', id='wording-differs'),
    pytest.param('dist', manifests(SET.replace('"00"', f'"{SHA_X}"'), transcript_list='"reference-set"'), 90_000_000,
                 True, ', 0 problems', id='reference-set'),
    pytest.param('tree', {member: content for member, content in manifests(SET.replace('"00"', f'"{SHA_X}"')).items()
                          if not member.endswith('t.txt')},
                 90_000_000, False, 'names t.txt, which is missing', id='tree'),
])
def test_check_data(mode, members, max_bytes, ok, message, tmp_path):
    """Catches an archive with an LFS pointer, a file over the size cap, or a manifest, in an archive or in the working
    tree, naming a set, or a file, that is not there or has other bytes (R60), and a `transcript_list` of "reference-set"
    checked as a file."""
    if mode == 'tree':  # the script checks the repository it sits in, so copy it into one holding `members`
        script = tmp_path / 'scripts/check_data.py'
        files = {**members, 'scripts/check_data.py': (REPO / 'scripts/check_data.py').read_bytes()}
        for member, content in files.items():
            (tmp_path / member).parent.mkdir(parents=True, exist_ok=True)
            (tmp_path / member).write_bytes(content)
        subprocess.run(['git', 'init', '-q', tmp_path], check=True)
        args = [script, 'tree']
    else:
        whl = tmp_path / 'x-1.0-py3-none-any.whl'
        with zipfile.ZipFile(whl, 'w') as z:
            for member, content in members.items():
                z.writestr(member, content)
        (tmp_path / 'lfs.txt').write_text('')
        args = [REPO / 'scripts/check_data.py', 'dist', whl, '--max-bytes', str(max_bytes),
                '--lfs-list', tmp_path / 'lfs.txt']
    r = subprocess.run([sys.executable, *args], capture_output=True, text=True)
    assert (r.returncode == 0) == ok and message in r.stdout, r.stdout + r.stderr
