"""Run-start resolution: which files a profile and the flags give a run (R16), the manifests' stops (R11, R21), the
sha256 warning (R19), the provenance lines (R18) and the run-start warnings (R16, R20)."""
import json

import pytest
from support import CV6, MINI_TABLE, PACKAGE, PROFILES, use_test_data

import Profile
import ReferenceSet

SET = 'reference_sets/refseq-2015/set.json'


def _edit(rel, change):
    def apply(tmp_path, monkeypatch):
        data = json.loads((PACKAGE / 'data' / rel).read_text())
        change(data)
        (tmp_path / rel).parent.mkdir(parents=True, exist_ok=True)
        (tmp_path / rel).write_text(json.dumps(data))
        monkeypatch.setenv('IANNOTATESV_DATA_DIR', str(tmp_path))
    return apply


@pytest.mark.parametrize('name,build,flags,edit,expect', [
    pytest.param('msk', 'hg19', {}, None, {'transcript_list': None, 'profile': True}, id='msk'),
    pytest.param('msk', 'hg18', {}, None, {'table': 'references/hg18.sv.table.txt'}, id='msk-hg18'),
    pytest.param('msk-legacy', 'hg19', {}, None,
                 {'transcript_list': 'profiles/msk/canonical_transcripts.tsv', 'flags': ()}, id='msk-legacy'),
    pytest.param('msk', 'hg19', {'drop_list': True}, None, {'flags': (), 'warn': 'pass -c', 'n_warnings': 1},
                 id='msk-a-noop'),
    pytest.param('msk-legacy', 'hg19', {'drop_list': True}, None,
                 {'transcript_list': None, 'flags': ('-a',), 'warn': 'drop -a to match sv_annotator'}, id='msk-legacy-a'),
    pytest.param('msk-legacy', 'hg19', {'transcript_list': str(CV6), 'drop_list': True}, None,
                 {'transcript_list': str(CV6), 'warn': '-a is ignored'}, id='c-beats-a'),
    pytest.param('legacy', 'hg38', {'table': str(MINI_TABLE)}, None,
                 {'table': str(MINI_TABLE), 'set_table': 'references/hg38.sv.table.txt',
                  'log': ['profile legacy', 'reference set refseq-2015', '-rf replaces the set\'s table',
                          'cosmic/cancer_gene_census.tsv, sha256 9bfcd570']}, id='rf-hg38-provenance'),
    pytest.param('legacy', 'hg38', {}, _edit(SET, lambda m: m['builds'].pop('hg38')), {'stop': r'no hg38 .*--profile legacy.*-rf'}, id='set-without-build'),
    pytest.param('legacy', 'hg38', {}, _edit('profiles/legacy/profile.json', lambda m: m.update(colour='blue')),
                 {'stop': r'profiles/legacy/profile\.json: unknown key colour'}, id='unknown-key'),
    pytest.param('legacy', 'hg38', {}, _edit('profiles/legacy/profile.json', lambda m: m.update(format=2)),
                 {'stop': 'format is 2, expected 1'}, id='format'),
    pytest.param('msk', 'hg38', {}, _edit('profiles/msk/profile.json', lambda m: m['wording'].update(hotspots='profiles/msk/nothere.txt')),
                 {'stop': r'hotspots names .*nothere\.txt, which does not exist'}, id='missing-file'),
    pytest.param('msk', 'hg38', {}, _edit('profiles/msk/profile.json', lambda m: m['wording']['sha256'].update(hotspots='0' * 64)),
                 {'warn': 'profiles/msk/hotspots.txt differs from its manifest'}, id='sha256'),
    pytest.param('nope', 'hg19', {}, None, {'unknown': True}, id='names'),
])
def test_resolve(name, build, flags, edit, expect, tmp_path, monkeypatch, caplog):
    """Catches: `msk` getting a list or a misread wording file in 1.8.0; `msk-legacy` not reaching its list; hg18
    runs stopped by R23 on a set that has
    hg18; `-a` logged or warned when there is no list; `-a` not dropping a list, `-c` losing to `-a` or no warning;
    `-rf` ignored or changing the set's other files; provenance lines missing; a set without the build, an unknown
    key, another format or a missing named file not stopping the run; a changed package file without its warning;
    `--profile` names that differ from the folders holding a `profile.json` (R15), and `none` not being `legacy`
    (R49)."""
    (edit or (lambda t, m: use_test_data(m)))(tmp_path, monkeypatch)
    caplog.set_level('INFO')
    if 'unknown' in expect:
        assert sorted(Profile.PROFILE_NAMES) == sorted(p.parent.name for p in PROFILES.glob('*/profile.json'))
        assert Profile.read_manifest('none').name == 'legacy' and Profile.load_profile('none') is None
        with pytest.raises(ValueError, match="unknown profile 'nope'"):
            Profile.read_manifest(name)
        return
    if 'stop' in expect:
        with pytest.raises(SystemExit, match=expect['stop']):
            ReferenceSet.resolve(Profile.read_manifest(name), build, **flags)
        return
    r = ReferenceSet.resolve(Profile.read_manifest(name), build, **flags)
    for field in ('table', 'set_table', 'transcript_list'):
        if field in expect:
            got = getattr(r, field)
            assert got is None if expect[field] is None else got.endswith(expect[field])
    assert 'flags' not in expect or r.flags == expect['flags']
    if expect.get('profile'):
        p = Profile.load_profile(name)
        assert p.canonical['ABL1'] == ('NM_005157.4', 'NM_005157')
        assert 'ALK' in p.hotspots and 'BCR:ABL1' in p.fallback_fusions and 'EGFR' in p.panel
        assert p.kinase_cds.set_index('gene').loc['ALK', ['cds_from', 'cds_to']].tolist() == [3349, 4146]
    warnings = [x.getMessage() for x in caplog.records if x.levelname == 'WARNING']
    assert ('warn' not in expect or sum(expect['warn'] in w for w in warnings) == 1)
    assert 'n_warnings' not in expect or len(warnings) == expect['n_warnings']
    assert all(any(s in x.getMessage() for x in caplog.records if x.levelname == 'INFO') for s in expect.get('log', []))
