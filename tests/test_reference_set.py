"""Run-start resolution: which files a profile and the flags give a run (R16), the manifests' stops (R11, R21), the
sha256 warning (R19), the provenance lines (R18) and the run-start warnings (R16, R20)."""
import json

import pandas as pd
import pytest
from support import CV6, MINI_TABLE, PACKAGE, PROFILES, use_test_data

import Profile
import ReferenceSet

SET = 'reference_sets/refseq-2015/set.json'
LEGACY = 'profiles/legacy/profile.json'
MSK = 'profiles/msk/profile.json'
DEFAULT = 'profiles/default/profile.json'
NEW = 'reference_sets/refseq-2026-12/'


def _edit(rel, change):
    def apply(tmp_path, monkeypatch):
        data = json.loads((PACKAGE / 'data' / rel).read_text())
        change(data)
        (tmp_path / rel).parent.mkdir(parents=True, exist_ok=True)
        (tmp_path / rel).write_text(json.dumps(data))
        monkeypatch.setenv('IANNOTATESV_DATA_DIR', str(tmp_path))
    return apply


@pytest.mark.parametrize('name,build,flags,edit,expect', [
    pytest.param('msk', 'hg19', {'external': False}, None,
                 {'transcript_list': None, 'profile': True, 'no_log': ['reads cosmic', 'reads kinase_fallback_list']},
                 id='msk'),
    pytest.param('msk', 'hg18', {}, None, {'table': 'references/hg18.sv.table.txt'}, id='msk-hg18'),
    pytest.param('msk-legacy', 'hg19', {}, None,
                 {'transcript_list': 'profiles/msk/canonical_transcripts.tsv', 'flags': (),
                  'log': ['reads kinase_fallback_list']}, id='msk-legacy'),
    pytest.param('msk', 'hg19', {'drop_list': True}, None, {'flags': (), 'warn': 'pass -c', 'n_warnings': 1},
                 id='msk-a-noop'),
    pytest.param('msk-legacy', 'hg19', {'drop_list': True}, None,
                 {'transcript_list': None, 'flags': ('-a',), 'warn': 'drop -a to match sv_annotator',
                  'log': ["-a drops the profile's transcript list"]}, id='msk-legacy-a'),
    pytest.param('msk-legacy', 'hg19', {'transcript_list': str(CV6), 'drop_list': True}, None,
                 {'transcript_list': str(CV6), 'warn': '-a is ignored',
                  'log': ["-c replaces the profile's transcript list"]}, id='c-beats-a'),
    pytest.param('legacy', 'hg38', {'table': str(MINI_TABLE)}, None,
                 {'table': str(MINI_TABLE), 'set_table': 'references/hg38.sv.table.txt',
                  'log': ['profile legacy', 'reference set refseq-2015', '-rf replaces the set\'s table',
                          'cosmic/cancer_gene_census.tsv, sha256 9bfcd570']}, id='rf-hg38-provenance'),
    pytest.param('legacy', 'hg38', {'cosmic_census': 'my/census.tsv', 'cosmic_fusion_counts': 'my/counts.tsv'}, None,
                 {'cosmic_census': 'my/census.tsv', 'cosmic_fusion_counts': 'my/counts.tsv', 'flags': ('-cc', '-cct'),
                  'log': ["-cc replaces the set's cosmic_census", "-cct replaces the set's cosmic_fusion_counts"]},
                 id='cc-cct'),
    pytest.param('legacy', 'hg38', {}, _edit(SET, lambda m: m['builds'].pop('hg38')), {'stop': r'no hg38 .*--profile legacy.*-rf'}, id='set-without-build'),
    pytest.param('legacy', 'hg38', {}, _edit(LEGACY, lambda m: m.update(colour='blue')),
                 {'stop': r'profiles/legacy/profile\.json: unknown key colour'}, id='unknown-key'),
    pytest.param('legacy', 'hg38', {}, _edit(SET, lambda m: m['builds']['hg38']['sha256'].pop('table')),
                 {'stop': r'set\.json: missing key builds\.hg38\.sha256\.table'}, id='build-sha256-key'),
    pytest.param('legacy', 'hg38', {}, _edit(SET, lambda m: m.update(built_by='x', counts={})),
                 {'stop': r'set\.json: missing key builds\.hg18\.default_list'}, id='built-set-keys'),
    pytest.param('legacy', 'hg38', {}, _edit(LEGACY, lambda m: m.update(format=2)),
                 {'stop': 'format is 2, expected 1'}, id='format'),
    pytest.param('legacy', 'hg38', {}, _edit(LEGACY, lambda m: m.update(transcript_list=1)),
                 {'stop': 'transcript_list is 1, expected null, "reference-set" or a path'}, id='list-type'),
    pytest.param('legacy', 'hg38', {}, _edit(LEGACY, lambda m: m.update(wording='x')),
                 {'stop': 'wording is not an object'}, id='wording-type'),
    pytest.param('msk', 'hg38', {}, _edit(MSK, lambda m: m['wording'].update(rules='x')),
                 {'stop': r"wording\.rules is 'x', expected 'msk'"}, id='rules'),
    pytest.param('msk', 'hg38', {}, _edit(MSK, lambda m: m['wording'].update(hotspots='profiles/msk/nothere.txt')),
                 {'stop': r'hotspots names .*nothere\.txt, which does not exist'}, id='missing-file'),
    pytest.param('msk', 'hg38', {}, _edit(MSK, lambda m: m['wording']['sha256'].update(hotspots='0' * 64)),
                 {'warn': 'profiles/msk/hotspots.txt differs from its manifest'}, id='sha256'),
    pytest.param('default', 'hg19', {}, None,
                 {'table': NEW + 'hg19.sv.table.txt.gz', 'transcript_list': NEW + 'hg19.transcripts.tsv',
                  'kinase_fallback_list': NEW + 'hg19.transcripts.tsv', 'log': ['reference set refseq-2026-12']},
                 id='default'),
    pytest.param('default', 'hg38', {'table': str(MINI_TABLE)}, None,
                 {'transcript_list': NEW + 'hg38.transcripts.tsv'}, id='default-hg38'),
    pytest.param('default', 'hg38', {}, _edit(DEFAULT, lambda m: m.update(reference_set='refseq-2015')),
                 {'stop': r'profile default .*reference-set.* refseq-2015'}, id='no-default-list'),
    pytest.param('nope', 'hg19', {}, None, {'unknown': True}, id='names'),
])
def test_resolve(name, build, flags, edit, expect, tmp_path, monkeypatch, caplog):
    """Catches: `msk` getting a list or a misread wording file in 1.8.0, or reading the COSMIC files without the
    external columns or the kinase fallback list without a list; `msk-legacy` not reaching its list or not reading the
    kinase fallback list; hg18 runs stopped by R23 on a set that has hg18; `-a` logged or warned when there is no list;
    `-a` not dropping a list or not logging the drop; `-c` losing to `-a`, with no warning or no log line; `-rf`, `-cc`
    or `-cct` ignored or unlogged, or `-rf` changing the set's other files; provenance lines missing; a set without the
    build, an unknown or missing key, a built set's build without a default list, another format, a `transcript_list`
    or `wording` of the wrong type, other wording rules, or a missing named file not stopping the run; `default`
    reading "reference-set" as a path or taking another build's list, and a set without a default list giving a
    KeyError for it instead of a message; a changed
    package file without its warning; `--profile` names that differ from the folders holding a `profile.json` (R15),
    and `none` not being `legacy` (R49)."""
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
    for field in ('table', 'set_table', 'transcript_list', 'kinase_fallback_list', 'cosmic_census',
                  'cosmic_fusion_counts'):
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
    info = [x.getMessage() for x in caplog.records if x.levelname == 'INFO']
    assert all(any(s in line for line in info) for s in expect.get('log', []))
    assert not any(s in line for line in info for s in expect.get('no_log', []))


REF = pd.DataFrame({'#name': ['NM_1', 'NM_2'], 'name2': ['A', 'B2']})
LISTED = {'Gene': ['Transcripts'], 'A': ['NM_1.3'], 'B': ['NM_2'], 'C': ['NM_9']}


@pytest.mark.parametrize('listed,breakpoints,words,user_list,user_table,warn,info,more', [
    pytest.param(LISTED, None, False, True, False,
                 ['transcript list: 1 of 3 listed transcripts are not in this table: C NM_9; their genes fall back',
                  'transcript list: 1 listed genes have another name in this table: B (B2 here)'], [], {}, id='user-list'),
    pytest.param(LISTED, None, True, False, False, [],
                 ['transcript list: 1 of 3 listed transcripts are not in this table (names at DEBUG)',
                  'transcript list: 1 listed genes have another name in this table (names at DEBUG)',
                  'panel: 1 of 1 genes are not gene names in this table (names at DEBUG)',
                  'kinase domains: 1 of 1 transcripts are not in this table (names at DEBUG)'], {}, id='shipped'),
    pytest.param({'A': ['NM_1']}, None, True, True, True,
                 ['panel: 1 of 1 genes are not gene names in this table: P'],
                 ['kinase domains: 1 of 1 transcripts are not in this table (names at DEBUG)'], {}, id='user-table'),
    pytest.param({}, {'x1': ('A', 'NM_7'), 'x2': ('A', '')}, False, True, False,
                 ['breakpoint file: 1 of 1 transcripts are not in this table: NM_7'], [], {}, id='breakpoints'),
    pytest.param({'H': [], 'I': [''], **{'G%02d' % i: ['NM_9'] for i in range(10, -1, -1)}}, None, False, False, True,
                 ['11 of 11 listed transcripts are not in this table: %s, ...; their genes'
                  % ', '.join('G%02d NM_9' % i for i in range(10))], [],
                 {'debug': [', '.join('G%02d NM_9' % i for i in range(11)) + '; their genes']}, id='long-list'),
    pytest.param({}, None, False, True, False, [],
                 ['kinase fallback list: 1 of 1 listed transcripts are not in this table (names at DEBUG); their genes '
                  'get no kinase domain'], {'fallback': {'C': ['NM_9']}}, id='fallback-list'),
    pytest.param({}, None, True, False, True,
                 ['panel: 1 of 1 genes are not gene names in this table: P',
                  'hotspots: 1 of 1 genes are not gene names in this table: H',
                  'tumour suppressors: 1 of 1 genes are not gene names in this table: T',
                  'fallback fusions: 1 of 2 genes are not gene names in this table: F',
                  'kinase domains: 1 of 1 genes are not gene names in this table: K'], [],
                 {'wording': {'hotspots': {'H'}, 'tumour_suppressors': {'T'}, 'fallback_fusions': {'A:F'},
                              'kinase_cds': pd.DataFrame({'gene': ['K'], 'transcript': ['NM_1.4']})}}, id='wording-lists'),
    pytest.param({'A': ['NM_1']}, {'x1': ('A', 'NM_1.5')}, False, True, False, [], [],
                 {'ref': pd.DataFrame({'#name': ['NM_1.2'], 'name2': ['A']})}, id='table-version'),
    pytest.param({'B': ['NM_1'], 'C': ['NM_1']}, None, False, False, True,
                 ['transcript list: 1 listed genes have another name in this table: C (A here)'], [],
                 {'ref': pd.DataFrame({'#name': ['NM_1', 'NM_1'], 'name2': ['A', 'B']})}, id='shared-transcript'),
])
def test_fit_check(listed, breakpoints, words, user_list, user_table, warn, info, more, caplog):
    """Catches a list that misfits the table being applied without a word (R17), a version difference on either side
    counted as a misfit (listed, breakpoint and kinase domain transcripts), a listed gene that is any one of its
    transcript's gene names called renamed or a renamed one shown with another than the first, shipped files (the list
    and the wording's gene lists) warning on every run instead of one INFO line each (owner, 2026-12-29), wording lists
    left unchecked against a user's `-rf` table, the kinase table's transcripts warning on an `-rf` table although the
    set's table places them (R9), a fitting list writing a line, breakpoint transcripts left unchecked, an empty
    breakpoint transcript counted as one, a long list's WARNING naming every gene or not its first 10 in order, a listed
    gene with no transcript field or an empty one checked, a line without its DEBUG line of every name, the kinase
    fallback list or a wording gene list left unchecked (or one gene of an `A:B`), and the fallback list warning with
    only `-c`."""
    caplog.set_level('DEBUG')
    kinase = pd.DataFrame({'gene': ['A'], 'transcript': ['NM_5']})
    wording = Profile.Profile('t', {}, {'P'}, set(), set(), kinase, set())._replace(**more.get('wording', {}))
    ReferenceSet.fit_check(more.get('ref', REF), listed, breakpoints, more.get('fallback', {}),
                           wording if words else None, user_list, user_table)
    by_level = {lvl: [r.getMessage() for r in caplog.records if r.levelname == lvl] for lvl in ('WARNING', 'INFO')}
    assert len(by_level['WARNING']) == len(warn) and all(any(w in m for m in by_level['WARNING']) for w in warn)
    assert len(by_level['INFO']) == len(info) and all(any(i in m for m in by_level['INFO']) for i in info)
    followed = [r.getMessage() for r in caplog.records][1::2]
    assert [r.levelname for r in caplog.records][1::2] == ['DEBUG'] * len(warn + info)
    assert all(any(d in m for m in followed) for d in more.get('debug', []))
