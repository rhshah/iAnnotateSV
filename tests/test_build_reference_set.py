"""The reference-set builder (R24-R35) on a small input: its table, checks, default list, COSMIC names and set.json."""
import copy
import datetime
import gzip
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys

import pytest

import build_reference_set as brs
import ReferenceSet

NAME = 'refseq-test'
BUILDS = ('hg19', 'hg38')
HEADER_2015 = '#name chrom strand txStart txEnd cdsStart cdsEnd exonCount exonStarts exonEnds name2 exonFrames'.split()
COLUMN = brs.UCSC_COLUMNS.index
ENV = {name: value for name, value in os.environ.items() if not name.startswith('GIT_')}
ENV.update(GIT_CONFIG_GLOBAL=os.devnull, GIT_CONFIG_NOSYSTEM='1', PYTHONHASHSEED='1')  # no user hooks or signing


def _tx(name, chrom, start, name2, span=300):
    """A UCSC ncbiRefSeqCurated row: exons [start, start+100) and [start+200, start+span), coding from start+50 to
    start+250 in frames 0 and 1, or, for an NR_ row, not coding."""
    end = start + span
    cds, frames = ((end, end), '-1,-1,') if name.startswith('NR_') else ((start + 50, start + 250), '0,1,')
    return ['0', name, chrom, '+', str(start), str(end), str(cds[0]), str(cds[1]), '2', f'{start},{start + 200},',
            f'{start + 100},{end},', '0', name2, 'cmpl', 'cmpl', frames]


def _old(row):
    """A UCSC row as a 2015 table row: 12 columns, the name without its version."""
    return [row[1].split('.')[0], *row[2:11], row[12], row[15]]


# Out of order on purpose: chr10 before chr2 and chrY before chrX, NM_000025 before NM_000010 at the same span, the
# longer NM_000020 before them at the same start, and NR_000040 starting first on chr2 but ending last.
UCSC = [_tx('NM_000060.1', 'chr10', 1000, 'GENEF'), _tx('NM_000055.1', 'chrY', 100, 'GENEY'),
        _tx('NM_000030.2', 'chr2', 1000, 'GENEC'), _tx('NR_000040.1', 'chr2', 900, 'GENED', span=900),
        _tx('NM_000020.1', 'chr1', 1000, 'NEWB', span=400), _tx('NM_000025.1', 'chr1', 1000, 'GENEB'),
        _tx('NM_000010.3', 'chr1', 1000, 'GENEA'), _tx('NM_000050.4', 'chrX', 100, 'GENEE'),
        _tx('XM_000070.1', 'chr1', 2000, 'GENEG'), _tx('NM_000080.1', 'chrUn_gl000220', 100, 'GENEH')]
SORTED = ['NM_000010', 'NM_000025', 'NM_000020', 'NR_000040', 'NM_000030', 'NM_000060', 'NM_000050', 'NM_000055']
BASE = {
    # hg19's source lacks NM_000080, a MANE Select, which is fatal only on hg38 (R31); its chrUn row is another.
    'ucsc': {'hg19': UCSC[:-1] + [_tx('NM_000081.1', 'chrUn_gl000220', 100, 'GENEH')], 'hg38': UCSC},
    # MANE's symbol for NM_000010 is not the table's: the default list takes the table's.
    'mane': [['#NCBI_GeneID', 'symbol', 'RefSeq_nuc', 'MANE_status', 'GRCh38_chr'],
             ['GeneID:10', 'GENEA1', 'NM_000010.3', 'MANE Select', 'NC_000001.11'],
             ['GeneID:20', 'NEWB', 'NM_000020.1', 'MANE Select', 'NC_000001.11'],
             ['GeneID:50', 'GENEE', 'NM_000050.4', 'MANE Plus Clinical', 'NC_000023.11'],
             ['GeneID:80', 'GENEH', 'NM_000080.1', 'MANE Select', 'NT_187633.1']],
    # Identical, renamed (OLDC), changed (other exons), and on hg19 gone, in two rows, on hg38 identical.
    'old': {b: [HEADER_2015, _old(UCSC[6]), _old(_tx('NM_000030.2', 'chr2', 1000, 'OLDC')),
                _old(_tx('NM_000060.1', 'chr10', 1000, 'GENEF', span=500)), *last]
            for b, last in (('hg19', [_old(_tx('NM_000077.1', 'chr3', at, 'GONE')) for at in (100, 500)]),
                            ('hg38', [_old(UCSC[5])]))},
    # GENEE's row names X and Y, and MANE puts it on X. OLDC, without a Gene ID, is GENEC by its 2015 accession, so
    # two census symbols share GENEC.
    'census': [['Symbol', 'Name', 'GeneID', 'Chr', 'Tumour Types', ''], ['NEWB', 'b', '20', '1', '"CML, ALL"', ''],
               ['GENEA', 'a', '10', '1', 'AML', ''], ['LOST1', 'l', '999', '9', '', ''],
               ['GENEE', 'e', '50', '"X,Y"', '', ''], ['OLDC', 'c', '', '2', '', ''], ['GENEC', 'c', '', '2', '', '']],
    'fusion': [['Gene1', 'Gene2', 'lung', 'Counts'], ['GENEC', 'GENEA', '3', '3'], ['GENEF', 'NEWB', '', '1']],
    'kinase': [['Chr', 'Start', 'End', 'Refseq_transcriptID', 'HUGO'], ['1', '1', '2', 'NM_000010', 'GENEA'],
               ['2', '1', '2', 'NM_000030', 'GENEC']],
    'msk': [['Gene', 'Transcripts'], ['GENEA', 'NM_000010.3'], ['GENEC', 'NM_000030.1'], ['GENEF', 'NM_000060.2']],
}
FETCHED = {'downloaded': '2026-12-23', 'last_modified': 'Wed, 18 Sep 2024 10:00:00 GMT'}
GIVEN = ('kinase', 'census', 'fusion', 'msk')
COUNTS_HG19 = {'rows': {'NM_': 7, 'NR_': 1}, 'dropped_prefix': {'XM_': 1}, 'dropped_chromosome': 1,
               'mane_select': 2, 'mane_plus_clinical': 1, 'mane_version_differences': 0,
               'mane_left_out': ['NM_000080.1'],
               'vs_2015': {'identical': 1, 'changed': 2, 'new': 5, 'gone': 2}, 'renamed_genes': 1,
               'required': {'kinase table': {'transcripts': 2, 'version_differences': 0},
                            'MSK list': {'transcripts': 3, 'version_differences': 2}},
               'cosmic_untranslated': ['LOST1'], 'cosmic_other_chromosome': [],
               'cosmic_shared_names': {'GENEC': ['GENEC', 'OLDC']}}
# hg38's 2015 table has NM_000025, identical, where hg19's has NM_000077's two rows, gone.
COUNTS = {'hg19': COUNTS_HG19, 'hg38': {**COUNTS_HG19, 'vs_2015': {'identical': 2, 'changed': 2, 'new': 4, 'gone': 0}}}
LIST = 'Gene\tTranscripts\nGENEA\tNM_000010.3\nNEWB\tNM_000020.1\n'


def _tsv(rows):
    return ''.join('\t'.join(row) + '\n' for row in rows).encode()


def _sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _given(repo, name):
    return {'name': name, 'url': None, 'release': None, 'last_modified': None, 'downloaded': None,
            'size': (repo / name).stat().st_size, 'sha256': _sha(repo / name)}


def _git(repo, *args):
    return subprocess.run(['git', '-c', 'user.name=A', '-c', 'user.email=a@example.com', *args], cwd=repo, env=ENV,
                          check=True, capture_output=True, text=True).stdout.strip()


@pytest.fixture(scope='module')
def builder(tmp_path_factory):
    """A git repository that holds this builder, committed before HEAD, as (its folder, the builder's commit)."""
    repo = tmp_path_factory.mktemp('repo')
    (repo / 'scripts').mkdir()
    shutil.copy(brs.__file__, repo / brs.SCRIPT)
    _git(repo, 'init', '-q')
    _git(repo, 'config', 'core.abbrev', '12')  # this clone's `%h` is longer than built_by's seven
    _git(repo, 'add', brs.SCRIPT)
    _git(repo, 'commit', '-q', '-m', 'builder')
    _git(repo, 'commit', '-q', '--allow-empty', '-m', 'later')
    return repo, _git(repo, 'rev-parse', 'HEAD~1')


def _write(tmp_path, repo, data):
    """Write the inputs: each build's table and the MANE summary into a cache, with PINS.json and the cache's
    fetch.json (hg19's table as pinned, the MANE summary under another sha256, no record of hg38's table), and the
    other inputs into the builder's repository. Return build's arguments (absolute paths), the pins and the inputs'
    folder."""
    cache, inputs = tmp_path / 'cache', repo / tmp_path.name
    cache.mkdir()
    inputs.mkdir()
    downloads = {f'{b}.ncbiRefSeqCurated.txt.gz': ('ncbiRefSeqCurated', [b], data['ucsc'][b]) for b in BUILDS}
    downloads['MANE.summary.txt.gz'] = ('MANE', list(BUILDS), data['mane'])
    pins = []
    for file, (name, builds, rows) in downloads.items():
        content = gzip.compress(_tsv(rows), mtime=0)
        (cache / file).write_bytes(content)
        pins.append({'name': name, 'file': file, 'builds': builds, 'url': 'https://example.org/' + file,
                     'release': 'r1', 'last_modified': '2024-09-18', 'size': len(content),
                     'sha256': hashlib.sha256(content).hexdigest()})
    if 'flip' in data:  # one cached byte changed after it was pinned
        flipped = bytearray((cache / data['flip']).read_bytes())
        flipped[-1] ^= 1
        (cache / data['flip']).write_bytes(flipped)
    if 'mane_twice' in data:
        pins.append(pins[-1])
    (tmp_path / 'PINS.json').write_text(json.dumps({'format': 1, 'sources': pins}))
    records = {pins[0]['file']: pins[0]['sha256'], pins[2]['file']: '0' * 64}  # MANE's is of a file since replaced
    (cache / 'fetch.json').write_text(json.dumps({file: {**FETCHED, 'sha256': sha} for file, sha in records.items()}))
    for name in GIVEN:
        (inputs / name).write_bytes(_tsv(data[name]))
    for build in BUILDS:
        (inputs / f'old.{build}').write_bytes(_tsv(data['old'][build]))
    args = ['build', '--name', NAME, '--pins', tmp_path / 'PINS.json', '--cache', cache,
            '--table-2015', *(f'{b}={inputs / f"old.{b}"}' for b in BUILDS), '--kinase-table', inputs / 'kinase',
            '--census', inputs / 'census', '--fusion-counts', inputs / 'fusion', '--msk-list', inputs / 'msk',
            '--out', tmp_path / 'data' / 'reference_sets']
    return [str(arg) for arg in args], pins, inputs


def _set(accession, builds=BUILDS, **columns):
    """An edit: the UCSC row `accession` of each of `builds` takes `columns`."""
    def edit(data):
        for build in builds:
            data['ucsc'][build] = [list(row) for row in data['ucsc'][build]]
            row = next(row for row in data['ucsc'][build] if row[1] == accession)
            for column, value in columns.items():
                row[COLUMN(column)] = value
    return edit


def _gene_id(symbol, gene_id):
    """An edit: the census row of `symbol` takes `gene_id`."""
    def edit(data):
        next(row for row in data['census'] if row[0] == symbol)[2] = gene_id
    return edit


def _with(**items):
    """An edit: the data takes `items`, which `_write` or `test_build` reads."""
    return lambda data: data.update(items)


def _check_fetch(tmp_path, repo, pins):
    """Run `fetch` on the cache with file:// pins: the first file stays cached, over a record of another sha256, the
    second is downloaded, and the third's download differs from its pin. Then run it again, and once more after the
    cached file changes."""
    cache, server = tmp_path / 'cache', tmp_path / 'server'
    server.mkdir()
    (cache / 'fetch.json').write_text(json.dumps({pins[0]['file']: {**FETCHED, 'sha256': '0' * 64}}))
    modified = 1726653600  # 2024-09-18 10:00 UTC
    os.utime(cache / pins[0]['file'], (modified, modified))
    for pin in pins[1:]:
        (cache / pin['file']).rename(server / pin['file'])
        os.utime(server / pin['file'], (modified, modified))
        pin['url'] = (server / pin['file']).as_uri()
    served, wrong = pins[2]['sha256'], '0' * 64
    pins[2]['sha256'] = wrong
    (tmp_path / 'PINS.json').write_text(json.dumps({'format': 1, 'sources': pins}))
    args = ['fetch', '--pins', str(tmp_path / 'PINS.json'), '--cache', str(cache)]
    command = [sys.executable, repo / brs.SCRIPT, *args]
    run = subprocess.run(command, env=ENV, capture_output=True, text=True)
    assert run.returncode == 1 and f'{pins[2]["file"]}.part: sha256 {served}, pinned {wrong}' in run.stderr, run.stderr
    assert (cache / f'{pins[2]["file"]}.part').is_file() and not (cache / pins[2]['file']).exists()
    assert (cache / pins[1]['file']).read_bytes() == (server / pins[1]['file']).read_bytes()
    dates = (datetime.date.fromtimestamp(modified).isoformat(), datetime.date.today().isoformat())
    answers = (None, FETCHED['last_modified'])  # a file cached before has no server answer
    assert json.loads((cache / 'fetch.json').read_text()) == {
        pin['file']: {'url': pin['url'], 'downloaded': day, 'last_modified': answer, 'size': pin['size'],
                      'sha256': pin['sha256']} for pin, day, answer in zip(pins[:2], dates, answers)}
    record = (cache / 'fetch.json').read_bytes()
    subprocess.run(command, env=ENV, capture_output=True)
    assert (cache / 'fetch.json').read_bytes() == record  # both files are cached now: their records stay
    with open(cache / pins[0]['file'], 'ab') as cached:
        cached.write(b'x')
    run = subprocess.run(command, env=ENV, capture_output=True, text=True)
    changed = f'{pins[0]["file"]}: sha256 {_sha(cache / pins[0]["file"])}, pinned {pins[0]["sha256"]}'
    assert run.returncode == 1 and changed in run.stderr, run.stderr


def _old_names(*rows):
    """An edit: the census and the fusion counts name NEWB and GENEC by their old symbols, and each build's 2015
    table gains `rows`."""
    def edit(data):
        data['census'][1][0], data['fusion'][1][0] = 'OLDB', 'OLDC'
        data['old'] = {build: data['old'][build] + list(rows) for build in BUILDS}
    return edit


@pytest.mark.parametrize('edit,expect', [
    pytest.param(None, {'ok': True, 'cosmic': 'GENEC'}, id='ok'),
    pytest.param(_set('NM_000010.3', exonCount='1'), {'stop': r'hg19 NM_000010\.3: exonCount 1, with 2 starts'},
                 id='structure'),
    pytest.param(_set('NM_000010.3', exonStarts='1000,1050,'),
                 {'stop': r'hg19 NM_000010\.3: exons out of order or overlapping'}, id='exon-order'),
    pytest.param(_set('NM_000010.3', cdsEnd='1350'), {'stop': r'hg19 NM_000010\.3: not txStart <= cdsStart'},
                 id='cds-bounds'),
    pytest.param(_set('NR_000040.1', exonFrames='0,-1,'), {'stop': r'hg19 NR_000040\.1: an NR_ row needs'},
                 id='noncoding-frames'),
    pytest.param(_set('NM_000010.3', exonFrames='0,-1,'), {'stop': r'hg19 NM_000010\.3: exon 2: frame -1 in the'},
                 id='frame'),
    pytest.param(_set('NM_000010.3', txStart='999'),
                 {'stop': r'hg19 NM_000010\.3: differs from the refseq-2015 row with its exons'}, id='vs-2015'),
    pytest.param(_set('NM_000010.3', name='NM_000010.2'), {'mane_version': True}, id='mane-version'),
    pytest.param(lambda d: d['ucsc'].update(hg38=[row for row in UCSC if row[1] != 'NM_000020.1']),
                 {'stop': r'hg38 NM_000020\.1: MANE Select, in neither the table nor its source'}, id='missing-mane'),
    pytest.param(lambda d: d['kinase'].append(['9', '1', '2', 'NM_000099', 'GENEZ']),
                 {'stop': r'hg19 NM_000099: in the kinase table, not in the table\nhg38 NM_000099: in the kinase'},
                 id='missing-kinase'),
    pytest.param(lambda d: d.update(flip='hg19.ncbiRefSeqCurated.txt.gz'),
                 {'stop': r'hg19\.ncbiRefSeqCurated\.txt\.gz: sha256 [0-9a-f]{64}, pinned [0-9a-f]{64}'}, id='pin'),
    pytest.param(_old_names(), {'cosmic': 'GENEC'}, id='cosmic'),
    # OLDC's 2015 accessions, NM_000030 and NM_000025, carry two new names, GENEC and GENEB: it stays OLDC.
    pytest.param(_old_names(_old(_tx('NM_000025.1', 'chr1', 1000, 'OLDC'))), {'cosmic': 'OLDC'}, id='cosmic-split'),
    # OLDC's row carries NEWB's Gene ID, but MANE puts NEWB on chromosome 1, not 2: OLDC takes its 2015 name.
    pytest.param(_gene_id('OLDC', '20'), {'cosmic': 'GENEC', 'other_chromosome': ['OLDC']}, id='cosmic-chromosome'),
    pytest.param(_set('NM_000060.1', builds=('hg38',), name2='GENEF2'),
                 {'stop': r'COSMIC symbol GENEF: GENEF on hg19, GENEF2 on hg38'}, id='cosmic-clash'),
    pytest.param(None, {'fetch': True}, id='fetch'),
    pytest.param(_with(dirty=True), {'stop': r'build_reference_set\.py differs from its last commit'},
                 id='dirty-builder'),
    # A later option wins, so `extra` replaces one of build's arguments.
    pytest.param(_with(extra=['--census', '{tmp}/PINS.json']), {'stop': r'PINS\.json: outside the repository'},
                 id='outside-repo'),
    pytest.param(_with(mane_twice=True), {'stop': r'PINS\.json has 2 pins named MANE; it needs one'}, id='mane-pins'),
    pytest.param(_with(extra=['--table-2015', 'hg19={inputs}/old.hg19']),
                 {'stop': r'build_reference_set: no --table-2015 for hg38'}, id='no-table-2015'),
])
def test_build(edit, expect, tmp_path, monkeypatch, builder):
    """Catches, in the built set: a row of another prefix or off chr1-22, X and Y kept, or not counted (R26); rows out
    of chromosome, txStart, txEnd, #name order (R28); other columns, a versioned #name or an unversioned accession
    (R27); MANE unmarked, or marked only at MANE's version, or its version difference uncounted (R29); a default list
    not of MANE Select, not keyed by the table's name2 or not with the table's accession, and a kinase fallback list
    other than it (R30); a wrong count (R34); a source without R12's fields, or a sha256 that is not its file's;
    bytes that differ between two builds, or a gzip time stamp (R33); a COSMIC name not translated by its Gene ID or
    its 2015 accessions, a Gene ID trusted where MANE puts its gene on another chromosome than the census row's, or
    not listed, a name taken from 2015 accessions that carry two, or any other text changed (R35); a build
    reading another build's 2015 table; `built_by` naming HEAD, not the builder's commit; a source named by its
    absolute path; dates taken from a fetch.json record of another sha256; `read_set` refusing a built set. And a
    build that goes on past a row failing a structure check or differing from its 2015 row in more than name2 (R32), a
    missing MANE Select on hg38 or a missing kinase transcript (R31), a cached file that differs from its pin (R24),
    or a COSMIC symbol named differently on two builds; or one that stops naming one build's problems only; or one
    that goes on with a builder that differs from its last commit, an input outside the repository, not one MANE pin
    or a build without its 2015 table. And a `fetch` that keeps a download or accepts a cached file that differs from
    its pin, records a file wrongly in fetch.json, keeps a record of another sha256, changes a record on a later run,
    or loses the records of the files before a failing one (R24)."""
    data = copy.deepcopy(BASE)
    if edit:
        edit(data)
    repo, commit = builder
    if 'dirty' in data:  # a copy, changed after its commit: the other rows share `repo`
        repo = shutil.copytree(repo, tmp_path / 'clone')
        with open(repo / brs.SCRIPT, 'a') as script:
            script.write('# changed\n')
    args, pins, inputs = _write(tmp_path, repo, data)
    if 'fetch' in expect:
        _check_fetch(tmp_path, repo, pins)
        return
    args += [arg.format(tmp=tmp_path, inputs=inputs) for arg in data.get('extra', [])]
    run = subprocess.run([sys.executable, repo / brs.SCRIPT, *args], env=ENV, capture_output=True, text=True)
    if 'stop' in expect:
        assert run.returncode == 1 and re.search(expect['stop'], run.stderr), run.stderr
        return
    assert run.returncode == 0, run.stderr
    root = tmp_path / 'data'
    manifest = json.loads((root / 'reference_sets' / NAME / 'set.json').read_text())
    files = manifest['builds']['hg19']
    rows = [line.split('\t') for line in gzip.decompress((root / files['table']).read_bytes()).decode().splitlines()]
    census, fusion = ((root / files[f]).read_bytes() for f in ('cosmic_census', 'cosmic_fusion_counts'))
    if 'mane_version' in expect:
        assert next(row for row in rows if row[0] == 'NM_000010')[12:] == ['NM_000010.2', 'MANE Select']
        assert manifest['counts']['hg19']['mane_version_differences'] == 1
        assert (root / files['default_list']).read_text() == LIST.replace('NM_000010.3', 'NM_000010.2')
    if 'cosmic' in expect:  # the census's OLDB is NEWB by its Gene ID; OLDC, in both files, is expect's name
        names = {'OLDB': 'NEWB', 'OLDC': expect['cosmic']}
        assert census == _tsv([[names.get(row[0], row[0]), *row[1:]] for row in data['census']])
        assert fusion == _tsv([[names.get(gene, gene) for gene in row[:2]] + row[2:] for row in data['fusion']])
        assert manifest['counts']['hg19']['cosmic_other_chromosome'] == expect.get('other_chromosome', [])
    if 'ok' not in expect:
        return
    assert rows[:2] == [HEADER_2015 + ['accession', 'mane'],
                        ['NM_000010', 'chr1', '+', '1000', '1300', '1050', '1250', '2', '1000,1200,', '1100,1300,',
                         'GENEA', '0,1,', 'NM_000010.3', 'MANE Select']]
    assert [row[0] for row in rows[1:]] == SORTED
    assert manifest['counts'] == COUNTS and manifest['built_by'] == f'{brs.SCRIPT} at {commit[:7]}'
    assert (root / files['default_list']).read_text() == LIST and files['kinase_fallback_list'] == files['default_list']
    pinned = [dict({k: pin[k] for k in ('name', 'url', 'release')}, **fetched, size=pin['size'], sha256=pin['sha256'])
              for pin, fetched in ((pins[0], FETCHED), (pins[2], {'last_modified': None, 'downloaded': None}))]
    assert files['sources'] == pinned + [_given(repo, f'{inputs.name}/{name}') for name in ('old.hg19', *GIVEN)]
    assert all(_sha(root / build[field]) == sha for build in manifest['builds'].values()
               for field, sha in build['sha256'].items())
    monkeypatch.setenv('IANNOTATESV_DATA_DIR', str(root))
    assert ReferenceSet.read_set(NAME)[1] == manifest
    assert (root / files['table']).read_bytes()[4:8] == bytes(4)  # gzip's time stamp
    again = tmp_path / 'again'  # a second build, with another hash seed
    subprocess.run([sys.executable, repo / brs.SCRIPT, *args[:-1], str(again / 'reference_sets')], check=True,
                   capture_output=True, env={**ENV, 'PYTHONHASHSEED': '0'})
    assert ({p.relative_to(again): p.read_bytes() for p in again.rglob('*') if p.is_file()}
            == {p.relative_to(root): p.read_bytes() for p in root.rglob('*') if p.is_file()})
