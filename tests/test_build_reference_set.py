"""The reference-set builder (R24-R35) on a small input: its table, checks, default list, COSMIC names and set.json."""
import copy
import gzip
import hashlib
import json
import os
import subprocess
import sys

import pytest

import build_reference_set as brs
import ReferenceSet

NAME = 'refseq-test'
BUILDS = ('hg19', 'hg38')
HEADER_2015 = '#name chrom strand txStart txEnd cdsStart cdsEnd exonCount exonStarts exonEnds name2 exonFrames'.split()
COLUMN = brs.UCSC_COLUMNS.index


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
    'mane': [['#NCBI_GeneID', 'symbol', 'RefSeq_nuc', 'MANE_status'],
             ['GeneID:10', 'GENEA1', 'NM_000010.3', 'MANE Select'], ['GeneID:20', 'NEWB', 'NM_000020.1', 'MANE Select'],
             ['GeneID:50', 'GENEE', 'NM_000050.4', 'MANE Plus Clinical'],
             ['GeneID:80', 'GENEH', 'NM_000080.1', 'MANE Select']],
    # Identical, renamed (OLDC), changed (other exons) and gone.
    'old': [HEADER_2015, _old(UCSC[6]), _old(_tx('NM_000030.2', 'chr2', 1000, 'OLDC')),
            _old(_tx('NM_000060.1', 'chr10', 1000, 'GENEF', span=500)), _old(_tx('NM_000077.1', 'chr3', 100, 'GONE'))],
    'census': [['Symbol', 'Name', 'GeneID', 'Tumour Types', ''], ['NEWB', 'b', '20', '"CML, ALL"', ''],
               ['GENEA', 'a', '10', 'AML', ''], ['LOST1', 'l', '999', '', '']],
    'fusion': [['Gene1', 'Gene2', 'lung', 'Counts'], ['GENEC', 'GENEA', '3', '3'], ['GENEF', 'NEWB', '', '1']],
    'kinase': [['Chr', 'Start', 'End', 'Refseq_transcriptID', 'HUGO'], ['1', '1', '2', 'NM_000010', 'GENEA'],
               ['2', '1', '2', 'NM_000030', 'GENEC']],
    'msk': [['Gene', 'Transcripts'], ['GENEA', 'NM_000010.3'], ['GENEC', 'NM_000030.1'], ['GENEF', 'NM_000060.2']],
}
FETCHED = {'downloaded': '2026-12-23', 'last_modified': 'Wed, 18 Sep 2024 10:00:00 GMT'}
GIVEN = ('old', 'kinase', 'census', 'fusion', 'msk')
COUNTS = {'rows': {'NM_': 7, 'NR_': 1}, 'dropped_prefix': {'XM_': 1}, 'dropped_chromosome': 1,
          'mane_select': 2, 'mane_plus_clinical': 1, 'mane_version_differences': 0, 'mane_left_out': ['NM_000080.1'],
          'vs_2015': {'identical': 1, 'changed': 2, 'new': 5, 'gone': 1}, 'renamed_genes': 1,
          'required': {'kinase table': {'transcripts': 2, 'version_differences': 0},
                       'MSK list': {'transcripts': 3, 'version_differences': 2}},
          'cosmic_untranslated': ['LOST1']}
LIST = 'Gene\tTranscripts\nGENEA\tNM_000010.3\nNEWB\tNM_000020.1\n'


def _tsv(rows):
    return ''.join('\t'.join(row) + '\n' for row in rows).encode()


def _sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _given(path):
    return {'name': str(path), 'url': None, 'release': None, 'last_modified': None, 'downloaded': None,
            'size': path.stat().st_size, 'sha256': _sha(path)}


def _write(tmp_path, data):
    """Write the inputs: each build's table and the MANE summary into a cache, with PINS.json and the cache's
    fetch.json (which knows the two tables), and the other inputs beside it. Return build's arguments and the pins."""
    cache = tmp_path / 'cache'
    cache.mkdir()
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
    (tmp_path / 'PINS.json').write_text(json.dumps({'format': 1, 'sources': pins}))
    (cache / 'fetch.json').write_text(json.dumps({file: FETCHED for file in downloads if 'ncbiRefSeq' in file}))
    for name in GIVEN:
        (tmp_path / name).write_bytes(_tsv(data[name]))
    args = ['build', '--name', NAME, '--pins', tmp_path / 'PINS.json', '--cache', cache,
            '--table-2015', *(f'{b}={tmp_path / "old"}' for b in BUILDS), '--kinase-table', tmp_path / 'kinase',
            '--census', tmp_path / 'census', '--fusion-counts', tmp_path / 'fusion', '--msk-list', tmp_path / 'msk',
            '--out', tmp_path / 'data' / 'reference_sets']
    return [str(arg) for arg in args], pins


def _set(accession, builds=BUILDS, **columns):
    """An edit: the UCSC row `accession` of each of `builds` takes `columns`."""
    def edit(data):
        for build in builds:
            data['ucsc'][build] = [list(row) for row in data['ucsc'][build]]
            row = next(row for row in data['ucsc'][build] if row[1] == accession)
            for column, value in columns.items():
                row[COLUMN(column)] = value
    return edit


def _old_names(data):
    """An edit: the census and the fusion counts name NEWB and GENEC by their old symbols."""
    data['census'][1][0], data['fusion'][1][0] = 'OLDB', 'OLDC'


@pytest.mark.parametrize('edit,expect', [
    pytest.param(None, {'ok': True}, id='ok'),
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
    pytest.param(_set('NM_000010.3', exonFrames='1,1,'),
                 {'stop': r'hg19 NM_000010\.3: differs from the refseq-2015 row with its exons'}, id='vs-2015'),
    pytest.param(_set('NM_000010.3', name='NM_000010.2'), {'mane_version': True}, id='mane-version'),
    pytest.param(lambda d: d['ucsc'].update(hg38=[row for row in UCSC if row[1] != 'NM_000020.1']),
                 {'stop': r'hg38 NM_000020\.1: MANE Select, in neither the table nor its source'}, id='missing-mane'),
    pytest.param(lambda d: d['kinase'].append(['9', '1', '2', 'NM_000099', 'GENEZ']),
                 {'stop': r'hg19 NM_000099: in the kinase table, not in the table'}, id='missing-kinase'),
    pytest.param(lambda d: d.update(flip='hg19.ncbiRefSeqCurated.txt.gz'),
                 {'stop': r'hg19\.ncbiRefSeqCurated\.txt\.gz: sha256 [0-9a-f]{64}, pinned [0-9a-f]{64}'}, id='pin'),
    pytest.param(_old_names, {'cosmic': True}, id='cosmic'),
    pytest.param(_set('NM_000060.1', builds=('hg38',), name2='GENEF2'),
                 {'stop': r'COSMIC symbol GENEF: GENEF on hg19, GENEF2 on hg38'}, id='cosmic-clash'),
])
def test_build(edit, expect, tmp_path, monkeypatch):
    """Catches, in the built set: a row of another prefix or off chr1-22, X and Y kept, or not counted (R26); rows out
    of chromosome, txStart, txEnd, #name order (R28); other columns, a versioned #name or an unversioned accession
    (R27); MANE unmarked, or marked only at MANE's version, or its version difference uncounted (R29); a default list
    not of MANE Select, not keyed by the table's name2 or not with the table's accession, and a kinase fallback list
    other than it (R30); a wrong count (R34); a source without R12's fields, or a sha256 that is not its file's;
    bytes that differ between two builds, or a gzip time stamp (R33); a COSMIC name not translated by its Gene ID or
    its 2015 accessions, or any other text changed (R35); `read_set` refusing a built set. And a build that goes on
    past a row failing a structure check or differing from its 2015 row in more than name2 (R32), a missing MANE
    Select on hg38 or a missing kinase transcript (R31), a cached file that differs from its pin (R24), or a COSMIC
    symbol named differently on two builds."""
    data = copy.deepcopy(BASE)
    if edit:
        edit(data)
    args, pins = _write(tmp_path, data)
    if 'stop' in expect:
        with pytest.raises(SystemExit, match=expect['stop']):
            brs.main(args)
        return
    brs.main(args)
    root = tmp_path / 'data'
    manifest = json.loads((root / 'reference_sets' / NAME / 'set.json').read_text())
    files = manifest['builds']['hg19']
    rows = [line.split('\t') for line in gzip.decompress((root / files['table']).read_bytes()).decode().splitlines()]
    census, fusion = ((root / files[f]).read_bytes() for f in ('cosmic_census', 'cosmic_fusion_counts'))
    if 'mane_version' in expect:
        assert next(row for row in rows if row[0] == 'NM_000010')[12:] == ['NM_000010.2', 'MANE Select']
        assert manifest['counts']['hg19']['mane_version_differences'] == 1
        assert (root / files['default_list']).read_text() == LIST.replace('NM_000010.3', 'NM_000010.2')
    if 'cosmic' in expect:
        assert (census, fusion) == (_tsv(BASE['census']), _tsv(BASE['fusion']))
    if 'ok' not in expect:
        return
    assert rows[:2] == [HEADER_2015 + ['accession', 'mane'],
                        ['NM_000010', 'chr1', '+', '1000', '1300', '1050', '1250', '2', '1000,1200,', '1100,1300,',
                         'GENEA', '0,1,', 'NM_000010.3', 'MANE Select']]
    assert [row[0] for row in rows[1:]] == SORTED
    assert manifest['counts'] == {'hg19': COUNTS, 'hg38': COUNTS}
    assert (root / files['default_list']).read_text() == LIST and files['kinase_fallback_list'] == files['default_list']
    assert (census, fusion) == (_tsv(BASE['census']), _tsv(BASE['fusion']))
    pinned = [dict({k: pin[k] for k in ('name', 'url', 'release')}, **fetched, size=pin['size'], sha256=pin['sha256'])
              for pin, fetched in ((pins[0], FETCHED), (pins[2], {'last_modified': None, 'downloaded': None}))]
    assert files['sources'] == pinned + [_given(tmp_path / name) for name in GIVEN]
    assert all(_sha(root / build[field]) == sha for build in manifest['builds'].values()
               for field, sha in build['sha256'].items())
    monkeypatch.setenv('IANNOTATESV_DATA_DIR', str(root))
    assert ReferenceSet.read_set(NAME)[1] == manifest
    assert (root / files['table']).read_bytes()[4:8] == bytes(4)  # gzip's time stamp
    again = tmp_path / 'again'  # a second build, run as a file with another hash seed
    subprocess.run([sys.executable, brs.__file__, *args[:-1], str(again / 'reference_sets')], check=True,
                   capture_output=True, env={**os.environ, 'PYTHONHASHSEED': '0'})
    assert ({p.relative_to(again): p.read_bytes() for p in again.rglob('*') if p.is_file()}
            == {p.relative_to(root): p.read_bytes() for p in root.rglob('*') if p.is_file()})
