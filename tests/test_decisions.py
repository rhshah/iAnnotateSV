import sys

import pytest

from support import REPO

sys.path.insert(0, str(REPO / 'scripts'))
import decisions  # noqa: E402


def entry(n, *, status='active', replaces='', date='2026-12-29 (owner)', governs=('docs/a.md',), drop=(), extra=''):
    globs = []
    for item in governs:
        path, planned, _ = item.partition(' (planned)')
        globs.append(f'`{path}`{planned}')
    fields = [('Status', status), ('Replaces', replaces), ('Date', date), ('Governs', ', '.join(globs)),
              ('Decision', 'Keep.'), ('Why', 'Reason.'), ('Source', 'Owner.')]
    lines = [f'- **{name}:** {value}' for name, value in fields
             if name not in drop and (name != 'Replaces' or value)]
    return '\n'.join([f'## DEC-{n:03d} Title {n}', '', *lines, extra]) + '\n'


def waiting_entry(n, *, label='rare', drop=()):
    fields = [('Label', label), ('What happens', 'Crash.'), ('Where', 'Parser.'), ('Found', 'Review.'),
              ('Date', '2026-12-29')]
    lines = [f'- **{name}:** {value}' for name, value in fields if name not in drop]
    return '\n'.join([f'## W-{n:03d} Finding {n}', '', *lines]) + '\n'


def doc(*entries):
    return '# Header\n\nText.\n\n' + '\n'.join(entries)


W = doc(waiting_entry(1))
ONE = doc(entry(1))
WIDE = doc(entry(1, governs=('docs/a.md', 'docs/b.md')))
TRACKED = ['docs/a.md']
RECORD_CASES = [
    ('well formed', doc(entry(1, status='replaced by DEC-002'),
                        entry(2, replaces='DEC-001', governs=('docs/a.md', 'docs/new.md (planned)'))),
     W, TRACKED, '', ''),
    ('repeated id', doc(entry(1), entry(1)), W, TRACKED, '', 'expected DEC-002'),
    ('missing field', doc(entry(1, drop=('Why',))), W, TRACKED, '', 'DEC-001: missing Why'),
    ('unknown field', doc(entry(1, extra='- **Govern:** x')), W, TRACKED, '', 'unknown field Govern'),
    ('bad status', doc(entry(1, status='done')), W, TRACKED, '', 'Status must be active or replaced by DEC-nnn'),
    ('status without replaces', doc(entry(1, status='replaced by DEC-002'), entry(2)), W, TRACKED, '',
     'DEC-002 does not list DEC-001 in Replaces'),
    ('replaces without status', doc(entry(1), entry(2, replaces='DEC-001')), W, TRACKED, '',
     'DEC-001 is not marked replaced by DEC-002'),
    ('bad date', doc(entry(1, date='2026-12-29')), W, TRACKED, '', 'Date must be YYYY-MM-DD (owner) or (ruling)'),
    ('untracked glob', doc(entry(1, governs=('docs/gone.md',))), W, TRACKED, '',
     'docs/gone.md matches no tracked file'),
    ('no glob', doc(entry(1, governs=())), W, TRACKED, '', 'Governs names no path'),
    ('unreadable governs', doc(entry(1, drop=('Governs',), extra='- **Governs:** `docs/a.md`, docs/b.md')), W,
     TRACKED, '', 'Governs must be backticked globs'),
    ('stray heading', ONE + '\n## Notes\n', W, TRACKED, '', '## Notes is not an entry heading'),
    ('deleted entry', ONE, W, TRACKED, doc(entry(1), entry(2)), 'DEC-002 is on the base branch but missing here'),
    ('narrowed in place', ONE, W, ['docs/a.md', 'docs/b.md'], WIDE,
     'DEC-001 no longer governs docs/b.md, which still exists'),
    ('followed a deleted file', ONE, W, TRACKED, WIDE, ''),
    ('parked user finding', ONE, doc(waiting_entry(1, label='user')), TRACKED, '', 'W-001: Label must be rare'),
    ('waiting field', ONE, doc(waiting_entry(1, drop=('Where',))), TRACKED, '', 'W-001: missing Where'),
    ('waiting order', ONE, doc(waiting_entry(2), waiting_entry(1)), TRACKED, '', 'W-001 after W-002'),
]


@pytest.mark.parametrize('record, waiting, tracked, base, expected', [c[1:] for c in RECORD_CASES],
                         ids=[c[0] for c in RECORD_CASES])
def test_record_checks(record, waiting, tracked, base, expected):
    """A malformed, deleted or silently narrowed decision or waiting entry passes CI unseen; only this reads them."""
    errors = decisions.record_errors(record, waiting, tracked, base)
    assert (errors == []) if not expected else (len(errors) == 1 and expected in errors[0]), errors
