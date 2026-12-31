import os
import shutil
import subprocess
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


REC = doc(entry(1, governs=('docs/**',)), entry(2, governs=('*.py',)))


def commit(message='Subject', *, paths=('docs/a.md',), before=REC, after=REC, waiting_before='', waiting_after='',
           author='A', sha='1' * 40):
    return decisions.Commit(sha=sha, author=author, message=message, paths=paths, record_before=before,
                            record_after=after, waiting_before=waiting_before, waiting_after=waiting_after)


def M(trailers):
    return 'Subject\n\n' + trailers


D = 'Decisions: DEC-001\n'
w1, w2 = waiting_entry(1), waiting_entry(2)
ANY_MD = doc(entry(1, governs=('**/*.md',)))
ANY_CHAR = doc(entry(1, governs=('docs/?.md',)))
PER_PATH = doc(entry(1), entry(2, governs=('*.py',)))
REPLACED = doc(entry(1, status='replaced by DEC-002', governs=('docs/**',)),
               entry(2, replaces='DEC-001', governs=('src/**',)))
CREATED = doc(entry(1, governs=('docs/**',)), entry(2, governs=('tests/**',)))
REPLACING = doc(entry(1, status='replaced by DEC-003', governs=('docs/**',)), entry(2, governs=('*.py',)),
                entry(3, replaces='DEC-001', governs=('docs/**',)))
EDITOR = ('Subject\n\nDecisions: DEC-001\n# Please enter the commit message.\n#\n'
          '# ------------------------ >8 ------------------------\ndiff --git a/docs/a.md b/docs/a.md\n')
CAPPED = 'round 4 takes only leak, user, rule or request fixes, or a commit that only parks a rare finding'
COMMIT_CASES = [
    ('every path', [commit(M('Decisions: DEC-002'), paths=('x.py', 'docs/a.md'), before=PER_PATH, after=PER_PATH)],
     'Decisions: DEC-001, DEC-002'),
    ('not named', [commit()], 'add this trailer: Decisions: DEC-001'),
    ('nested directories', [commit(paths=('docs/x/y/z.md',))], 'Decisions: DEC-001'),
    ('no directory', [commit(paths=('a.md',), before=ANY_MD, after=ANY_MD)], 'Decisions: DEC-001'),
    ('star stops at slash', [commit(paths=('scripts/x.py',))], ''),
    ('literal path', [commit(paths=('docs/a.md.orig',), before=ONE, after=ONE)], ''),
    ('question mark', [commit(before=ANY_CHAR, after=ANY_CHAR)], 'Decisions: DEC-001'),
    ('replaced entry', [commit(before=REPLACED, after=REPLACED)], ''),
    ('record created', [commit(M('Decisions: DEC-001'), before='', after=CREATED)], 'DEC-002'),
    ('entry replaced', [commit(M('Decisions: DEC-003'), after=REPLACING)], 'DEC-001'),
    ('unknown id', [commit(M('Decisions: DEC-001, DEC-009'))], 'DEC-009 is not in .agents/decisions.md'),
    ('editor message', [commit(EDITOR)], ''),
    ('round without severity', [commit(M(D + 'Review-round: 2'))], 'Review-round needs a Severity'),
    ('round not a number', [commit(M(D + 'Review-round: two\nSeverity: user'))],
     'Review-round must be a whole number'),
    ('unknown severity', [commit(M(D + 'Review-round: 2\nSeverity: minor'))],
     'Severity minor is not one of leak, user, rule, rare, request'),
    ('twice', [commit(M(D + 'Review-round: 2\nSeverity: user\nSeverity: rule'))], 'Severity appears 2 times'),
    ('rare without waiting', [commit(M(D + 'Review-round: 2\nSeverity: rare'))],
     'Severity: rare needs a Waiting trailer'),
    ('waiting entry untouched', [commit(M(D + 'Review-round: 2\nSeverity: rare\nWaiting: W-001'),
                                        waiting_before=doc(w1), waiting_after=doc(w1))],
     'W-001 is not added to or removed from .agents/waiting.md'),
    ('round 3 rare fix', [commit(M(D + 'Review-round: 3\nSeverity: rare\nWaiting: W-001'),
                                 paths=('docs/a.md', '.agents/waiting.md'), waiting_before=doc(w1))], ''),
    ('round 4 rare fix', [commit(M(D + 'Review-round: 4\nSeverity: rare\nWaiting: W-001'),
                                 paths=('docs/a.md', '.agents/waiting.md'), waiting_before=doc(w1))], CAPPED),
    ('round 4 rule', [commit(M(D + 'Review-round: 4\nSeverity: rule'))], ''),
    ('round 4 parks', [commit(M('Review-round: 4\nSeverity: rare\nWaiting: W-002'), paths=('.agents/waiting.md',),
                              waiting_before=doc(w1), waiting_after=doc(w1, w2))], ''),
    ('round 4 parks with code', [commit(M(D + 'Review-round: 4\nSeverity: rare\nWaiting: W-002'),
                                        paths=('.agents/waiting.md', 'docs/a.md'), waiting_before=doc(w1),
                                        waiting_after=doc(w1, w2))], 'round 4 takes only'),
    ('round 4 removes a finding', [commit(M('Review-round: 4\nSeverity: rare\nWaiting: W-001'),
                                          paths=('.agents/waiting.md',), waiting_before=doc(w1))], CAPPED),
    ('amends with changes', [commit(M('Decisions: DEC-001')), commit(M(D + 'Amends: 1111111'), sha='2' * 40)],
     'an Amends commit changes no files'),
    ('amends supplies trailer', [commit(), commit(M('Amends: 1111111\nDecisions: DEC-001'), sha='2' * 40, paths=())],
     ''),
    ('amends outside', [commit(M('Amends: 9999999\nDecisions: DEC-001'), paths=())],
     'Amends 9999999 names no commit of this range'),
    ('amends short sha', [commit(M(D)), commit(M('Amends: 111111'), sha='2' * 40, paths=())],
     'Amends 111111 names no commit of this range'),
    ('amends replaces a value', [commit(M(D + 'Severity: minor')),
                                 commit(M('Amends: 1111111\nSeverity: user'), sha='2' * 40, paths=())], ''),
    ('amends after a round', [commit(M(D + 'Review-round: 2\nSeverity: user')),
                              commit(M('Amends: 1111111'), sha='2' * 40, paths=())], ''),
    ('round dropped', [commit(M(D + 'Review-round: 2\nSeverity: user')), commit(M('Decisions: DEC-001'), sha='2' * 40)],
     'carries no Review-round after a commit at round 2'),
    ('round went down', [commit(M(D + 'Review-round: 3\nSeverity: user')),
                         commit(M(D + 'Review-round: 2\nSeverity: user'), sha='2' * 40)],
     'Review-round 2 after round 3'),
    ('dependabot', [commit(author='dependabot[bot]')], ''),
]


@pytest.mark.parametrize('commits, expected', [c[1:] for c in COMMIT_CASES], ids=[c[0] for c in COMMIT_CASES])
def test_commit_checks(commits, expected):
    """A commit that skips a governing decision, a review-round rule or a waiting entry passes the hook and CI unseen;
    only this reads commit messages and the commits of a range."""
    errors = decisions.range_errors(commits)
    assert (errors == []) if not expected else (len(errors) == 1 and expected in errors[0]), errors


GAINED = doc(entry(1), entry(2, status='replaced by DEC-003', governs=('*.py',)),
             entry(3, replaces='DEC-002', governs=('*.py',)))
GAINED_CASES = [
    ('gained', 'a.py', 'A', False, 'DEC-003 came to develop after this branch forked'),
    ('gained elsewhere', 'README.md', 'A', False, ''),
    ('merged in', 'a.py', 'A', True, ''),
    ('dependabot', 'a.py', 'dependabot[bot]', False, ''),
]


@pytest.mark.parametrize('path, author, merged, expected', [c[1:] for c in GAINED_CASES],
                         ids=[c[0] for c in GAINED_CASES])
def test_gained_decisions(path, author, merged, expected, tmp_path):
    """A decision the base branch gains while a pull request is open passes that pull request unseen: its commits are
    checked against their own record. Only this runs `range` on git history, where it reads the base's record now."""
    env = {name: value for name, value in os.environ.items() if not name.startswith('GIT_')}
    env.update(GIT_CONFIG_GLOBAL=os.devnull, GIT_CONFIG_NOSYSTEM='1')  # the user's hooks, signing and filters stay out

    def git(*args):
        subprocess.run(['git', '-c', 'user.name=A', '-c', 'user.email=a@example.com', *args], cwd=tmp_path, env=env,
                       check=True, capture_output=True)

    def save(files, message, by='A'):
        for name, text in files.items():
            (tmp_path / name).parent.mkdir(parents=True, exist_ok=True)
            (tmp_path / name).write_text(text)
        git('add', *files)
        git('commit', '-q', '-m', message, f'--author={by} <a@example.com>')

    git('init', '-q', '-b', 'develop')
    save({decisions.RECORD: ONE, decisions.WAITING: doc(), 'docs/a.md': '', 'a.py': '', 'README.md': ''}, 'Fork')
    git('update-ref', 'refs/remotes/origin/develop', 'develop')  # stays at the fork: only BASE gains DEC-003
    git('checkout', '-q', '-b', 'feature')
    save({path: 'changed'}, 'Change', author)
    git('checkout', '-q', 'develop')
    save({decisions.RECORD: GAINED}, 'Gain')
    git('checkout', '-q', 'feature')  # the working tree holds the branch's record, not BASE's
    if merged:
        git('merge', '-q', '--no-edit', 'develop')
    (tmp_path / 'scripts').mkdir()
    shutil.copy(REPO / 'scripts' / 'decisions.py', tmp_path / 'scripts')  # untracked; its ROOT is this repository
    result = subprocess.run([sys.executable, 'scripts/decisions.py', 'range', 'develop', 'feature'],
                            cwd=tmp_path, env=env, capture_output=True, encoding='utf-8')
    errors = result.stderr.splitlines()
    assert result.returncode == len(errors) == (1 if expected else 0) and expected in result.stderr, errors
