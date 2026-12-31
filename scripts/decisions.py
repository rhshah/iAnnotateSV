"""Read and check the project's decision record.

    python3 scripts/decisions.py check              check the record and the waiting list of the working tree
    python3 scripts/decisions.py index              one line per active decision: ID, title, governed paths
    python3 scripts/decisions.py index --hook       SessionStart hook: as index; on compact or clear, show starts over
    python3 scripts/decisions.py applies PATH...    the full text of each active decision that governs one of the paths
    python3 scripts/decisions.py show               PreToolUse hook: the edited file's active decisions, once per agent
    python3 scripts/decisions.py commit-msg FILE    commit-msg hook: check the message in FILE and the staged changes
    python3 scripts/decisions.py range BASE HEAD    CI: HEAD's record, its commits not on BASE or origin/develop, and
                                                    the decisions BASE gained since HEAD forked that govern their paths

The record, `.agents/decisions.md`, holds one `## DEC-nnn Title` entry per project decision; its field lines say
whether it is active, who decided and which paths it governs. The waiting list, `.agents/waiting.md`, holds one
`## W-nnn Title` entry per finding that waits for a fix. A commit names the decisions its paths need in a
`Decisions:` trailer. A `Review-round:` trailer needs a `Severity:`, and once one commit of a range carries a round,
every later one carries one, no lower. A commit that changes a golden names, beside each changed row's SV key, its
defect ID or the DEC ID of the decision it follows. Needs only the Python 3.9 standard library.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import subprocess
import sys
import tempfile
from collections.abc import Iterable
from dataclasses import dataclass, replace
from pathlib import Path

import golden_diff

ROOT = Path(__file__).resolve().parent.parent
RECORD = '.agents/decisions.md'
WAITING = '.agents/waiting.md'
MEMORY = Path(tempfile.gettempdir()) / 'iannotatesv-decisions'  # what show has shown, one file per session and agent

FIELDS = {'DEC': ('Status', 'Replaces', 'Date', 'Governs', 'Decision', 'Why', 'Not taken', 'Source'),
          'W': ('Label', 'What happens', 'Where', 'Found', 'Date')}
OPTIONAL_FIELDS = ('Replaces', 'Not taken')
FIELD_LINE = re.compile(r'^- \*\*([^*]+):\*\* ?(.*)$')
GLOB_ITEM = r'`([^`]+)`( \(planned\))?'  # one item of a Governs value
GLOB_LIST = re.compile(rf'{GLOB_ITEM}(, {GLOB_ITEM})*')

SCISSORS = '# ------------------------ >8 ------------------------'  # `git commit -v` puts the diff below it
TRAILER = re.compile(r'([A-Za-z][A-Za-z0-9-]*): (.*)')
LIST_TRAILERS = ('Decisions', 'Waiting')  # values split on commas
ONE_VALUE = ('Review-round', 'Severity', 'Amends')
SEVERITIES = ('leak', 'user', 'rule', 'rare', 'request')
ROUND = re.compile(r'[1-9][0-9]*')
CAP = 4  # from this review round on, a rare finding is only parked
DEPENDABOT = 'dependabot[bot]'  # its commits are not checked
GOLDEN = re.compile(r'tests/fixtures/golden/[^/]+\.tsv')
ROW_ID = re.compile(r'\b(?:D[0-9]+|DEC-[0-9]{3})\b')  # a defect ID (the findings spec, section 2) or a DEC ID


@dataclass(frozen=True)
class Entry:
    id: str
    title: str
    fields: dict[str, str]
    text: str


@dataclass(frozen=True)
class Commit:
    """One commit as the checks read it; the four texts are the record and the waiting list before and after it."""
    sha: str
    author: str
    message: str
    paths: tuple[str, ...]
    record_before: str
    record_after: str
    waiting_before: str
    waiting_after: str
    goldens: tuple[tuple[str, str, str], ...] = ()  # each golden it changes: path, text before, text after


def parse_entries(text: str, prefix: str) -> tuple[list[Entry], list[str]]:
    """The `prefix` entries ('DEC' or 'W') in file order, and the format errors."""
    heading = re.compile(rf'^## ({prefix}-\d{{3}}) (.+)$')
    blocks, errors, block = [], [], None
    for line in text.splitlines():
        if line.startswith('## '):
            match = heading.match(line)
            block = None
            if match:
                block = (match[1], match[2], [line])
                blocks.append(block)
            else:
                errors.append(f'{line} is not an entry heading')
        elif block:
            block[2].append(line)
    entries = []
    for entry_id, title, lines in blocks:
        fields, name = {}, None
        for line in lines[1:]:
            match = FIELD_LINE.match(line)
            if match:
                name = match[1]
                fields[name] = match[2].strip()
                if name not in FIELDS[prefix]:
                    errors.append(f'{entry_id}: unknown field {name}')
            elif name and line.startswith('  '):
                fields[name] = f'{fields[name]} {line.strip()}'.strip()
            else:
                name = None
        errors += [f'{entry_id}: missing {required}' for required in FIELDS[prefix]
                   if required not in OPTIONAL_FIELDS and required not in fields]
        entries.append(Entry(entry_id, title, fields, '\n'.join(lines).rstrip()))
    return entries, errors


def governs(entry: Entry) -> list[tuple[str, bool]]:
    """The entry's Governs globs as (pattern, planned)."""
    found = re.findall(GLOB_ITEM, entry.fields.get('Governs', ''))
    return [(pattern, bool(planned)) for pattern, planned in found]


def glob_match(pattern: str, path: str) -> bool:
    """Whether `pattern` matches the whole repository-relative path: `**` spans whole directories, `*` and `?` stay
    within one name, every other character is literal."""
    segments = pattern.split('/')
    parts = []
    for number, segment in enumerate(segments, 1):
        last = number == len(segments)
        if segment == '**':
            parts.append('.*' if last else '(?:[^/]+/)*')
        else:
            name = ''.join({'*': '[^/]*', '?': '[^/]'}.get(char, re.escape(char)) for char in segment)
            parts.append(name if last else name + '/')
    return re.fullmatch(''.join(parts), path) is not None


def is_active(entry: Entry) -> bool:
    return entry.fields.get('Status') == 'active'


def _matches_any(pattern: str, paths: list[str]) -> bool:
    return any(glob_match(pattern, path) for path in paths)


def _replaced_ids(entry: Entry) -> list[str]:
    return [item.strip() for item in entry.fields.get('Replaces', '').split(',') if item.strip()]


def _decision_errors(entries: list[Entry], tracked: list[str]) -> list[str]:
    errors = []
    for number, entry in enumerate(entries, 1):
        if entry.id != f'DEC-{number:03d}':
            errors.append(f'{entry.id}: expected DEC-{number:03d}')
            break  # every later ID would be reported too
    by_id = {entry.id: entry for entry in entries}
    for entry in entries:
        status = entry.fields.get('Status')
        if status is not None and status != 'active':
            match = re.fullmatch(r'replaced by (DEC-\d{3})', status)
            if not match:
                errors.append(f'{entry.id}: Status must be active or replaced by DEC-nnn')
            elif match[1] not in by_id or entry.id not in _replaced_ids(by_id[match[1]]):
                errors.append(f'{entry.id}: {match[1]} does not list {entry.id} in Replaces')
        for old in _replaced_ids(entry):
            if old not in by_id or by_id[old].fields.get('Status') != f'replaced by {entry.id}':
                errors.append(f'{old} is not marked replaced by {entry.id}')
        date = entry.fields.get('Date')
        if date is not None and not re.fullmatch(r'\d{4}-\d{2}-\d{2} \((owner|ruling)\)', date):
            errors.append(f'{entry.id}: Date must be YYYY-MM-DD (owner) or (ruling)')
        value = entry.fields.get('Governs')
        if value == '':
            errors.append(f'{entry.id}: Governs names no path')
        elif value is not None and not GLOB_LIST.fullmatch(value):
            errors.append(f'{entry.id}: Governs must be backticked globs separated by ", "')
        errors += [f'{entry.id}: {pattern} matches no tracked file' for pattern, planned in governs(entry)
                   if not planned and not _matches_any(pattern, tracked)]
    return errors


def _waiting_errors(entries: list[Entry]) -> list[str]:
    errors = [f'{later.id} after {earlier.id}: waiting IDs must increase'
              for earlier, later in zip(entries, entries[1:]) if later.id <= earlier.id]
    errors += [f'{entry.id}: Label must be rare' for entry in entries
               if 'Label' in entry.fields and entry.fields['Label'] != 'rare']
    return errors


def _base_errors(entries: list[Entry], base_record: str, tracked: list[str]) -> list[str]:
    """Entries of the base record that are gone, or that stopped governing a path that still exists."""
    by_id = {entry.id: entry for entry in entries}
    errors = []
    for old in parse_entries(base_record, 'DEC')[0]:
        if old.id not in by_id:
            errors.append(f'{old.id} is on the base branch but missing here')
            continue
        kept = {pattern for pattern, _ in governs(by_id[old.id])}
        errors += [f'{old.id} no longer governs {pattern}, which still exists' for pattern, _ in governs(old)
                   if pattern not in kept and _matches_any(pattern, tracked)]
    return errors


def gained_errors(fork_record: str, latest_record: str, commits: list[Commit], base: str) -> list[str]:
    """Active entries that `base` gained after this branch forked from it (its record then and now) and that govern a
    path the branch's commits change, Dependabot's left out. Those commits are checked against their own record, which
    lacks them."""
    paths = {path for commit in commits if commit.author != DEPENDABOT for path in commit.paths}
    known = {entry.id for entry in parse_entries(fork_record, 'DEC')[0]}
    errors = []
    for entry in parse_entries(latest_record, 'DEC')[0]:
        hit = sorted(path for path in paths if any(glob_match(pattern, path) for pattern, _ in governs(entry)))
        if is_active(entry) and entry.id not in known and hit:
            errors.append(f'{entry.id} came to {base} after this branch forked and governs {", ".join(hit)}, which '
                          f'this branch changes: merge {base} in, then give {entry.id} a stance')
    return errors


def record_errors(record: str, waiting: str, tracked: list[str], base_record: str = '') -> list[str]:
    """What is wrong with the record and the waiting list, given the tracked paths and the base record: the base
    branch's record where this branch forked from it, so entries the base branch gained later are not deletions."""
    entries, errors = parse_entries(record, 'DEC')
    parked, parked_errors = parse_entries(waiting, 'W')
    return (errors + _decision_errors(entries, tracked) + parked_errors + _waiting_errors(parked)
            + _base_errors(entries, base_record, tracked))


def index_lines(record: str) -> list[str]:
    entries = parse_entries(record, 'DEC')[0]
    if not entries:
        return []
    heading = (f'Active decisions in {RECORD}, by ID, title and governed paths '
               '(python3 scripts/decisions.py applies PATH... prints the full text):')
    return [heading] + [f'{entry.id} {entry.title}: {", ".join(pattern for pattern, _ in governs(entry))}'
                        for entry in entries if is_active(entry)]


def _message_lines(message: str) -> list[str]:
    """The lines git keeps of a commit message: lines starting with `#` and everything from the scissors line on are
    left out."""
    lines = message.splitlines()
    if SCISSORS in lines:
        lines = lines[:lines.index(SCISSORS)]
    return [line for line in lines if not line.startswith('#')]


def parse_trailers(message: str) -> dict[str, list[str]]:
    """The trailers of a commit message, by name, values in order. The trailers are the last paragraph, when it is
    not the first and every line in it is `Key: value`. Decisions and Waiting values are split on commas."""
    text = '\n'.join(_message_lines(message))
    paragraphs = re.split(r'\n\s*\n', text.strip())
    matches = [TRAILER.fullmatch(line) for line in paragraphs[-1].splitlines()]
    if len(paragraphs) < 2 or not all(matches):
        return {}
    trailers: dict[str, list[str]] = {}
    for match in matches:
        name, value = match[1], match[2].strip()
        values = [item.strip() for item in value.split(',') if item.strip()] if name in LIST_TRAILERS else [value]
        trailers.setdefault(name, []).extend(values)
    return trailers


def governing(entries: list[Entry], paths: Iterable[str]) -> list[Entry]:
    """The active entries with a Governs glob, planned or not, that matches one of the paths."""
    paths = list(paths)
    return [entry for entry in entries
            if is_active(entry) and any(_matches_any(pattern, paths) for pattern, _ in governs(entry))]


def _one(trailers: dict[str, list[str]], name: str) -> str | None:
    """The value of a one-value trailer; None when it is absent or repeated."""
    values = trailers.get(name, [])
    return values[0] if len(values) == 1 else None


def _round(trailers: dict[str, list[str]]) -> int | None:
    """The Review-round number; None when it is absent, repeated or not a whole number of 1 or more."""
    value = _one(trailers, 'Review-round')
    return int(value) if value is not None and ROUND.fullmatch(value) else None


def _ids(text: str, prefix: str) -> set[str]:
    return {entry.id for entry in parse_entries(text, prefix)[0]}


def _named_decision_errors(commit: Commit, named: set[str]) -> list[str]:
    """What is wrong with the decisions a commit names: an ID the record lacks, or a required one left out. Required
    are the entries governing its paths, the ones it adds, and the active ones it replaces or removes."""
    before = parse_entries(commit.record_before, 'DEC')[0]
    after = parse_entries(commit.record_after, 'DEC')[0]
    known = {entry.id for entry in after}
    required = {entry.id for entry in governing(after, commit.paths)} | (known - {entry.id for entry in before})
    required |= {entry.id for entry in before if is_active(entry)} - {entry.id for entry in after if is_active(entry)}
    errors = [f'{entry_id} is not in {RECORD}' for entry_id in sorted(named - known)]
    if required - named:
        errors.append('the paths and record changes of this commit need these decisions; add this trailer: '
                      f'Decisions: {", ".join(sorted(required | (named & known)))}')
    return errors


def _golden_errors(commit: Commit) -> list[str]:
    """The changed rows of a golden that this commit changes whose SV key the message does not give beside a defect
    or DEC ID, on one line or on a line and the indented lines under it. A golden added or deleted is not checked."""
    items: list[str] = []
    for line in _message_lines(commit.message):
        if line[:1].isspace() and items:
            items[-1] += '\n' + line
        else:
            items.append(line)
    named = '\n'.join(item for item in items if ROW_ID.search(item))
    return [f'{path}: row {key} changed, and no line of the message names it with its defect ID (Dnn) or the DEC ID '
            'of the decision it follows; a row with neither is a bug: fix the code, not the golden'
            for path, before, after in commit.goldens if before and after
            for key in golden_diff.changed_rows(before.splitlines(True), after.splitlines(True))
            if not re.search(rf'(?<!\w){re.escape(key)}(?!\w)', named)]


def commit_errors(commit: Commit, trailers: dict[str, list[str]] | None = None) -> list[str]:
    """What is wrong with one commit: the decisions it must name, its review trailers and its waiting entries.
    `trailers` defaults to the message's own; range_errors passes them merged with those of an Amends commit."""
    if trailers is None:
        trailers = parse_trailers(commit.message)
    if 'Amends' in trailers:
        if commit.paths:
            return ['an Amends commit changes no files']
        trailers = {'Amends': trailers['Amends']}  # its other trailers are judged with the commit it names
    errors = [f'{name} appears {len(trailers[name])} times' for name in ONE_VALUE if len(trailers.get(name, [])) > 1]
    errors += _named_decision_errors(commit, set(trailers.get('Decisions', []))) + _golden_errors(commit)
    number, severity = _round(trailers), _one(trailers, 'Severity')
    if 'Review-round' in trailers:
        if 'Severity' not in trailers:
            errors.append('Review-round needs a Severity')
        value = _one(trailers, 'Review-round')
        if value is not None and number is None:
            errors.append(f'Review-round must be a whole number of 1 or more, not {value}')
    if severity is not None and severity not in SEVERITIES:
        errors.append(f'Severity {severity} is not one of {", ".join(SEVERITIES)}')
    waiting = trailers.get('Waiting', [])
    if severity == 'rare' and not waiting:
        errors.append('Severity: rare needs a Waiting trailer')
    parked_before, parked_after = _ids(commit.waiting_before, 'W'), _ids(commit.waiting_after, 'W')
    errors += [f'{waiting_id} is not added to or removed from {WAITING}' for waiting_id in waiting
               if (waiting_id in parked_before) == (waiting_id in parked_after)]
    parks = set(waiting) <= parked_after - parked_before and commit.paths == (WAITING,)
    # leak, user, rule and request pass the cap; a missing, repeated or unknown Severity is reported above
    if number is not None and number >= CAP and severity == 'rare' and not parks:
        errors.append(f'round {number} takes only leak, user, rule or request fixes, or a commit that only parks a '
                      'rare finding')
    return errors


def range_errors(commits: list[Commit]) -> list[str]:
    """What is wrong with the commits of a pull request, oldest first; Dependabot's are left out. A commit an Amends
    commit names is judged with that commit's other trailers added (list values joined, one-value trailers replaced)
    and its message too, which may name golden rows."""
    commits = [commit for commit in commits if commit.author != DEPENDABOT]
    trailers = [parse_trailers(commit.message) for commit in commits]
    notes: dict[str, str] = {}  # the messages of the Amends commits, by the sha they name
    errors = []
    for commit, own in zip(commits, trailers):
        value = _one(own, 'Amends')
        if value is None:
            continue
        sha, target = next(((other.sha, theirs) for other, theirs in zip(commits, trailers)
                            if other.sha.startswith(value)), ('', None))
        if len(value) < 7 or target is None:
            errors.append(f'{commit.sha[:7]}: Amends {value} names no commit of this range')
            continue
        notes[sha] = notes.get(sha, '') + '\n' + commit.message
        for name, values in own.items():
            if name != 'Amends':
                target[name] = values if name in ONE_VALUE else target.get(name, []) + values
    for commit, merged in zip(commits, trailers):
        judged = replace(commit, message=commit.message + notes.get(commit.sha, ''))
        errors += [f'{commit.sha[:7]}: {error}' for error in commit_errors(judged, merged)]
    last = None  # the latest readable Review-round
    for commit, merged in zip(commits, trailers):
        if 'Amends' in merged:
            continue
        number = _round(merged)
        if 'Review-round' not in merged and last is not None:
            errors.append(f'{commit.sha[:7]}: carries no Review-round after a commit at round {last}')
        elif number is not None:
            if last is not None and number < last:
                errors.append(f'{commit.sha[:7]}: Review-round {number} after round {last}')
            last = number
    return errors


def git_text(*args: str) -> str:
    """The output of `git <args>` in the repository, or '' when git fails."""
    result = subprocess.run(['git', *args], cwd=ROOT, capture_output=True, encoding='utf-8')
    return result.stdout if result.returncode == 0 else ''


def _git_paths(*args: str) -> list[str]:
    """The paths that `git <args>` prints separated by NUL (the args include -z)."""
    return [path for path in git_text(*args).split('\0') if path]


def _git_file(revision: str, name: str) -> str:
    """The file `name` at `revision` (the index when `revision` is ''), or '' when it is not there."""
    return git_text('show', f'{revision}:{name}')


def _git_commit(sha: str, author: str, message: str, paths: list[str], before: str, after: str) -> Commit:
    """A Commit whose record, waiting list and goldens are read at the revisions `before` and `after` ('' is the
    index)."""
    goldens = tuple((path, _git_file(before, path), _git_file(after, path)) for path in paths if GOLDEN.fullmatch(path))
    return Commit(sha=sha, author=author, message=message, paths=tuple(paths),
                  record_before=_git_file(before, RECORD), record_after=_git_file(after, RECORD),
                  waiting_before=_git_file(before, WAITING), waiting_after=_git_file(after, WAITING), goldens=goldens)


def _file_text(name: str) -> str:
    path = ROOT / name
    return path.read_text(encoding='utf-8') if path.is_file() else ''


def _repo_path(path: str) -> str | None:
    """`path`, read from the current folder, relative to the repository; None when it lies outside ROOT."""
    try:
        return Path(path).resolve().relative_to(ROOT).as_posix()
    except ValueError:
        return None


def _record_governing(paths: list[str]) -> list[Entry]:
    """The active entries of the working tree's record that govern one of the paths."""
    return governing(parse_entries(_file_text(RECORD), 'DEC')[0], paths)


def _reported(errors: list[str]) -> bool:
    """Print each error to stderr; whether there was one."""
    for error in errors:
        print(f'decisions: {error}', file=sys.stderr)
    return bool(errors)


def _hook_input() -> dict:
    """The JSON object a Claude Code hook passes on stdin; {} when the input is not one."""
    try:
        data = json.loads(sys.stdin.read())
    except ValueError:
        return {}
    return data if isinstance(data, dict) else {}


def _digest(value: object) -> str:
    return hashlib.sha256(str(value).encode('utf-8')).hexdigest()[:16]


def _private_memory() -> bool:
    """Whether the memory folder is this user's own and no symlink, making it if needed: the temp folder may be
    shared, and another user could own the folder or plant links in it."""
    getuid = getattr(os, 'getuid', None)  # absent on Windows, where the memory is not used
    if getuid is None:
        return False
    try:
        MEMORY.mkdir(mode=0o700, exist_ok=True)
        return not MEMORY.is_symlink() and MEMORY.stat().st_uid == getuid()
    except OSError:
        return False


def _shown(memory: Path) -> set[str]:
    """The IDs that show has already given the agent whose memory file this is."""
    try:
        return set(json.loads(memory.read_text(encoding='utf-8')))
    except (OSError, ValueError):
        return set()


def _check() -> int:
    if _reported(record_errors(_file_text(RECORD), _file_text(WAITING), _git_paths('ls-files', '-z'))):
        return 1
    print('decisions: the record and the waiting list are well formed')
    return 0


def _index(hook: bool) -> int:
    if hook:
        event = _hook_input()
        # what show showed may be gone from the context
        if event.get('source') in ('compact', 'clear') and _private_memory():
            for memory in MEMORY.glob(f'{_digest(event.get("session_id", ""))}-*.json'):
                memory.unlink(missing_ok=True)
    for line in index_lines(_file_text(RECORD)):
        print(line)
    return 0


def _applies(paths: list[str]) -> int:
    named = [path for path in map(_repo_path, paths) if path is not None]
    # a folder stands for its tracked files; a path git does not track, such as a planned file, is matched as given
    files = [file for path in named for file in _git_paths('--literal-pathspecs', 'ls-files', '-z', '--', path) or [path]]
    entries = _record_governing(files)
    print('\n\n'.join(entry.text for entry in entries) or f'No active decision in {RECORD} governs these paths.')
    return 0


def _show() -> int:
    event = _hook_input()
    tool_input = event.get('tool_input')
    target = (tool_input.get('file_path') or tool_input.get('notebook_path')) if isinstance(tool_input, dict) else None
    path = _repo_path(target) if isinstance(target, str) else None
    if path is None:
        return 0
    entries = _record_governing([path])
    if not entries:
        return 0
    memory = MEMORY / f'{_digest(event.get("session_id", ""))}-{_digest(event.get("agent_id") or "main")}.json'
    private = _private_memory()
    shown = _shown(memory) if private else set()
    entries = [entry for entry in entries if entry.id not in shown]
    if not entries:
        return 0
    context = f'{path} is governed by these active decisions in {RECORD}:\n\n' + '\n\n'.join(e.text for e in entries)
    print(json.dumps({'hookSpecificOutput': {'hookEventName': 'PreToolUse', 'additionalContext': context}}))
    if private:
        try:
            memory.write_text(json.dumps(sorted(shown | {entry.id for entry in entries})), encoding='utf-8')
        except OSError:
            pass  # not remembered: the note is shown again next time
    return 0


def _commit_msg(message_file: str) -> int:
    if git_text('rev-parse', '-q', '--verify', 'MERGE_HEAD'):
        return 0  # merge commits are not checked
    staged = _git_paths('diff', '--cached', '--name-only', '--no-renames', '-z')
    commit = _git_commit('', '', Path(message_file).read_text(encoding='utf-8'), staged, 'HEAD', '')
    if _reported(commit_errors(commit)):
        print('See .agents/rules/corrections.md.', file=sys.stderr)
        return 1
    return 0


def _range(base: str, head: str) -> int:
    # git_text gives '' when git fails, so a missing ref would otherwise read as an empty range that passes
    if _reported([f'cannot resolve {ref}' for ref in dict.fromkeys((base, head, 'origin/develop'))
                  if not git_text('rev-parse', '-q', '--verify', f'{ref}^{{commit}}')]):
        return 1
    shas = git_text('rev-list', '--reverse', '--topo-order', '--no-merges', head, f'^{base}', '^origin/develop').split()
    commits = []
    for sha in shas:
        author, message = git_text('log', '-1', '--format=%an', sha).strip(), git_text('log', '-1', '--format=%B', sha)
        paths = _git_paths('diff-tree', '--root', '--no-commit-id', '-r', '--name-only', '--no-renames', '-z', sha)
        commits.append(_git_commit(sha, author, message, paths, f'{sha}^', sha))
    tracked = _git_paths('ls-tree', '-r', '--name-only', '-z', head)
    fork = git_text('merge-base', base, head).strip()  # '' when the two share no history: no base checks
    base_record = _git_file(fork, RECORD) if fork else ''
    errors = range_errors(commits) + record_errors(_git_file(head, RECORD), _git_file(head, WAITING), tracked,
                                                   base_record)
    if fork:
        errors += gained_errors(base_record, _git_file(base, RECORD), commits, base)
    if _reported(errors):
        return 1
    print(f'decisions: checked {len(commits)} commits')
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description='Read and check the decision record.')
    commands = parser.add_subparsers(dest='command', required=True)
    commands.add_parser('check', help='check the record and the waiting list')
    index = commands.add_parser('index', help='list the active decisions')
    index.add_argument('--hook', action='store_true', help="read a SessionStart hook's JSON on stdin first")
    applies = commands.add_parser('applies', help='print the active decisions that govern the paths')
    applies.add_argument('paths', nargs='+', metavar='PATH')
    commands.add_parser('show', help="for a PreToolUse hook: the edited file's active decisions not yet shown")
    commit_msg = commands.add_parser('commit-msg', help='check a commit message against the staged changes')
    commit_msg.add_argument('message_file', metavar='FILE')
    span = commands.add_parser('range', help="check HEAD's record, its commits not on BASE or origin/develop, "
                                             "and the decisions BASE gained since HEAD forked")
    span.add_argument('base', metavar='BASE')
    span.add_argument('head', metavar='HEAD')
    args = parser.parse_args(argv)
    if args.command == 'check':
        return _check()
    if args.command == 'index':
        return _index(args.hook)
    if args.command == 'applies':
        return _applies(args.paths)
    if args.command == 'show':
        return _show()
    if args.command == 'commit-msg':
        return _commit_msg(args.message_file)
    return _range(args.base, args.head)


if __name__ == '__main__':
    sys.exit(main())
