"""Read and check the project's decision record.

    python3 scripts/decisions.py check    check the record and the waiting list of the working tree
    python3 scripts/decisions.py index    one line per active decision: ID, title, governed paths

The record, `.agents/decisions.md`, holds one `## DEC-nnn Title` entry per project decision; its field lines say
whether it is active, who decided and which paths it governs. The waiting list, `.agents/waiting.md`, holds one
`## W-nnn Title` entry per finding that waits for a fix. Needs only the Python 3.9 standard library.
"""
from __future__ import annotations

import argparse
import re
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RECORD = '.agents/decisions.md'
WAITING = '.agents/waiting.md'

FIELDS = {'DEC': ('Status', 'Replaces', 'Date', 'Governs', 'Decision', 'Why', 'Not taken', 'Source'),
          'W': ('Label', 'What happens', 'Where', 'Found', 'Date')}
OPTIONAL_FIELDS = ('Replaces', 'Not taken')
FIELD_LINE = re.compile(r'^- \*\*([^*]+):\*\* ?(.*)$')
GLOB_ITEM = r'`([^`]+)`( \(planned\))?'  # one item of a Governs value
GLOB_LIST = re.compile(rf'{GLOB_ITEM}(, {GLOB_ITEM})*')


@dataclass(frozen=True)
class Entry:
    id: str
    title: str
    fields: dict[str, str]
    text: str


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
    """Entries of the base branch that are gone, or that stopped governing a path that still exists."""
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


def record_errors(record: str, waiting: str, tracked: list[str], base_record: str = '') -> list[str]:
    """What is wrong with the record and the waiting list, given the tracked paths and the base branch's record."""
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


def git_text(*args: str) -> str:
    """The output of `git <args>` in the repository, or '' when git fails."""
    result = subprocess.run(['git', *args], cwd=ROOT, capture_output=True, encoding='utf-8')
    return result.stdout if result.returncode == 0 else ''


def _file_text(name: str) -> str:
    path = ROOT / name
    return path.read_text(encoding='utf-8') if path.is_file() else ''


def _check() -> int:
    tracked = [path for path in git_text('ls-files', '-z').split('\0') if path]
    errors = record_errors(_file_text(RECORD), _file_text(WAITING), tracked)
    for error in errors:
        print(f'decisions: {error}', file=sys.stderr)
    if errors:
        return 1
    print('decisions: the record and the waiting list are well formed')
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description='Read and check the decision record.')
    commands = parser.add_subparsers(dest='command', required=True)
    commands.add_parser('check', help='check the record and the waiting list')
    commands.add_parser('index', help='list the active decisions')
    args = parser.parse_args(argv)
    if args.command == 'check':
        return _check()
    for line in index_lines(_file_text(RECORD)):
        print(line)
    return 0


if __name__ == '__main__':
    sys.exit(main())
