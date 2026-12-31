"""Show what changed between two annotation tables, one TSV line per change.

    python scripts/golden_diff.py OLD.tsv NEW.tsv

Lines (tab-separated):
    chr1:pos1>chr2:pos2   column   old   new     a changed cell
    added row / removed row   chr1:pos1>chr2:pos2
    added column   NAME at POS         POS is the 1-based position in NEW; cells are not listed
    added column   NAME is not at the end     also printed when a column is not after all existing ones
    removed column   NAME at POS              POS is the 1-based position in OLD
    moved column   NAME OLDPOS NEWPOS         a column present in both files whose order changed
    row KEY: N fields, header has M           a row shorter than its header (its present cells are compared)
Rows are matched by `chr1:pos1>chr2:pos2`; a repeated SV is matched by its order of appearance.
Moved columns are the ones outside the longest run of columns that keep their relative order.
"""
import csv
import sys
from collections import Counter


def read_rows(lines):
    """Return (column names, {(sv key, occurrence): row dict}, {(sv key, occurrence): short row line}), values kept as
    text."""
    reader = csv.reader(lines, delimiter="\t")
    header = next(reader)
    seen = Counter()
    rows = {}
    short = {}
    for fields in reader:
        row = dict(zip(header, fields))
        sv = "{}:{}>{}:{}".format(*(row.get(c, "?") for c in ("chr1", "pos1", "chr2", "pos2")))
        rows[(sv, seen[sv])] = row
        seen[sv] += 1
        if len(fields) < len(header):
            short[(sv, seen[sv] - 1)] = "row %s: %d fields, header has %d" % (sv, len(fields), len(header))
    return header, rows, short


def moved_columns(old_shared, new_shared):
    """Columns outside a longest common subsequence of the two orders (both lists hold the same names)."""
    n = len(old_shared)
    best = [[0] * (n + 1) for _ in range(n + 1)]
    for i in range(n - 1, -1, -1):
        for j in range(n - 1, -1, -1):
            if old_shared[i] == new_shared[j]:
                best[i][j] = best[i + 1][j + 1] + 1
            else:
                best[i][j] = max(best[i + 1][j], best[i][j + 1])
    kept, i, j = set(), 0, 0
    while i < n and j < n:
        if old_shared[i] == new_shared[j]:
            kept.add(old_shared[i])
            i += 1
            j += 1
        elif best[i + 1][j] >= best[i][j + 1]:
            i += 1
        else:
            j += 1
    return [name for name in old_shared if name not in kept]


def diff_lines(old_lines, new_lines):
    """The changes from one table to the other, each given as the lines of the table."""
    old_cols, old_rows, old_short = read_rows(old_lines)
    new_cols, new_rows, new_short = read_rows(new_lines)
    for name in old_cols:
        if name not in new_cols:
            yield ("removed column", "%s at %d" % (name, old_cols.index(name) + 1))
    shared = [name for name in old_cols if name in new_cols]
    last_shared = max((new_cols.index(name) for name in shared), default=-1)
    for position, name in enumerate(new_cols):
        if name not in old_cols:
            yield ("added column", "%s at %d" % (name, position + 1))
            if position < last_shared:
                yield ("added column", "%s is not at the end" % name)
    new_order = [name for name in new_cols if name in old_cols]
    for name in moved_columns(shared, new_order):
        yield ("moved column", "%s %d %d" % (name, old_cols.index(name) + 1, new_cols.index(name) + 1))
    for line in [*old_short.values(), *new_short.values()]:
        yield (line,)
    for key, old in old_rows.items():
        if key not in new_rows:
            yield ("removed row", key[0])
            continue
        for name in shared:
            if name in old and name in new_rows[key] and old[name] != new_rows[key][name]:
                yield (key[0], name, old[name], new_rows[key][name])
    for key in new_rows:
        if key not in old_rows:
            yield ("added row", key[0])


def changed_rows(old_lines, new_lines):
    """The SV keys of the rows whose cells changed, that were added or removed, or whose number of fields changed,
    once each, in order."""
    old_lines, new_lines = list(old_lines), list(new_lines)
    keys = {}
    for fields in diff_lines(old_lines, new_lines):
        if len(fields) == 4 or fields[0] in ("added row", "removed row"):
            keys[fields[0] if len(fields) == 4 else fields[1]] = None
    old_short, new_short = read_rows(old_lines)[2], read_rows(new_lines)[2]
    for key in {**old_short, **new_short}:
        if old_short.get(key) != new_short.get(key):
            keys[key[0]] = None
    return list(keys)


def main(argv):
    if len(argv) != 3:
        print(__doc__, file=sys.stderr)
        return 2
    with open(argv[1], newline="") as old, open(argv[2], newline="") as new:
        for fields in diff_lines(old, new):
            print("\t".join(fields))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
