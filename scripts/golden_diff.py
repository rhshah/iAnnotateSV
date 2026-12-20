"""Show what changed between two annotation tables, one TSV line per change.

    python scripts/golden_diff.py OLD.tsv NEW.tsv

Lines (tab-separated):
    chr1:pos1>chr2:pos2   column   old   new     a changed cell
    added row / removed row   chr1:pos1>chr2:pos2
    added column / removed column   NAME         cells of an added column are not listed
Rows are matched by `chr1:pos1>chr2:pos2`; a repeated SV is matched by its order of appearance.
"""
import csv
import sys
from collections import Counter


def read_rows(path):
    """Return (column names, {(sv key, occurrence): row dict}) with every value kept as text."""
    with open(path, newline="") as fin:
        reader = csv.DictReader(fin, delimiter="\t")
        seen = Counter()
        rows = {}
        for row in reader:
            sv = "{chr1}:{pos1}>{chr2}:{pos2}".format(**row)
            rows[(sv, seen[sv])] = row
            seen[sv] += 1
        return reader.fieldnames, rows


def diff_lines(old_path, new_path):
    old_cols, old_rows = read_rows(old_path)
    new_cols, new_rows = read_rows(new_path)
    for name in old_cols:
        if name not in new_cols:
            yield ("removed column", name)
    for name in new_cols:
        if name not in old_cols:
            yield ("added column", name)
    shared = [name for name in old_cols if name in new_cols]
    for key, old in old_rows.items():
        if key not in new_rows:
            yield ("removed row", key[0])
            continue
        for name in shared:
            if old[name] != new_rows[key][name]:
                yield (key[0], name, old[name], new_rows[key][name])
    for key in new_rows:
        if key not in old_rows:
            yield ("added row", key[0])


def main(argv):
    if len(argv) != 3:
        print(__doc__, file=sys.stderr)
        return 2
    for fields in diff_lines(argv[1], argv[2]):
        print("\t".join(fields))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
