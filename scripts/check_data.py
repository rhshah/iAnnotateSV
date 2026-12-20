"""Check the data files against their Git LFS pointers.

    python scripts/check_data.py tree

For each `oid  path` in `git lfs ls-files -l`, the working file's sha256 must equal the oid.
Exits 1 and lists every mismatch, and every file that is still a pointer.
"""
import hashlib
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
POINTER_START = b"version https://git-lfs.github.com/spec"


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as fin:
        for block in iter(lambda: fin.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def check_tree():
    listing = subprocess.run(
        ["git", "lfs", "ls-files", "-l"], cwd=ROOT, capture_output=True, text=True, check=True
    ).stdout
    problems = []
    checked = 0
    for line in listing.splitlines():
        oid, _, path = line.split(maxsplit=2)  # "oid * path" (or "oid - path" when not checked out)
        full = ROOT / path
        if not full.is_file():
            problems.append(f"{path}: missing")
        elif full.read_bytes()[: len(POINTER_START)] == POINTER_START:
            problems.append(f"{path}: still an LFS pointer; run `git lfs pull --include {path}`")
        elif sha256(full) != oid:
            problems.append(f"{path}: sha256 differs from its LFS pointer")
        checked += 1
    for problem in problems:
        print(problem)
    print(f"{checked} LFS files checked, {len(problems)} problems")
    return 1 if problems else 0


if __name__ == "__main__":
    if sys.argv[1:] != ["tree"]:
        sys.exit(__doc__)
    sys.exit(check_tree())
