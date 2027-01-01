"""Check the data files against their Git LFS pointers.

    python scripts/check_data.py tree
    python scripts/check_data.py dist FILE... [--max-bytes 90000000] [--lfs-list FILE]

tree: for each `oid  path` in `git lfs ls-files -l`, the working file's sha256 must equal the oid.
dist: each wheel (zip) or sdist (tar.gz) is at most --max-bytes; no member under `iAnnotateSV/data/`
starts with the LFS pointer line; a member that is an LFS file has the sha256 of its oid.
Both: each manifest among the data files (`profiles/*/profile.json`, `reference_sets/*/set.json`) names a set and
files that are there, and each file has the sha256 that its manifest gives (R60).
--lfs-list FILE replaces the `git lfs ls-files -l` output (for tests).
Exits 1 and lists every problem.
"""
import argparse
import hashlib
import io
import json
import subprocess
import sys
import tarfile
import zipfile
from fnmatch import fnmatch
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
POINTER_START = b"version https://git-lfs.github.com/spec"


def sha256(fin, head=b""):
    digest = hashlib.sha256(head)
    for block in iter(lambda: fin.read(1 << 20), b""):
        digest.update(block)
    return digest.hexdigest()


def check_content(fin, where, oid, hint=""):
    """Return a problem for a pointer or a sha256 differing from oid (oid may be None: pointer check only)."""
    head = fin.read(len(POINTER_START))
    if head == POINTER_START:
        return f"{where}: still an LFS pointer{hint}"
    if oid and sha256(fin, head) != oid:
        return f"{where}: sha256 differs from its LFS oid"
    return None


def check_manifests(names, read):
    """Return the problems of the manifests among `names`, the data files present, relative to iAnnotateSV/data/;
    read(rel) gives the bytes of one, or None."""
    problems = []
    for manifest in names:
        if fnmatch(manifest, "reference_sets/*/set.json"):
            named, hashed = [], list(json.loads(read(manifest))["builds"].values())
        elif fnmatch(manifest, "profiles/*/profile.json"):
            profile = json.loads(read(manifest))
            listed = profile["transcript_list"]
            named = [f"reference_sets/{profile['reference_set']}/set.json",
                     None if listed == "reference-set" else listed]  # the set's own list, which its set.json names
            hashed = [profile["wording"]] if profile["wording"] else []
        else:
            continue
        files = [(rel, None) for rel in named if rel]
        files += [(entry[field], oid) for entry in hashed for field, oid in entry["sha256"].items()]
        for rel, oid in files:
            content = read(rel)
            if content is None:
                problems.append(f"{manifest}: names {rel}, which is missing")
            elif oid and sha256(io.BytesIO(content)) != oid:
                problems.append(f"{manifest}: {rel}: sha256 differs from the manifest's")
    return problems


def lfs_files(listing_file=None):
    """Return {path: oid} from `git lfs ls-files -l`, or from a file with the same lines."""
    if listing_file:
        listing = Path(listing_file).read_text()
    else:
        listing = subprocess.run(
            ["git", "lfs", "ls-files", "-l"], cwd=ROOT, capture_output=True, text=True, check=True
        ).stdout
    # "oid * path" (or "oid - path" when not checked out)
    return {line.split(maxsplit=2)[2]: line.split()[0] for line in listing.splitlines()}


def report(problems, label):
    for problem in problems:
        print(problem)
    print(f"{label}, {len(problems)} problems")
    return 1 if problems else 0


def check_tree():
    problems = []
    files = lfs_files()
    for path, oid in files.items():
        full = ROOT / path
        if not full.is_file():
            problems.append(f"{path}: missing")
            continue
        with open(full, "rb") as fin:
            problem = check_content(fin, path, oid, f"; run `git lfs pull --include {path}`")
        if problem:
            problems.append(problem)
    data = ROOT / "iAnnotateSV/data"
    names = [path.relative_to(data).as_posix() for path in data.rglob("*") if path.is_file()]
    problems += check_manifests(names, lambda rel: (data / rel).read_bytes() if (data / rel).is_file() else None)
    return report(problems, f"{len(files)} LFS files checked")


def archive_members(archive):
    """Yield (member name, open file) for each file in a wheel (zip) or sdist (tar.gz)."""
    if zipfile.is_zipfile(archive):
        with zipfile.ZipFile(archive) as zf:
            for info in zf.infolist():
                if not info.is_dir():
                    with zf.open(info) as fin:
                        yield info.filename, fin
    else:
        with tarfile.open(archive) as tf:
            for info in tf:
                if info.isfile():
                    yield info.name, tf.extractfile(info)


def check_dist(archives, max_bytes, listing_file):
    lfs = lfs_files(listing_file)
    problems = []
    for archive in archives:
        size = Path(archive).stat().st_size
        if size > max_bytes:
            problems.append(f"{archive}: {size} bytes, over the limit of {max_bytes}")
        data = {}
        for name, fin in archive_members(archive):
            rel = name.partition("iAnnotateSV/data/")[2]
            if not rel:
                continue
            data[rel] = fin.read()
            oid = next((o for path, o in lfs.items() if name == path or name.endswith("/" + path)), None)
            problem = check_content(io.BytesIO(data[rel]), f"{archive}: {name}", oid)
            if problem:
                problems.append(problem)
        problems += [f"{archive}: {problem}" for problem in check_manifests(data, data.get)]
    return report(problems, f"{len(archives)} files checked")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    parser.add_argument("mode", choices=["tree", "dist"])
    parser.add_argument("files", nargs="*")
    parser.add_argument("--max-bytes", type=int, default=90_000_000)
    parser.add_argument("--lfs-list")
    args = parser.parse_args()
    if args.mode == "tree":
        sys.exit(check_tree())
    if not args.files:
        sys.exit("dist: no files given; pass the wheel and sdist, for example dist/*")
    sys.exit(check_dist(args.files, args.max_bytes, args.lfs_list))
