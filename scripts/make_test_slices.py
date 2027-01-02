"""Build the small plain-git slices of the five LFS data files that the tests read.

    python scripts/make_test_slices.py --build hg19 --svs FILE... --out DIR [--check]

A slice keeps only the rows the test SVs can reach, so ordinary tests and CI never need the LFS files.
`--check` rebuilds into a temp folder, compares byte for byte with DIR (a `.gz` slice by its decompressed bytes) and
exits 1 on any difference.
"""
import argparse
import gzip
import os
import sys
import tempfile
from bisect import bisect_left
from collections import defaultdict
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO / "iAnnotateSV"))
import helper as hp  # noqa: E402
from ResourceIntervals import NpzColumns, WriteNpz  # noqa: E402

REACH = 100000  # a transcript within this distance of a breakpoint is kept
NEAREST = 3  # nearest transcripts kept per breakpoint, by start and by end

REL_PATHS = {  # each sliced file's path under the data folder, by its role
    "references": "references/{build}.sv.table.txt",
    "repeat": "repeat_region/{build}_repeatRegion.npz",
    "dgv": "database_of_genomic_variants/{build}_DGv_Annotation.tsv",
    "uniprot": "UcscUniprotdomainInfo/{build}.uniprot.spAnnot.table.txt",
    "set_table": "reference_sets/refseq-2026-12/{build}.sv.table.txt.gz",
}


def bare(chrom):
    """Chromosome name without `chr`, so '1' and 'chr1' compare equal."""
    return chrom[3:] if chrom.startswith("chr") else chrom


def read_breakpoints(sv_files):
    """Map chromosome -> sorted list of breakpoint positions from `chr1 pos1 chr2 pos2` columns."""
    points = defaultdict(set)
    for sv_file in sv_files:
        with open(sv_file) as fin:
            header = fin.readline().rstrip("\n").split("\t")
            cols = {name: header.index(name) for name in ("chr1", "pos1", "chr2", "pos2")}
            for line in fin:
                fields = line.rstrip("\n").split("\t")
                if len(fields) < len(header):
                    continue
                points[bare(fields[cols["chr1"]])].add(int(fields[cols["pos1"]]))
                points[bare(fields[cols["chr2"]])].add(int(fields[cols["pos2"]]))
    return {chrom: sorted(pos) for chrom, pos in points.items()}


def full_path(rel):
    """The full LFS file, never a slice: DataPath without the data-folder override."""
    os.environ.pop(hp.DATA_DIR_ENV, None)
    return hp.DataPath(rel)


def read_lines(path):
    """A file's lines as bytes; a `.gz` file's decompressed."""
    with (gzip.open if str(path).endswith(".gz") else open)(path, "rb") as fin:
        return fin.readlines()


def write_lines(target, lines):
    """Write a slice; a `.gz` one through gzip without a time stamp, so a rebuild gives the same bytes."""
    target.parent.mkdir(parents=True, exist_ok=True)
    data = b"".join(lines)
    target.write_bytes(gzip.compress(data, mtime=0) if target.suffix == ".gz" else data)


def slice_bytes(path):
    """A slice's bytes as `--check` compares them: a `.gz` slice's decompressed, as zlib's output may differ between
    builds."""
    data = path.read_bytes()
    return gzip.decompress(data) if path.suffix == ".gz" else data


def hits_point(points, start, end):
    """True when a sorted position list has a value in [start, end]."""
    i = bisect_left(points, start)
    return i < len(points) and points[i] <= end


def slice_references(lines, points):
    header = lines[0].rstrip(b"\r\n").split(b"\t")
    chrom_i, start_i, end_i, name2_i = (header.index(name) for name in (b"chrom", b"txStart", b"txEnd", b"name2"))
    rows = []
    for line in lines[1:]:
        fields = line.rstrip(b"\r\n").split(b"\t")
        rows.append((bare(fields[chrom_i].decode()), int(fields[start_i]), int(fields[end_i]), fields[name2_i]))
    by_chrom = defaultdict(list)
    for i, (chrom, _, _, _) in enumerate(rows):
        by_chrom[chrom].append(i)
    kept = set()
    for chrom, positions in points.items():
        indexes = by_chrom.get(chrom, [])
        for pos in positions:
            kept.update(i for i in indexes if rows[i][1] <= pos + REACH and rows[i][2] >= pos - REACH)
            kept.update(sorted(indexes, key=lambda i: abs(rows[i][1] - pos))[:NEAREST])
            kept.update(sorted(indexes, key=lambda i: abs(pos - rows[i][2]))[:NEAREST])
    genes = {rows[i][3] for i in kept}
    kept.update(i for i, row in enumerate(rows) if row[3] in genes)
    kept_rows = [rows[i][:3] for i in sorted(kept)]
    return [lines[0]] + [lines[1 + i] for i in sorted(kept)], kept_rows


def slice_by_points(lines, points):
    """Keep the header, then rows with start <= pos <= end for a breakpoint."""
    out = lines[:1]
    for line in lines[1:]:
        chrom, start, end = line.split(b"\t", 3)[:3]
        if hits_point(points.get(bare(chrom.decode()), []), int(start), int(end)):
            out.append(line)
    return out


def slice_npz(path, points):
    """The `.npz` repeat file's first row, then the rows with start <= pos <= end for a breakpoint (on the values as
    stored, as `slice_by_points` compares a text file's), in file order, as WriteNpz takes them."""
    chroms, starts, ends, labels = NpzColumns(path)
    codes, names = chroms
    by_code = [points.get(bare(name), []) for name in names]
    rows = enumerate(zip(codes.tolist(), starts.tolist(), ends.tolist()))
    kept = [row for row, (code, start, end) in rows if row == 0 or hits_point(by_code[code], start, end)]

    def recode(column):
        """Only the names the kept rows use: the full file's names alone would make the slice hundreds of KB."""
        codes, names = column
        used, new_codes = np.unique(codes[kept], return_inverse=True)
        return new_codes, [names[code] for code in used.tolist()]

    return recode(chroms), starts[kept], ends[kept], [recode(label) for label in labels]


def slice_uniprot(lines, transcripts):
    """Keep the header, then the `domain` rows (the only ones the kinase step reads) overlapping a kept transcript's
    [txStart, txEnd]; `transcripts` holds the kept rows of every sliced table."""
    spans = defaultdict(list)
    for chrom, start, end in transcripts:
        spans[chrom].append((start, end))
    kind = lines[0].rstrip(b"\r\n").split(b"\t").index(b"annotationType")
    out = lines[:1]
    for line in lines[1:]:
        fields = line.split(b"\t")
        chrom, start, end = fields[0], int(fields[1]), int(fields[2])
        if fields[kind] == b"domain" and any(s <= end and e >= start for s, e in spans.get(bare(chrom.decode()), [])):
            out.append(line)
    return out


def build_slices(build, sv_files, out_dir):
    points = read_breakpoints(sv_files)
    rel = {role: path.format(build=build) for role, path in REL_PATHS.items()}
    ref_lines, ref_transcripts = slice_references(read_lines(full_path(rel["references"])), points)
    set_lines, set_transcripts = slice_references(read_lines(full_path(rel["set_table"])), points)
    slices = {
        rel["references"]: ref_lines,
        rel["set_table"]: set_lines,
        rel["dgv"]: slice_by_points(read_lines(full_path(rel["dgv"])), points),
        # both tables' kept transcripts, so a run on either table reads the UniProt rows it reads on the full data
        rel["uniprot"]: slice_uniprot(read_lines(full_path(rel["uniprot"])), ref_transcripts + set_transcripts),
    }
    for path, lines in slices.items():
        write_lines(Path(out_dir) / path, lines)
    repeat_target = Path(out_dir) / rel["repeat"]
    repeat_target.parent.mkdir(parents=True, exist_ok=True)
    # Uncompressed: deflate output can differ between zlib builds, which would fail --check's byte comparison on
    # another machine; stored members are byte-stable.
    WriteNpz(repeat_target, *slice_npz(full_path(rel["repeat"]), points), compress=False)
    return [*slices, rel["repeat"]]


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--build", required=True, choices=["hg19"])
    parser.add_argument("--svs", required=True, nargs="+", help="SV files with chr1 pos1 chr2 pos2 columns")
    parser.add_argument("--out", required=True, help="slice folder, for example tests/fixtures/slices/hg19")
    parser.add_argument("--check", action="store_true", help="compare a fresh build with --out; exit 1 on a difference")
    args = parser.parse_args()
    if not args.check:
        build_slices(args.build, args.svs, args.out)
        return 0
    with tempfile.TemporaryDirectory() as fresh:
        differ = [
            rel for rel in build_slices(args.build, args.svs, fresh)
            if not (Path(args.out) / rel).is_file()
            or slice_bytes(Path(args.out) / rel) != slice_bytes(Path(fresh) / rel)
        ]
    for rel in differ:
        print(f"differs: {Path(args.out) / rel}")
    return 1 if differ else 0


if __name__ == "__main__":
    sys.exit(main())
