"""Slim a UCSC DGV table to the five columns iAnnotateSV reads.

    python scripts/slim_dgv.py IN OUT

OUT has the header `chrom chromStart chromEnd name varType` and, for every row of IN in the same order, those five
fields. The columns are found the way `AnnotateForDGv.ReadDGvFile` finds them.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "iAnnotateSV"))
import AnnotateForDGv as afd  # noqa: E402

HEADER = ("chrom",) + afd.DGV_COLUMNS


def slim(src, dst):
    with open(src) as fin, open(dst, "w") as fout:
        positions = (0,) + afd.DgvColumnPositions(fin.readline())
        fout.write("\t".join(HEADER) + "\n")
        for line in fin:
            fields = line.rstrip("\n").split("\t")
            fout.write("\t".join(fields[i] for i in positions) + "\n")


if __name__ == "__main__":
    slim(*sys.argv[1:3])
