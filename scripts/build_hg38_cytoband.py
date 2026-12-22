"""Build the hg38 cytoband table from UCSC's cytoBand file.

    python -I scripts/build_hg38_cytoband.py cytoBand.txt.gz iAnnotateSV/data/cytoband/cytoband_hg38.tsv

The input is UCSC hg38 `database/cytoBand.txt.gz`
(https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cytoBand.txt.gz, Last-Modified 2022-10-29), with the sha256
in SHA256; any other file is refused. Its columns are `chrom chromStart chromEnd name gieStain`, starts 0-based.

The output is in the form of `cytoband_hg19.tsv`: columns `chrom start end arm band`, chrom without `chr`, 1-22 then X
and Y (hg19 has no mitochondrion, so chrM and the unplaced contigs are left out), arm and band split from `name`, a
start of 1 for a chromosome's first band and otherwise the previous band's end, so neighbours share their boundary base.
"""
import gzip
import hashlib
import sys
from pathlib import Path

SHA256 = "e514e48b0a12a516fd5231b44241a20a282f290bdd6131cadcddc6276ee26082"
CHROMOSOMES = [str(n) for n in range(1, 23)] + ["X", "Y"]


def build(src, dst):
    data = Path(src).read_bytes()
    if hashlib.sha256(data).hexdigest() != SHA256:
        sys.exit("%s is not the expected UCSC hg38 cytoBand.txt.gz (sha256 differs)" % src)
    rows = []
    for line in gzip.decompress(data).decode("ascii").splitlines():
        chrom, start, end, name = line.split("\t")[:4]
        chrom = chrom.removeprefix("chr")
        if chrom in CHROMOSOMES:
            rows.append((CHROMOSOMES.index(chrom), max(1, int(start)), int(end), name[0], name[1:]))
    with open(dst, "w", newline="\n") as out:
        out.write("chrom\tstart\tend\tarm\tband\n")
        for index, start, end, arm, band in sorted(rows):
            out.write("%s\t%d\t%d\t%s\t%s\n" % (CHROMOSOMES[index], start, end, arm, band))


if __name__ == "__main__":
    build(*sys.argv[1:3])
