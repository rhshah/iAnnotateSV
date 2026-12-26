"""Write a made-up SV table of any size, sampled from a reference table, to time the annotation with.

    python scripts/make_benchmark_svs.py --n N --seed S --build hg19 -o OUT [--ref PATH]

Each breakpoint is exonic (coding), intronic, UTR or intergenic (outside every transcript and its promoter); some
pairs join two chromosomes (translocations), the rest stay on one. The same arguments give the same bytes.
"""
import argparse
import random
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "iAnnotateSV"))
import helper as hp  # noqa: E402

CHROMS = ["chr%s" % name for name in [*range(1, 23), "X", "Y"]]
KINDS = ("exonic", "intronic", "utr", "intergenic")
PROMOTER = 3000  # the CLI's default -d: an intergenic position stays this far from every transcript
TRANSLOCATED = 0.25  # share of pairs on two chromosomes


def commas(text):
    return [int(value) for value in str(text).rstrip(",").split(",")]


def read_regions(ref_path):
    """(chromosome of each transcript, chromosome -> kind -> list of 1-based closed intervals)."""
    table = hp.ToOneBased(hp.ReadFile(ref_path))
    table = table[table["chrom"].isin(CHROMS)]
    regions = defaultdict(lambda: {kind: [] for kind in KINDS})
    spans = defaultdict(list)
    for row in table.itertuples(index=False):
        of_chrom = regions[row.chrom]
        spans[row.chrom].append((row.txStart, row.txEnd))
        exons = list(zip(commas(row.exonStarts), commas(row.exonEnds)))
        of_chrom["intronic"].extend((left[1] + 1, right[0] - 1) for left, right in zip(exons, exons[1:])
                                    if right[0] - left[1] > 1)
        if row.cdsStart > row.cdsEnd:  # non-coding: neither coding exons nor UTRs
            continue
        for start, end in exons:
            coding = (max(start, row.cdsStart), min(end, row.cdsEnd))
            if coding[0] <= coding[1]:
                of_chrom["exonic"].append(coding)
            for utr in ((start, min(end, row.cdsStart - 1)), (max(start, row.cdsEnd + 1), end)):
                if utr[0] <= utr[1]:
                    of_chrom["utr"].append(utr)
    for chrom, taken in spans.items():
        reached = 1
        for start, end in sorted(taken):
            if start - PROMOTER > reached:
                regions[chrom]["intergenic"].append((reached, start - PROMOTER - 1))
            reached = max(reached, end + PROMOTER + 1)
    return [chrom for chrom in table["chrom"] if any(regions[chrom].values())], regions


def breakpoint_on(rng, regions, chrom):
    """[chromosome without `chr`, position, read strand] in a region of a random kind."""
    of_chrom = regions[chrom]
    start, end = rng.choice(of_chrom[rng.choice([kind for kind in KINDS if of_chrom[kind]])])
    return [chrom[3:], rng.randint(start, end), rng.randint(0, 1)]


def sv_rows(rng, chroms, regions, count):
    several = len(set(chroms)) > 1  # a translocation needs a second chromosome
    for _ in range(count):
        first = rng.choice(chroms)  # a chromosome is drawn as often as it has transcripts
        second = first
        if several and rng.random() < TRANSLOCATED:
            while second == first:
                second = rng.choice(chroms)
        yield breakpoint_on(rng, regions, first) + breakpoint_on(rng, regions, second)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--n", type=int, required=True, help="number of SVs")
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--build", required=True, choices=("hg18", "hg19", "hg38"))
    parser.add_argument("-o", "--out", required=True)
    parser.add_argument("--ref", help="reference table [the bundled one of --build]")
    args = parser.parse_args(argv)
    chroms, regions = read_regions(args.ref or hp.DataPath("references/%s.sv.table.txt" % args.build))
    with open(args.out, "w", newline="\n") as fout:
        fout.write("chr1\tpos1\tstr1\tchr2\tpos2\tstr2\n")
        for row in sv_rows(random.Random(args.seed), chroms, regions, args.n):
            fout.write("\t".join(map(str, row)) + "\n")


if __name__ == "__main__":
    main()
