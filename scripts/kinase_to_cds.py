"""Convert the MSK profile's hg19 genomic kinase-domain ranges to c. numbers on the hg19 transcript model.

    python scripts/kinase_to_cds.py

Reads, under `iAnnotateSV/data/`, `profiles/msk/kinase_domains_hg19_genomic.tsv` (`Chr Start End Refseq_transcriptID
HUGO`, Start > End on minus-strand genes) and the full `references/hg19.sv.table.txt` (through `helper.DataPath`, so
an LFS pointer is refused), and writes `profiles/msk/kinase_domains_cds.tsv` (`gene transcript cds_from cds_to`,
cds_from <= cds_to): one row per range, its two genomic ends as coding c. numbers on its transcript, the transcript
matched without its version on both sides. At run time `SiteFacts.genomic_from_cds` maps the numbers onto the build
in use (spec S5).

A range whose transcript the table lacks on its chromosome, or with an end that is not a coding base (`c.N`), is
skipped and printed with the reason; `iAnnotateSV/data/README.md` lists the skipped ranges.
"""
import re
import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO / "iAnnotateSV"))
import helper as hp  # noqa: E402
import SiteFacts as sf  # noqa: E402

MSK = REPO / "iAnnotateSV" / "data" / "profiles" / "msk"
CODING = re.compile(r"c\.(\d+)$")


def convert(ranges, table):
    """(rows `gene transcript cds_from cds_to`, skipped ranges as (gene, transcript, reason)) for the genomic
    `ranges` on the 1-based reference `table`."""
    ids = table["#name"].map(hp.StripVersion)
    chroms = table["chrom"].str.removeprefix("chr")
    rows, skipped = [], []
    for r in ranges.itertuples(index=False):
        match = table[(ids == hp.StripVersion(r.Refseq_transcriptID)) & (chroms == str(r.Chr))]
        if match.empty:
            skipped.append((r.HUGO, r.Refseq_transcriptID, "transcript not in the table on chromosome %s" % r.Chr))
            continue
        cdna = [sf.cds_position(match.iloc[0], end) for end in (r.Start, r.End)]
        numbers = [CODING.match(c or "") for c in cdna]
        if not all(numbers):
            skipped.append((r.HUGO, r.Refseq_transcriptID, "an end is not a coding base: %s %s, %s %s"
                            % (r.Start, cdna[0], r.End, cdna[1])))
            continue
        rows.append((r.HUGO, r.Refseq_transcriptID, *sorted(int(m.group(1)) for m in numbers)))
    return rows, skipped


def main():
    ranges = pd.read_csv(MSK / "kinase_domains_hg19_genomic.tsv", sep="\t", dtype={"Chr": str})
    table = hp.ToOneBased(hp.ReadFile(hp.DataPath("references/hg19.sv.table.txt")))
    rows, skipped = convert(ranges, table)
    pd.DataFrame(rows, columns=["gene", "transcript", "cds_from", "cds_to"]).to_csv(
        MSK / "kinase_domains_cds.tsv", sep="\t", index=False)
    print("%d of %d ranges converted, %d skipped" % (len(rows), len(ranges), len(skipped)))
    for gene, transcript, reason in skipped:
        print("skipped %s %s: %s" % (gene, transcript, reason))


if __name__ == "__main__":
    main()
