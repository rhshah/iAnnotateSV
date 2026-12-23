"""Merge sv_annotator's canonical transcript list with cv6 into the MSK profile's one list.

    python scripts/build_msk_canonical.py

Reads `profiles/msk/refseq_canonical_transcripts.tsv` and `canonicalInfo/canonical_transcripts_cv6.txt` under
`iAnnotateSV/data/`, and writes next to the first:

- `canonical_transcripts.tsv` (`Gene Transcripts Reported_Transcript IsPanel`): one row per gene, in the source's
  order, `Transcripts` being sv_annotator's versioned `Lookup_Transcript`. The source's stray header row is skipped.
- `canonical_differences.tsv` (`Gene cv6 sv_annotator`): the genes where the unversioned ids differ, and cv6 genes
  the source does not list (empty `sv_annotator`; off the panel). cv6 wins in both, so the existing output columns do
  not change until the open question in the spec, section 6, is decided.

For a gene the source lists more than once, sv_annotator's transcript is its first row. ERG (NM_182918, then
NM_004449, which sv_annotator's notes call non-canonical) therefore differs from cv6's NM_004449. CDKN2A (NM_058195,
then NM_000077) has no cv6 entry and takes NM_058195.
"""
import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO / "iAnnotateSV"))
import helper as hp  # noqa: E402

DATA = REPO / "iAnnotateSV" / "data"
MSK = DATA / "profiles" / "msk"
COLUMNS = ["Gene", "Transcripts", "Reported_Transcript", "IsPanel"]


def merge(source, cv6):
    """(rows of the merged list, rows of the differences) from the source table and cv6 as {gene: transcript}."""
    by_gene = {}
    for row in source.to_dict("records"):
        by_gene.setdefault(row["Gene"], []).append(row)
    merged, differences = [], []
    for gene, rows in by_gene.items():
        wanted = cv6.get(gene)
        first = rows[0]
        ids = (first["Lookup_Transcript"], first["Reported_Transcript"])
        if wanted and hp.StripVersion(ids[0]) != wanted:
            differences.append((gene, wanted, hp.StripVersion(ids[0])))
            match = next((r for r in rows if hp.StripVersion(r["Lookup_Transcript"]) == wanted), None)
            ids = (match["Lookup_Transcript"], match["Reported_Transcript"]) if match else (wanted, wanted)
        merged.append((gene, *ids, first["IsPanel"]))
    for gene in sorted(set(cv6) - set(by_gene)):
        place = next((i for i, row in enumerate(merged) if row[0] > gene), len(merged))
        merged.insert(place, (gene, cv6[gene], cv6[gene], "0"))
        differences.append((gene, cv6[gene], ""))
    return merged, differences


def main():
    source = pd.read_csv(MSK / "refseq_canonical_transcripts.tsv", sep="\t", dtype=str, keep_default_na=False)
    source = source[source["Gene"] != "Gene"]  # a header row repeated inside the source
    # Split on any whitespace: two cv6 rows (the CDKN2A isoforms) are space-separated.
    cv6 = pd.read_csv(DATA / "canonicalInfo" / "canonical_transcripts_cv6.txt", sep=r"\s+", dtype=str)
    merged, differences = merge(source, dict(zip(cv6["Gene"], cv6["Transcripts"])))
    for name, columns, rows in (("canonical_transcripts.tsv", COLUMNS, merged),
                                ("canonical_differences.tsv", ["Gene", "cv6", "sv_annotator"], differences)):
        pd.DataFrame(rows, columns=columns).to_csv(MSK / name, sep="\t", index=False)
    print("%d genes, %d differences" % (len(merged), len(differences)))


if __name__ == "__main__":
    main()
