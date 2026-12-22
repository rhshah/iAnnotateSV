"""The columns a run appends after the 1.3.0 ones (`OutputColumns`): the facts of every SV and, with a profile, its
wording. Both are computed on the transcript iAnnotateSV chose for each site (spec section 4, "Three layers"); one
OncoKB call covers the whole run."""
from typing import NamedTuple

import pandas as pd

import Cytoband
import MskReport
import OncoKB
import OutputColumns as oc
import SiteFacts as sf

LIVE = "live"
FALLBACK = "fallback-2019-01"
FUSION_PREFIXES = ("Protein Fusion", "Transcript Fusion")


def run(annDF, sites, refDF, build, profile, token, url):
    """`annDF` with the `OutputColumns.FACT` columns appended, then `OutputColumns.PROFILE` unless `profile` is None.
    `sites[i]` is the pair of `annotateBreakpoint` results of row `i` of `annDF`; a row with a `-` site (None) gets
    every new column empty. `refDF` is the table the sites were found in (1-based, with `geneStart`/`geneEnd`),
    `build` names the cytoband file, and `token` and `url` go to `OncoKB.annotate`. The profile's kinase domains are
    placed on `refDF` once (`MskReport.place_kinase_domains`)."""
    bands = Cytoband.load(build)
    kinases = MskReport.place_kinase_domains(refDF, profile) if profile is not None else {}
    svs = {i: _Sv(annDF.loc[i], pair, refDF) for i, pair in sites.items() if all(pair)}
    live = OncoKB.annotate([sv.query for sv in svs.values()], token, url)
    new = pd.DataFrame("", index=annDF.index, columns=oc.FACT + (oc.PROFILE if profile is not None else []))
    for i, sv in svs.items():
        new.loc[i] = sv.columns(bands, kinases, live.get(sv.query), profile)
    return pd.concat([annDF, new], axis=1)


class _Site(NamedTuple):
    """One annotated site: `tx` is the reference row of the transcript iAnnotateSV chose, `zone` its zone there."""

    chrom: str
    pos: int
    gene: str
    tx: pd.Series
    zone: int


def _site(refDF, chrom, pos, ann):
    """The `_Site` of `annotateBreakpoint`'s result `ann` (gene, transcript, site, zone, ...): the row of its
    transcript on `chrom` that covers `pos`, or for an intergenic site, whose transcript is the nearest one, the first
    row of that name on `chrom`."""
    rows = refDF[(refDF["#name"] == ann[1]) & (refDF["chrom"] == "chr" + str(chrom).removeprefix("chr"))]
    covering = rows[(rows["geneStart"] <= pos) & (rows["geneEnd"] >= pos)]
    return _Site(chrom, pos, ann[0], (covering if len(covering) else rows).iloc[0], int(ann[3]))


class _Sv:
    """One SV whose two sites were annotated: its sites, SV type (inferred from the read strands) and fusion text, and
    its OncoKB query `(geneA, geneB, svtype, functional_fusion)`, with the `{A:B}` fusion partners as the genes when
    the fusion text names them, else gene1 and gene2."""

    def __init__(self, row, pair, refDF):
        self.sites = [_site(refDF, row["chr%d" % n], int(row["pos%d" % n]), ann) for n, ann in zip((1, 2), pair)]
        # int(): SiteFacts.sv_type compares the strands with 0 and 1, so a string strand gives a wrong type.
        self.svtype = sf.sv_type(row["chr1"], int(row["str1"]), row["chr2"], int(row["str2"]), int(row["pos1"]),
                                 int(row["pos2"]))
        self.fusion = row["fusion"]
        genes = MskReport.fusion_partners(self.fusion) or tuple(site.gene for site in self.sites)
        self.query = (*genes, self.svtype, self.fusion.startswith(FUSION_PREFIXES))

    def columns(self, bands, kinases, result, profile):
        """The row's new cells: the facts, then with `profile` its four columns (`kinases` from
        `MskReport.place_kinase_domains`). `result` is OncoKB's answer for the query, or None (no token, a failed
        lookup, or a query the reply left out); the wording then reads known fusions from the profile's fallback
        list."""
        facts = [self.svtype, *(sf.breakpoint_cdna(s.tx, s.chrom, s.pos) for s in self.sites),
                 *(Cytoband.band_or_empty(bands, s.chrom, s.pos) for s in self.sites)]
        if result is not None:
            facts += [str(result.known_fusion), result.oncogenic, result.highest_level, LIVE]
        else:
            facts += ["", "", "", FALLBACK if profile is not None else ""]
        if profile is None:
            return facts
        known = MskReport.known_fusion(self.fusion, profile, None if result is None else result.known_fusion)
        # An intergenic site has no transcript model (MskReport.make_breakpoint), whatever its nearest transcript.
        bkps = [MskReport.make_breakpoint(s.chrom, s.pos, s.gene, s.tx if s.zone else None, s.zone, bands, profile,
                                          kinases) for s in self.sites]
        return facts + list(MskReport.report(MskReport.Event(self.svtype, *bkps, self.fusion, known), profile))
