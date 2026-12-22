"""The columns a run appends after the 1.3.0 ones (`OutputColumns`): the facts of every SV and, with a profile, its
wording. Both are computed on the transcript iAnnotateSV chose for each site (spec section 4, "Three layers"); one
OncoKB call covers the whole run."""
import logging
from typing import NamedTuple

import pandas as pd

import Cytoband
import helper as hp
import MskReport
import OncoKB
import OutputColumns as oc
import SiteFacts as sf

logger = logging.getLogger(__name__)

LIVE = "live"
FALLBACK = "fallback-2019-01"


def run(annDF, sites, refDF, build, profile, token, url, given=None):
    """`annDF` with the `OutputColumns.FACT` columns appended, then `OutputColumns.PROFILE` unless `profile` is None.
    `sites[i]` is the pair of `annotateBreakpoint` results of row `i` of `annDF`; a row with a `-` site (None) gets
    every new column empty. `refDF` is the table the sites were found in (1-based, with `geneStart`/`geneEnd`),
    `build` names the cytoband file and the kinase domains' fallback table, and `token` and `url` go to
    `OncoKB.annotate`. `given` is the SV file's type column (`SV_Type` or `svtype`, indexed as `annDF`), or None; see
    `_given_types`. The profile's kinase domains are placed once (`MskReport.place_kinase_domains`)."""
    bands = Cytoband.load(build)
    kinases = MskReport.place_kinase_domains(refDF, profile, build) if profile is not None else {}
    rows = [i for i, pair in sites.items() if all(pair)]
    types = _given_types(given, rows)
    svs = {i: _Sv(annDF.loc[i], sites[i], refDF, types[i]) for i in rows}
    live = OncoKB.annotate([sv.query for sv in svs.values()], token, url)
    new = pd.DataFrame("", index=annDF.index, columns=oc.FACT + (oc.PROFILE if profile is not None else []))
    for i, sv in svs.items():
        new.loc[i] = sv.columns(bands, kinases, live.get(sv.query), profile)
    return pd.concat([annDF, new], axis=1)


def _given_types(given, rows):
    """{row: the input's SV type for `SiteFacts.sv_type`, or None} for `rows`. `given` (a column of the SV file, or
    None) holds DEL DUP INV TRA BND or the full names, any case; an empty or unknown value gives None, so that SV's
    type is inferred from its read strands, and those values get one warning for the run (never the SVs)."""
    if given is None:
        return dict.fromkeys(rows)
    values = {i: "" if pd.isna(given.loc[i]) else str(given.loc[i]).strip() for i in rows}
    unknown = sorted({v for v in values.values() if v.upper() not in sf.SV_TYPES})
    if unknown:
        count = sum(v in unknown for v in values.values())
        logger.warning("AnnotateFactsAndProfile: the input's %s column gives no known SV type for %d of %d SVs (values: "
                       "%s); their type is inferred from the read strands", given.name, count, len(rows),
                       ", ".join(map(repr, unknown)))
    return {i: v if v.upper() in sf.SV_TYPES else None for i, v in values.items()}


class _Site(NamedTuple):
    """One annotated site: `tx` is the reference row of the transcript iAnnotateSV chose, `zone` its zone there."""

    chrom: str
    pos: int
    gene: str
    tx: pd.Series
    zone: int


def _site(refDF, chrom, pos, ann):
    """The `_Site` of `annotateBreakpoint`'s result `ann` (gene, transcript, site, zone, ...): the row of its
    transcript on `chrom` that covers `pos`, or where no row covers it, the first row of that name on `chrom`: an
    intergenic site (its transcript is the nearest one) or a promoter site (zone 5, which never occurs today)."""
    rows = refDF[(refDF["#name"] == ann[1]) & (refDF["chrom"] == "chr" + hp.StripChr(chrom))]
    covering = rows[(rows["geneStart"] <= pos) & (rows["geneEnd"] >= pos)]
    return _Site(chrom, pos, ann[0], (covering if len(covering) else rows).iloc[0], int(ann[3]))


class _Sv:
    """One SV whose two sites were annotated: its sites, SV type (the input's `given` type, else inferred from the
    read strands) and fusion text, and its OncoKB query `(geneA, geneB, svtype, functional_fusion)`, with the `{A:B}`
    fusion partners as the genes when the fusion text names them, else gene1 and gene2."""

    def __init__(self, row, pair, refDF, given):
        self.sites = [_site(refDF, row["chr%d" % n], int(row["pos%d" % n]), ann) for n, ann in zip((1, 2), pair)]
        # int(): SiteFacts.sv_type compares the strands with 0 and 1, so a string strand gives a wrong type.
        self.svtype = sf.sv_type(row["chr1"], int(row["str1"]), row["chr2"], int(row["str2"]), int(row["pos1"]),
                                 int(row["pos2"]), given)
        self.fusion = row["fusion"]
        genes = MskReport.fusion_partners(self.fusion) or tuple(site.gene for site in self.sites)
        self.query = (*genes, self.svtype, MskReport.functional_fusion(self.fusion))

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
