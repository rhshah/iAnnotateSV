"""Cytobands: load a build's band table and name the band that holds a breakpoint, as sv_annotator does."""
import os

import pandas as pd

import helper as hp

COLUMNS = ["chrom", "start", "end", "arm", "band"]


class MissingCytoBand(Exception):
    """No band, or more than one band, holds the position (sv_annotator raises in both cases)."""


def data_path(build):
    """The band file of `build`, `cytoband/cytoband_<build>.tsv` through `helper.DataPath`; it may not exist."""
    return hp.DataPath("cytoband/cytoband_%s.tsv" % build)


def load(build):
    """The bands of `build` (the file at `data_path(build)`), columns `chrom start end arm band`, chrom without `chr`,
    start and end 1-based closed, except that neighbouring bands share their boundary base (one band's `end` is the
    next one's `start`), so a boundary base lies in two bands and `band` raises for it. A build without the file gives
    an empty frame; the caller warns."""
    path = data_path(build)
    if not os.path.isfile(path):
        return pd.DataFrame(columns=COLUMNS)
    # Band names stay text: read as numbers, 11.20 would become 11.2.
    return pd.read_csv(path, sep="\t", dtype={"chrom": str, "arm": str, "band": str}, keep_default_na=False)


def band(bands, chrom, position):
    """Arm and band (`q34.12`) of the one band of `bands` that holds `position` on `chrom` (with or without `chr`).
    Neighbouring bands share their boundary base, as in sv_annotator's table, so a boundary base, like a position no
    band holds, raises MissingCytoBand."""
    chrom = str(chrom).removeprefix("chr")
    hits = bands[(bands["chrom"] == chrom) & (bands["start"] <= position) & (bands["end"] >= position)]
    if len(hits) != 1:
        raise MissingCytoBand("chr%s:%s lies in %d cytobands, not one" % (chrom, position, len(hits)))
    return hits["arm"].iloc[0] + hits["band"].iloc[0]


def band_or_empty(bands, chrom, position):
    """`band`, or `''` where `band` raises MissingCytoBand."""
    try:
        return band(bands, chrom, position)
    except MissingCytoBand:
        return ""
