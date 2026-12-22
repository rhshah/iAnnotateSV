"""Facts about one breakpoint on one transcript (HGVS c. position, exon and intron number, coding bounds) and the SV
type of a breakpoint pair.

Every `tx` is one row of a reference table already passed through `helper.ToOneBased`, so every interval is 1-based
and closed. Exon, intron and c. numbers follow the transcript: on a `-` transcript they run against genomic order.
Intron k lies between exons k and k+1.
"""

SV_TYPES = {
    "DEL": "DELETION", "DUP": "DUPLICATION", "INV": "INVERSION", "TRA": "TRANSLOCATION", "BND": "TRANSLOCATION",
    "DELETION": "DELETION", "DUPLICATION": "DUPLICATION", "INVERSION": "INVERSION", "TRANSLOCATION": "TRANSLOCATION",
}


def _sign(tx):
    """-1 on a `-` transcript, else 1: a genomic position times the sign grows along the transcript."""
    return -1 if tx["strand"] == "-" else 1


def _exons(tx):
    """(number, low, high, before) for each exon in transcript order: `low`..`high` is the exon on the transcript
    axis (genomic position times `_sign`), `before` the count of exon bases ahead of it."""
    spans = [(int(s), int(e)) for s, e in zip(tx["exonStarts"].split(","), tx["exonEnds"].split(",")) if s and e]
    axis = sorted((s, e) if _sign(tx) > 0 else (-e, -s) for s, e in spans)
    before = 0
    for number, (low, high) in enumerate(axis, 1):
        yield number, low, high, before
        before += high - low + 1


def _locate(tx, position):
    """Where `position` falls on `tx`, or None outside txStart-txEnd. In exon k: (k, None, t, 0), with t the base's
    number along the spliced transcript (1 is its first base). In intron k: (None, k, t, d), with t the nearer
    flanking exon base and d the signed distance from it along the transcript: + after exon k, - before exon k+1,
    + when both are equally near."""
    x = position * _sign(tx)
    previous_high = None
    for number, low, high, before in _exons(tx):
        if low <= x <= high:
            return number, None, before + x - low + 1, 0
        if previous_high is not None and previous_high < x < low:
            after, ahead = x - previous_high, low - x
            if after <= ahead:
                return None, number - 1, before, after
            return None, number - 1, before + 1, -ahead
        previous_high = high
    return None


def _cds_ends(tx):
    """Genomic (first, last) coding base in transcript order, or None for a non-coding transcript."""
    start, end = int(tx["cdsStart"]), int(tx["cdsEnd"])
    if start >= end:
        return None
    return (end, start) if _sign(tx) < 0 else (start, end)


def _cds_span(tx):
    """Transcript numbers t of the first and last coding base, or None for a non-coding transcript."""
    ends = _cds_ends(tx)
    return None if ends is None else tuple(_locate(tx, end)[2] for end in ends)


def cds_position(tx, position):
    """HGVS c. text of one base: `c.N` in a coding exon, `c.N+d` or `c.N-d` in an intron (from the nearer exon, `+`
    when both are equally near), `c.-N` or `c.*N` in a UTR exon, `c.-N+d` or `c.*N-d` style in a UTR intron. None
    outside txStart-txEnd or for a non-coding transcript (cdsStart == cdsEnd in the file)."""
    span, place = _cds_span(tx), _locate(tx, position)
    if span is None or place is None:
        return None
    (first, last), (t, d) = span, place[2:]
    label = "-%d" % (first - t) if t < first else "*%d" % (t - last) if t > last else "%d" % (t - first + 1)
    return "c." + label + ("%+d" % d if d else "")


def genomic(chrom, position):
    """`chr<chrom>:g.<position>`, the genomic form of a breakpoint (`chrom` with or without `chr`)."""
    return "chr%s:g.%d" % (str(chrom).removeprefix("chr"), position)


def breakpoint_cdna(tx, chrom, position):
    """The c. position when it is coding (`c.N`, `c.N+d`, `c.N-d`), else `genomic`: sv_annotator's rule, which keeps
    UTR (`c.-`, `c.*`), non-coding and out-of-transcript positions genomic."""
    cdna = cds_position(tx, position)
    if cdna and not cdna.startswith(("c.-", "c.*")):
        return cdna
    return genomic(chrom, position)


def exon_intron(tx, position):
    """(exon, intron) in transcript order: (k, None) when exon k holds `position`, (None, k) when it lies between
    exons k and k+1, (None, None) outside txStart-txEnd."""
    place = _locate(tx, position)
    return (None, None) if place is None else place[:2]


def coding_bounds(tx):
    """(number of the last exon holding coding bases, in transcript order; lowest coding base; highest coding base),
    the bases genomic and 1-based, so start < end on either strand. This is the transcript's row of sv_annotator's
    refFlat_summary.txt (`last_exon pos1 pos2`). A non-coding transcript raises ValueError."""
    ends = _cds_ends(tx)
    if ends is None:
        raise ValueError("%s is non-coding: it has no coding bounds" % tx["#name"])
    return _locate(tx, ends[1])[0], min(ends), max(ends)


def genomic_from_cds(tx, n):
    """Genomic position of coding base c.N: the inverse of `cds_position` on coding bases. An N outside 1 to the
    coding length, or a non-coding transcript, raises ValueError."""
    span = _cds_span(tx)
    if span is not None and 1 <= n <= span[1] - span[0] + 1:
        t = span[0] + n - 1
        for _, low, high, before in _exons(tx):
            if t <= before + high - low + 1:
                return _sign(tx) * (low + t - before - 1)
    raise ValueError("c.%s is not a coding base of %s" % (n, tx["#name"]))


def sv_type(chr1, str1, chr2, str2, pos1, pos2, given=None):
    """DELETION, DUPLICATION, INVERSION or TRANSLOCATION. A `given` type (DEL DUP INV TRA BND or the full names, any
    case) wins; any other value raises ValueError. Otherwise different chromosomes are a TRANSLOCATION and equal read
    strands (0 = plus, 1 = minus) an INVERSION; with the breakpoints in position order, read strands (0, 1) are a
    DELETION and (1, 0) a DUPLICATION."""
    if given:
        if given.upper() not in SV_TYPES:
            raise ValueError("unknown SV type %r; known: %s" % (given, " ".join(SV_TYPES)))
        return SV_TYPES[given.upper()]
    if str(chr1).removeprefix("chr") != str(chr2).removeprefix("chr"):
        return "TRANSLOCATION"
    if str1 == str2:
        return "INVERSION"
    ordered = (str1, str2) if pos1 <= pos2 else (str2, str1)
    return "DELETION" if ordered == (0, 1) else "DUPLICATION"
