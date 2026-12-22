"""
Describe a breakpoint in one transcript: site text, intron number and intron frame.

Auto mode (`FindTranscript.FindATranscript`) and the `-c` list mode (`FindTranscript.FindAllTranscripts`)
both use `describe_site`, so the two modes cannot drift apart again (D1, D8).
"""
from typing import NamedTuple

import pandas as pd

import helper as hp


class SiteAnnotation(NamedTuple):
    gene: str
    transcript: str
    desc: str
    zone: int
    strand: str
    intronnum: int | None
    intronframe: int | None
    row: int  # the transcript's label in the reference table, so later steps read the row the site was described on


def describe_site(coord: pd.Series, tx: pd.Series) -> SiteAnnotation:
    """Describe one breakpoint in one transcript.

    `coord` is the transcript's row of the table `AnnotateEachBreakpoint` builds: `c` zone (1 exon, 2 intron,
    3 3'-UTR, 4 5'-UTR, 5 promoter), `d` distance, `e` exon, `d1`/`d2` distances to the flanking exons
    `e1`/`e2`, `f` intron frame from `exonFrames`, `j` true for an RNA junction (zone 2 at an exon edge, text
    `Junction of ...`). `tx` is the transcript's reference row. Only an intron (zone 2) has an intron number
    (along the transcript, as the exon numbers) and frame.
    """
    zone = int(coord['c'])
    gene = tx['name2']
    strand = tx['strand']
    of_gene = f"{gene}({strand})"
    intronnum = intronframe = None
    if zone == 1:
        desc = f"Exon {_exon_number(coord['e'], tx)} of {of_gene}"
    elif zone == 2:
        d1, d2 = int(coord['d1']), int(coord['d2'])
        e1, e2 = _exon_number(coord['e1'], tx), _exon_number(coord['e2'], tx)
        # The nearer flanking exon names the site; on a - transcript the genomic order is reversed.
        if d1 < d2:
            dist, side, exon = d1, 'after' if strand == '+' else 'before', e1
        else:
            dist, side, exon = d2, 'before' if strand == '+' else 'after', e2
        if coord['j']:
            desc = f"Junction of {of_gene}: {side} exon {exon}"
        else:
            desc = f"Intron of {of_gene}:{hp.bp2str(dist, 2)} {side} exon {exon}"
        # Intron k lies between exons k and k + 1 along the transcript; e1 is the higher of the two on - (D18). An
        # RNA junction's number is that of the intron it faces.
        intronnum = min(e1, e2)
        intronframe = int(coord['f'])
    elif zone == 3:
        desc = f"3'-UTR of {of_gene}:{hp.bp2str(int(coord['d']), 2)} after coding stop"
    elif zone == 4:
        desc = f"5'-UTR of {of_gene}:{hp.bp2str(int(coord['d']), 2)} before coding start"
    elif zone == 5:
        desc = f"Promoter of {of_gene}:{hp.bp2str(int(coord['d']), 2)} from tx start"
    else:
        desc = 'Unexpected Error'
    return SiteAnnotation(gene, tx['#name'], desc, zone, strand, intronnum, intronframe, tx.name)


def _exon_number(k, tx):
    """Exon number along the transcript. `k` counts from 1 in genomic order, which a - transcript reverses."""
    k = int(k)
    return int(tx['exonCount']) - k + 1 if tx['strand'] == '-' else k
