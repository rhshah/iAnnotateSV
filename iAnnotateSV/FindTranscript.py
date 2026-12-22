'''
Created on Mar 4, 2015

@author: Ronak H Shah
'''

import pandas as pd
import SiteDescription as sd


def FindATranscript(queryDF, refDF):
    """Describe the breakpoint in one candidate transcript (auto mode, no `-c`): a `SiteAnnotation`.
    `queryDF` has one row per candidate, labelled by its row in `refDF` (a default index, so label = position), with
    the zone `c` and the distance `d` from `AnnotateEachBreakpoint`."""
    # The pick (D16): the lowest zone (1 exon < 2 intron < 3 3'-UTR < 4 5'-UTR < 5 promoter, as FindCT's fallback in
    # -c mode), then the smallest d in that zone (an exon has none), then the first candidate (idxmin keeps the first
    # on ties); the first candidate also when no candidate has a zone. Non-numbers read as missing, so it never raises.
    zone = pd.to_numeric(queryDF['c'], errors='coerce')
    pick = queryDF.index[0]
    if zone.notna().any():
        d = pd.to_numeric(queryDF['d'], errors='coerce')[zone == zone.min()]
        pick = d.idxmin() if d.notna().any() else d.index[0]
    return sd.describe_site(queryDF.loc[pick], refDF.iloc[pick])


def FindAllTranscripts(queryDF, refDF):
    """Describe the breakpoint in every candidate transcript (`-c` mode): eight lists, one entry per candidate (the
    `SiteAnnotation` fields), for `FindCanonicalTranscript.FindCT`. A missing intron number or frame is the string
    "Null"."""
    sites = [sd.describe_site(row, refDF.iloc[count]) for count, row in queryDF.iterrows()]
    return ([s.gene for s in sites], [s.transcript for s in sites], [s.desc for s in sites],
            [s.zone for s in sites], [s.strand for s in sites],
            ["Null" if s.intronnum is None else s.intronnum for s in sites],
            ["Null" if s.intronframe is None else s.intronframe for s in sites], [s.row for s in sites])
