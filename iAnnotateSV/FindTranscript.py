'''
Created on Mar 4, 2015

@author: Ronak H Shah
'''

import pandas as pd
import SiteDescription as sd


def FindATranscript(queryDF, refDF):
    """Describe the breakpoint in one candidate transcript (auto mode, no `-c`): a `SiteAnnotation` 7-tuple."""
    tmpDF = queryDF.copy()
    if(len(queryDF.index) > 1):
        # pandas 2's Series.idxmin rejects axis=1, so this falls back to the first candidate. Kept as is:
        # picking another transcript changes the output, which needs a defect ID.
        try:
            tmpDF['d'] = pd.to_numeric(queryDF['d'], downcast='signed')
            idxMin = int(tmpDF['d'].idxmin(axis=1))
        except ValueError:
            idxMin = queryDF.index.values.tolist()[0]
    else:
        idxMin = queryDF.index.values.tolist()[0]
    return sd.describe_site(queryDF.loc[idxMin], refDF.iloc[idxMin])


def FindAllTranscripts(queryDF, refDF):
    """Describe the breakpoint in every candidate transcript (`-c` mode): seven lists, one entry per candidate,
    for `FindCanonicalTranscript.FindCT`. A missing intron number or frame is the string "Null"."""
    sites = [sd.describe_site(row, refDF.iloc[count]) for count, row in queryDF.iterrows()]
    return ([s.gene for s in sites], [s.transcript for s in sites], [s.desc for s in sites],
            [s.zone for s in sites], [s.strand for s in sites],
            ["Null" if s.intronnum is None else s.intronnum for s in sites],
            ["Null" if s.intronframe is None else s.intronframe for s in sites])
