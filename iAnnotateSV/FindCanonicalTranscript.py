'''
Created on  Mar 4, 2015

@author: Ronak H Shah
'''
from operator import itemgetter
import logging
import helper as hp
logger = logging.getLogger(__name__)


def ListedIndex(transcriptList, transcript):
    '''Index of the first candidate that is this listed transcript (version ignored on both sides, exact otherwise),
    or None.'''
    wanted = hp.StripVersion(transcript)
    return next((i for i, t in enumerate(transcriptList) if hp.StripVersion(t) == wanted), None)


'''
Get the mininmumIndex for a list and return the variables that match canonical transcript
Preference:# zone: 1=exon, 2=intron, 3=3'-UTR, 4=5'-UTR, 5=promoter
bkpTx = (gene, transcript) is the transcript listed for this breakpoint: the first candidate with that transcript wins;
if none matches, a warning names it and the gene rule applies. The gene rule takes the first candidate gene that ctDict
lists and that has a transcript-body hit (zone 1-4), or, when no candidate has one, the first listed gene (D17), then
the one transcript ctDict lists for that gene the same way, even where that transcript's hit is its promoter, else
the lowest zone. Both matches ignore a trailing .N version on both sides (D7).
rowList holds each candidate's label in the reference table; the pick returns its label last, so later steps read
the row the site was described on even where two rows share a transcript name.
'''  
def FindCT(geneList,transcriptList,siteList,zoneList,strandList,intronnumList,intronframeList,rowList,ctDict,bkpTx=None):
    gene = None
    transcript = None
    site = None
    zone = None
    strand = None
    intronnum = None
    intronframe = None
    chkval = isinstance(geneList,list)
    # print geneList,transcriptList
    if(chkval):
        cts = None
        minIndex = None
        if bkpTx:
            minIndex = ListedIndex(transcriptList, bkpTx[1])
            if minIndex is None:
                logger.warning("iAnnotateSV::FindCanonicalTranscript: The given transcript %s does not cover the coordinates; using the gene rule.", bkpTx[1])
        if minIndex is None:
            # The gene rule (D17): the first listed gene with a transcript-body hit (zone 1-4); a gene whose only hits
            # are promoters (zone 5) counts only when no candidate has a body hit. So another gene's promoter never
            # beats an exon, intron or UTR, and the picks from before D17, when promoters were not candidates, stay.
            body = {g for g, z in zip(geneList, zoneList) if z < 5} or set(geneList)
            cts = next((ctDict[g] for g in geneList if g in ctDict and g in body), None)
            if(cts):
                if(len(cts) > 1 ):
                    minIndex = min(enumerate(zoneList), key=itemgetter(1))[0]
                else:
                    minIndex = ListedIndex(transcriptList, cts[0])
                    if minIndex is None:
                        logger.warning("iAnnotateSV::FindCanonicalTranscript: The given canonical transcript %s does not cover the coordinates; using the lowest zone.", cts[0])
                        minIndex = min(enumerate(zoneList), key=itemgetter(1))[0]
            else:
                minIndex = min(enumerate(zoneList), key=itemgetter(1))[0]
        #print minIndex
        gene = geneList[minIndex]
        transcript = transcriptList[minIndex]
        site = siteList[minIndex] 
        zone = zoneList[minIndex]
        strand = strandList[minIndex]
        intronnum = intronnumList[minIndex] 
        if(intronnum == "Null"):
            intronnum = None
        intronframe = intronframeList[minIndex]  
        if(intronframe == "Null"):
            intronframe = None
        row = rowList[minIndex]
    else:
        gene = geneList
        transcript = transcriptList
        site = siteList
        zone = zoneList
        strand = strandList
        intronnum = intronnumList
        intronframe = intronframeList
        row = rowList
    return(gene,transcript,site,zone,strand,intronnum,intronframe,row)