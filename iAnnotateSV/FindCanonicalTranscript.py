'''
Created on  Mar 4, 2015

@author: Ronak H Shah
'''
from operator import itemgetter
import logging
import helper as hp
logger = logging.getLogger(__name__)


def ListedIndex(transcriptList, transcript, zoneList):
    '''Index of the candidate that is this listed transcript (version ignored on both sides, exact otherwise), or
    None. Where several rows share the name (a multicopy gene), the lowest zone, then the first: the copy whose body
    holds the breakpoint, not a neighbouring copy whose promoter does (D17).'''
    wanted = hp.StripVersion(transcript)
    matches = [i for i, t in enumerate(transcriptList) if hp.StripVersion(t) == wanted]
    return min(matches, key=lambda i: zoneList[i], default=None)


'''
Get the mininmumIndex for a list and return the variables that match canonical transcript
Preference:# zone: 1=exon, 2=intron, 3=3'-UTR, 4=5'-UTR, 5=promoter
bkpTx = (gene, transcript) is the transcript listed for this breakpoint: the candidate with that transcript wins; if
none matches, a warning names it and the gene rule applies. The gene rule (D17) takes the first gene that ctDict lists
among the candidates with an exon, intron or UTR hit (zone 1-4), in table order; only when no candidate has such a hit
does it look at the promoter (zone 5) candidates. A listed gene whose only hit is a promoter is never chosen over a
body hit, but within the chosen gene the one transcript ctDict lists wins over every other candidate, even where its
hit is its promoter. Else (no listed gene, several listed transcripts, or the listed one not a candidate) the lowest
zone wins. A transcript name on several rows matches the lowest-zone row (ListedIndex), and every match ignores a
trailing .N version on both sides (D7).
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
            minIndex = ListedIndex(transcriptList, bkpTx[1], zoneList)
            if minIndex is None:
                logger.warning("iAnnotateSV::FindCanonicalTranscript: The given transcript %s does not cover the coordinates; using the gene rule.", bkpTx[1])
        if minIndex is None:
            # The gene rule (D17): genes in the order of their body hits (zone 1-4), so a gene that comes first only
            # through a promoter row (zone 5) does not jump ahead; promoter rows count only when there is no body hit.
            hits = [g for g, z in zip(geneList, zoneList) if z < 5] or geneList
            cts = next((ctDict[g] for g in hits if g in ctDict), None)
            if(cts):
                if(len(cts) > 1 ):
                    minIndex = min(enumerate(zoneList), key=itemgetter(1))[0]
                else:
                    minIndex = ListedIndex(transcriptList, cts[0], zoneList)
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