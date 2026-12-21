'''
Created on  Mar 4, 2015

@author: Ronak H Shah
'''
from operator import itemgetter
import logging
import re
logger = logging.getLogger(__name__)


def StripVersion(transcript):
    '''A transcript id without its trailing .N version, so ENST00000318522.14 equals ENST00000318522.'''
    return re.sub(r'\.\d+$', '', str(transcript))


'''
Get the mininmumIndex for a list and return the variables that match canonical transcript
Preference:# zone: 1=exon, 2=intron, 3=3'-UTR, 4=5'-UTR, 5=promoter
bkpTx = (gene, transcript) is the transcript listed for this breakpoint: the first candidate with that transcript
(version ignored on both sides, exact otherwise) wins; if none matches, a warning names it and the gene rule applies.
'''  
def FindCT(geneList,transcriptList,siteList,zoneList,strandList,intronnumList,intronframeList,ctDict,bkpTx=None):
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
            wanted = StripVersion(bkpTx[1])
            matches = [i for i, t in enumerate(transcriptList) if StripVersion(t) == wanted]
            if matches:
                minIndex = matches[0]
            else:
                logger.warning("iAnnotateSV::FindCanonicalTranscript: The given transcript %s does not cover the coordinates; using the gene rule.", bkpTx[1])
        if minIndex is None:
            for gene in geneList:
                if gene in ctDict:
                    cts = ctDict.get(gene)
                    break
            if(cts):
                if(len(cts) > 1 ):
                    minIndex = min(enumerate(zoneList), key=itemgetter(1))[0]
                else:
                    try:
                        minIndex = transcriptList.index(cts[0])
                    except ValueError:
                        logger.warning("iAnnotateSV::FindCanonicalTranscript: The given canonical transcript does not cover the coordinates.")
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
    else:
        gene = geneList
        transcript = transcriptList
        site = siteList
        zone = zoneList
        strand = strandList
        intronnum = intronnumList
        intronframe = intronframeList
    return(gene,transcript,site,zone,strand,intronnum,intronframe)