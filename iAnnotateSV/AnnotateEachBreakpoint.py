'''
Created on Dec 29, 2014

@author: Ronak H Shah
'''
import pandas as pd
import numpy as np
import helper as hp
import re
import FindTranscript as ft
from models import *

def _nearest_transcript(chromRows,position):
    """Nearest transcript of an intergenic breakpoint: (row label, 'before' or 'after', distance in bp).
    'before' is a transcript that starts after the position, 'after' one that ends before it; a tie goes to 'before'."""
    distBefore = (chromRows['txStart'] - position)[chromRows['txStart'] > position]
    distAfter = (position - chromRows['txEnd'])[chromRows['txEnd'] < position]
    if(distAfter.empty or (not distBefore.empty and distBefore.min() <= distAfter.min())):
        return(distBefore.idxmin(),'before',int(distBefore.min()))
    return(distAfter.idxmin(),'after',int(distAfter.min()))

def _edge_intron(position,k,exonStarts,exonEnds):
    """RNA junction rule: the intron next to exon `k` (0-based, genomic order) when `position` is on the exon edge
    facing it, as (intron index, d1, d2), else None. The outer edges of the first and last exon face no intron."""
    if(position == int(exonEnds[k]) and k < len(exonEnds) - 1):
        return(k,0,int(exonStarts[k+1]) - position)
    if(position == int(exonStarts[k]) and k > 0):
        return(k-1,position - int(exonEnds[k-1]),0)
    return None

def Candidates(chromosome, position, txIndex) -> tuple[str, list]:
    """(the chromosome with its 'chr' prefix, the labels of the rows whose span, promoter included, holds the
    position); raises ChrError for a chromosome outside chr1-22, X and Y."""
    if(chromosome.startswith('chr')):
        chromosome = chromosome
    else:
        chromosome = "chr" + chromosome
    if not re.match(r"(chr[1-9]$|chr1[0-9]$|chr2[0-2]$|chr[X|Y]$)", chromosome):
        raise ChrError(":".join([str(chromosome), str(position)]))
    #Find all overlapping transcripts
    return(chromosome, txIndex.containing(chromosome, position).tolist())

def AnnotateEachBreakpoint(chromosome,position,strand,df,txIndex,autoSelect,rnaJunction=False,keep=None):
    """Annotate one breakpoint on the transcripts of `df`; `txIndex` is
    `IntervalIndex.from_table(df, 'chrom', 'geneStart', 'geneEnd')`. `keep`, when not None, is the list of row labels
    to annotate in place of every row that holds the position."""
    #print "Annotating a coordinate:",position
    chromosome, transcriptIndex = Candidates(chromosome, position, txIndex)
    if keep is not None:
        transcriptIndex = keep
    # row: the chosen transcript's label in df (the nearest one for an intergenic site), returned last
    geneName, transcript, desc, zone, strandDirection, intronnum, intronframe, row = (None,)*8
    if(transcriptIndex):
        coordData = pd.DataFrame(index=np.asarray(transcriptIndex),columns=['c', 'd', 'e', 'd1', 'd2', 'e1', 'e2','f'])
        coordData['j'] = False # True for an RNA exon-junction (zone 2 at an exon edge)
        #print coordData.head()
        #print transcriptIndex,coordData.index
        for tindex in (transcriptIndex):
            #Annotate coords with each transcript
            #For coords within a transcript
            c = None # zone: 1=exon, 2=intron, 3=3'-UTR, 4=5'-UTR, 5=promoter
            d,e = (None for i in range(2)) # for exons: which one, and how far
            d1,d2,e1,e2 = (None for i in range(4)) # for introns: between which exons and how far?
            f = None #for introns: how many bases in the partially completed codon?
    
            #print df.iloc[tindex]['#name']
            #in promoter region ? geneStart-geneEnd adds only the upstream flank (helper.ExtendPromoterRegion, D17), so
            #a position outside txStart-txEnd is before txStart on + or after txEnd on -: d is its distance from the TSS
            txStart = df.iloc[tindex]['txStart']
            txEnd = df.iloc[tindex]['txEnd']
            if position < txStart or position > txEnd:
                c = 5
                d = txStart - position if position < txStart else position - txEnd
                apList = [c,d,e,d1,d2,e1,e2,f]
                coordData.loc[tindex,['c', 'd', 'e', 'd1', 'd2', 'e1', 'e2','f']] = apList
                continue

            #in UTR region ?
            if(df.iloc[tindex]['strand'] == '+'):
                if df.iloc[tindex]['cdsStart'] > position:
                    c = 4 
                    d = df.iloc[tindex]['cdsStart'] - position
                    apList = [c,d,e,d1,d2,e1,e2,f]
                    coordData.loc[tindex,['c', 'd', 'e', 'd1', 'd2', 'e1', 'e2','f']] = apList
                    #print "In 5'UTR","c=",c,"d=",d,"e=",e,"e1=",e1,"e2=",e2,"d1=",d1,"d2=",d2,"f=",f
                    continue
                else:
                    c = None
                    d = None
                if position > df.iloc[tindex]['cdsEnd']:
                    c = 3 
                    d = position - df.iloc[tindex]['cdsEnd']
                    apList = [c,d,e,d1,d2,e1,e2,f]
                    coordData.loc[tindex,['c', 'd', 'e', 'd1', 'd2', 'e1', 'e2','f']] = apList
                    #print "In 3'UTR","c=",c,"d=",d,"e=",e,"e1=",e1,"e2=",e2,"d1=",d1,"d2=",d2,"f=",f
                    continue
                else:
                    c = None
                    d = None
            else:
                if df.iloc[tindex]['cdsStart'] > position:
                    c = 3
                    d = (df.iloc[tindex]['cdsStart'] - position)
                    apList = [c,d,e,d1,d2,e1,e2,f]
                    coordData.loc[tindex,['c', 'd', 'e', 'd1', 'd2', 'e1', 'e2','f']] = apList
                    #print "In 3'UTR","c=",c,"d=",d,"e=",e,"e1=",e1,"e2=",e2,"d1=",d1,"d2=",d2,"f=",f
                    continue
                else:
                    c = None
                    d = None
                if position > df.iloc[tindex]['cdsEnd']:
                    c = 4
                    d = position - df.iloc[tindex]['cdsEnd']
                    apList = [c,d,e,d1,d2,e1,e2,f]
                    coordData.loc[tindex,['c', 'd', 'e', 'd1', 'd2', 'e1', 'e2','f']] = apList
                    #print "In 5'UTR","c=",c,"d=",d,"e=",e,"e1=",e1,"e2=",e2,"d1=",d1,"d2=",d2,"f=",f
                    continue
                else:
                    c = None
                    d = None
            #In exonic region
            exonStarts = list(filter(None,df.iloc[tindex]['exonStarts'].split(",")))
            exonEnds = list(filter(None,df.iloc[tindex]['exonEnds'].split(",")))
            in_exon = None
            junction = None
            for k in range(len(exonStarts)):
                if(int(exonStarts[k])<= int(position) and int(exonEnds[k]) >= int(position)):
                    in_exon = k+1
                    if(rnaJunction):
                        junction = _edge_intron(position,k,exonStarts,exonEnds)
                    #print in_exon
                    break
            if(in_exon and junction is None):
                c = 1
                e = in_exon 
                apList = [c,d,e,d1,d2,e1,e2,f]
                coordData.loc[tindex,['c', 'd', 'e', 'd1', 'd2', 'e1', 'e2','f']] = apList
                #print "In Exon","c=",c,"d=",d,"e=",e,"e1=",e1,"e2=",e2,"d1=",d1,"d2=",d2,"f=",f
                continue
            else:
                c = None
                e = None
            #In Intronic Region (or at an exon edge with an intron on that side, RNA junction)
            c = 2
            exonCount = df.iloc[tindex]['exonCount']
            exonFrames = list(filter(None,df.iloc[tindex]['exonFrames'].split(",")))
            intron = junction
            if(intron is None):
                for k in range(exonCount - 1):
                    if(int(exonEnds[k]) < int(position) and int(exonStarts[k+1]) > position ):
                        intron = (k,int(position) - int(exonEnds[k]),int(exonStarts[k+1]) - int(position))
                        break
            if(intron is not None):
                (k,d1,d2) = intron
                f = exonFrames[k+1] if df.iloc[tindex]['strand'] == '+' else exonFrames[k]
                e1 = k+1
                e2 = k+2
                d = (min(d1,d2))
                apList = [c,d,e,d1,d2,e1,e2,f,junction is not None]
                coordData.loc[tindex,['c', 'd', 'e', 'd1', 'd2', 'e1', 'e2','f','j']] = apList
            #print "In Intron","c=",c,"d=",d,"e=",e,"e1=",e1,"e2=",e2,"d1=",d1,"d2=",d2,"f=",f
        if(autoSelect):
            (geneName,transcript,desc,zone,strandDirection,intronnum,intronframe,row) = ft.FindATranscript(coordData, df)
        else:
            (geneName,transcript,desc,zone,strandDirection,intronnum,intronframe,row) = ft.FindAllTranscripts(coordData, df)
    #For Intergenic calls
    else:
        chromRows = txIndex.rows(chromosome).tolist()
        if not chromRows:
            raise IntergenicError(":".join([str(chromosome), str(position)]))
        (nearestIdx,side,dist) = _nearest_transcript(df.loc[chromRows], position)
        geneName = df.loc[nearestIdx,'name2']
        strandDirection = df.loc[nearestIdx,'strand']
        transcript = df.loc[nearestIdx,'#name']
        row = nearestIdx
        zone = 0
        desc = 'IGR: ' + hp.bp2str(dist,2) + ' ' + side + ' ' + str(geneName) + '(' + str(strandDirection) + ')'
    return(geneName,transcript,desc,zone,strandDirection,intronnum,intronframe,row)
