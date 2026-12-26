'''
Created on 01/09/2018
@Ronak Shah

'''
import os
import sys
import pandas as pd
import logging
import re
from typing import NamedTuple
import numpy as np
import helper as hp
from IntervalIndex import IntervalIndex, as_int64
logger = logging.getLogger(__name__)


class KinaseLookup(NamedTuple):
    """What each breakpoint's lookup needs from the transcript and UniProt tables, built once per run."""

    names: dict[str, list[int]]  # transcript name (version stripped) -> its row labels, in table order
    domains: IntervalIndex  # UniProt rows by chromosome and interval
    isDomain: np.ndarray  # per UniProt row: whether annotationType is 'domain'


def kinaseLookup(refDF, upDF):
    """Build the KinaseLookup of a transcript table (names already stripped) and a UniProt table, both indexed 0..n-1."""
    names = {}
    for label, name in zip(refDF.index.tolist(), refDF['name'].tolist()):
        names.setdefault(name, []).append(label)
    return KinaseLookup(names, IntervalIndex.from_table(upDF, '#chrom', 'chromStart', 'chromEnd'),
                        (upDF['annotationType'] == 'domain').to_numpy())


def checkDomainTable(upDF, upPath):
    """Stop with SystemExit naming `upPath` when the UniProt table lacks a column the lookup reads, has a start or end
    that is not a whole number in int64's range (an empty cell is allowed), or has a row whose chromStart is greater
    than its chromEnd.

    This stops at the start of the run, where 1.6.0 completed a run whose lookups never reached the bad column,
    compared a fractional or out-of-range coordinate as it was, and counted an inverted row for a transcript when
    txStart <= chromStart and chromEnd <= txEnd, even one that starts past txEnd, which the index would miss.
    """
    missing = [column for column in ("#chrom", "chromStart", "chromEnd", "annotationType") if column not in upDF.columns]
    if missing:
        raise SystemExit("iAnnotateSV: UniProt domain file has no %s column: %s" % (", ".join(missing), upPath))
    whole = {}  # column -> (whether each cell is given, its int64 value or 0)
    for column in ("chromStart", "chromEnd"):
        given = upDF[column].notna().to_numpy()
        values = np.zeros(len(upDF), dtype=np.int64)
        try:  # a cell that is not a number becomes NaN, which as_int64 refuses
            values[given] = as_int64(pd.to_numeric(upDF[column][given], errors="coerce"))
        except ValueError:
            raise SystemExit("iAnnotateSV: UniProt domain file has a %s that is not a whole number in int64's range: %s"
                             % (column, upPath)) from None
        whole[column] = (given, values)
    (startGiven, starts), (endGiven, ends) = whole["chromStart"], whole["chromEnd"]
    if (startGiven & endGiven & (starts > ends)).any():
        raise SystemExit("iAnnotateSV: UniProt domain file has a row whose chromStart is greater than its chromEnd: %s"
                         % upPath)


def run(svDFA, refPath, ctPath, allctPath, upPath, verbose, bkpMode=False):
    svDF = svDFA.copy()
    svDF.insert(loc=9, column='kinase_domain1', value=None)
    svDF.insert(loc=13, column='kinase_domain2', value=None)
    # No UniProt file (none for this build, or --no-external): both columns stay empty
    if not (upPath and os.path.isfile(upPath)):
        return(svDF)
    upDF = hp.ReadFile(upPath)
    checkDomainTable(upDF, upPath)
    if bkpMode:
        ctDF = pd.DataFrame()  # a breakpoint file is not a gene list; each row's own transcript is used
    elif(os.path.isfile(ctPath)):
        ctDF = hp.ReadFile(ctPath)
    else:
        if(verbose):
            logger.warning(
                "iAnnotateSV::AnnotationForKinaseDomain: Location of assay specific canonical transcript file is incorrect!!!")
        ctDF = pd.DataFrame()
    if(os.path.isfile(allctPath)):
        allctDF = hp.ReadFile(allctPath)
    else:
        if(verbose):
            logger.critical(
                "iAnnotateSV::AnnotationForKinaseDomain: Location of all canonical transcript file is incorrect!!!")
        sys.exit(1)
    if(os.path.isfile(refPath)):
        refDF = hp.ReadFile(refPath)
        refDF.columns = refDF.columns.str.replace('#', '')
        # getKinaseInfo strips the chosen transcript too, so a listed NM_004333.4 finds NM_004333 (D7)
        refDF['name'] = refDF['name'].map(hp.StripVersion)
    else:
        if(verbose):
            logger.critical(
                "iAnnotateSV::AnnotationForKinaseDomain: Location of reference based annotation file is incorrect!!!")
        sys.exit(1)
    lookup = kinaseLookup(refDF, upDF)
    for count, row in svDFA.iterrows():
        # print row
        if(verbose):
            logger.info(
                "iAnnotateSV::AnnotateForKinaseDomain: Checking Entry %d in Uniprot data", count)
        chr1 = str(row.loc['chr1'])
        chr2 = str(row.loc['chr2'])
        if(chr1.startswith('chr')):
            chr1 = chr1
        else:
            chr1 = "chr" + chr1
        if(chr2.startswith('chr')):
            chr2 = chr2
        else:
            chr2 = "chr" + chr2
        pos1 = int(row.loc['pos1'])
        pos2 = int(row.loc['pos2'])
        gene1 = str(row.loc['gene1'])
        gene2 = str(row.loc['gene2'])

        transcript1 = chosenTranscript(gene1, row.loc['transcript1'], ctDF, allctDF, bkpMode)
        transcript2 = chosenTranscript(gene2, row.loc['transcript2'], ctDF, allctDF, bkpMode)
        fusion = str(row.loc['fusion'])

        kanno1 = None
        kanno2 = None

        if(fusion != "-"):
            # First Gene +, Second Gene -
            fusionevent = re.search(r'\{(.*)\}', fusion)
            if(fusionevent):
                eventType = fusionevent.group(1)
                if(":" in eventType):
                    # print fusion, fusionevent, eventType
                    (egene1, egene2) = (str(eventType)).split(":")

                    if(transcript1):
                        kanno1 = getKinaseInfo(
                            chr1, pos1, gene1, egene1, egene2, transcript1, refDF, upDF, lookup)
                    else:
                        kanno1 = None

                    if(transcript2):
                        kanno2 = getKinaseInfo(
                            chr2, pos2, gene2, egene1, egene2, transcript2, refDF, upDF, lookup)
                    else:
                        kanno2 = None
                else:
                    kanno1 = None
                    kanno2 = None
            else:
                kanno1 = None
                kanno2 = None
            svDF.loc[count, 'kinase_domain1'] = kanno1
            svDF.loc[count, 'kinase_domain2'] = kanno2

    return(svDF)


def chosenTranscript(gene, rowTranscript, ctDF, allctDF, bkpMode):
    '''Gene mode: the -c list, then the all-canonical list. Breakpoint mode: the transcript processSV chose for the row.'''
    if bkpMode:
        return(None if pd.isna(rowTranscript) or str(rowTranscript) in ('', '-') else str(rowTranscript))
    for df in (ctDF, allctDF):
        try:
            return(df.Transcripts[df.Gene[df.Gene == gene].index.tolist()[0]])
        except IndexError:
            pass
    return(None)


def processData(chrom, transcript, refDF, upDF, lookup):
    """The UniProt domain rows inside a transcript, as `(rows, max_len, min_len)`; three Nones without a transcript row.

    A name with several rows takes the first on `chrom`; a name with one row takes it whatever its chromosome. A
    UniProt row counts when it starts and ends inside txStart-txEnd.
    """
    labels = lookup.names.get(transcript, [])
    if len(labels) > 1:
        labels = [i for i in labels if refDF['chrom'].iat[i] == chrom]
    if not labels:
        return (None, None, None)
    refTxSt = int(refDF.iloc[labels[0]]['txStart'])
    refTxEn = int(refDF.iloc[labels[0]]['txEnd'])
    up_recordIndex = [i for i in lookup.domains.within(chrom, refTxSt, refTxEn).tolist() if lookup.isDomain[i]]
    allMaxVal = []
    allMinVal = []
    for _, val in enumerate(up_recordIndex):
        chromStart = upDF.iloc[val]['chromStart']
        chromEnd = upDF.iloc[val]['chromEnd']
        maxVal = max(refTxEn, chromEnd)
        allMaxVal.append(maxVal)
        minVal = min(refTxSt, chromStart)
        allMinVal.append(minVal)
    if (allMaxVal):
        max_len = max(allMaxVal)
    else:
        max_len = refTxEn
    if (allMinVal):
        min_len = max(allMinVal)
    else:
        min_len = refTxSt
    return (up_recordIndex, max_len, min_len)


def getKinaseInfo(chrom, pos, gene, egene1, egene2, transcript, refDF, upDF, lookup):
    """The kinase-domain text of one breakpoint of a fusion `egene1`:`egene2`, or None when there is nothing to say.

    The domains are those `processData` finds; the strand is that of the name's first row in the transcript table.
    """
    transcript = hp.StripVersion(transcript)  # run stripped refDF's names the same way (D7)
    (domainIdx, _, _) = processData(chrom, transcript, refDF, upDF, lookup)
    if(domainIdx is None):
        return None
    strand = refDF.strand[lookup.names[transcript][0]]
    if(strand == "+"):
        if(egene1 == gene):
            # print "Here1"
            # See if Kinase occurs after the breakpoint or within the breakpoint
            for _, val in enumerate(domainIdx):
                chromStart = upDF.iloc[val]['chromStart']
                chromEnd = upDF.iloc[val]['chromEnd']
                fname = upDF.iloc[val]['name']
                if("Protein kinase" in fname):
                    if (pos > chromEnd):
                        kanno = "Kinase Domain Included"
                    else:
                        if(chromStart <= pos):
                            if(pos <= chromEnd):
                                kanno = "Partial Kinase Domain Included"
                            else:
                                kanno = "Kinase Domain Not Included"
                        else:
                            if(chromEnd <= pos):
                                if(pos <= chromStart):
                                    kanno = "Partial Kinase Domain Included"
                                else:
                                    kanno = "Kinase Domain Not Included"
                            else:
                                kanno = "Kinase Domain Not Included"
                    # print gene, pos, chromStart, chromEnd, transcript, strand, kanno
                    return(kanno)

        if(egene2 == gene):
            # print "Here2"
            # See if Kinase occurs after the breakpoint or within the breakpoint
            for _, val in enumerate(domainIdx):
                chromStart = upDF.iloc[val]['chromStart']
                chromEnd = upDF.iloc[val]['chromEnd']
                fname = upDF.iloc[val]['name']
                if("Protein kinase" in fname):
                    if(pos < chromStart):
                        kanno = "Kinase Domain Included"
                    else:
                        if(chromStart <= pos):
                            if(pos <= chromEnd):
                                kanno = "Partial Kinase Domain Included"
                            else:
                                kanno = "Kinase Domain Not Included"
                        else:
                            if(chromEnd <= pos):
                                if(pos <= chromStart):
                                    kanno = "Partial Kinase Domain Included"
                                else:
                                    kanno = "Kinase Domain Not Included"
                            else:
                                kanno = "Kinase Domain Not Included"
                    # print gene, pos, chromStart, chromEnd, transcript, strand, kanno
                    return(kanno)
    else:
        if(egene1 == gene):
            # print "Here3"
            # See if Kinase occurs after the breakpoint or within the breakpoint
            for _, val in enumerate(domainIdx):
                chromStart = upDF.iloc[val]['chromStart']
                chromEnd = upDF.iloc[val]['chromEnd']
                fname = upDF.iloc[val]['name']
                if ("Protein kinase" in fname):
                    if(pos < chromStart):
                        kanno = "Kinase Domain Included"
                    else:
                        if(chromStart <= pos):
                            if(pos <= chromEnd):
                                kanno = "Partial Kinase Domain Included"
                            else:
                                kanno = "Kinase Domain Not Included"
                        else:
                            if(chromEnd <= pos):
                                if(pos <= chromStart):
                                    kanno = "Partial Kinase Domain Included"
                                else:
                                    kanno = "Kinase Domain Not Included"
                            else:
                                kanno = "Kinase Domain Not Included"
                    # print gene, pos, chromStart, chromEnd, transcript, strand, kanno
                    return(kanno)

        if(egene2 == gene):
            # print "Here4"
            # See if Kinase occurs after the breakpoint or within the breakpoint
            for _, val in enumerate(domainIdx):
                chromStart = upDF.iloc[val]['chromStart']
                chromEnd = upDF.iloc[val]['chromEnd']
                fname = upDF.iloc[val]['name']
                if("Protein kinase" in fname):
                    if(pos > chromEnd):
                        kanno = "Kinase Domain Included"
                    else:
                        if(chromStart <= pos):
                            if(pos <= chromEnd):
                                kanno = "Partial Kinase Domain Included"
                            else:
                                kanno = "Kinase Domain Not Included"
                        else:
                            if(chromEnd <= pos):
                                if(pos <= chromStart):
                                    kanno = "Partial Kinase Domain Included"
                                else:
                                    kanno = "Kinase Domain Not Included"
                            else:
                                kanno = "Kinase Domain Not Included"
                    # print gene, pos, chromStart, chromEnd, transcript, strand, kanno
                    return(kanno)
