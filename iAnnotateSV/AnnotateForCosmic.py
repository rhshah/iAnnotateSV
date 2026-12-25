'''
Created on 12/23/2015
@Ronak Shah

'''
import pandas as pd
import logging
logger = logging.getLogger(__name__)
# Gives elements at particular index in list
getVar = lambda searchList, ind: [searchList[i] for i in ind]
def ReadCosmicCensusFile(filename):
    # Gene (the first field) to its (line number, fields), in file order
    census = {}
    with open(filename, 'r') as filecontent:
        filecontent.readline()
        for number, line in enumerate(filecontent):
            data = line.rstrip('\n').split('\t')
            census.setdefault(data[0], []).append((number, data))
    return census

def AnnotateFromCosmicCensusFile (census, verbose, count, sv):
    if(verbose):
        logger.info("iAnnotateSV::AnnotateForCosmic: Checking Entry %d in Cosmic", count)
    # Initialize List to store COSMIC annotations
    list_ccData = []
    sv_gene1 = str(sv.loc['gene1'])
    sv_gene2 = str(sv.loc['gene2'])

    hits = [(number, "site1:", data) for number, data in census.get(sv_gene1, [])]
    hits += [(number, "site2:", data) for number, data in census.get(sv_gene2, [])]
    # File order; a line that matches both genes gives its site1 entry first
    for _, site, data in sorted(hits, key=lambda hit: hit[:2]):
        slicedData = getVar(data,[4,7,9,12,13])
        slicedProcessedData = []
        for sData in slicedData:
            if(sData):
                sData = site + sData
                slicedProcessedData.append(sData)
            else:
                slicedProcessedData.append(" ")
        joinedData = '\t'.join(slicedProcessedData)
        list_ccData.append(joinedData)
    return list_ccData

def ReadCosmicFusionCountsFile(filename):
    """Return each Gene1-Gene2 and Gene2-Gene1 string mapped to the (row number, Counts) of the first row that forms it.

    A file without a Gene1, Gene2 or Counts column stops the run, where 1.6.0 failed for a missing Gene1 or Gene2 only
    when an SV was looked up, and for a missing Counts only when an SV hit a row. A header-only file with the three
    columns gives an empty result, so every SV gets None, where 1.6.0 raised UnboundLocalError.
    """
    countDF = pd.read_csv(filename, sep='\t', header=0, keep_default_na='True')
    missing = [column for column in ("Gene1", "Gene2", "Counts") if column not in countDF.columns]
    if missing:
        raise SystemExit("iAnnotateSV: COSMIC fusion counts file has no %s column: %s" % (", ".join(missing), filename))
    counts = {}
    for number, (_, row) in enumerate(countDF.iterrows()):
        gene1 = str(row.loc["Gene1"])
        gene2 = str(row.loc["Gene2"])
        hit = (number, row.loc['Counts'])
        counts.setdefault(gene1 + "-" + gene2, hit)
        counts.setdefault(gene2 + "-" + gene1, hit)
    return counts

def AnnotateFromCosmicFusionCountsFile (counts, verbose, count, sv):
    if(verbose):
        logger.info("iAnnotateSV::AnnotateForCosmic: Checking Entry %d in Cosmic Counts data", count)
    sv_gene1 = str(sv.loc['gene1'])
    sv_gene2 = str(sv.loc['gene2'])
    combos = (sv_gene1 + "-" + sv_gene2, sv_gene2 + "-" + sv_gene1)

    hits = [counts[combo] for combo in combos if combo in counts]
    if not hits:
        return None
    return int(min(hits, key=lambda hit: hit[0])[1])
