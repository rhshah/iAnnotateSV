# Python API

The modules of iAnnotateSV in run order, with their functions and classes, read from the source.

> [!NOTE]
>
> The modules are not a library yet, because they import each other by flat names (D11). Roadmap L1 adds `iAnnotateSV.annotate(...)`.

## iAnnotateSV

Created on 25/11/2014.

@author: Ronak H Shah

### WarnIfMissing

```python
WarnIfMissing(path, used)
```

One warning for a default data file this build does not ship; its columns are written empty.

### main

```python
main(command=None)
```

### annotateBreakpoint

```python
annotateBreakpoint(chrom, pos, readStrand, refDF, args, ctDict, bkpTx)
```

### breakpointTranscript

```python
breakpointTranscript(bkpDict, svId)
```

### processSV

```python
processSV(svDF, refDF, args)
```

## helper

Created on 25/11/2014.

@author: Ronak H Shah

### LFS\_POINTER\_START

```python
LFS_POINTER_START = b'version https://git-lfs.github.com/spec/v1'
```

### RefuseLfsPointer

```python
RefuseLfsPointer(path, include)
```

### CheckGivenPaths

```python
CheckGivenPaths(options)
```

### DataPath

```python
DataPath(rel)
```

### ReadFile

```python
ReadFile(infile, dtype=None)
```

### ReadTranscriptFile

```python
ReadTranscriptFile(infile)
```

### StripVersion

```python
StripVersion(transcript)
```

### ReadCanonicalFile

```python
ReadCanonicalFile(path)
```

### ToOneBased

```python
ToOneBased(df)
```

### ExtendPromoterRegion

```python
ExtendPromoterRegion(df, distance)
```

### bp2str

```python
bp2str(b, decimal_places)
```

## AnnotateEachBreakpoint

Created on Dec 29, 2014

@author: Ronak H Shah

### AnnotateEachBreakpoint

```python
AnnotateEachBreakpoint(chromosome, position, strand, df, autoSelect, rnaJunction=False)
```

## FindTranscript

Created on Mar 4, 2015

@author: Ronak H Shah

### FindATranscript

```python
FindATranscript(queryDF, refDF)
```

Describe the breakpoint in one candidate transcript (auto mode, no `-c`): a `SiteAnnotation` 7-tuple.

### FindAllTranscripts

```python
FindAllTranscripts(queryDF, refDF)
```

Describe the breakpoint in every candidate transcript (`-c` mode): seven lists, one entry per candidate, for `FindCanonicalTranscript.FindCT`. A missing intron number or frame is the string "Null".

## SiteDescription

Describe a breakpoint in one transcript: site text, intron number and intron frame.

Auto mode (`FindTranscript.FindATranscript`) and the `-c` list mode (`FindTranscript.FindAllTranscripts`) both use `describe_site`, so the two modes cannot drift apart again (D1, D8).

### SiteAnnotation

Bases: `NamedTuple`

#### gene

```python
gene: str
```

#### transcript

```python
transcript: str
```

#### desc

```python
desc: str
```

#### zone

```python
zone: int
```

#### strand

```python
strand: str
```

#### intronnum

```python
intronnum: int | None
```

#### intronframe

```python
intronframe: int | None
```

### describe\_site

```python
describe_site(coord: pd.Series, tx: pd.Series) -> SiteAnnotation
```

Describe one breakpoint in one transcript.

`coord` is the transcript's row of the table `AnnotateEachBreakpoint` builds: `c` zone (1 exon, 2 intron, 3 3'-UTR, 4 5'-UTR, 5 promoter), `d` distance, `e` exon, `d1`/`d2` distances to the flanking exons `e1`/`e2`, `f` intron frame from `exonFrames`, `j` true for an RNA junction (zone 2 at an exon edge, text `Junction of ...`). `tx` is the transcript's reference row. Only an intron (zone 2) has an intron number and frame.

## FindCanonicalTranscript

Created on Mar 4, 2015

@author: Ronak H Shah

### ListedIndex

```python
ListedIndex(transcriptList, transcript)
```

Index of the first candidate that is this listed transcript (version ignored on both sides, exact otherwise), or None.

### FindCT

```python
FindCT(geneList, transcriptList, siteList, zoneList, strandList, intronnumList, intronframeList, ctDict, bkpTx=None)
```

## PredictFunction

Created on Dec 30, 2014.

@author: Ronak H Shah

### PredictFunctionForSV

```python
PredictFunctionForSV(ann1S, ann2S)
```

## AnnotationForKinaseDomain

Created on 01/09/2018 @Ronak Shah

### run

```python
run(svDFA, refPath, ctPath, allctPath, upPath, verbose, bkpMode=False)
```

### chosenTranscript

```python
chosenTranscript(gene, rowTranscript, ctDF, allctDF, bkpMode)
```

Gene mode: the -c list, then the all-canonical list. Breakpoint mode: the transcript processSV chose for the row.

### processData

```python
processData(chrom, transcript, refDF, upDF)
```

### getKinaseInfo

```python
getKinaseInfo(chrom, pos, gene, egene1, egene2, transcript, refDF, upDF)
```

### getValueOrDefault

```python
getValueOrDefault(value, index, default=None)
```

## AddExternalAnnotations

Created on 12/23/2015.

@Ronak Shah

### main

```python
main(command=None)
```

### ReadSVFile

```python
ReadSVFile(args)
```

## AnnotateForRepeatRegion

Created on 12/23/2015 @Ronak Shah

### ReadRepeatFile

```python
ReadRepeatFile(filename, verbose)
```

### AnnotateRepeatRegion

```python
AnnotateRepeatRegion(verbose, count, sv, rrDict)
```

## AnnotateForDGv

Created on 12/23/2015 @Ronak Shah

### DGV\_COLUMNS

```python
DGV_COLUMNS = ('chromStart', 'chromEnd', 'name', 'varType')
```

### UCSC\_POSITIONS

```python
UCSC_POSITIONS = (1, 2, 3, 9)
```

### DgvColumnPositions

```python
DgvColumnPositions(header)
```

Positions of DGV\_COLUMNS in the header line, or the UCSC positions (with a warning) if one is missing.

### ReadDGvFile

```python
ReadDGvFile(filename, verbose)
```

Return {chromosome without 'chr': \[(chromStart, chromEnd, name, varType), ...\]} in file order.

### AnnotateDGv

```python
AnnotateDGv(verbose, count, sv, dgvDict)
```

## AnnotateForCosmic

Created on 12/23/2015 @Ronak Shah

### AnnotateFromCosmicCensusFile

```python
AnnotateFromCosmicCensusFile(filename, verbose, count, sv)
```

### AnnotateFromCosmicFusionCountsFile

```python
AnnotateFromCosmicFusionCountsFile(filename, verbose, count, sv)
```

## models

### Error

Bases: `Exception`

Base class for other exceptions

### ChrError

Bases: `Error`

Raise when the breakpoint is not in autosome or allosome, where annotation is not possible

### IntergenicError

Bases: `Error`

Raise when a breakpoint in intergenic region cannot be resolved
