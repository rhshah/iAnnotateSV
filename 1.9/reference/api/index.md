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

### promoterLength

```python
promoterLength(text)
```

The -d value as a whole number of bases, 0 or more (D17); anything else stops the run with argparse's usage error, before anything is written.

### main

```python
main(command=None)
```

### pairByStrand

```python
pairByStrand(refDF, txIndex, site1, site2)
```

With --rna (D23): for each side (chrom, pos, readStrand, bkpTx), the table labels its pick may use, or None for no restriction, by the rule in the findings spec's D23 row and docs/concepts/strands.md ("RNA fusions").

### annotateBreakpoint

```python
annotateBreakpoint(chrom, pos, readStrand, refDF, txIndex, args, ctDict, bkpTx, keep)
```

### breakpointTranscript

```python
breakpointTranscript(bkpDict, svId)
```

### geneBodyHolds

```python
geneBodyHolds(refDF, label, pos)
```

### processSV

```python
processSV(svDF, refDF, txIndex, args, profile, resolved)
```

## helper

Created on 25/11/2014.

@author: Ronak H Shah

### LFS\_POINTER\_START

```python
LFS_POINTER_START = b'version https://git-lfs.github.com/spec/v1'
```

### PACKAGE\_DATA

```python
PACKAGE_DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data')
```

Find a bundled data file by its path under the package data folder. IANNOTATESV\_DATA\_DIR, when set and holding the file, wins over the package copy. A Git LFS pointer is refused: annotating with pointer text gives wrong output (D12).

### RefuseLfsPointer

```python
RefuseLfsPointer(path, include)
```

### InPackageData

```python
InPackageData(path)
```

### CheckGivenPaths

```python
CheckGivenPaths(options)
```

### DataPath

```python
DataPath(rel)
```

### ReadManifest

```python
ReadManifest(rel, required)
```

### CheckKeys

```python
CheckKeys(obj, required, path, where='')
```

### CheckFileKeys

```python
CheckFileKeys(obj, files, others, path, where)
```

### ManifestFile

```python
ManifestFile(path, where, rel)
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

### StripChr

```python
StripChr(chrom)
```

### SvName

```python
SvName(chr1, pos1, chr2, pos2)
```

### BreakpointLabels

```python
BreakpointLabels(intervals, sv)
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

## IntervalIndex

A sorted per-chromosome index of a table's intervals, built once per run, so that a lookup does not scan the table.

Intervals are closed on both ends and no coordinate is converted. Every lookup returns row numbers (positions in the table) in ascending order, so callers see hits in table order. Chromosome names are compared as given. A row with a missing start or end (NaN, None) has no interval: no position lookup returns it, but `rows` still lists it. Every other start and end must be a whole number in int64's range, or building the index raises ValueError (`as_int64`).

### IntervalIndex

The rows of a table, grouped by chromosome and sorted by interval start.

#### from\_table

```python
from_table(table, chrom, start, end)
```

Index the columns `chrom`, `start` and `end` of a DataFrame.

Raises `ValueError` when the table's index is not 0..n-1, because a row number would then not be a row label.

#### rows

```python
rows(chrom)
```

Every row on `chrom`, with or without an interval, as a read-only array that the index holds (no copy per call).

#### containing

```python
containing(chrom, pos)
```

Rows on `chrom` with start \<= `pos` \<= end.

#### within

```python
within(chrom, lo, hi)
```

Rows on `chrom` that lie inside `lo`..`hi`: `lo` \<= start and end \<= `hi`.

### as\_int64

```python
as_int64(values)
```

Return `values` as an int64 array, with no copy when they are int64 already.

Raises `ValueError` naming the first value that is not a whole number in int64's range, where a plain cast would wrap a uint64 above 2\*\*63 - 1 to a negative number, turn a float outside the range into a wrong one, cut a fraction, or raise OverflowError for a larger Python int. NaN is not a whole number.

## ResourceIntervals

The repeat and DGV files, read into an IntervalIndex and the label of each row (R82), as text or as `.npz`.

A file's parser returns its values as written, as FromColumns takes them; the `.npz` form stores those values (`WriteNpz`, `NpzColumns`). Everything done to them after that (the 'chr' prefix, the +1 on starts, the index and the labels) is done here, once for both files.

Run as a file, it converts either file, KIND `repeat` or `dgv`, both ways:

```text
python iAnnotateSV/ResourceIntervals.py to-npz KIND IN OUT
python iAnnotateSV/ResourceIntervals.py to-text KIND IN OUT
```

### NPZ\_ARRAYS

```python
NPZ_ARRAYS = ('format', 'chrom_codes', 'chrom_names', 'start_gaps', 'lengths')
```

### NPZ\_FORMAT

```python
NPZ_FORMAT = 1
```

### Labels

Labels by row: label i joins row i's fields with '-'.

Each field is kept as (codes, names), so a label costs a few bytes until a hit asks for its text.

### Coded

```python
Coded(values)
```

`values`, one string per row, as (codes, names): row i holds names\[codes\[i\]\].

### FromColumns

```python
FromColumns(chroms, starts, ends, labels) -> tuple[IntervalIndex, Labels]
```

The index and labels of an interval file from its values as written.

`chroms` and each of `labels` are (codes, names) pairs; chromosome names lose 'chr'. `starts`, 0-based in the file, as in UCSC's tables, get 1 added, so every interval is 1-based closed, like the input positions (D20, D21); ends are the file's values. A start or end outside int64's range, or a start of int64's maximum, which the +1 would wrap, raises ValueError (`as_int64`'s message).

### Read

```python
Read(path: str, read_text, name: str) -> tuple[IntervalIndex, Labels]
```

The index and labels of the interval file at `path`; a missing file gives an empty index.

A path ending in `.npz` is read by NpzColumns; any other path is text, which `read_text(path)` parses into FromColumns' arguments. A number FromColumns refuses stops the run with a message giving `name` and `path`.

### BridgeRepeatPath

```python
BridgeRepeatPath(path: str | None) -> str | None
```

Until 2.0.0 (R8): a path named hg19\_repeatRegion.tsv that does not exist, with hg19\_repeatRegion.npz beside it, becomes that .npz, with one warning naming it; any other path comes back as given.

### WriteNpz

```python
WriteNpz(path, chroms, starts, ends, labels, compress=True) -> None
```

FromColumns' inputs in file row order: `chrom_codes`/`chrom_names`; `start_gaps` (the first start, then each start minus the one before, signed) and `lengths` (end - start); per label field `label{i}_codes`/`label{i}_names`; names as numpy unicode arrays; `format` = 1. The gaps, the lengths and every codes array are each stored in the smallest integer type that holds it. np.savez\_compressed (np.savez when `compress` is False).

### NpzColumns

```python
NpzColumns(path) -> tuple
```

The values WriteNpz stored, as FromColumns takes them. One check: a file that np.load(allow\_pickle=False) cannot read, whose arrays are not exactly WriteNpz's, or whose `format` is not 1 stops the run with a message naming the file.

### main

```python
main() -> None
```

The converter: `to-npz KIND IN OUT` and `to-text KIND IN OUT`.

`to-text` writes the values stored, tab-separated, one line per row: with no header line for `repeat` (R81), and for `dgv` under the header of the slim form (`scripts/slim_dgv.py`).

## AnnotateEachBreakpoint

Created on Dec 29, 2014

@author: Ronak H Shah

### Candidates

```python
Candidates(chromosome, position, txIndex) -> tuple[str, list]
```

(the chromosome with its 'chr' prefix, the labels of the rows whose span, promoter included, holds the position); raises ChrError for a chromosome outside chr1-22, X and Y.

### AnnotateEachBreakpoint

```python
AnnotateEachBreakpoint(chromosome, position, strand, df, txIndex, autoSelect, rnaJunction=False, keep=None)
```

Annotate one breakpoint on the transcripts of `df`; `txIndex` is `IntervalIndex.from_table(df, 'chrom', 'geneStart', 'geneEnd')`. `keep`, when not None, is the list of row labels to annotate in place of every row that holds the position.

## FindTranscript

Created on Mar 4, 2015

@author: Ronak H Shah

### FindATranscript

```python
FindATranscript(queryDF, refDF)
```

Describe the breakpoint in one candidate transcript (auto mode, no `-c`): a `SiteAnnotation`. `queryDF` has one row per candidate, labelled by its row in `refDF` (a default index, so label = position), with the zone `c` and the distance `d` from `AnnotateEachBreakpoint`.

### FindAllTranscripts

```python
FindAllTranscripts(queryDF, refDF)
```

Describe the breakpoint in every candidate transcript (`-c` mode): eight lists, one entry per candidate (the `SiteAnnotation` fields), for `FindCanonicalTranscript.FindCT`. A missing intron number or frame is the string "Null".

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

#### row

```python
row: int
```

### describe\_site

```python
describe_site(coord: pd.Series, tx: pd.Series) -> SiteAnnotation
```

Describe one breakpoint in one transcript.

`coord` is the transcript's row of the table `AnnotateEachBreakpoint` builds: `c` zone (1 exon, 2 intron, 3 3'-UTR, 4 5'-UTR, 5 promoter), `d` distance, `e` exon, `d1`/`d2` distances to the flanking exons `e1`/`e2`, `f` intron frame from `exonFrames`, `j` true for an RNA junction (zone 2 at an exon edge, text `Junction of ...`). `tx` is the transcript's reference row. Only an intron (zone 2) has an intron number (along the transcript, as the exon numbers) and frame.

## FindCanonicalTranscript

Created on Mar 4, 2015

@author: Ronak H Shah

### ListedIndex

```python
ListedIndex(transcriptList, transcript, zoneList)
```

Index of the candidate that is this listed transcript (version ignored on both sides, exact otherwise), or None. Where several rows share the name (a multicopy gene), the lowest zone, then the first: the copy whose body holds the breakpoint, not a neighbouring copy whose promoter does (D17).

### FindCT

```python
FindCT(geneList, transcriptList, siteList, zoneList, strandList, intronnumList, intronframeList, rowList, ctDict, bkpTx=None)
```

## PredictFunction

Created on Dec 30, 2014.

@author: Ronak H Shah

### strandmatch

```python
strandmatch(txstrand: str, readstrand: int) -> bool
```

True when a read strand agrees with its transcript strand: '+' with 0, '-' with 1 (the 5' partner).

### PredictFunctionForSV

```python
PredictFunctionForSV(ann1S, ann2S, isoformBody1=False, isoformBody2=False)
```

## AnnotationForKinaseDomain

Created on 01/09/2018 @Ronak Shah

### KinaseLookup

Bases: `NamedTuple`

What each breakpoint's lookup needs from the transcript and UniProt tables, built once per run.

#### names

```python
names: dict[str, list[int]]
```

#### domains

```python
domains: IntervalIndex
```

#### isDomain

```python
isDomain: np.ndarray
```

### kinaseLookup

```python
kinaseLookup(refDF, upDF)
```

Build the KinaseLookup of a transcript table (names already stripped) and a UniProt table, both indexed 0..n-1.

### checkDomainTable

```python
checkDomainTable(upDF, upPath)
```

Stop with SystemExit naming `upPath` when the UniProt table lacks a column the lookup reads, has a start or end that is not a whole number in int64's range (an empty cell is allowed), or has a row whose chromStart is greater than its chromEnd.

This stops at the start of the run, where 1.6.0 completed a run whose lookups never reached the bad column, compared a fractional or out-of-range coordinate as it was, and counted an inverted row for a transcript when txStart \<= chromStart and chromEnd \<= txEnd, even one that starts past txEnd, which the index would miss.

### run

```python
run(svDFA, refPath, ctDict, fallbackDict, upPath, verbose, bkpMode=False)
```

### chosenTranscript

```python
chosenTranscript(gene, rowTranscript, ctDict, fallbackDict, bkpMode)
```

Gene mode: the first transcript on the gene's row of the transcript list (-c or the profile's), else of the kinase fallback list; the first list that names the gene decides. A row with the gene alone gives None; a row whose transcript cell is empty (the gene, then a tab) gives ''. Breakpoint mode: the transcript processSV chose for the row; None when it is empty or '-'.

### processData

```python
processData(chrom, transcript, refDF, upDF, lookup)
```

The UniProt domain rows inside a transcript, as `(rows, max_len, min_len)`; three Nones without a transcript row.

A name with several rows takes the first on `chrom`; a name with one row takes it whatever its chromosome. A UniProt row counts when it starts and ends inside txStart-txEnd.

### getKinaseInfo

```python
getKinaseInfo(chrom, pos, gene, egene1, egene2, transcript, refDF, upDF, lookup)
```

The kinase-domain text of one breakpoint of a fusion `egene1`:`egene2`, or None when there is nothing to say.

The domains are those `processData` finds; the strand is that of the name's first row in the transcript table.

## AnnotateFactsAndProfile

The columns a run appends after the 1.3.0 ones (`OutputColumns`): the facts of every SV and, with a profile, its wording. Both are computed on the transcript iAnnotateSV chose for each site (spec section 4, "Three layers"); one OncoKB call covers the whole run.

### LIVE

```python
LIVE = 'live'
```

### FALLBACK

```python
FALLBACK = 'fallback-2019-01'
```

### run

```python
run(annDF, sites, refDF, build, profile, token, url, given=None, set_table=None)
```

`annDF` with the `OutputColumns.FACT` columns appended, then `OutputColumns.PROFILE` unless `profile` is None. `sites[i]` is the pair of `annotateBreakpoint` results of row `i` of `annDF`; a row with a `-` site (None) gets every new column empty. `refDF` is the table the sites were found in (1-based, with `geneStart`/`geneEnd`), `build` names the cytoband file, `set_table` (the set's table, relative to the data folder, or None) is the kinase domains' fallback table, and `token` and `url` go to `OncoKB.annotate`. `given` is the SV file's type column (`SV_Type` or `svtype`, indexed as `annDF`), or None; see `_given_types`. The profile's kinase domains are placed once (`MskReport.place_kinase_domains`).

## OutputColumns

The columns a run appends after the 1.3.0 columns of `_functional.txt` and `_Annotated.txt`, in this order (spec section 4, "Output rule"): the facts, always written, then the MSK profile's columns (sv\_annotator's names), written with a profile that has the MSK wording.

### FACT

```python
FACT = ['svtype', 'cdna1', 'cdna2', 'cytoband1', 'cytoband2', 'oncokb_known_fusion', 'oncokb_oncogenic', 'oncokb_highest_level', 'oncokb_source']
```

### PROFILE

```python
PROFILE = ['Note', 'Annotation', 'Position', 'oncokb_sv_type']
```

## SiteFacts

Facts about one breakpoint on one transcript (HGVS c. position, exon and intron number, coding bounds) and the SV type of a breakpoint pair.

Every `tx` is one row of a reference table already passed through `helper.ToOneBased`, so every interval is 1-based and closed. Exon, intron and c. numbers follow the transcript: on a `-` transcript they run against genomic order. Intron k lies between exons k and k+1.

### SV\_TYPES

```python
SV_TYPES = {'DEL': 'DELETION', 'DUP': 'DUPLICATION', 'INV': 'INVERSION', 'TRA': 'TRANSLOCATION', 'BND': 'TRANSLOCATION', 'DELETION': 'DELETION', 'DUPLICATION': 'DUPLICATION', 'INVERSION': 'INVERSION', 'TRANSLOCATION': 'TRANSLOCATION'}
```

### cds\_position

```python
cds_position(tx, position)
```

HGVS c. text of one base: `c.N` in a coding exon, `c.N+d` or `c.N-d` in an intron (from the nearer exon, `+` when both are equally near), `c.-N` or `c.*N` in a UTR exon, `c.-N+d` or `c.*N-d` style in a UTR intron. None outside txStart-txEnd or for a non-coding transcript (cdsStart == cdsEnd in the file).

### genomic

```python
genomic(chrom, position)
```

`chr<chrom>:g.<position>`, the genomic form of a breakpoint (`chrom` with or without `chr`).

### breakpoint\_cdna

```python
breakpoint_cdna(tx, chrom, position)
```

The c. position when it is coding (`c.N`, `c.N+d`, `c.N-d`), else `genomic`: sv\_annotator's rule, which keeps UTR (`c.-`, `c.*`), non-coding and out-of-transcript positions genomic.

### exon\_intron

```python
exon_intron(tx, position)
```

(exon, intron) in transcript order: (k, None) when exon k holds `position`, (None, k) when it lies between exons k and k+1, (None, None) outside txStart-txEnd.

### coding\_bounds

```python
coding_bounds(tx)
```

(number of the last exon holding coding bases, in transcript order; lowest coding base; highest coding base), the bases genomic and 1-based, so start \< end on either strand. This is the transcript's row of sv\_annotator's refFlat\_summary.txt (`last_exon pos1 pos2`). A non-coding transcript raises ValueError.

### genomic\_from\_cds

```python
genomic_from_cds(tx, n)
```

Genomic position of coding base c.N: the inverse of `cds_position` on coding bases. An N outside 1 to the coding length, or a non-coding transcript, raises ValueError.

### sv\_type

```python
sv_type(chr1, str1, chr2, str2, pos1, pos2, given=None)
```

DELETION, DUPLICATION, INVERSION or TRANSLOCATION. A `given` type (DEL DUP INV TRA BND or the full names, any case) wins; any other value raises ValueError. Otherwise different chromosomes are a TRANSLOCATION and equal read strands (0 = plus, 1 = minus) an INVERSION; with the breakpoints in position order, read strands (0, 1) are a DELETION and (1, 0) a DUPLICATION.

## Cytoband

Cytobands: load a build's band table and name the band that holds a breakpoint, as sv\_annotator does.

### COLUMNS

```python
COLUMNS = ['chrom', 'start', 'end', 'arm', 'band']
```

### MissingCytoBand

Bases: `Exception`

No band, or more than one band, holds the position (sv\_annotator raises in both cases).

### data\_path

```python
data_path(build)
```

The band file of `build`, `cytoband/cytoband_<build>.tsv` through `helper.DataPath`; it may not exist.

### load

```python
load(build)
```

The bands of `build` (the file at `data_path(build)`), columns `chrom start end arm band`, chrom without `chr`, start and end 1-based closed, except that neighbouring bands share their boundary base (one band's `end` is the next one's `start`), so a boundary base lies in two bands and `band` raises for it. A build without the file gives an empty frame; the caller warns.

### band

```python
band(bands, chrom, position)
```

Arm and band (`q34.12`) of the one band of `bands` that holds `position` on `chrom` (with or without `chr`). Neighbouring bands share their boundary base, as in sv\_annotator's table, so a boundary base, like a position no band holds, raises MissingCytoBand.

### band\_or\_empty

```python
band_or_empty(bands, chrom, position)
```

`band`, or `''` where `band` raises MissingCytoBand.

## OncoKB

OncoKB structural-variant annotation: the only network call in iAnnotateSV.

### DEFAULT\_URL

```python
DEFAULT_URL = 'https://www.oncokb.org/api/v1/annotate/structuralVariants'
```

### BATCH\_SIZE

```python
BATCH_SIZE = 100
```

### PLAIN\_TEXT

```python
PLAIN_TEXT = re.compile('[A-Za-z0-9 _-]*')
```

### Result

Bases: `NamedTuple`

OncoKB's answer for one query; `highest_level` is empty when there is no sensitive level.

#### known\_fusion

```python
known_fusion: bool
```

#### oncogenic

```python
oncogenic: str
```

#### highest\_level

```python
highest_level: str
```

### check\_url

```python
check_url(url)
```

Refuse an endpoint that is not https, which would send the token in clear text. The message does not quote the URL, which could hold the token.

### annotate

```python
annotate(queries, token, url=DEFAULT_URL, timeout=30)
```

Return `{query: Result}` for queries `(geneA, geneB, svtype, functional_fusion)`.

`svtype` is DELETION, DUPLICATION, INVERSION or TRANSLOCATION, as OncoKB names them. Without a token nothing is sent; a `url` that is not https raises ValueError (`check_url`). If any batch fails the result is empty, with one warning, so a run never mixes live and missing answers because of a failure. An `oncogenic` or highest-level value that is not `PLAIN_TEXT` is written empty, with one warning for the run.

## Profile

Profiles: each is a manifest, `profiles/NAME/profile.json` (R13), naming its reference set, its transcript list and its wording. The wording's files are the gene lists and canonical transcripts that sv\_annotator's wording depends on.

### PROFILE\_NAMES

```python
PROFILE_NAMES = ('msk', 'msk-legacy', 'legacy', 'default')
```

### PROFILE\_ALIASES

```python
PROFILE_ALIASES = {'none': 'legacy'}
```

### CHOICES

```python
CHOICES = PROFILE_NAMES + tuple(PROFILE_ALIASES)
```

### MANIFEST\_KEYS

```python
MANIFEST_KEYS = frozenset({'format', 'name', 'description', 'reference_set', 'transcript_list', 'wording'})
```

### WORDING\_FILES

```python
WORDING_FILES = ('transcripts', 'hotspots', 'tumour_suppressors', 'kinase_domains_cds', 'oncokb_fallback_fusions')
```

### Manifest

Bases: `NamedTuple`

A profile's manifest: `name` is the profile's name with any alias resolved, `path` the file read and `data` its fields.

#### name

```python
name: str
```

#### path

```python
path: str
```

#### data

```python
data: dict
```

### Profile

Bases: `NamedTuple`

One profile's wording data. `canonical` is gene -\> (transcript, reported transcript); `kinase_cds` holds the kinase domains in c. numbers (columns `gene transcript cds_from cds_to`, the numbers as ints, built from the hg19 ranges by scripts/kinase\_to\_cds.py); `fallback_fusions` holds `A:B` names.

#### name

```python
name: str
```

#### canonical

```python
canonical: dict
```

#### panel

```python
panel: set
```

#### hotspots

```python
hotspots: set
```

#### tumour\_suppressors

```python
tumour_suppressors: set
```

#### kinase\_cds

```python
kinase_cds: pd.DataFrame
```

#### fallback\_fusions

```python
fallback_fusions: set
```

### read\_list

```python
read_list(path)
```

A list file with one name per line and no header, as the profile's gene lists are written.

### read\_manifest

```python
read_manifest(name)
```

The named profile's manifest (an alias gives its profile's); an unknown name raises ValueError. A broken manifest (R11), or a wording file that does not exist, stops the run: `load_wording` reads every wording file, so checking them here keeps a run from meeting a missing one later.

### load\_wording

```python
load_wording(manifest)
```

The wording data of a profile's manifest (from `read_manifest`), None for a profile without wording.

### load\_profile

```python
load_profile(name)
```

The named profile's wording data, None for a profile without wording; an unknown name raises ValueError.

## ReferenceSet

Reference sets and run-start resolution. A set is a manifest, `reference_sets/NAME/set.json` (R12), that gives for each build a table, a kinase fallback list and the two COSMIC files; a set that scripts/build\_reference\_set.py built gives a default list too, and its `built_by` and `counts`. `resolve` decides once, at run start, which files a run reads: a flag wins, else the profile or its set (R16). It logs the profile, the set, each file it gives the run with its sha256 and each flag that set a value (R18), warns when a package file differs from its manifest (R19), gives the run-start warnings about the transcript list (R16, R20), and stops for a set without the run's build (R21) or without the default list that its profile takes. `fit_check` reports the listed transcripts and genes that the run's table lacks (R17).

### SET\_KEYS

```python
SET_KEYS = frozenset({'format', 'name', 'description', 'builds'})
```

### SET\_FILES

```python
SET_FILES = ('table', 'kinase_fallback_list', 'cosmic_census', 'cosmic_fusion_counts')
```

### BUILT\_KEYS

```python
BUILT_KEYS = SET_KEYS | {'built_by', 'counts'}
```

### BUILT\_FILES

```python
BUILT_FILES = SET_FILES + ('default_list',)
```

### Resolved

Bases: `NamedTuple`

What `resolve` gives a run. `table`, `transcript_list` (None: no list), `kinase_fallback_list` and the two COSMIC files are the paths the run reads. `set_table` is the set's table for the build as its manifest writes it, relative to the data folder and not checked: MskReport reads it only when it needs it (R9). `flags` holds the flags, out of -rf -c -a -cc -cct, that set a value; -a only when it dropped the profile's list.

#### table

```python
table: str
```

#### set\_table

```python
set_table: str
```

#### transcript\_list

```python
transcript_list: str | None
```

#### kinase\_fallback\_list

```python
kinase_fallback_list: str
```

#### cosmic\_census

```python
cosmic_census: str
```

#### cosmic\_fusion\_counts

```python
cosmic_fusion_counts: str
```

#### flags

```python
flags: tuple[str, ...]
```

### read\_set

```python
read_set(name)
```

The named reference set's manifest as (path, data), with its keys and every build's checked; no file it names is checked. A set with `built_by` is a built set, which has `counts` too and a default list in each build (R12); any other set has neither, as `refseq-2015`.

### resolve

```python
resolve(manifest, build, table=None, transcript_list=None, drop_list=False, cosmic_census=None, cosmic_fusion_counts=None, external=True)
```

The files a run on `build` reads, from a profile's `manifest` (Profile.read\_manifest), its set, and the values of -rf (`table`), -c (`transcript_list`), -a (`drop_list`), -cc and -cct; `external` is whether the run writes the external columns. Only the files the run reads from the profile or the set are checked and hashed: the set's table unless -rf, the profile's list unless -c or -a, the kinase fallback list when a list applies, and the COSMIC files when `external` and no flag replaced them; the wording files, which read\_manifest checked, are hashed. Only the run's build is looked at.

### fit\_check

```python
fit_check(ref, listed, breakpoints, fallback, wording, user_list, user_table)
```

Report what misfits the table `ref` (columns `#name`, `name2`) of: `listed`, the transcript list's gene dict; `breakpoints`, the breakpoint file's id -\> (gene, transcript), or None; `fallback`, the kinase fallback list's gene dict; and `wording`, a Profile or None. Transcripts are compared without versions (D7). Only what the user brought warns (the owner's change to R17): every kind with `user_table` (-rf), the transcript list and the breakpoint file with `user_list` (-c), each False for a file in the package data. The kinase domains' transcripts never warn, since place\_kinase\_domains places them on the set's table (R9).

## MskReport

The MSK profile's wording for one SV: sv\_annotator's Note, Annotation, Position and oncokb\_sv\_type.

Ported from andurill/sv\_annotator (commit de479f1, MIT, Copyright 2019 GowthamJ; the licence is in licenses/sv\_annotator-LICENSE.txt): `main/models.py` (`bkp.expand`, `sv.expand`), `main/annotation.py` and `main/notes.py`. The wording is copied exactly, odd spacing included. What changed (spec section 2): every fact of a breakpoint comes from one transcript and from fields, not from iAnnotateSV's site text (S1, S2); there is no VEP (S3); kinase status is computed in a plain loop (S4), on kinase domains placed on the build in use (S5); EGFR vIII, CTD and KDD come from the exon numbers (S6). Where sv\_annotator raises, `report` returns four empty strings and logs one warning.

### EMPTY

```python
EMPTY = ('', '', '', '')
```

### SHORT\_TYPE

```python
SHORT_TYPE = {'DUPLICATION': 'dup', 'DELETION': 'del', 'INVERSION': 'inv'}
```

### ERG\_NON\_CANONICAL

```python
ERG_NON_CANONICAL = 'NM_004449'
```

### SPECIAL\_NOTES

```python
SPECIAL_NOTES = {'KDD': 'The EGFR rearrangement is a kinase domain duplication (KDD) alteration.', 'vIII': 'The EGFR rearrangement is a vIII alteration.', 'CTD': 'The EGFR rearrangement is a C-terminal domain (CTD) alteration.', 'ERG': 'The structural variant involves the ERG non-canonical transcript (NM_004449).'}
```

### CLINICAL\_WARNING

```python
CLINICAL_WARNING = ' Functional significance is undetermined and further testing to determine the presence or absence of a targetable oncogenic fusion involving %s is required. This sample has been nominated for further analysis using the Archer targeted RNAseq assay. Archer will be performed and reported under a separate accession number if additional material is available.'
```

### Breakpoint

One breakpoint on one transcript (S1): exon and intron numbers, `cdna`, `last_exon` (the last exon holding coding bases) and the coding bounds `cds_start` \< `cds_end` (genomic) all come from that transcript; `kinase` is the gene's kinase domain (low, high) from `place_kinase_domains`, whatever the transcript (None: unknown, or not a kinase gene). `chrom` has no `chr`; `transcript` is the reported, unversioned name (None when the profile lists no transcript for the gene); `strand` is the transcript's (`''` without one); `zone` is iAnnotateSV's (0 intergenic, 1 exon, 2 intron, 3 3'-UTR, 4 5'-UTR, 5 promoter); `cytoband` is `''` when no single band holds the position.

#### chrom

```python
chrom: str
```

#### pos

```python
pos: int
```

#### gene

```python
gene: str
```

#### transcript

```python
transcript: str | None
```

#### strand

```python
strand: str
```

#### zone

```python
zone: int
```

#### exon

```python
exon: int | None
```

#### intron

```python
intron: int | None
```

#### cdna

```python
cdna: str
```

#### cytoband

```python
cytoband: str
```

#### last\_exon

```python
last_exon: int | None
```

#### cds\_start

```python
cds_start: int | None
```

#### cds\_end

```python
cds_end: int | None
```

#### kinase

```python
kinase: tuple[int, int] | None
```

### Event

One SV: `svtype` as `SiteFacts.sv_type` names it, `fusion` iAnnotateSV's fusion column text, `known_fusion` whether OncoKB (or the profile's fallback list) knows the `{A:B}` fusion.

#### svtype

```python
svtype: str
```

#### bkp1

```python
bkp1: Breakpoint
```

#### bkp2

```python
bkp2: Breakpoint
```

#### fusion

```python
fusion: str
```

#### known\_fusion

```python
known_fusion: bool
```

### make\_breakpoint

```python
make_breakpoint(chrom, pos, gene, tx, zone, bands, profile, kinases)
```

The Breakpoint at `chrom`:`pos` named after `gene`, on `tx` (one row of a reference table passed through `helper.ToOneBased`) with iAnnotateSV's `zone` on it, `bands` from `Cytoband.load`, `kinases` from `place_kinase_domains` on the same reference. With no `tx` (an intergenic breakpoint) or a gene the profile does not list, the breakpoint has no transcript model and its cDNA is the g. form; as in sv\_annotator, its transcript is then the gene's reported canonical one (None for an unlisted gene). An RNA junction (zone 2 on an exon edge) gets the intron the edge faces.

### functional\_fusion

```python
functional_fusion(fusion)
```

Whether iAnnotateSV's `fusion` text calls the SV a fusion (`Protein Fusion` or `Transcript Fusion`).

### fusion\_partners

```python
fusion_partners(fusion)
```

(A, B) from the `{A:B}` of iAnnotateSV's fusion text, or None when it names no such pair.

### known\_fusion

```python
known_fusion(fusion, profile, live=None)
```

Whether the `{A:B}` fusion of iAnnotateSV's `fusion` text counts as known for the wording: OncoKB's `live` answer when there is one, else whether `A:B` is in the profile's fallback list (False when the text names no pair).

### report

```python
report(event, profile)
```

(Note, Annotation, Position, oncokb\_sv\_type) for `event` under `profile`, sv\_annotator's four columns; four empty strings, with one warning naming the SV, where sv\_annotator raises.

### place\_kinase\_domains

```python
place_kinase_domains(ref, profile, set_table=None)
```

The profile's kinase domains on the build in use (S5): {(gene, chrom without `chr`): (low, high)} genomic bases, each from the c. numbers on the kinase table's own transcript, found without its version in `ref` (a reference table passed through `helper.ToOneBased`), the first row per chromosome. When `ref` lacks one of those transcripts (an Ensembl table), the domains are also placed on the set's table (R9): `set_table`, the reference set's table for the build relative to the data folder, read through `helper.DataPath` only then; `ref` wins where both place a gene. A genomic range depends only on the build, so either table places it. A gene placed on neither, or whose transcript is shorter than the range, is left out: its domain is unknown, and `report` leaves the profile columns empty for an SV that needs it. A set's table that is missing or a Git LFS pointer (a clone without LFS) is skipped with one warning, never an error (`_shipped_table`). Called once per run.

## AddExternalAnnotations

Created on 12/23/2015.

@Ronak Shah

### CENSUS

```python
CENSUS = ['CC_Chr_Band', 'CC_Tumour_Types(Somatic)', 'CC_Cancer_Syndrome', 'CC_Mutation_Type', 'CC_Translocation_Partner']
```

### EXTERNAL

```python
EXTERNAL = ['Cosmic_Fusion_Counts', 'repName-repClass-repFamily:-site1', 'repName-repClass-repFamily:-site2', *CENSUS, 'DGv_Name-DGv_VarType-site1', 'DGv_Name-DGv_VarType-site2']
```

### main

```python
main(command=None)
```

### WriteOutputs

```python
WriteOutputs(data, args)
```

## AnnotateForRepeatRegion

Created on 12/23/2015 @Ronak Shah

### READ\_OPTIONS

```python
READ_OPTIONS = dict(sep='\t', header=None, quoting=csv.QUOTE_NONE, na_filter=False)
```

### DataLineTabs

```python
DataLineTabs(filename)
```

Return (data lines, tab counts seen, first line's tabs) for a repeat file, read in 1 MB blocks. The data lines are the lines after the first that hold more than spaces, the lines pandas reads as rows; a line ends at \\n, \\r or \\r\\n. The tab counts hold at least the fewest and the most tabs on one data line, so one count means every line has it. The first line's tabs are None only for a file with no line; whether it is data is the caller's call.

A NUL byte anywhere in the file stops the run: pandas would end the field at it.

### FirstLineIsHeader

```python
FirstLineIsHeader(filename)
```

True when pandas cannot read the start and end (the second and third fields) of the file's first line as int64, nor as integers of its own choosing, as for a header such as `chrom start end`, or a line with fewer than three fields (an empty or space-only line among them). A start or end from 2**63 to 2**64 - 1 is read as uint64, so its line is data and the full read stops on it, as on pandas 2. Bytes that are not text are replaced here, as only the start and end decide; the full read stops on them.

### ReadRepeatFile

```python
ReadRepeatFile(filename, verbose)
```

Return (IntervalIndex of the repeats, their Labels) through ResourceIntervals.Read, which adds 1 to every start (D20, fixed in 1.6.2); a missing file, or one with no data line, gives an empty index. A repeat's label is every field after the end column, joined with '-'.

### RepeatColumns

```python
RepeatColumns(filename)
```

The values of a repeat file as written, as ResourceIntervals.FromColumns takes them: (chroms, starts, ends, labels), the chromosomes and each label column as (codes, names); all empty for a file with no data line.

Rows follow the file's data lines in order. The first line is data unless it is a header (`FirstLineIsHeader`); 1.6.1 and earlier always skipped it, and the bundled hg19 file has no header, so its first repeat was never reported (D13, fixed in 1.6.2). Lines that are empty or hold only spaces are skipped, as pandas skips them.

A file whose data lines have different numbers of fields stops the run, where 1.6.0 read each line as it was. A start or end that is missing or not an integer stops the run when the file is read, where 1.6.0 failed only when a breakpoint fell on that chromosome; pandas decides what is an integer, so 12.0 and 1e3 pass and 1\_000 does not. A start or end outside int64's range, or a NUL byte anywhere in the file, stops the run too, where 1.6.0 compared the number as it was and kept the NUL in the field.

### AnnotateRepeatRegion

```python
AnnotateRepeatRegion(verbose, count, sv, repeats)
```

Labels of the repeats holding each breakpoint, in file order: (site1 labels, site2 labels).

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

Return (IntervalIndex of the DGV rows, their Labels name-varType) through ResourceIntervals.Read, which adds 1 to every start (D21, fixed in 1.6.2); a missing file gives an empty index.

### DgvColumns

```python
DgvColumns(filename)
```

The values of a DGV file as written, as ResourceIntervals.FromColumns takes them: (chroms, starts, ends, labels), rows in file order, blank lines skipped. Columns are found by DgvColumnPositions; the labels are name and varType.

### AnnotateDGv

```python
AnnotateDGv(verbose, count, sv, dgv)
```

Labels of the DGV rows holding each breakpoint, in file order: (site1 labels, site2 labels).

## AnnotateForCosmic

Created on 12/23/2015 @Ronak Shah

### ReadCosmicCensusFile

```python
ReadCosmicCensusFile(filename)
```

### AnnotateFromCosmicCensusFile

```python
AnnotateFromCosmicCensusFile(census, verbose, count, sv)
```

### ReadCosmicFusionCountsFile

```python
ReadCosmicFusionCountsFile(filename)
```

Return each Gene1-Gene2 and Gene2-Gene1 string mapped to the (row number, Counts) of the first row that forms it.

A file without a Gene1, Gene2 or Counts column stops the run, where 1.6.0 failed for a missing Gene1 or Gene2 only when an SV was looked up, and for a missing Counts only when an SV hit a row. A header-only file with the three columns gives an empty result, so every SV gets None, where 1.6.0 raised UnboundLocalError.

### AnnotateFromCosmicFusionCountsFile

```python
AnnotateFromCosmicFusionCountsFile(counts, verbose, count, sv)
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
