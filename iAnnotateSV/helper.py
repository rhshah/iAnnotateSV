"""
Created on 25/11/2014.

@author: Ronak H Shah

"""
from __future__ import division
import json
import logging
import os
import re
import pandas as pd
logger = logging.getLogger(__name__)

LFS_POINTER_START = b"version https://git-lfs.github.com/spec/v1"
DATA_DIR_ENV = "IANNOTATESV_DATA_DIR"
PACKAGE_DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")

'''
Find a bundled data file by its path under the package data folder.
IANNOTATESV_DATA_DIR, when set and holding the file, wins over the package copy.
A Git LFS pointer is refused: annotating with pointer text gives wrong output (D12).
'''


def RefuseLfsPointer(path, include):
    with open(path, "rb") as fin:
        if fin.read(len(LFS_POINTER_START)) == LFS_POINTER_START:
            raise RuntimeError(
                "%s is a Git LFS pointer, not data. Fetch it with: "
                "git lfs pull --include \"%s\"" % (path, include))


'''
Whether `path` lies inside the package's data folder, compared as real paths, so a relative path or one with `..` to a
package file counts. A file under IANNOTATESV_DATA_DIR is not package data. A package file is shipped: its sha256
is compared when a manifest gives one (R19), and the fit check does not warn about it, also when -c or -rf names it
(R17).
'''


def InPackageData(path):
    return os.path.realpath(path).startswith(os.path.realpath(PACKAGE_DATA) + os.sep)


'''
Check the data paths given on the command line, as (option, path) pairs; a path of None is skipped.
Exit when one is missing, and refuse one that is a Git LFS pointer (D12).
'''


def CheckGivenPaths(options):
    for option, path in options:
        if not path:
            continue
        if not os.path.isfile(path):
            raise SystemExit("iAnnotateSV: %s file not found: %s" % (option, path))
        RefuseLfsPointer(path, path)


def DataPath(rel):
    path = os.path.join(PACKAGE_DATA, rel)
    override_dir = os.environ.get(DATA_DIR_ENV)
    if override_dir and os.path.isfile(os.path.join(override_dir, rel)):
        path = os.path.join(override_dir, rel)
    if os.path.isfile(path):
        RefuseLfsPointer(path, "iAnnotateSV/data/" + rel)
    return path

'''
Read a manifest (a profile's profile.json or a reference set's set.json, R11) at `rel` under the data folder, through
DataPath, and return (its path, its data). `required` is every top-level key it must have and may have. A missing
file, bad JSON, a format other than 1, or an unknown or missing key stops the run with a message naming the manifest.
The format is checked before the keys, which another format may change.
'''


def ReadManifest(rel, required):
    path = DataPath(rel)
    if not os.path.isfile(path):
        raise SystemExit("iAnnotateSV: manifest %s: does not exist" % path)
    with open(path, encoding="utf-8") as fin:
        try:
            data = json.load(fin)
        except ValueError as error:  # a JSONDecodeError, or bytes that are not UTF-8
            raise SystemExit("iAnnotateSV: manifest %s: not valid JSON (%s)" % (path, error)) from None
    if isinstance(data, dict) and data.get("format", 1) != 1:  # a missing format is a missing key, below
        raise SystemExit("iAnnotateSV: manifest %s: format is %r, expected 1" % (path, data["format"]))
    CheckKeys(data, required, path)
    return path, data

'''
Stop the run unless `obj`, the object at `where` in the manifest at `path` ("" for the top level), is a JSON object
whose keys are exactly `required`. The message names an unknown key, else a missing one (the first in sort order), as
WHERE.KEY.
'''


def CheckKeys(obj, required, path, where=""):
    if not isinstance(obj, dict):
        raise SystemExit("iAnnotateSV: manifest %s: %s is not an object" % (path, where or "the top level"))
    prefix = where + "." if where else ""
    for problem, keys in (("unknown key", set(obj) - required), ("missing key", required - set(obj))):
        if keys:
            raise SystemExit("iAnnotateSV: manifest %s: %s %s%s" % (path, problem, prefix, min(keys)))

'''
Stop the run unless `obj`, the object at `where` in the manifest at `path`, holds exactly the file fields `files`, the
other keys `others` and `sha256`, an object keyed exactly by `files`: a set's build (R12) or a profile's wording (R13).
'''


def CheckFileKeys(obj, files, others, path, where):
    CheckKeys(obj, frozenset(files + others + ("sha256",)), path, where)
    CheckKeys(obj["sha256"], frozenset(files), path, where + ".sha256")

'''
The path, through DataPath, of a file that a manifest at `path` names at `where` (for example wording.hotspots or
builds.hg19.table) as `rel`. A file that does not exist stops the run; DataPath refuses a Git LFS pointer.
'''


def ManifestFile(path, where, rel):
    found = DataPath(rel)
    if not os.path.isfile(found):
        raise SystemExit("iAnnotateSV: manifest %s: %s names %s, which does not exist" % (path, where, found))
    return found

'''
Read a tab-separated file with a header line (a reference table, an SV file, a list); `dtype` fixes the types of
named columns, as iAnnotateSV does for the SV file's id1 and id2.
'''


def ReadFile(infile, dtype=None):
    dataDF = pd.read_csv(infile, sep='\t', header=0, keep_default_na=True, dtype=dtype)
    return(dataDF)

'''
Read the Human Canonical Transcript Files and return a dictionary of gene -> the fields after it.
Every cell is trimmed of surrounding whitespace, and a gene listed twice keeps its first row, with one warning
naming every such gene (D22). The transcript pick and the kinase step both read a list through this.
A file with a Reported_Transcript column (the MSK profile's) gives only the transcript; its other columns are not
transcripts.
'''


def ReadTranscriptFile(infile):
    with open(infile) as fin:
        rows = [[cell.strip() for cell in line.split('\t')] for line in fin]
    end = 2 if rows and 'Reported_Transcript' in rows[0] else None
    genes, repeated = {}, set()
    for row in rows:
        if row[0] not in genes:
            genes[row[0]] = row[1:end]
        elif row[0]:  # a second blank line is not a repeated gene
            repeated.add(row[0])
    if repeated:
        logger.warning("iAnnotateSV: %s lists %d genes more than once; the first row of each is used: %s",
                       infile, len(repeated), ", ".join(sorted(repeated)))
    return(genes)

'''
A transcript id without its trailing .N version, so ENST00000318522.14 equals ENST00000318522. A transcript listed
in a transcript list (-c or the profile's) is matched this way on both sides, by FindCT and by the kinase step (D7).
'''


def StripVersion(transcript):
    return re.sub(r'\.\d+$', '', str(transcript))

'''
A chromosome name without its leading 'chr', so chr7 equals 7. The repeat, DGV, cytoband and MSK kinase-domain
lookups compare names this way, so input written either way gets the same annotation (D15); the reference and
UniProt lookups add 'chr' instead (AnnotateEachBreakpoint, AnnotationForKinaseDomain).
'''


def StripChr(chrom):
    return str(chrom).removeprefix('chr')

'''
How log lines and warnings name an SV: chr1:pos1>chr2:pos2, the two breakpoints as the input gives them.
'''


def SvName(chr1, pos1, chr2, pos2):
    return "%s:%s>%s:%s" % (chr1, pos1, chr2, pos2)

'''
Look up both breakpoints of an SV row in a reader's (IntervalIndex, labels) pair (repeats, DGV). Returns
((site1 labels, site2 labels), absent): the labels of the rows whose interval holds the breakpoint, in file order,
and the breakpoint chromosomes (without 'chr') that have no row, once per breakpoint, for the caller's log line.
'''


def BreakpointLabels(intervals, sv):
    index, labels = intervals
    breakpoints = [(StripChr(sv.loc['chr1']), int(sv.loc['pos1'])), (StripChr(sv.loc['chr2']), int(sv.loc['pos2']))]
    sites = tuple([labels[row] for row in index.containing(chrom, pos).tolist()] for chrom, pos in breakpoints)
    return sites, [chrom for chrom, _ in breakpoints if len(index.rows(chrom)) == 0]

'''
Read the transcript list (-c or the profile's). With an `id` column (any case) it lists one transcript per breakpoint
id: ('breakpoint', {id: (gene, transcript)}), ids as strings. Otherwise it is the gene list:
('gene', {gene: [transcripts]}). A breakpoint file without gene and transcript columns, or with an id listed more than
once, exits with a message naming the file (and the ids), rather than failing on a missing column or keeping one of
the transcripts silently.
'''


def ReadCanonicalFile(path):
    with open(path) as fin:
        header = [name.strip().lower() for name in fin.readline().rstrip("\n").split('\t')]
    if 'id' not in header:
        return('gene', ReadTranscriptFile(path))
    if not {'gene', 'transcript'} <= set(header):
        raise SystemExit("iAnnotateSV: breakpoint transcript file needs gene, transcript and id columns: %s" % path)
    df = pd.read_csv(path, sep='\t', header=0, dtype=str, keep_default_na=False)
    df.columns = header
    repeated = sorted(set(df['id'][df['id'].duplicated()]))
    if repeated:
        raise SystemExit("iAnnotateSV: breakpoint transcript file lists ids more than once: %s: %s"
                         % (", ".join(repeated), path))
    return('breakpoint', {row['id']: (row['gene'], row['transcript']) for _, row in df.iterrows()})

'''
Convert the genePred starts (txStart, cdsStart, every exonStarts value) from 0-based to 1-based,
so every interval is 1-based closed. Applying it twice changes nothing.
'''


def ToOneBased(df):
    if df.attrs.get('one_based'):
        return(df)
    df = df.copy()
    df['txStart'] = df['txStart'] + 1
    df['cdsStart'] = df['cdsStart'] + 1
    df['exonStarts'] = df['exonStarts'].map(
        lambda starts: ''.join(str(int(s) + 1) + ',' for s in starts.split(',') if s))
    df.attrs['one_based'] = True
    return(df)

'''
Set geneStart-geneEnd, the span in which AnnotateEachBreakpoint finds a transcript: txStart-txEnd plus the promoter,
the `distance` bases upstream of the transcription start (D17). On a + transcript that is txStart - distance to
txStart - 1, on a - transcript txEnd + 1 to txEnd + distance; the downstream side is never a promoter. `df` is
1-based (ToOneBased); `distance` is a whole number of bases, and 0 means no promoter.
'''


def ExtendPromoterRegion(df, distance):
    df['geneStart'] = df['txStart'].where(df['strand'] != '+', df['txStart'] - distance)
    df['geneEnd'] = df['txEnd'].where(df['strand'] != '-', df['txEnd'] + distance)
    return(df)

'''
Convert the total number of bases to a string value like kb,mb
'''


def bp2str(b, decimal_places):
    if not 'decimal_places' in globals():
        decimal_places = 0
    fs = '{0:.' + str(decimal_places) + 'f}'
    x = []
    x.append(fs.format(b) + 'bp')
    if b >= 1000:
        x.append(fs.format(b / 1000) + 'Kb')
    if b >= 1000000:
        x.append(fs.format(b / 1000000) + 'Mb')
    s = min(x, key=len)
    return s
