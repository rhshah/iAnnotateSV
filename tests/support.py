"""Shared paths and helpers for the tests."""
import functools
import importlib.util
import os
import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parent.parent
PACKAGE = REPO / "iAnnotateSV"
FIXTURES = REPO / "tests" / "fixtures"
SLICES = FIXTURES / "slices" / "hg19"
GOLDEN = FIXTURES / "golden"
CASES = REPO / "tests" / "cases"
MINI_TABLE = FIXTURES / "ensembl_hg38_mini.sv.table.txt"
CV6 = PACKAGE / "data" / "canonicalInfo" / "canonical_transcripts_cv6.txt"
TEST_DATA = PACKAGE / "data" / "test" / "testData.txt"
BIG_TEST_DATA = PACKAGE / "data" / "test" / "bigTestData.txt"
DGV_UCSC = FIXTURES / "dgv_ucsc_format.tsv"
PROFILES = PACKAGE / "data" / "profiles"
ORACLE = FIXTURES / "sv_annotator" / "oracle.tsv"
REFFLAT_SUMMARY = FIXTURES / "sv_annotator" / "refflat_summary_hg19.tsv"
FACTS_TABLE = FIXTURES / "hg19_refseq_facts.sv.table.txt"
MSK_CANONICAL = PROFILES / "msk" / "canonical_transcripts.tsv"
EDGE_SVS = FIXTURES / "edge_svs.txt"
HG38_EML4_ALK = FIXTURES / "hg38_refseq_eml4_alk.sv.table.txt"
# The 1.3.0 columns of each output file, keyed by (file kind, run with -c); `output-contract.md` lists them.
_SITES = "chr1 pos1 str1 chr2 pos2 str2 gene1 transcript1 site1 {}gene2 transcript2 site2 {}fusion"
_EXTERNAL = ("Cosmic_Fusion_Counts repName-repClass-repFamily:-site1 repName-repClass-repFamily:-site2 CC_Chr_Band "
             "CC_Tumour_Types(Somatic) CC_Cancer_Syndrome CC_Mutation_Type CC_Translocation_Partner "
             "DGv_Name-DGv_VarType-site1 DGv_Name-DGv_VarType-site2").split()
_FUNCTIONAL = {False: _SITES.format("", "").split(), True: _SITES.format("kinase_domain1 ", "kinase_domain2 ").split()}
COLUMNS_1_3 = {(kind, c): _FUNCTIONAL[c] + (_EXTERNAL if kind == "annotated" else [])
               for kind in ("functional", "annotated") for c in (False, True)}
# Files that the breakpoint-fix plan creates.
RNA_V1 = FIXTURES / "rna_v1.sv.txt"
RNA_IDS = FIXTURES / "rna_ids.sv.txt"
RNA_IDS_TX = FIXTURES / "rna_ids.transcripts.txt"

# The package uses flat imports (`import helper as hp`), so its folder must be on the path.
if str(PACKAGE) not in sys.path:
    sys.path.insert(0, str(PACKAGE))

import AnnotateEachBreakpoint as aeb  # noqa: E402
import Cytoband  # noqa: E402
import helper as hp  # noqa: E402
from IntervalIndex import IntervalIndex  # noqa: E402
import MskReport  # noqa: E402
import PredictFunction as pf  # noqa: E402
from Profile import load_profile  # noqa: E402

MSK = load_profile("msk")


def _load_cli():
    """Load iAnnotateSV/iAnnotateSV.py by path; the name `iAnnotateSV` is also the package folder."""
    spec = importlib.util.spec_from_file_location("iannotatesv_cli", PACKAGE / "iAnnotateSV.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


_CLI = _load_cli()


def annotate(ref, chrom, pos, auto=True, strand=0, **kw):
    """Annotate one breakpoint; `strand` is the read strand, passed through as `processSV` passes it."""
    index = IntervalIndex.from_table(ref, "chrom", "geneStart", "geneEnd")
    return aeb.AnnotateEachBreakpoint(chrom, pos, strand, ref, index, auto, **kw)


def site(*args, **kw):
    """Site text (element 2 of `annotate`)."""
    return annotate(*args, **kw)[2]


def fusion(ref, chrom1, pos1, str1, chrom2, pos2, str2, **kw):
    """Fusion text for one SV, built as `processSV` builds it in auto mode."""
    gene1, tx1, site1, zone1, strand1, num1, frame1 = annotate(ref, chrom1, pos1, strand=str1, **kw)[:7]
    gene2, tx2, site2, zone2, strand2, num2, frame2 = annotate(ref, chrom2, pos2, strand=str2, **kw)[:7]
    ann1 = pd.Series(
        [gene1, tx1, site1, zone1, strand1, str1, num1, frame1],
        index=["gene1", "transcript1", "site1", "zone1", "txstrand1", "readstrand1", "intronnum1", "intronframe1"])
    ann2 = pd.Series(
        [gene2, tx2, site2, zone2, strand2, str2, num2, frame2],
        index=["gene2", "transcript2", "site2", "zone2", "txstrand2", "readstrand2", "intronnum2", "intronframe2"])
    return pf.PredictFunctionForSV(ann1, ann2)


def run_cli(args):
    """Run the command line with `args` as one string (no spaces inside a path)."""
    _CLI.main(args)


def read_tsv(path):
    """Read a table as strings, so a comparison sees exactly what was written."""
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def case_rows(name):
    """Rows of tests/cases/<name>.tsv as named tuples of strings; an empty cell is ''."""
    return list(read_tsv(CASES / f"{name}.tsv").itertuples(index=False))


def as_int(text):
    """A case cell as an int; an empty cell is None."""
    return int(text) if text else None


@functools.cache
def _facts_table():
    return hp.ToOneBased(hp.ReadFile(FACTS_TABLE))


def facts_tx(name):
    """The 1-based row of the hg19 facts fixture for a transcript name, or for `gene:NAME` the row of that gene."""
    table = _facts_table()
    column, value = ("name2", name[len("gene:"):]) if name.startswith("gene:") else ("#name", name)
    return table[table[column] == value].iloc[0]


def hg38_tx(name):
    """The 1-based row of the hg38 EML4 and ALK fixture for a transcript name."""
    table = hp.ToOneBased(hp.ReadFile(HG38_EML4_ALK))
    return table[table["#name"] == name].iloc[0]


def in_coding_exon(tx, position):
    """Whether `position` is a coding base of `tx` (a 1-based row), read from its exon and CDS columns."""
    exons = zip(tx["exonStarts"].split(","), tx["exonEnds"].split(","))
    return tx["cdsStart"] <= position <= tx["cdsEnd"] and any(s and int(s) <= position <= int(e) for s, e in exons)


@functools.cache
def facts_kinases():
    """The MSK profile's kinase domains placed on the hg19 facts fixture."""
    return MskReport.place_kinase_domains(_facts_table(), MSK)


@functools.cache
def _oracle_hg19():
    return read_tsv(ORACLE).set_index("row"), Cytoband.load("hg19")


def oracle_event(row):
    """The MskReport.Event of one oracle row on the hg19 facts fixture. Each breakpoint is on its gene's MSK canonical
    transcript where that transcript covers it, its zone found by AnnotateEachBreakpoint on that one row (S1: one
    transcript per breakpoint); elsewhere it has no transcript (sv_annotator's intergenic rule: zone 0, g. form).
    The kinase domains are placed on the same fixture; `known_fusion` comes from the profile's fallback list."""
    oracle, bands = _oracle_hg19()
    o, table = oracle.loc[str(row)], _facts_table()
    bkps = []
    for chrom, pos, gene in ((o.chr1, int(o.pos1), o.gene1), (o.chr2, int(o.pos2), o.gene2)):
        names = [hp.StripVersion(t) for t in MSK.canonical.get(gene, ())]  # the lookup and the reported id
        rows = table[table["#name"].map(hp.StripVersion).isin(names) & (table["chrom"] == "chr" + chrom)
                     & (table["txStart"] <= pos) & (table["txEnd"] >= pos)].reset_index(drop=True)
        tx, zone = None, 0
        if not rows.empty:
            tx, zone = rows.iloc[0], annotate(hp.ExtendPromoterRegion(rows, 3000), chrom, pos)[3]
        bkps.append(MskReport.make_breakpoint(chrom, pos, gene, tx, zone, bands, MSK, facts_kinases()))
    return MskReport.Event(o.svtype, *bkps, o.fusion, MskReport.known_fusion(o.fusion, MSK))


def refflat_summary_hg19():
    """sv_annotator's refFlat_summary rows, as strings, indexed by transcript."""
    return read_tsv(REFFLAT_SUMMARY).set_index("Transcript")


def kinase_rows_for(genes):
    """Each gene's kinase range in both forms: transcript, cds_from, cds_to, and the genomic start, end (ints).
    A gene without a row in kinase_domains_cds.tsv raises KeyError."""
    msk = PROFILES / "msk"
    rows = pd.read_csv(msk / "kinase_domains_cds.tsv", sep="\t").merge(
        pd.read_csv(msk / "kinase_domains_hg19_genomic.tsv", sep="\t"),
        left_on=["gene", "transcript"], right_on=["HUGO", "Refseq_transcriptID"])
    rows = rows.rename(columns={"Start": "start", "End": "end"}).set_index("gene").loc[genes]
    return list(rows[["transcript", "cds_from", "cds_to", "start", "end"]].itertuples(index=False))


def case_kw(row):
    """Keyword arguments a case-table row asks for: `rna` 1 passes rnaJunction=True."""
    return {"rnaJunction": True} if row["rna"] == "1" else {}


def use_test_data(monkeypatch):
    """Point default data at the slices, unless IANNOTATESV_TEST_DATA=full asks for the package data."""
    if os.environ.get("IANNOTATESV_TEST_DATA") == "full":
        monkeypatch.delenv("IANNOTATESV_DATA_DIR", raising=False)
    else:
        monkeypatch.setenv("IANNOTATESV_DATA_DIR", str(SLICES))
