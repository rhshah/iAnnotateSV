"""Shared paths and helpers for the tests."""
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
# Files that the breakpoint-fix plan creates.
RNA_V1 = FIXTURES / "rna_v1.sv.txt"
RNA_IDS = FIXTURES / "rna_ids.sv.txt"
RNA_IDS_TX = FIXTURES / "rna_ids.transcripts.txt"

# The package uses flat imports (`import helper as hp`), so its folder must be on the path.
if str(PACKAGE) not in sys.path:
    sys.path.insert(0, str(PACKAGE))

import AnnotateEachBreakpoint as aeb  # noqa: E402
import PredictFunction as pf  # noqa: E402


def _load_cli():
    """Load iAnnotateSV/iAnnotateSV.py by path; the name `iAnnotateSV` is also the package folder."""
    spec = importlib.util.spec_from_file_location("iannotatesv_cli", PACKAGE / "iAnnotateSV.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


_CLI = _load_cli()


def annotate(ref, chrom, pos, auto=True, strand=0, **kw):
    """Annotate one breakpoint; `strand` is the read strand, passed through as `processSV` passes it."""
    return aeb.AnnotateEachBreakpoint(chrom, pos, strand, ref, auto, **kw)


def site(*args, **kw):
    """Site text (element 2 of `annotate`)."""
    return annotate(*args, **kw)[2]


def fusion(ref, chrom1, pos1, str1, chrom2, pos2, str2, **kw):
    """Fusion text for one SV, built as `processSV` builds it in auto mode."""
    gene1, tx1, site1, zone1, strand1, num1, frame1 = annotate(ref, chrom1, pos1, strand=str1, **kw)
    gene2, tx2, site2, zone2, strand2, num2, frame2 = annotate(ref, chrom2, pos2, strand=str2, **kw)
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


def read_list(path):
    """A list file with one name per line and no header, as the profile's gene lists are written."""
    return path.read_text().splitlines()


def case_kw(row):
    """Keyword arguments a case-table row asks for: `rna` 1 passes rnaJunction=True."""
    return {"rnaJunction": True} if row["rna"] == "1" else {}


def use_test_data(monkeypatch):
    """Point default data at the slices, unless IANNOTATESV_TEST_DATA=full asks for the package data."""
    if os.environ.get("IANNOTATESV_TEST_DATA") == "full":
        monkeypatch.delenv("IANNOTATESV_DATA_DIR", raising=False)
    else:
        monkeypatch.setenv("IANNOTATESV_DATA_DIR", str(SLICES))
