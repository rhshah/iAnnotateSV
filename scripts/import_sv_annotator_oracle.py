"""Import sv_annotator's 157-SV test spreadsheet as the oracle table `tests/fixtures/sv_annotator/oracle.tsv`.

    python -I scripts/import_sv_annotator_oracle.py SV_ANNOTATOR_DIR

SV_ANNOTATOR_DIR is a clone of andurill/sv_annotator at de479f1; only `test/test_data_with_results.xlsx` is read (one
sheet: a banner row, a header row, then one SV per row). Only the columns in `SHEET_COLUMNS` are copied. `row` is the
sheet row counted from 0 (the Excel row number minus 1), the numbering the case tables use: row 6 is BCR-ABL1.

The spreadsheet has no read strands, so `strands` says where `str1 str2` come from:
- `type`: a deletion is `0 1`, a duplication `1 0`;
- `inferred`: for an inversion (`0 0`, then `1 1`) or a translocation (`0 0`, `1 1`, `0 1`, `1 0`), the first pair for
  which this repo's iAnnotateSV (hg19 package data, `-c` cv6) gives the spreadsheet's `fusion` text exactly;
- `none`: no pair gives it; `str1` and `str2` are empty.
"""
import os
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

import openpyxl
import pandas as pd

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO / "iAnnotateSV"))
import helper as hp  # noqa: E402

ORACLE = REPO / "tests" / "fixtures" / "sv_annotator" / "oracle.tsv"
CV6 = REPO / "iAnnotateSV" / "data" / "canonicalInfo" / "canonical_transcripts_cv6.txt"
SHEET_COLUMNS = {  # spreadsheet header -> oracle column
    "SV": "svtype", "bkp1.Chr": "chr1", "bkp1.Pos": "pos1", "bkp2.Chr": "chr2", "bkp2.Pos": "pos2",
    "Gene1": "gene1", "Gene2": "gene2", "bkp1.desc": "site1", "bkp2.desc": "site2", "sv.desc": "fusion",
    "Notes": "note", "Position": "position", "Annotation": "annotation",
}
COLUMNS = ("row", "svtype", "chr1", "pos1", "str1", "chr2", "pos2", "str2", "gene1", "gene2", "site1", "site2",
           "fusion", "note", "position", "annotation", "strands")
SV_COLUMNS = ("chr1", "pos1", "str1", "chr2", "pos2", "str2")
TYPE_STRANDS = {"DELETION": ("0", "1"), "DUPLICATION": ("1", "0")}
TRIED_STRANDS = {
    "INVERSION": (("0", "0"), ("1", "1")),
    "TRANSLOCATION": (("0", "0"), ("1", "1"), ("0", "1"), ("1", "0")),
}


def read_sheet(path):
    """One dict per SV with the oracle's column names; an empty cell becomes ''."""
    sheet = openpyxl.load_workbook(path, data_only=True).worksheets[0]
    header = [cell.value for cell in sheet[2]]
    records = []
    for cells in sheet.iter_rows(min_row=3):
        values = dict(zip(header, (cell.value for cell in cells)))
        record = {name: "" if values[col] is None else str(values[col]) for col, name in SHEET_COLUMNS.items()}
        record["row"] = str(cells[0].row - 1)
        records.append(record)
    return records


def fusions(svs):
    """The `fusion` text iAnnotateSV gives each SV (a tuple in `SV_COLUMNS` order), from one run in a temp folder."""
    env = {key: value for key, value in os.environ.items() if key != hp.DATA_DIR_ENV}  # package data, not slices
    with tempfile.TemporaryDirectory() as tmp:
        pd.DataFrame(svs, columns=SV_COLUMNS).to_csv(Path(tmp) / "svs.txt", sep="\t", index=False)
        subprocess.run(
            [sys.executable, str(REPO / "iAnnotateSV" / "iAnnotateSV.py"), "-r", "hg19", "-c", str(CV6),
             "-i", str(Path(tmp) / "svs.txt"), "-ofp", "svs", "-o", tmp, "--no-external"],
            check=True, env=env)
        functional = pd.read_csv(Path(tmp) / "svs_functional.txt", sep="\t", dtype=str, keep_default_na=False)
    return functional["fusion"].tolist()


def set_strands(records):
    """Fill `str1`, `str2` and `strands` of every record, as the module docstring describes."""
    tried = [(r, pair) for r in records if r["svtype"] not in TYPE_STRANDS for pair in TRIED_STRANDS[r["svtype"]]]
    svs = [(r["chr1"], r["pos1"], s1, r["chr2"], r["pos2"], s2) for r, (s1, s2) in tried]
    found = {}
    for (record, pair), fusion in zip(tried, fusions(svs)):
        if fusion == record["fusion"]:
            found.setdefault(record["row"], pair)  # the first pair in TRIED_STRANDS order wins
    for record in records:
        if record["svtype"] in TYPE_STRANDS:
            pair, how = TYPE_STRANDS[record["svtype"]], "type"
        elif record["row"] in found:
            pair, how = found[record["row"]], "inferred"
        else:
            pair, how = ("", ""), "none"
        record["str1"], record["str2"] = pair
        record["strands"] = how


def main(src):
    records = read_sheet(src / "test" / "test_data_with_results.xlsx")
    set_strands(records)
    ORACLE.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(records, columns=COLUMNS).to_csv(ORACLE, sep="\t", index=False)
    print("strands:", dict(Counter(r["strands"] for r in records)))
    print("rows with none:", " ".join(r["row"] for r in records if r["strands"] == "none"))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
