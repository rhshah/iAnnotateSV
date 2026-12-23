"""Export sv_annotator's reference data (andurill/sv_annotator at de479f1, MIT) into iAnnotateSV's data folders.

    python -I scripts/export_sv_annotator_data.py SV_ANNOTATOR_DIR

SV_ANNOTATOR_DIR is a clone of sv_annotator. Its code is never imported or run: `main/constants.py` is parsed with
`ast` and only literal values are read. Written, relative to the repo root:

- `iAnnotateSV/data/profiles/msk/refseq_canonical_transcripts.tsv`: byte copy of
  `data/REFERENCE_refseq_canonical_transcripts.txt`
- `iAnnotateSV/data/profiles/msk/hotspots.txt`, `tumour_suppressors.txt`: one gene per line, no header, source order
- `iAnnotateSV/data/profiles/msk/kinase_domains_hg19_genomic.tsv`: `Chr Start End Refseq_transcriptID HUGO`; rows
  whose gene starts with `#` (genes sv_annotator skips) are dropped and their genes printed
- `iAnnotateSV/data/profiles/msk/oncokb_fusions_2019-01.tsv`: one column `fusion`, `A:B` as in the source
- `iAnnotateSV/data/cytoband/cytoband_hg19.tsv`: `chrom start end arm band`, values unchanged
- `tests/fixtures/sv_annotator/refflat_summary_hg19.tsv`: the rows of `data/refFlat_summary.txt` for `TEST_TRANSCRIPTS`
"""
import ast
import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
MSK = REPO / "iAnnotateSV" / "data" / "profiles" / "msk"
CYTOBAND = REPO / "iAnnotateSV" / "data" / "cytoband" / "cytoband_hg19.tsv"
REFFLAT_FIXTURE = REPO / "tests" / "fixtures" / "sv_annotator" / "refflat_summary_hg19.tsv"
# Transcripts whose coding bounds the tests compare with sv_annotator's.
TEST_TRANSCRIPTS = ("NM_019063", "NM_004304", "NM_005228", "NM_002168", "NM_004327", "NM_005157")
KINASE_COLUMNS = ("Chr", "Start", "End", "Refseq_transcriptID", "HUGO")


def read_constants(path):
    """Top-level names bound to a literal in a Python file, read with `ast`; the file is never run."""
    values = {}
    for node in ast.parse(Path(path).read_text()).body:
        if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
            try:
                values[node.targets[0].id] = ast.literal_eval(node.value)
            except ValueError:  # a call such as pd.read_csv(...), not data
                pass
    return values


def write_table(path, header, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fout:
        for fields in [header, *rows]:
            fout.write("\t".join(str(field) for field in fields) + "\n")


def write_list(path, names):
    path.write_text("".join(name + "\n" for name in names))


def export(src):
    constants = read_constants(src / "main" / "constants.py")
    MSK.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(src / "data" / "REFERENCE_refseq_canonical_transcripts.txt",
                    MSK / "refseq_canonical_transcripts.tsv")
    write_list(MSK / "hotspots.txt", constants["IMPACT_Hotspots"])
    write_list(MSK / "tumour_suppressors.txt", constants["IMPACT_TumourSuppressors"])
    kinase = constants["impact_468_kinase_domain_annotation"]
    rows = list(zip(*(kinase[column] for column in KINASE_COLUMNS)))
    write_table(MSK / "kinase_domains_hg19_genomic.tsv", KINASE_COLUMNS, [r for r in rows if not r[-1].startswith("#")])
    print("dropped kinase genes:", " ".join(dict.fromkeys(r[-1] for r in rows if r[-1].startswith("#"))))
    write_table(MSK / "oncokb_fusions_2019-01.tsv", ("fusion",), [(f,) for f in constants["OncoKb_known_fusions"]])
    ideogram = constants["ideogram_9606_GCF_000001305_13_850_V1"]
    write_table(CYTOBAND, ("chrom", "start", "end", "arm", "band"),
                zip(*(ideogram[column] for column in ("Chr", "Bp_start", "Bp_stop", "Arm", "Band"))))
    with open(src / "data" / "refFlat_summary.txt") as fin:
        header = fin.readline().rstrip("\n").split("\t")
        transcript = header.index("Transcript")
        rows = [line.rstrip("\n").split("\t") for line in fin]
    write_table(REFFLAT_FIXTURE, header, [r for r in rows if r[transcript] in TEST_TRANSCRIPTS])


if __name__ == "__main__":
    export(Path(sys.argv[1]))
