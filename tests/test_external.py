import logging
import re

import numpy as np
import pandas as pd
import pytest

from support import read_tsv
import AddExternalAnnotations as aea
import AnnotateForCosmic as afc
import AnnotateForDGv as afd
import AnnotateForRepeatRegion as afr
import ResourceIntervals


def _sv(chr1, pos1, chr2, pos2):
    return pd.Series({"chr1": chr1, "pos1": pos1, "chr2": chr2, "pos2": pos2})


def test_external_lookups_keep_file_order(tmp_path, caplog):
    """Hits listed in file order even when their starts are not; a repeat file's first line skipped when it is a header,
    whatever its width, and read when it is data (D13, fixed in 1.6.2: the hg19 file's first line, AluSp, alone in a
    file); repeat starts read as 0-based, so the base the file gives as AluSp's start is outside it and the next base
    inside (D20, fixed in 1.6.2), and DGV starts too (D21, fixed in 1.6.2); empty and space-only lines skipped, in a
    CRLF file with no last line end; every field after the end column in the repeat label, keeping the file's text (a
    score written `007`, a column of `TRUE` and `false`) where pandas 3 reads such columns as numbers and booleans; chr
    prefixes ignored; the missing-chromosome log line; a malformed repeat file (lines of different widths, even when
    their tabs add up, a start that is not an integer, bytes that are not text, a NUL byte, an end past int64's range, a
    start of int64's maximum; its first line checked like the rest) stops the run with a message naming the file, and so does a DGV file with an
    end past int64's range, or a `.npz` of another format; a census gene listed twice, both genes the same, gene names that contain `-`; fusion counts
    from the first row that forms either gene order (1-Y with X forms row 4's 1-Y-X first and row 0's X-1-Y second, and
    row 0 wins); a fusion counts file without Counts stops the run with a message naming the file; through
    AddExternalAnnotations, a missing `-r` hg19_repeatRegion.tsv with a `.npz` beside it reads the `.npz`, with one
    warning naming it (R8), one that exists is read as text, and one with no `.npz` stops the run naming it."""
    rows = ["chrom\tstart\tend", "chr1\t140\t160\tFirst\t007\t+\tTRUE", "chr1\t100\t200\tAluY\t2626\t-\tfalse",
            "1\t50\t160\tL2a\t1422\t+\tTrue", "chr2\t5\t9\tMIR\t300\t+\tFALSE"]
    hits = repeat_hits = ["First-007-+-TRUE", "AluY-2626---false", "L2a-1422-+-True"]
    (tmp_path / "rr.tsv").write_bytes("\r\n".join(rows[:3] + ["", "   "] + rows[3:]).encode())
    repeats = afr.ReadRepeatFile(str(tmp_path / "rr.tsv"), True)
    assert afr.AnnotateRepeatRegion(True, 0, _sv("1", 150, "chr2", 9), repeats) == (hits, ["MIR-300-+-FALSE"])
    with caplog.at_level(logging.INFO):
        assert afr.AnnotateRepeatRegion(True, 0, _sv("1", 145, "3", 1), repeats) == (hits, [])
    assert "Chromosome 3 is not there in the repeat dictionary" in caplog.text
    (tmp_path / "one.tsv").write_text("1\t16777160\t16777470\tAluSp\t2147\t+\n")  # the hg19 file's first line
    one = afr.ReadRepeatFile(str(tmp_path / "one.tsv"), False)
    assert afr.AnnotateRepeatRegion(False, 0, _sv("1", 16777161, "1", 16777160), one) == (["AluSp-2147-+"], [])
    malformed = {"short.tsv": b"chrom\tstart\tend\n1\t5\t9\tA\t1\t+\n1\t1\t5\tB\n",  # widths of the lines after it
                 "first.tsv": b"1\t5\t9\tA\t1\t+\n1\t1\t5\tB\t1\n",  # no header: the first line's width counts (D13)
                 "cancel.tsv": b"1\t5\t9\tA\t1\t+\n1\t15\t25\tL2\n1\t12\t30\tMIR\t7\t-\tE1\tE2\n",  # 15 tabs, 3 x 5
                 "start.tsv": b"1\t5\t9\tA\t1\t+\n1\tNA\t9\tB\t1\t+\n",
                 "latin1.tsv": b"1\t5\t9\tCaf\xe9\t1\t+\n", "nul.tsv": b"1\t0\t10\tA\t1\t+\n1\x00x\t-10\t10\tB\t1\t+\n",
                 "uint64.tsv": b"1\t9\t10000000000000000000\tB\t1\t+\n1\t5\t9\tA\t1\t+\n",  # end past int64, on line 1
                 "max.tsv": b"1\t9223372036854775807\t9223372036854775807\tB\t1\t+\n"}  # the +1 would wrap it (W-017)
    for name, data in malformed.items():
        (tmp_path / name).write_bytes(data)
        with pytest.raises(SystemExit, match=re.escape(str(tmp_path / name))):
            afr.ReadRepeatFile(str(tmp_path / name), False)
    dgv = ["chrom\tchromStart\tchromEnd\tname\tvarType", "1\t100\t300\tA\tGain", "1\t90\t400\tC\tGain"]
    (tmp_path / "dgv.tsv").write_text("\n".join(dgv) + "\n")
    hits = afd.AnnotateDGv(False, 0, _sv("chr1", 101, "1", 90), afd.ReadDGvFile(str(tmp_path / "dgv.tsv"), False))
    assert hits == (["A-Gain", "C-Gain"], [])
    (tmp_path / "dgv_huge.tsv").write_text("\n".join(dgv + ["1\t5\t10000000000000000000\tD\tGain"]) + "\n")
    with pytest.raises(SystemExit, match=re.escape(str(tmp_path / "dgv_huge.tsv"))):
        afd.ReadDGvFile(str(tmp_path / "dgv_huge.tsv"), False)
    np.savez(tmp_path / "format2.npz", format=2, chrom_codes=[0], chrom_names=["1"], start_gaps=[0], lengths=[9],
             label0_codes=[0], label0_names=["A"])
    with pytest.raises(SystemExit, match=re.escape(str(tmp_path / "format2.npz"))):
        afr.ReadRepeatFile(str(tmp_path / "format2.npz"), False)
    census = ["Gene\tf1\tf2\tf3\tf4\tf5\tf6\tf7\tf8\tf9\tf10\tf11\tf12\tf13",
              "GENEA\t\t\t\t5q\t\t\tAML\t\t\t\t\tT\tGENEB",
              "GENEB\t\t\t\t7p\t\t\tALL\t\tX\t\t\tL\tGENEA",
              "GENEA\t\t\t\t5q\t\t\tMDS\t\t\t\t\tT\t"]
    (tmp_path / "cc.tsv").write_text("\n".join(census) + "\n")
    cc = afc.ReadCosmicCensusFile(str(tmp_path / "cc.tsv"))
    entry = lambda site, *f: "\t".join(f"{site}:{x}" if x else " " for x in f)
    assert afc.AnnotateFromCosmicCensusFile(cc, False, 0, pd.Series({"gene1": "GENEB", "gene2": "GENEA"})) == [
        entry("site2", "5q", "AML", "", "T", "GENEB"), entry("site1", "7p", "ALL", "X", "L", "GENEA"),
        entry("site2", "5q", "MDS", "", "T", "")]
    assert afc.AnnotateFromCosmicCensusFile(cc, False, 0, pd.Series({"gene1": "GENEA", "gene2": "GENEA"})) == [
        entry("site1", "5q", "AML", "", "T", "GENEB"), entry("site2", "5q", "AML", "", "T", "GENEB"),
        entry("site1", "5q", "MDS", "", "T", ""), entry("site2", "5q", "MDS", "", "T", "")]
    (tmp_path / "cct.tsv").write_text("Gene1\tGene2\tCounts\nX-1\tY\t3\nY\tX-1\t7\nA\tB\t2\nB\tA\t9\n1\tY-X\t4\n")
    counts = afc.ReadCosmicFusionCountsFile(str(tmp_path / "cct.tsv"))
    for gene1, gene2, expected in (("A", "C", None), ("X", "1-Y", 3), ("1-Y", "X", 3)):
        sv = pd.Series({"gene1": gene1, "gene2": gene2})
        assert afc.AnnotateFromCosmicFusionCountsFile(counts, False, 0, sv) == expected
    (tmp_path / "nocounts.tsv").write_text("Gene1\tGene2\nA\tB\n")
    with pytest.raises(SystemExit, match=re.escape(str(tmp_path / "nocounts.tsv"))):
        afc.ReadCosmicFusionCountsFile(str(tmp_path / "nocounts.tsv"))
    for folder in ("new", "old", "none"):
        (tmp_path / folder).mkdir()
    for folder, source in (("new", "rr.tsv"), ("old", "one.tsv")):  # old's `.npz` holds other rows than its text
        ResourceIntervals.WriteNpz(tmp_path / folder / "hg19_repeatRegion.npz",
                                   *afr.RepeatColumns(str(tmp_path / source)))
    (tmp_path / "old" / "hg19_repeatRegion.tsv").write_bytes((tmp_path / "rr.tsv").read_bytes())
    (tmp_path / "sv.txt").write_text("chr1\tpos1\tchr2\tpos2\tgene1\tgene2\n1\t150\t1\t1\tGENEA\tGENEB\n")

    def external(folder):
        caplog.clear()
        aea.main(command=f"-r {tmp_path / folder / 'hg19_repeatRegion.tsv'} -d {tmp_path / 'dgv.tsv'} "
                         f"-c {tmp_path / 'cc.tsv'} -cct {tmp_path / 'cct.tsv'} -s {tmp_path / 'sv.txt'} "
                         f"-ofp {folder} -o {tmp_path}")
        hit = read_tsv(tmp_path / f"{folder}.txt").loc[0, "repName-repClass-repFamily:-site1"]
        return hit, [r.getMessage() for r in caplog.records if r.levelname == "WARNING"]

    hit, warnings = external("new")
    assert hit == "<=>".join(repeat_hits) and len(warnings) == 1 and "hg19_repeatRegion.npz" in warnings[0]
    assert external("old") == ("<=>".join(repeat_hits), [])
    with pytest.raises(SystemExit, match=re.escape(f"-r file not found: {tmp_path / 'none' / 'hg19_repeatRegion.tsv'}")):
        external("none")
