import itertools
import logging
import re

import pandas as pd
import pytest

import AnnotateForCosmic as afc
import AnnotateForDGv as afd
import AnnotateForRepeatRegion as afr


def _sv(chr1, pos1, chr2, pos2):
    return pd.Series({"chr1": chr1, "pos1": pos1, "chr2": chr2, "pos2": pos2})


def test_external_lookups_keep_file_order(tmp_path, caplog):
    """Hits listed in file order even when their starts are not; the first repeat line read when it is data (D13,
    fixed in 1.6.2: a file whose one line is the hg19 file's first repeat, AluSp, finds it) and skipped when pandas
    cannot read its start and end as integers (a header), whatever its width; empty and
    space-only lines skipped, in a CRLF file with no last line end; every field after the end column in the repeat
    label; chr prefixes ignored; the missing-chromosome log line; a malformed repeat file (a short or a long line, or
    both with tabs that add up, too few columns, a start that is not an integer, bytes that are not text, a NUL byte, an
    end past int64's range), with or without a header line, stops the run with a message naming the file, and so does
    a DGV file with an end past int64's range; a census gene listed twice, both genes the same, gene names that contain
    `-`; fusion counts from the first row that forms either gene order (1-Y with X forms row 4's 1-Y-X first and row
    0's X-1-Y second, and row 0 wins); a fusion counts file without Counts stops the run with a message naming the
    file."""
    rows = ["chr1\t140\t160\tFirst\t1\t+\tz", "chr1\t100\t200\tAluY\t2626\t-\textra",
            "1\t50\t160\tL2a\t1422\t+\tmore", "chr2\t5\t9\tMIR\t300\t+\tx"]
    hits = ["First-1-+-z", "AluY-2626---extra", "L2a-1422-+-more"]
    for name, header in (("rr.tsv", []), ("rr_header.tsv", ["chrom\tstart\tend"])):
        (tmp_path / name).write_bytes("\r\n".join(header + rows[:2] + ["", "   "] + rows[2:]).encode())
        repeats = afr.ReadRepeatFile(str(tmp_path / name), True)
        assert afr.AnnotateRepeatRegion(True, 0, _sv("1", 150, "chr2", 9), repeats) == (hits, ["MIR-300-+-x"])
    with caplog.at_level(logging.INFO):
        assert afr.AnnotateRepeatRegion(True, 0, _sv("1", 145, "3", 1), repeats) == (hits, [])
    assert "Chromosome 3 is not there in the repeat dictionary" in caplog.text
    (tmp_path / "one.tsv").write_text("1\t16777160\t16777470\tAluSp\t2147\t+\n")  # the hg19 file's first line
    one = afr.ReadRepeatFile(str(tmp_path / "one.tsv"), False)
    assert afr.AnnotateRepeatRegion(False, 0, _sv("1", 16777200, "2", 5), one) == (["AluSp-2147-+"], [])
    malformed = {"short.tsv": b"1\t5\t9\tA\t1\t+\n1\t1\t5\tB\n", "long.tsv": b"1\t5\t9\tA\t1\t+\n1\t5\t9\tB\t1\t+\tX\n",
                 "cancel.tsv": b"1\t5\t9\tA\t1\t+\n1\t15\t25\tL2\n1\t12\t30\tMIR\t7\t-\tE1\tE2\n",  # 15 tabs, 3 x 5
                 "narrow.tsv": b"1\t5\n2\t6\n", "start.tsv": b"1\t5\t9\tA\t1\t+\n1\tNA\t9\tB\t1\t+\n",
                 "latin1.tsv": b"1\t5\t9\tCaf\xe9\t1\t+\n", "nul.tsv": b"1\t0\t10\tA\t1\t+\n1\x00x\t-10\t10\tB\t1\t+\n",
                 "uint64.tsv": b"1\t5\t9\tA\t1\t+\n1\t9\t10000000000000000000\tB\t1\t+\n"}  # read as uint64
    for (name, data), header in itertools.product(malformed.items(), (b"", b"a header line\n")):
        (tmp_path / name).write_bytes(header + data)
        with pytest.raises(SystemExit, match=re.escape(str(tmp_path / name))):
            afr.ReadRepeatFile(str(tmp_path / name), False)
    dgv = ["chrom\tchromStart\tchromEnd\tname\tvarType", "1\t100\t300\tA\tGain", "1\t150\t160\tB\tLoss",
           "1\t90\t400\tC\tGain"]
    (tmp_path / "dgv.tsv").write_text("\n".join(dgv) + "\n")
    hits = afd.AnnotateDGv(False, 0, _sv("chr1", 155, "1", 400), afd.ReadDGvFile(str(tmp_path / "dgv.tsv"), False))
    assert hits == (["A-Gain", "B-Loss", "C-Gain"], ["C-Gain"])
    (tmp_path / "dgv_huge.tsv").write_text("\n".join(dgv + ["1\t5\t10000000000000000000\tD\tGain"]) + "\n")
    with pytest.raises(SystemExit, match=re.escape(str(tmp_path / "dgv_huge.tsv"))):
        afd.ReadDGvFile(str(tmp_path / "dgv_huge.tsv"), False)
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
    for gene1, gene2, expected in (("Y", "X-1", 3), ("B", "A", 2), ("A", "C", None), ("X", "1-Y", 3), ("1-Y", "X", 3)):
        sv = pd.Series({"gene1": gene1, "gene2": gene2})
        assert afc.AnnotateFromCosmicFusionCountsFile(counts, False, 0, sv) == expected
    (tmp_path / "nocounts.tsv").write_text("Gene1\tGene2\nA\tB\n")
    with pytest.raises(SystemExit, match=re.escape(str(tmp_path / "nocounts.tsv"))):
        afc.ReadCosmicFusionCountsFile(str(tmp_path / "nocounts.tsv"))
