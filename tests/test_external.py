import logging
import re

import pandas as pd
import pytest

import AnnotateForDGv as afd
import AnnotateForRepeatRegion as afr


def _sv(chr1, pos1, chr2, pos2):
    return pd.Series({"chr1": chr1, "pos1": pos1, "chr2": chr2, "pos2": pos2})


def test_external_lookups_keep_file_order(tmp_path, caplog):
    """Hits listed in file order even when their starts are not; the first repeat line skipped (D13, kept in 1.6.1),
    and empty and space-only lines, in a CRLF file with no last line end; every field after the end column in the
    repeat label; chr prefixes ignored; the missing-chromosome log line; a malformed repeat file (a short or a long line,
    or both with tabs that add up, too few columns, a start that is not an integer, bytes that are not text) stops the
    run with a message naming the file."""
    rows = ["chr1\t140\t160\tSKIPPED\t1\t+\tz", "chr1\t100\t200\tAluY\t2626\t-\textra",
            "1\t50\t160\tL2a\t1422\t+\tmore", "chr2\t5\t9\tMIR\t300\t+\tx"]
    (tmp_path / "rr.tsv").write_bytes("\r\n".join(rows[:2] + ["", "   "] + rows[2:]).encode())
    repeats = afr.ReadRepeatFile(str(tmp_path / "rr.tsv"), True)
    assert afr.AnnotateRepeatRegion(True, 0, _sv("1", 150, "chr2", 9), repeats) == (
        ["AluY-2626---extra", "L2a-1422-+-more"], ["MIR-300-+-x"])
    with caplog.at_level(logging.INFO):
        assert afr.AnnotateRepeatRegion(True, 0, _sv("1", 145, "3", 1), repeats) == (
            ["AluY-2626---extra", "L2a-1422-+-more"], [])
    assert "Chromosome 3 is not there in the repeat dictionary" in caplog.text
    malformed = {"short.tsv": b"1\t5\t9\tA\t1\t+\n1\t1\t5\tB\n", "long.tsv": b"1\t5\t9\tA\t1\t+\n1\t5\t9\tB\t1\t+\tX\n",
                 "cancel.tsv": b"1\t5\t9\tA\t1\t+\n1\t15\t25\tL2\n1\t12\t30\tMIR\t7\t-\tE1\tE2\n",  # 15 tabs, 3 x 5
                 "narrow.tsv": b"1\t5\n2\t6\n", "start.tsv": b"1\t5\t9\tA\t1\t+\n1\tNA\t9\tB\t1\t+\n",
                 "latin1.tsv": b"1\t5\t9\tCaf\xe9\t1\t+\n"}
    for name, data in malformed.items():
        (tmp_path / name).write_bytes(b"skipped first line\n" + data)
        with pytest.raises(SystemExit, match=re.escape(str(tmp_path / name))):
            afr.ReadRepeatFile(str(tmp_path / name), False)
    dgv = ["chrom\tchromStart\tchromEnd\tname\tvarType", "1\t100\t300\tA\tGain", "1\t150\t160\tB\tLoss",
           "1\t90\t400\tC\tGain"]
    (tmp_path / "dgv.tsv").write_text("\n".join(dgv) + "\n")
    hits = afd.AnnotateDGv(False, 0, _sv("chr1", 155, "1", 400), afd.ReadDGvFile(str(tmp_path / "dgv.tsv"), False))
    assert hits == (["A-Gain", "B-Loss", "C-Gain"], ["C-Gain"])
