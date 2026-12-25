import logging

import pandas as pd
import pytest

import AnnotateForDGv as afd
import AnnotateForRepeatRegion as afr


def _sv(chr1, pos1, chr2, pos2):
    return pd.Series({"chr1": chr1, "pos1": pos1, "chr2": chr2, "pos2": pos2})


def test_external_lookups_keep_file_order(tmp_path, caplog):
    """Hits listed in file order even when their starts are not; the first repeat line skipped (D13, kept in 1.6.1);
    every field after the end column in the repeat label; chr prefixes ignored; the missing-chromosome log line; a
    repeat file with a short line stops the read instead of padding it."""
    rows = ["chr1\t140\t160\tSKIPPED\t1\t+\tz", "chr1\t100\t200\tAluY\t2626\t-\textra",
            "1\t50\t160\tL2a\t1422\t+\tmore", "chr2\t5\t9\tMIR\t300\t+\tx"]
    (tmp_path / "rr.tsv").write_text("\n".join(rows) + "\n")
    repeats = afr.ReadRepeatFile(str(tmp_path / "rr.tsv"), True)
    assert afr.AnnotateRepeatRegion(True, 0, _sv("1", 150, "chr2", 9), repeats) == (
        ["AluY-2626---extra", "L2a-1422-+-more"], ["MIR-300-+-x"])
    with caplog.at_level(logging.INFO):
        assert afr.AnnotateRepeatRegion(True, 0, _sv("1", 145, "3", 1), repeats) == (
            ["AluY-2626---extra", "L2a-1422-+-more"], [])
    assert "Chromosome 3 is not there in the repeat dictionary" in caplog.text
    (tmp_path / "ragged.tsv").write_text("\n".join(rows + ["1\t1\t5\tB"]) + "\n")
    with pytest.raises(ValueError, match="different numbers of fields"):
        afr.ReadRepeatFile(str(tmp_path / "ragged.tsv"), False)
    dgv = ["chrom\tchromStart\tchromEnd\tname\tvarType", "1\t100\t300\tA\tGain", "1\t150\t160\tB\tLoss",
           "1\t90\t400\tC\tGain"]
    (tmp_path / "dgv.tsv").write_text("\n".join(dgv) + "\n")
    hits = afd.AnnotateDGv(False, 0, _sv("chr1", 155, "1", 400), afd.ReadDGvFile(str(tmp_path / "dgv.tsv"), False))
    assert hits == (["A-Gain", "B-Loss", "C-Gain"], ["C-Gain"])
