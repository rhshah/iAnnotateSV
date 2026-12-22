import pytest

from support import MSK, case_rows, oracle_event
import MskReport

COLS = ['note', 'annotation', 'position', 'oncokb_sv_type']


@pytest.mark.parametrize('r', case_rows('msk_report'))
def test_msk_report_cases(r):
    """A profile column drifts from sv_annotator's wording on an oracle SV (one row of tests/cases/msk_report.tsv
    each): partners in the wrong order (t(9;22), EML4-ALK), exons read from another transcript (S1), the kinase
    sentence dropped by a lazy `map` (S4), EGFR vIII missed (S6), or the ERG and Archer sentences lost."""
    got = MskReport.report(oracle_event(r.row), MSK)[COLS.index(r.column)]
    assert {'exact': got == r.expected, 'contains': r.expected in got, 'endswith': got.endswith(r.expected)}[r.match]


def test_gating_returns_empty(caplog):
    """Genes off the panel must leave the four profile columns empty with one warning naming the SV: sv_annotator
    raised there, which would drop the row or stop the run. Also an intron site (zone 2) whose transcript gives no
    intron number, which raised TypeError (None + 1) instead of gating."""
    ev = oracle_event('8')
    ev.bkp1.gene = ev.bkp2.gene = 'NOT_A_GENE'
    assert MskReport.report(ev, MSK) == ('', '', '', '')
    warnings = [rec.getMessage() for rec in caplog.records if rec.levelname == 'WARNING']
    assert len(warnings) == 1 and '15:90523585>15:90628575' in warnings[0]
    ev = oracle_event('4')
    ev.bkp1.intron = None
    assert MskReport.report(ev, MSK) == ('', '', '', '')
