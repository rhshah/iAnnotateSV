import pytest

from support import MSK, case_rows, facts_kinases, facts_tx, oracle_event
import Cytoband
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
    intron number, which raised TypeError (None + 1) instead of gating, and an intragenic SV whose coding
    breakpoints are on two transcripts of the gene (D16 picks each on its own), whose Note described both isoforms
    ("includes the kinase domain of AXL and does not include the kinase domain of AXL")."""
    ev = oracle_event('8')
    ev.bkp1.gene = ev.bkp2.gene = 'NOT_A_GENE'
    assert MskReport.report(ev, MSK) == ('', '', '', '')
    warnings = [rec.getMessage() for rec in caplog.records if rec.levelname == 'WARNING']
    assert len(warnings) == 1 and '15:90523585>15:90628575' in warnings[0]
    ev = oracle_event('4')
    ev.bkp1.intron = None
    assert MskReport.report(ev, MSK) == ('', '', '', '')
    ev = oracle_event('143')  # an intragenic EGFR duplication
    ev.bkp2.transcript = 'NM_000000'
    caplog.clear()
    assert MskReport.report(ev, MSK) == ('', '', '', '') and 'two of its transcripts' in caplog.text


def test_kinase_domain_from_the_reference():
    """S5: the kinase domain was read only from the kinase table's own transcript at the site, so a kinase gene on
    another transcript (FGFR2 on NM_001144916 without -c) had none and the Note said the SV does not include the
    kinase domain; a domain the reference lacks (an Ensembl table) must gate, never be written as absent."""
    ev = oracle_event('4')
    alk = facts_tx('NM_004304').copy()
    alk['#name'] = 'NM_000000'  # ALK on a transcript the kinase table does not name
    ev.bkp1 = MskReport.make_breakpoint('2', ev.bkp1.pos, 'ALK', alk, 2, Cytoband.load('hg19'), MSK, facts_kinases())
    assert ev.bkp1.kinase == facts_kinases()['ALK', '2'] and 'includes the kinase domain of ALK' in MskReport.report(ev, MSK)[0]
    ev.bkp1.kinase = None
    assert MskReport.report(ev, MSK) == ('', '', '', '')
