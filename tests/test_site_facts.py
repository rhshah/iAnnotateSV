import pytest

from support import as_int, case_rows, facts_tx, kinase_rows_for, refflat_summary_hg19
import Cytoband
import SiteFacts as sf


@pytest.mark.parametrize('r', case_rows('cdna'))
def test_cdna_cases(r):
    """A breakpoint gets the wrong c. position or misses the g. fallback (one row of tests/cases/cdna.tsv each): a
    `-` transcript counted in genomic order, an intron offset taken from the farther exon or off by one, or a
    non-coding or out-of-transcript position written as c."""
    assert sf.breakpoint_cdna(facts_tx(r.tx), r.chrom, int(r.pos)) == r.expected


@pytest.mark.parametrize('r', case_rows('exon_intron'))
def test_exon_intron_cases(r):
    """An exon or intron number counted in genomic order on a `-` transcript, or an intron named after the exon
    that follows it (one row of tests/cases/exon_intron.tsv each)."""
    assert sf.exon_intron(facts_tx(r.tx), int(r.pos)) == (as_int(r.exon), as_int(r.intron))


@pytest.mark.parametrize('r', case_rows('svtype'))
def test_svtype_cases(r):
    """An SV type inferred from breakpoints taken in input order instead of position order, or a given type that
    does not win (one row of tests/cases/svtype.tsv each)."""
    assert sf.sv_type(r.chr1, int(r.str1), r.chr2, int(r.str2), int(r.pos1), int(r.pos2), r.given or None) == r.expected


@pytest.mark.parametrize('r', case_rows('cytoband'))
def test_cytoband_cases(r):
    """A breakpoint gets a neighbouring band, the wrong arm or no band, which breaks the `t(9;22)(q34.12;q11.23)`
    text (one row of tests/cases/cytoband.tsv each)."""
    got = Cytoband.band(Cytoband.load(r.build), r.chrom, int(r.pos))
    assert got == r.expected if r.match == 'exact' else got.startswith(r.expected)


def test_coding_bounds_match_refflat_summary():
    """coding_bounds, which replaces sv_annotator's refFlat_summary.txt, disagrees with it: the last coding exon
    taken at cdsEnd instead of the 3' end of the CDS on a `-` transcript (ALK, IDH2), or a CDS bound left 0-based."""
    summary = refflat_summary_hg19()
    for tx in ['NM_019063', 'NM_004304', 'NM_005228', 'NM_002168', 'NM_004327', 'NM_005157']:
        last, start, end = sf.coding_bounds(facts_tx(tx))
        row = summary.loc[tx]
        assert (str(last), start, end) == (row.last_exon, int(row.pos1), int(row.pos2))


def test_kinase_round_trip_hg19():
    """kinase_domains_cds.tsv read back through genomic_from_cds misses sv_annotator's hg19 genomic kinase range:
    a c. number off by one, or counted from the wrong end on a `-` transcript (ALK)."""
    for r in kinase_rows_for(['ALK', 'ABL1', 'EGFR']):
        tx = facts_tx(r.transcript)
        assert {sf.genomic_from_cds(tx, r.cds_from), sf.genomic_from_cds(tx, r.cds_to)} == {r.start, r.end}
