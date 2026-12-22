"""The fact and MSK profile columns through the command line: where they go, and the rows that must leave them
empty."""
import pytest

from support import COLUMNS_1_3, CV6, EDGE_SVS, TEST_DATA, read_tsv, run_cli, use_test_data
import OutputColumns as oc


@pytest.mark.parametrize('profile,canonical', [('msk', CV6), ('none', None)])
def test_output_columns(profile, canonical, tmp_path, monkeypatch):
    """A new column inserted among the 1.3.0 columns or out of order, in either file, with or without `-c` (spec
    section 4, output rule), or a profile column written with `--profile none`."""
    use_test_data(monkeypatch)
    c = f' -c {canonical}' if canonical else ''
    run_cli(f'-r hg19 -i {TEST_DATA}{c} -ofp t -o {tmp_path} --profile {profile}')
    new = oc.FACT + (oc.PROFILE if profile == 'msk' else [])
    for kind, f in [('functional', 't_functional.txt'), ('annotated', 't_Annotated.txt')]:
        assert list(read_tsv(tmp_path / f).columns) == COLUMNS_1_3[kind, canonical is not None] + new


def test_error_rows_and_gating(tmp_path, monkeypatch, caplog):
    """Review Focus 1-3: a `-` site (MT, an unplaced contig) that crashes the run or gets facts; a pair of non-panel
    genes that gets MSK wording or loses its facts; an intergenic site written as a c. position. The input's
    `SV_Type` column: a known type (any case) that loses to the read strands in `svtype` or the Note, or an unknown
    one (CNV) that raises instead of being inferred. Also the run-level messages (the MSK profile without `-c`, no
    OncoKB token, the unknown SV types) missing or repeated."""
    use_test_data(monkeypatch)
    run_cli(f'-r hg19 -i {EDGE_SVS} -ofp t -o {tmp_path}')
    out = read_tsv(tmp_path / 't_Annotated.txt')
    error = (out.site1 == '-') | (out.site2 == '-')
    assert error.sum() == 2 and (out.loc[error, oc.FACT + oc.PROFILE] == '').all().all()
    non_panel = out.gene1 == 'PCGF3'
    assert non_panel.sum() == 1 and (out.loc[non_panel, 'Note'] == '').all() and (out.loc[non_panel, 'cdna1'] != '').all()
    assert out.loc[non_panel, 'svtype'].tolist() == ['TRANSLOCATION']
    igr = out[out.site1.str.startswith('IGR')]
    assert igr.cdna1.tolist() == ['chr15:g.90523585'] * 2 and igr.svtype.tolist() == ['DELETION', 'DUPLICATION']
    assert [n[:48] for n in igr.Note] == ['Note: The IDH2 rearrangement is a deletion of ex',
                                          'Note: The IDH2 rearrangement is a duplication of']
    for message in ['the MSK columns use auto-selected transcripts', 'no OncoKB token', "no known SV type for 1 of 3 SVs (values: 'CNV')"]:
        assert caplog.text.count(message) == 1
