"""The fact and MSK profile columns through the command line: where they go, the rows that must leave them empty,
and input written with a `chr` prefix giving the same output (D15)."""
import pandas as pd
import pytest

from support import COLUMNS_1_3, CV6, EDGE_SVS, TEST_DATA, read_tsv, run_cli, use_test_data
import OutputColumns as oc


@pytest.mark.parametrize('profile,canonical', [('msk', CV6), ('none', None)])
def test_output_columns(profile, canonical, tmp_path, monkeypatch, caplog):
    """A new column inserted among the 1.3.0 columns or out of order, in either file, with or without `-c` (spec
    section 4, output rule), or a profile column written with `--profile none`. Also D15: the same SVs written `chr7`
    instead of `7` must give the same cells (chr1/chr2 echo the input as written) and the same warnings; the repeat
    and DGV lookups missed a prefixed chromosome, so their four columns came out empty with one warning per
    breakpoint. The `chr` run is made once, with the msk profile: the other profile adds no break to it (testing.md
    rule 1)."""
    use_test_data(monkeypatch)
    c = f' -c {canonical}' if canonical else ''
    runs = [('t', TEST_DATA)]
    if profile == 'msk':
        svs = read_tsv(TEST_DATA)
        svs[['chr1', 'chr2']] = 'chr' + svs[['chr1', 'chr2']]
        svs.to_csv(tmp_path / 'chr.txt', sep='\t', index=False)
        runs.append(('p', tmp_path / 'chr.txt'))
    warnings = {}
    for prefix, path in runs:
        caplog.clear()
        run_cli(f'-r hg19 -i {path}{c} -ofp {prefix} -o {tmp_path} --profile {profile}')
        warnings[prefix] = [r.getMessage() for r in caplog.records if r.levelname == 'WARNING']
    new = oc.FACT + (oc.PROFILE if profile == 'msk' else [])
    for kind, f in [('functional', 'functional.txt'), ('annotated', 'Annotated.txt')]:
        out = read_tsv(tmp_path / f't_{f}')
        assert list(out.columns) == COLUMNS_1_3[kind, canonical is not None] + new
        if 'p' in warnings:
            pd.testing.assert_frame_equal(read_tsv(tmp_path / f'p_{f}'),
                                          out.assign(chr1='chr' + out.chr1, chr2='chr' + out.chr2))
    assert warnings.get('p', warnings['t']) == warnings['t']


def test_error_rows_and_gating(tmp_path, monkeypatch, caplog):
    """Review Focus 1-3: a `-` site (MT, an unplaced contig) that crashes the run or gets facts; a pair of non-panel
    genes that gets MSK wording or loses its facts; an intergenic site written as a c. position. The input's
    `SV_Type` column: a known type (any case) that loses to the read strands in `svtype` or the Note, or an unknown
    one (CNV) that raises instead of being inferred. Also the run-level messages (the MSK profile without `-c`, no
    OncoKB token, the unknown SV types) missing or repeated. Also output rows reordered or dropped, a duplicated SV
    collapsed into one, and a header-only input that stops the run or gets an Annotated file without the ten
    external columns (DEC-046)."""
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
    given = read_tsv(EDGE_SVS)
    assert out[["chr1", "pos1", "chr2", "pos2"]].equals(given[["chr1", "pos1", "chr2", "pos2"]])
    empty = tmp_path / "empty.txt"
    empty.write_text("\t".join(["chr1", "pos1", "str1", "chr2", "pos2", "str2"]) + "\n")
    run_cli(f"-r hg19 -i {empty} -ofp e -o {tmp_path}")
    for kind, name in [("functional", "e_functional.txt"), ("annotated", "e_Annotated.txt")]:
        assert (tmp_path / name).read_text() == "\t".join(COLUMNS_1_3[kind, False] + oc.FACT + oc.PROFILE) + "\n"
    assert caplog.text.count("does not have any structural variants to annotate") == 1
