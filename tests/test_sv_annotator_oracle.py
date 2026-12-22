"""sv_annotator's own SVs through the command line, against its own Note, Annotation and Position."""
import re

from support import FIXTURES, MSK_CANONICAL, ORACLE, read_tsv, run_cli, use_test_data

KNOWN = FIXTURES / 'sv_annotator' / 'known_differences.tsv'
COLUMNS = {'note': 'Note', 'annotation': 'Annotation', 'position': 'Position'}
CLASSES = re.compile(r'S1_TRANSCRIPT|TX_MODEL|VEP_SHIFT|FIXED:D\d+|NO_STRANDS|ORACLE_EMPTY')


def test_oracle_differences_are_all_listed(tmp_path, monkeypatch):
    """Any oracle Note, Annotation or Position that a change moves away from sv_annotator's output, or back to it,
    without the matching row of known_differences.tsv: the facts, the transcript iAnnotateSV picks or the MSK wording
    drifting on real SVs. The run: hg19 slices, `-c` the MSK canonical list, sv_annotator's own SV type (its input
    gave the type, so the run reads the `svtype` column as it would `SV_Type`), no OncoKB token; a row the run cannot
    take (no read strands) is an `all` difference; sv_annotator's `None` reads as empty."""
    use_test_data(monkeypatch)
    oracle = read_tsv(ORACLE).replace('None', '').set_index('row')
    svs = oracle[oracle.strands != 'none']
    svs[['chr1', 'pos1', 'str1', 'chr2', 'pos2', 'str2', 'svtype']].to_csv(tmp_path / 'svs.txt', sep='\t', index=False)
    run_cli(f'-r hg19 -i {tmp_path / "svs.txt"} -c {MSK_CANONICAL} --profile msk -ofp o -o {tmp_path} --no-external')
    got = read_tsv(tmp_path / 'o_functional.txt').set_index(svs.index)
    got['Note'] = got.Note.str.removeprefix('Note: ')
    mismatches = {(row, 'all') for row in oracle.index.difference(got.index)} | {
        (row, column) for row in got.index for column, name in COLUMNS.items()
        if got.at[row, name] != oracle.at[row, column]}
    known = read_tsv(KNOWN)
    assert all(CLASSES.fullmatch(c) for c in known['class'])
    assert mismatches == set(zip(known.row, known.column))
