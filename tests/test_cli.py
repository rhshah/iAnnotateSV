"""Command-line behaviour: the RNA flags, the removed -p flag, and a build that lacks the hg19-only data files."""
import pytest
from support import CV6, FIXTURES, GOLDEN, MINI_TABLE, RNA_IDS, RNA_IDS_TX, RNA_V1, read_tsv, run_cli, use_test_data


def test_rna_cli(tmp_path, monkeypatch, caplog):
    """Catches `--rna` not reaching the junction rule through the CLI (the exon-edge base reads as an exon, D2),
    `--no-external` still writing the Annotated file, and an unsupported-chromosome (MT) breakpoint crashing a run
    without `-c` (D6). Its second run catches the same crash in a `-c` run (D6), a versioned transcript id in a
    breakpoint file not matching (Review Focus 1), and an id missing from that file falling back with no warning
    naming it. Its third run (hg19 slices, with the kinase step) catches a breakpoint-mode `-c` file crashing the
    kinase step, which read it as a gene list (D6), and a breakpoint-mode kinase cell not taken from the row's own
    transcript. Its fourth run catches a versioned id in a gene-mode `-c` list leaving the kinase cell empty (D7). Its
    last runs catch `-p` (plotting, removed in 1.5.0) being ignored instead of stopping the run before it writes
    anything, and an `--oncokb-url` that is not https accepted, or refused with the token in the message."""
    run_cli(f"-r hg38 -rf {MINI_TABLE} -i {RNA_V1} -ofp t -o {tmp_path} --rna --no-external")
    out = read_tsv(tmp_path / 't_functional.txt')
    assert out.loc[0, 'site1'] == 'Junction of EML4(+): after exon 13'
    assert out.loc[0, 'fusion'] == 'Protein Fusion: in frame  {EML4:ALK}'
    assert out.loc[1, 'gene1'] == '-' and out.loc[1, 'fusion'] == '-'  # MT breakpoint, no -c
    assert not (tmp_path / 't_Annotated.txt').exists()
    run_cli(f"-r hg38 -rf {MINI_TABLE} -i {RNA_IDS} -c {RNA_IDS_TX} -ofp ids -o {tmp_path} --rna --no-external")
    out = read_tsv(tmp_path / 'ids_functional.txt')
    assert out.loc[0, 'gene1'] == '-' and out.loc[0, 'fusion'] == '-'  # MT breakpoint
    assert 'breakpoint id mt_1 is not in' in caplog.text  # mt_1 is not in the transcript file
    assert out.loc[1, 'site1'] == 'Junction of EML4(+): after exon 13'  # id 'fusion_1A', versioned transcript
    use_test_data(monkeypatch)
    run_cli(f"-r hg19 -i {FIXTURES / 'kinase_ids.sv.txt'} -c {FIXTURES / 'kinase_ids.transcripts.txt'} -ofp k -o {tmp_path}")
    out = read_tsv(tmp_path / 'k_functional.txt')
    assert out.loc[0, 'kinase_domain2'] == 'Kinase Domain Included' and out.loc[0, 'kinase_domain1'] == ''
    (tmp_path / 'genes.txt').write_text('Gene\tTranscripts\nBRAF\tNM_004333.4\n')
    run_cli(f"-r hg19 -i {FIXTURES / 'kinase_ids.sv.txt'} -c {tmp_path / 'genes.txt'} -ofp g -o {tmp_path}")
    assert read_tsv(tmp_path / 'g_functional.txt').loc[0, 'kinase_domain2'] == 'Kinase Domain Included'
    with pytest.raises(SystemExit, match='-p/--plotSV was removed in 1.5.0'):
        run_cli(f"-r hg38 -rf {MINI_TABLE} -i {RNA_V1} -ofp p -o {tmp_path} -p")
    with pytest.raises(SystemExit, match='--oncokb-url: .*https://') as stop:
        run_cli(f"-r hg38 -i {RNA_V1} -ofp p -o {tmp_path} --oncokb-token tok-123 --oncokb-url http://oncokb.example")
    assert 'tok-123' not in str(stop.value) and not list(tmp_path.glob('p_*'))


def test_hg38_without_hg19_only_data(tmp_path, caplog):
    """Catches an hg38 run that stops on the missing repeat, DGV or UniProt file (D10), drops or reorders a column
    instead of writing it empty, or warns twice (or not at all) for a missing file."""
    run_cli(f"-r hg38 -rf {MINI_TABLE} -i {RNA_V1} -c {CV6} -ofp t -o {tmp_path}")
    out = read_tsv(tmp_path / 't_Annotated.txt')
    assert list(out.columns) == list(read_tsv(GOLDEN / 'hg19_cv6_annotated.tsv').columns)
    empty = ['kinase_domain1', 'kinase_domain2', 'repName-repClass-repFamily:-site1', 'repName-repClass-repFamily:-site2',
             'DGv_Name-DGv_VarType-site1', 'DGv_Name-DGv_VarType-site2']
    assert (out[empty] == '').all().all()
    warnings = [r.getMessage() for r in caplog.records if r.levelname == 'WARNING']
    for f in ['hg38_repeatRegion.tsv', 'hg38_DGv_Annotation.tsv', 'hg38.uniprot.spAnnot.table.txt']:
        assert sum(f in w for w in warnings) == 1
