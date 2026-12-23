import shutil

from support import HG38_EML4_ALK, MINI_TABLE, RNA_V1, hg38_tx, in_coding_exon, kinase_rows_for, read_tsv, run_cli
import helper as hp
import SiteFacts as sf


def test_hg38_msk(tmp_path, monkeypatch, caplog):
    """An hg38 run that places the kinase domain by hg19 coordinates, so its bases miss ALK's coding exons or the
    Note loses the kinase sentence, or that writes empty cytobands because it did not load the hg38 band file. Its
    second run, the RNA workflow on an Ensembl `-rf` table, catches the kinase domain not placed from the build's
    RefSeq table (here the EML4 and ALK fixture as the data folder's `references/hg38.sv.table.txt`), which leaves
    the MSK columns empty, and a Note that keeps the `(ENST…)` ids in its opening words. Its third run, with that
    table a Git LFS pointer (a clone without LFS), catches the fallback ending an MSK run with RuntimeError instead of
    skipping the table with one warning and gating the ALK row (empty Note)."""
    tx = hg38_tx('NM_004304')
    r = kinase_rows_for(['ALK'])[0]
    ends = [sf.genomic_from_cds(tx, r.cds_from), sf.genomic_from_cds(tx, r.cds_to)]
    assert all(29_100_000 < e < 29_300_000 and in_coding_exon(tx, e) for e in ends)
    (tmp_path / 'data' / 'references').mkdir(parents=True)
    shutil.copy(HG38_EML4_ALK, tmp_path / 'data' / 'references' / 'hg38.sv.table.txt')
    monkeypatch.setenv(hp.DATA_DIR_ENV, str(tmp_path / 'data'))
    run_cli(f'-r hg38 -rf {HG38_EML4_ALK} -i {RNA_V1} -ofp t -o {tmp_path} --rna')
    out = read_tsv(tmp_path / 't_Annotated.txt')
    assert 'includes the kinase domain of ALK' in out.loc[0, 'Note']
    assert (out.loc[0, 'cytoband1'], out.loc[0, 'cytoband2']) == ('p21', 'p23.2')
    run_cli(f'-r hg38 -rf {MINI_TABLE} -i {RNA_V1} -ofp e -o {tmp_path} --rna')
    note = read_tsv(tmp_path / 'e_Annotated.txt').loc[0, 'Note']
    assert note.startswith('Note: The EML4 - ALK fusion involves') and 'includes the kinase domain of ALK' in note
    (tmp_path / 'data' / 'references' / 'hg38.sv.table.txt').write_bytes(hp.LFS_POINTER_START + b'\nsize 1\n')
    caplog.clear()
    run_cli(f'-r hg38 -rf {MINI_TABLE} -i {RNA_V1} -ofp p -o {tmp_path} --rna')
    assert read_tsv(tmp_path / 'p_Annotated.txt').loc[0, 'Note'] == ''
    warnings = [rec.getMessage() for rec in caplog.records if rec.levelname == 'WARNING']
    assert sum('hg38.sv.table.txt is a Git LFS pointer' in w for w in warnings) == 1
