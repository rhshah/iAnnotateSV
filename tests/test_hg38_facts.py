from support import HG38_EML4_ALK, RNA_V1, hg38_tx, in_coding_exon, kinase_rows_for, read_tsv, run_cli
import SiteFacts as sf


def test_hg38_msk(tmp_path):
    """An hg38 run that places the kinase domain by hg19 coordinates, so its bases miss ALK's coding exons or the
    Note loses the kinase sentence, or that writes empty cytobands because it did not load the hg38 band file."""
    tx = hg38_tx('NM_004304')
    r = kinase_rows_for(['ALK'])[0]
    ends = [sf.genomic_from_cds(tx, r.cds_from), sf.genomic_from_cds(tx, r.cds_to)]
    assert all(29_100_000 < e < 29_300_000 and in_coding_exon(tx, e) for e in ends)
    run_cli(f'-r hg38 -rf {HG38_EML4_ALK} -i {RNA_V1} -ofp t -o {tmp_path} --rna')
    out = read_tsv(tmp_path / 't_Annotated.txt')
    assert 'includes the kinase domain of ALK' in out.loc[0, 'Note']
    assert (out.loc[0, 'cytoband1'], out.loc[0, 'cytoband2']) == ('p21', 'p23.2')
