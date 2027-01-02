"""Command-line behaviour: the RNA flags, the promoter length -d, the removed -p flag, an unknown build, and the data
paths a run takes: a build that lacks the hg19-only files, and the old repeat file path."""
import os
import re

import pytest
from support import CV6, FIXTURES, GOLDEN, MINI_TABLE, PACKAGE, RNA_IDS, RNA_IDS_TX, RNA_V1, read_tsv, run_cli, use_test_data
import AnnotateForRepeatRegion as afr
import ResourceIntervals


def test_rna_cli(tmp_path, monkeypatch, caplog, capsys):
    """Catches `--rna` not reaching the junction rule through the CLI (the exon-edge base reads as an exon, D2),
    `--no-external` still writing the Annotated file, and an unsupported-chromosome (MT) breakpoint crashing a run
    without `-c` (D6). It also catches a side whose `--rna` restriction keeps no body row (D23: its partner is the MT
    breakpoint) left with an empty choice instead of no restriction, and so annotated on another gene. The next two
    runs, on a table with two overlapping rows named ENST00000318522 and the site on the second (an exon only it has),
    catch the c. position computed on the first row, with and without `-c` (the facts found the transcript again by
    name). The -d runs catch -d having no effect (D17: a breakpoint -d bases
    upstream of a + transcript is its promoter, one base further is not, and -d 0 turns promoters off) and a negative
    or fractional -d accepted instead of stopping the run. The next run catches a -rf table with a txEnd past int64's
    range read as a wrapped number instead of stopping with a message naming the file. The D19 runs (-c lists EML4's
    ENST00000406175, and the breakpoint is in its promoter) catch a 5' side dropped from the fusion although another
    EML4 isoform holds the breakpoint in its body, or kept when the only such rows are on another chromosome or
    strand, or there is none (second SV). The next run catches the same MT crash in a `-c` run (D6),
    a versioned transcript id in a breakpoint file not matching (Review Focus 1), and an id missing from that file
    falling back with no warning naming it. The next (hg19 slices, with the kinase step) catches a breakpoint-mode `-c` file
    crashing the kinase step, which read it as a gene list (D6), and a breakpoint-mode kinase cell not taken from the
    row's own transcript. The next catches a versioned id in a gene-mode `-c` list leaving the kinase cell empty (D7),
    and a user's own `-c` list that misfits the table drawing no fit-check warning (R17).
    The next runs catch `-p` (plotting, removed in 1.5.0) being ignored instead of stopping the run before it writes
    anything, an `--oncokb-url` that is not https accepted, or refused with the token in the message, and a build
    other than hg18, hg19 or hg38 not stopping the run with its message before it writes anything (before 1.8.0 a
    run without `-v` went on; with `-rf` and `--no-external` it wrote output, otherwise it crashed).
    The last four runs (D23: 12:65942693 in an intron of HMGA2 (+) and at an exon edge of ENST00000544279 (-), the
    partner an EML4 3' side) catch, in turn: with a `-c` gene list, a promoter-only row dropped although the list names
    it for a gene with a kept body hit, or the strands not picking the gene; a breakpoint-file transcript overridden by
    the strands; the strands not picking the gene on the auto pick path, or a promoter-only row offering a strand state;
    and a listed side offering the states of rows other than its listed transcript's, or a side whose listed transcript
    is not among its candidates escaping the restriction."""
    run_cli(f"-r hg38 -rf {MINI_TABLE} -i {RNA_V1} -ofp t -o {tmp_path} --rna --no-external")
    out = read_tsv(tmp_path / 't_functional.txt')
    assert out.loc[0, 'site1'] == 'Junction of EML4(+): after exon 13'
    assert out.loc[0, 'fusion'] == 'Protein Fusion: in frame  {EML4:ALK}'
    assert out.loc[1, 'gene2'] == 'ALK'  # the partner of the MT breakpoint, which offers no strand state
    assert not (tmp_path / 't_Annotated.txt').exists()
    (tmp_path / 'dup.txt').write_text(MINI_TABLE.read_text().replace('ENST00000401738', 'ENST00000318522'))
    (tmp_path / 'sv.txt').write_text('chr1\tpos1\tstr1\tchr2\tpos2\tstr2\n2\t42264930\t0\t2\t29223529\t0\n')
    for c in ('', f' -c {CV6}'):
        run_cli(f"-r hg38 -rf {tmp_path / 'dup.txt'} -i {tmp_path / 'sv.txt'}{c} -ofp d -o {tmp_path} --no-external "
                "--profile none")
        out = read_tsv(tmp_path / 'd_functional.txt')
        assert (out.loc[0, 'transcript1'], out.loc[0, 'site1'], out.loc[0, 'cdna1']) == (
            'ENST00000318522', 'Exon 7 of EML4(+)', 'c.679')  # c.667+199 on the first row
    (tmp_path / 'up.txt').write_text('chr1\tpos1\tstr1\tchr2\tpos2\tstr2\n2\t42169253\t0\t2\t42169252\t1\n')
    for d, sites in (('100', ['Promoter of EML4(+):100bp from tx start', 'IGR: 101bp before EML4(+)']),
                     ('0', ['IGR: 100bp before EML4(+)', 'IGR: 101bp before EML4(+)'])):
        run_cli(f"-r hg38 -rf {MINI_TABLE} -i {tmp_path / 'up.txt'} -d {d} -ofp up -o {tmp_path} --no-external "
                "--profile none")
        assert read_tsv(tmp_path / 'up_functional.txt').loc[0, ['site1', 'site2']].tolist() == sites
    for bad in ('-1', '1.5'):
        with pytest.raises(SystemExit):
            run_cli(f"-r hg38 -rf {MINI_TABLE} -i {tmp_path / 'up.txt'} -d {bad} -ofp bad -o {tmp_path}")
        assert 'must be a whole number of bases' in capsys.readouterr().err
    assert not list(tmp_path.glob('bad_*'))
    huge = MINI_TABLE.read_text().replace('\t182695\t184174\t', '\t182695\t10000000000000000000\t')  # a uint64 txEnd
    (tmp_path / 'huge.txt').write_text(huge)
    with pytest.raises(SystemExit, match=re.escape(str(tmp_path / 'huge.txt'))):
        run_cli(f"-r hg38 -rf {tmp_path / 'huge.txt'} -i {tmp_path / 'up.txt'} -ofp huge -o {tmp_path} --no-external")
    (tmp_path / 'eml4.txt').write_text('Gene\tTranscripts\nEML4\tENST00000406175\n')
    (tmp_path / 'p.sv.txt').write_text('chr1\tpos1\tstr1\tchr2\tpos2\tstr2\n'
                                       '2\t42284923\t0\t2\t29223529\t0\n2\t42169253\t0\t2\t29223529\t0\n')
    for place, fused in (('chr2\t+', 'Transcript Fusion {EML4:ALK}'), ('chr2_KI270776v1_alt\t+', '-'), ('chr2\t-', '-')):
        table = MINI_TABLE.read_text()
        for other in ('ENST00000318522', 'ENST00000401738'):  # where the two isoforms with a body at 42284923 sit
            table = table.replace(f'{other}\tchr2\t+', f'{other}\t{place}')
        (tmp_path / 'iso.txt').write_text(table)
        run_cli(f"-r hg38 -rf {tmp_path / 'iso.txt'} -i {tmp_path / 'p.sv.txt'} -c {tmp_path / 'eml4.txt'} -ofp p5 "
                f"-o {tmp_path} --no-external --profile none")
        out = read_tsv(tmp_path / 'p5_functional.txt')
        assert (out.loc[0, 'site1'], out.fusion.tolist()) == ('Promoter of EML4(+):1Kb from tx start', [fused, '-'])
    run_cli(f"-r hg38 -rf {MINI_TABLE} -i {RNA_IDS} -c {RNA_IDS_TX} -ofp ids -o {tmp_path} --rna --no-external")
    out = read_tsv(tmp_path / 'ids_functional.txt')
    assert out.loc[0, 'gene1'] == '-' and out.loc[0, 'fusion'] == '-'  # MT breakpoint
    assert 'breakpoint id mt_1 is not in' in caplog.text  # mt_1 is not in the transcript file
    assert out.loc[1, 'site1'] == 'Junction of EML4(+): after exon 13'  # id 'fusion_1A', versioned transcript
    use_test_data(monkeypatch)
    run_cli(f"-r hg19 -i {FIXTURES / 'kinase_ids.sv.txt'} -c {FIXTURES / 'kinase_ids.transcripts.txt'} -ofp k -o {tmp_path}")
    out = read_tsv(tmp_path / 'k_functional.txt')
    assert out.loc[0, 'kinase_domain2'] == 'Kinase Domain Included' and out.loc[0, 'kinase_domain1'] == ''
    (tmp_path / 'genes.txt').write_text('Gene\tTranscripts\nBRAF\tNM_004333.4\nNOPE\tNM_999999\n')
    caplog.clear()
    run_cli(f"-r hg19 -i {FIXTURES / 'kinase_ids.sv.txt'} -c {tmp_path / 'genes.txt'} -ofp g -o {tmp_path}")
    assert read_tsv(tmp_path / 'g_functional.txt').loc[0, 'kinase_domain2'] == 'Kinase Domain Included'
    assert any('fit check, transcript list: 1 of 2 listed transcripts are not in this table: NOPE NM_999999'
               in r.getMessage() for r in caplog.records if r.levelname == 'WARNING')
    with pytest.raises(SystemExit, match='-p/--plotSV was removed in 1.5.0'):
        run_cli(f"-r hg38 -rf {MINI_TABLE} -i {RNA_V1} -ofp p -o {tmp_path} -p")
    with pytest.raises(SystemExit, match='--oncokb-url: .*https://') as stop:
        run_cli(f"-r hg38 -i {RNA_V1} -ofp p -o {tmp_path} --oncokb-token tok-123 --oncokb-url http://oncokb.example")
    assert 'tok-123' not in str(stop.value) and not list(tmp_path.glob('p_*'))
    with pytest.raises(SystemExit, match='Please enter correct reference file version'):
        run_cli(f"-r hg17 -rf {MINI_TABLE} -i {RNA_V1} -ofp h17 -o {tmp_path} --no-external")
    assert not (tmp_path / 'h17_functional.txt').exists()
    # D23: the two ensembl_hg38 rows at 12:65942693, plus, in each of the other three tables, one literal row: an HMGA2
    # row whose promoter alone holds that site, and on chr2 a '-' row whose promoter alone, or whose body, holds
    # 2:42284923
    both = MINI_TABLE.read_text() + (
        'ENST00000403681\tchr12\t+\t65824482\t65966291\t65825270\t65963292\t5\t65824482,65828000,65838518,65951382,65963244,\t'
        '65825381,65828087,65838569,65951415,65966291,\tHMGA2\t0,0,0,0,0,\n'
        'ENST00000544279\tchr12\t-\t65934776\t65948479\t65948479\t65948479\t3\t65934776,65942637,65948434,\t'
        '65935129,65942693,65948479,\t\t-1,-1,-1,\n')
    for name, extra in (
            ('both', ''),
            ('listed', 'ENST_UPSTREAM\tchr12\t+\t65943000\t65966291\t65966291\t65966291\t1\t65943000,\t65966291,\tHMGA2\t-1,\n'),
            ('promoter', 'ENST_PROMOTER\tchr2\t-\t42280000\t42283000\t42283000\t42283000\t1\t42280000,\t42283000,\t\t-1,\n'),
            ('body', 'ENST_MINUS\tchr2\t-\t42284000\t42286000\t42286000\t42286000\t1\t42284000,\t42286000,\t\t-1,\n')):
        (tmp_path / f'{name}.txt').write_text(both + extra)
    (tmp_path / 'strands.sv.txt').write_text('chr1\tpos1\tstr1\tchr2\tpos2\tstr2\tid1\tid2\n'
                                             '12\t65942693\t0\t2\t42284923\t1\ta\tb\n'
                                             '12\t65942693\t1\t2\t42284923\t1\ta\tb\n')
    (tmp_path / 'hmga2.txt').write_text('Gene\tTranscripts\nHMGA2\tENST_UPSTREAM\n')
    (tmp_path / 'ab.txt').write_text('gene\ttranscript\tid\nHMGA2\tENST00000403681\ta\nEML4\tENST00000318522\tb\n')
    (tmp_path / 'b.txt').write_text('gene\ttranscript\tid\nHMGA2\tENST_NOPE\ta\nEML4\tENST00000318522\tb\n')
    picked, unmoved = ['ENST00000403681', 'ENST00000544279'], ['ENST00000403681', 'ENST00000403681']
    for flags, table, expected in ((f"--rna -c {tmp_path / 'hmga2.txt'}", 'listed', ['ENST_UPSTREAM', 'ENST00000544279']),
                                   (f"--rna -c {tmp_path / 'ab.txt'}", 'both', unmoved),
                                   ('--rna', 'promoter', picked),
                                   (f"--rna -c {tmp_path / 'b.txt'}", 'body', picked)):
        run_cli(f"-r hg38 -rf {tmp_path / table}.txt -i {tmp_path / 'strands.sv.txt'} {flags} -ofp s -o {tmp_path} "
                "--profile none --no-external")
        assert read_tsv(tmp_path / 's_functional.txt').transcript1.tolist() == expected, (flags, table)


def test_data_paths(tmp_path, caplog):
    """Catches an hg38 run that stops on the missing repeat, DGV or UniProt file (D10), drops or reorders a column
    instead of writing it empty, or warns twice (or not at all) for a missing file; a run that skips the fit check, or
    takes the user's own `-rf` table for a shipped one (R17). The second run, on the package's table and cv6 list
    (given by a relative path), catches a package file given with `-c` or `-rf` drawing a fit-check warning. The last run
    catches an `-rr` path to a missing hg19_repeatRegion.tsv with a `.npz` beside it stopping the run, on any build,
    instead of reading the `.npz` with one warning naming it (R8)."""
    run_cli(f"-r hg38 -rf {MINI_TABLE} -i {RNA_V1} -c {CV6} -ofp t -o {tmp_path}")
    out = read_tsv(tmp_path / 't_Annotated.txt')
    assert list(out.columns) == list(read_tsv(GOLDEN / 'hg19_cv6_annotated.tsv').columns)
    empty = ['kinase_domain1', 'kinase_domain2', 'repName-repClass-repFamily:-site1', 'repName-repClass-repFamily:-site2',
             'DGv_Name-DGv_VarType-site1', 'DGv_Name-DGv_VarType-site2']
    assert (out[empty] == '').all().all()
    warnings = [r.getMessage() for r in caplog.records if r.levelname == 'WARNING']
    for f in ['hg38_repeatRegion.npz', 'hg38_DGv_Annotation.tsv', 'hg38.uniprot.spAnnot.table.txt']:
        assert sum(f in w for w in warnings) == 1
    assert sum('fit check, transcript list:' in w for w in warnings) == 1
    caplog.clear()
    shipped = os.path.relpath(PACKAGE / 'data' / 'references' / 'hg38.sv.table.txt')
    run_cli(f"-r hg38 -rf {shipped} -i {RNA_V1} -c {os.path.relpath(CV6)} -ofp s -o {tmp_path} --no-external")
    assert not [r for r in caplog.records if r.levelname == 'WARNING' and 'fit check' in r.getMessage()]
    assert 'fit check, transcript list:' in caplog.text
    (tmp_path / 'new').mkdir()
    (tmp_path / 'rr.tsv').write_text('2\t42295000\t42296000\tAluSp\t2147\t+\n')  # over RNA_V1's first site1
    ResourceIntervals.WriteNpz(tmp_path / 'new' / 'hg19_repeatRegion.npz', *afr.RepeatColumns(str(tmp_path / 'rr.tsv')))
    caplog.clear()
    run_cli(f"-r hg38 -rf {MINI_TABLE} -i {RNA_V1} -rr {tmp_path / 'new' / 'hg19_repeatRegion.tsv'} -ofp b -o {tmp_path}")
    assert read_tsv(tmp_path / 'b_Annotated.txt').loc[0, 'repName-repClass-repFamily:-site1'] == 'AluSp-2147-+'
    warnings = [r.getMessage() for r in caplog.records if r.levelname == 'WARNING']
    assert sum('hg19_repeatRegion.npz' in w for w in warnings) == 1
