# iAnnotateSV: Annotation of structural variants detected from NGS

Author:   [Ronak H Shah](http://github.com/rhshah)

Contributors :   [Gowtham Jayakumaran](https://github.com/andurill) and [Ian Johonson](https://github.com/ionox0)

Contact:   <rons.shah@gmail.com>

Source code:   <http://github.com/rhshah/iAnnotateSV>

License:   [Apache License 2.0](http://www.apache.org/licenses/LICENSE-2.0)

Wording rules and data from [sv_annotator](https://github.com/andurill/sv_annotator) (commit `de479f1`; the MSK
profile, the hg19 cytobands and a test oracle) are under the MIT License, kept as
`licenses/sv_annotator-LICENSE.txt` (in the wheel: `iAnnotateSV/licenses/`).

[![image](https://img.shields.io/pypi/v/iAnnotateSV.svg)](https://pypi.python.org/pypi/iAnnotateSV)
[![image](https://zenodo.org/badge/18929/rhshah/iAnnotateSV.svg)](https://zenodo.org/badge/latestdoi/18929/rhshah/iAnnotateSV)

iAnnotateSV is a Python library and command-line software toolkit to
annotate structural variants detected from Next Generation
DNA sequencing data. This works for majority is just re-writing of a
tool called dRanger_annotate written in matlab by Mike Lawrence at Broad
Institue. But it also has some additional functionality and control over
the annotation w.r.t the what transcripts to be used for annotation. It
is designed for use with hybrid capture, including both whole-exome and
custom target panels, and short-read sequencing platforms such as
Illumina.

## Citation

We are in the process of publishing a manuscript describing iAnnotateSV
as part of the Structural Variant Detection framework. If you use this
software in a publication, for now, please cite our website
[iAnnotateSV](http://github.com/rhshah/iAnnotateSV).

## Acknowledgements

I would like to thanks Mike Lawrence from Broad Institute for sharing his code and Michael Berger for his insights into the dRanger_annotate tool.

## Required Packages

We require that you install:

python: [v3.10](https://www.python.org/downloads/release/)

pandas:  [v2.2.2](http://pandas.pydata.org/)

openpyxl:  [v3.1.5](https://pypi.python.org/pypi/openpyxl/)

coloredlogs:  [v15.0.1](https://pypi.python.org/pypi/coloredlogs)

## Utilities

[Generate Fusion Peptides](./generate_fusion_peptides/README.md) - Helen
Xie

## Quick Usage

To run the tests (from a clone of the repository, after `poetry install`): `python -m pytest tests -q`.

Else To Run:

- If you want to run with default options:

    ```bash
    python /path/to/iAnnotateSV.py -i svFile.txt -ofp outputfilePrefix -o /path/to/output/dir -r hg19 -d 3000
    ```

- If you want to run with your own transcripts:

    ```bash
    python path/to/path/to/iAnnotateSV.py -i svFile.txt -ofp outputfilePrefix -o /path/to/output/dir -r hg19 -d 3000 -c canonicalTranscripts.txt
    ```

## MSK profile and new columns

Every run appends new columns after the existing ones in `_functional.txt` and `_Annotated.txt`: facts (SV type, c.
positions, cytobands, OncoKB status) and, from the MSK profile, `Note`, `Annotation`, `Position` and
`oncokb_sv_type`. [`output-contract.md`](https://github.com/rhshah/iAnnotateSV/blob/master/.agents/rules/output-contract.md)
describes each column.

- The MSK profile is on by default; `--profile none` leaves out its four columns.
- To match [sv_annotator](https://github.com/andurill/sv_annotator), pass
  `-c iAnnotateSV/data/profiles/msk/canonical_transcripts.tsv`. Without `-c`, a warning prints the installed path.
- Promoter sites (`-d`, default 3000) are only the bases upstream of a transcript's transcription start, and their
  distance is from it (D17). sv_annotator called both flanks of a transcript promoter and measured from `txStart`, so
  its promoter site text can differ: a breakpoint past a gene's 3' end is not a promoter here, and a minus-strand
  promoter reads, for example, `Promoter of TERT(-):6bp` where sv_annotator printed `42Kb`. sv_annotator also counted
  every promoter as part of its gene in the fusion text; between two genes, a promoter on the side that keeps the
  gene's 5' end is no fusion partner here (D19), and such a row's fusion is `-`, unless
  another isoform of the gene on the same chromosome and strand holds the breakpoint in its body.
- OncoKB: pass `--oncokb-token TOKEN` or set `ONCOKB_TOKEN`; `--oncokb-url` must be `https://`. Each query sends only
  the two gene names, the SV type, whether iAnnotateSV calls the SV a functional fusion, and the query's index in its
  batch: no positions, no sample or patient data. With no token the OncoKB columns are empty and the MSK wording uses
  the bundled January 2019 fusion list.
- The wording rules and MSK profile lists come from sv_annotator (MIT License,
  `licenses/sv_annotator-LICENSE.txt`).

## RNA fusions

- Run with `--rna --no-external -r hg38 -rf iAnnotateSV/data/references/ensembl_hg38.sv.table.txt.gz`.
  With `--no-external` only `_functional.txt` is written (with `-c` its two kinase-domain columns are empty).
- The MSK columns need no `-c` here. Auto mode takes each breakpoint's lowest-zone transcript, then the nearest site,
  so a junction comes before an intron of another isoform. The MSK list
  (`iAnnotateSV/data/profiles/msk/canonical_transcripts.tsv`) names RefSeq transcripts, which the Ensembl table lacks,
  so with it each breakpoint only falls back to its lowest-zone transcript (one warning each). An SV whose two coding
  breakpoints land on two transcripts of one gene gets empty MSK columns and one warning; to choose its transcripts,
  pass `-c` Ensembl ids, as a gene list or a breakpoint file.
- Positions are the exon-boundary bases, as STAR-Fusion and Arriba report them.
- Strands: the 5′ partner has `str = 0` if its gene is on `+`, else `1`; the 3′ partner has `str = 1` if `+`, else `0`.
- Without `--no-external`, an hg38 run also writes the `_Annotated` files; their repeat and DGV columns (and, with
  `-c`, the kinase-domain columns) stay empty, with one warning per missing file, until hg38 data is added (roadmap L4).
