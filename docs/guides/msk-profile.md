# MSK profile and OncoKB

Add sv_annotator's report wording and OncoKB's answer to each SV, and match sv_annotator's output.

## The appended columns

A run appends 13 columns after all the other columns, 9 with `--profile legacy` (or `none`), in
`PREFIX_functional.txt` and in `PREFIX_Annotated.txt`. In `PREFIX_Annotated.txt` they come after the 10 external
columns.

| Columns | Written |
|---|---|
| `svtype`, `cdna1`, `cdna2`, `cytoband1`, `cytoband2` | always |
| `oncokb_known_fusion`, `oncokb_oncogenic`, `oncokb_highest_level` | always; empty without an OncoKB token |
| `oncokb_source` | always; empty with `--profile legacy` (or `none`) and no OncoKB answer |
| `Note`, `Annotation`, `Position`, `oncokb_sv_type` | with `--profile msk`, the default, or `msk-legacy` |

- The run computes all 13 on the transcript that it chose for each site, the one that `site1` and `site2` describe.
- A row with a `-` breakpoint, such as one on chromosome `MT`, has all 13 cells empty.
- [Output](../reference/output.md#functional-columns) gives the meaning of each column, with an example.

## Choose the profile

`--profile` names the profile. Two profiles write the MSK wording:

| Value | Effect |
|---|---|
| `msk` | The default. The run writes `Note`, `Annotation`, `Position` and `oncokb_sv_type` in sv_annotator's wording, on the transcripts that it picks. |
| `msk-legacy` | The same wording, on the transcripts of sv_annotator's list ([Match sv_annotator](#match-sv_annotator)). |
| `legacy` | The run leaves out these four columns. The 9 fact columns stay. |
| `none` | Another name for `legacy`. |

[Profiles](profiles.md) compares the profiles and the flags that override them.

The MSK wording's files are in `data/profiles/msk/` of the package: the transcript list, the hotspot and
tumour-suppressor genes, the kinase domains and the OncoKB fusion list of January 2019
([Data files](../reference/data.md)). `msk` and `msk-legacy` both read them.

## Match sv_annotator

The MSK columns describe the transcripts that the run picked. To use sv_annotator's transcripts, run the profile
`msk-legacy`:

```bash
python "$pkg/iAnnotateSV.py" -r hg19 -i svs.txt --profile msk-legacy -ofp sample -o out  # (1)!
```

1. `$pkg` is the package folder ([Install](../get-started/install.md#call-the-command-line)).

- `msk-legacy` reads the list `data/profiles/msk/canonical_transcripts.tsv`. It gives the same output as
  `--profile msk -c "$pkg/data/profiles/msk/canonical_transcripts.tsv"`.
- The list names sv_annotator's RefSeq transcript for each gene. Where cv6 names another transcript, the list takes
  cv6's.
- Without a list, the run picks each transcript itself ([Auto mode](transcripts.md#auto-mode)). With `--profile msk`,
  the log then has one warning that prints the installed path of the list
  ([The warning about auto mode](profiles.md#the-warning-about-auto-mode)).
- In auto mode, the two coding breakpoints of an SV within one gene can fall on two transcripts of that gene. The
  four profile columns of that SV are then empty, and one warning says to give `-c` with one transcript of the gene
  that covers both (D16).
- With the list, a breakpoint that two listed genes cover takes the first gene with an exon, intron or UTR hit
  ([A gene list](transcripts.md#a-gene-list)). Where genes overlap, a gene and its site can differ from
  sv_annotator's: on its test SV 37, `gene2` is MAP1A here and RNU6-28P in sv_annotator's output.
- [`tests/fixtures/sv_annotator/known_differences.tsv`](https://github.com/rhshah/iAnnotateSV/blob/develop/tests/fixtures/sv_annotator/known_differences.tsv)
  lists every difference from sv_annotator's own output in `Note`, `Annotation` and `Position`, on its 157 test SVs.

## Promoters differ from sv_annotator

- A promoter is the `-d` bases upstream of a transcript's transcription start, 3000 by default. The site text gives
  the distance from the transcription start (D17, [Promoters](../concepts/sites-and-zones.md#promoters)).
- sv_annotator called both flanks of a transcript a promoter, and measured the distance from `txStart`. So its
  promoter site text can differ:
    - a breakpoint past a gene's 3′ end is not a promoter here;
    - a promoter of a `-` gene can read `Promoter of TERT(-):6bp from tx start` here, where sv_annotator printed
      `42Kb`.
- sv_annotator counted every promoter as part of its gene in the `fusion` text. Here, between two genes, a promoter
  on the side that keeps the gene's 5′ end is no fusion partner, and the row's `fusion` is `-` (D19). The exception is
  a breakpoint that another transcript of the gene, on the same chromosome and strand, holds in its body
  ([A promoter on the 5′ side](../concepts/fusions-and-frame.md#promoter-on-the-5-side)).
- `Note`, `Annotation` and `Position` do not change with D19.

## When the profile columns are empty

The four profile columns are empty, and the log has one warning that names the SV, in each case where sv_annotator
stopped:

- neither gene is on the MSK panel;
- no breakpoint is both on the panel and coding;
- a translocation site has no single cytoband;
- a coding site has no transcript model, or no exon or intron number;
- the `fusion` text names other genes;
- the CDKN2A isoforms are not resolved.

Two more cases are new in iAnnotateSV:

- a coding site in a kinase gene whose kinase domain is not placed ([Kinase domains](#kinase-domains));
- an SV with both breakpoints coding in one gene, but on two of its transcripts
  ([Match sv_annotator](#match-sv_annotator)).

## Kinase domains

- The MSK profile holds the kinase domain of each kinase gene as coding c. numbers, in
  `profiles/msk/kinase_domains_cds.tsv`.
- Once per run, the run places each domain on the build in use, on the transcript that the profile names for the
  gene. So the kinase sentence of the `Note` works on hg19 and on hg38.
- Where the transcript table in use lacks that transcript, as the Ensembl table of the [RNA workflow](rna.md) does,
  the run places the domain on the table of the profile's reference set for the build,
  `references/BUILD.sv.table.txt` ([Reference sets](../reference/reference-sets.md)).
- A RefSeq table that is missing, or a Git LFS pointer in a clone without LFS, is skipped with one warning that names
  it. The run goes on.
- Where neither table has the transcript, the domain is not placed. An SV with a coding site in that gene gets empty
  profile columns, and one warning says to give `-rf` a table that has the transcript.
- These domains are not the `kinase_domain1` and `kinase_domain2` columns. Those come from the UniProt file, with a
  transcript list only ([Kinase domains](external.md#kinase-domains)).

## Give an OncoKB token

The three OncoKB value columns need an OncoKB API token. Set it in the environment variable `ONCOKB_TOKEN`:

```bash
read -rs ONCOKB_TOKEN && export ONCOKB_TOKEN  # (1)!
python "$pkg/iAnnotateSV.py" -r hg19 -i svs.txt --profile msk-legacy -ofp sample -o out
```

1. Reads the token without showing it, so it stays out of the terminal and the shell history.

- `--oncokb-token TOKEN` gives the token on the command line instead. Without it, the run reads `ONCOKB_TOKEN`.
- The run never logs the token, and no message quotes it.
- `--oncokb-url` names the OncoKB endpoint, `https://www.oncokb.org/api/v1/annotate/structuralVariants` by default.
  The URL must start with `https://`. Any other URL stops the run before it writes anything, and the message quotes
  neither the URL nor the token.
- One OncoKB lookup covers the run: the unique queries, 100 to a request.
- A failed request leaves the OncoKB columns of its rows empty, and the log has one warning.
- OncoKB is the only network call of a run.

### What a query sends

Each query holds only these four values:

- the two gene names: the partners in `{A:B}` of the `fusion` text, else `gene1` and `gene2`;
- the SV type, the value of `svtype`;
- whether iAnnotateSV calls the SV a functional fusion: `fusion` starts with `Protein Fusion` or
  `Transcript Fusion`;
- the query's index in its request, 0 to 99.

A query holds no position and no sample or patient identifier.

### Without a token

- `oncokb_known_fusion`, `oncokb_oncogenic` and `oncokb_highest_level` are empty, and the log has one warning.
- With the MSK wording (`msk` or `msk-legacy`), `oncokb_source` is `fallback-2019-01`. The MSK wording then reads
  the known fusions from the bundled OncoKB list of January 2019, `profiles/msk/oncokb_fusions_2019-01.tsv`.
- The goldens and the [first run](../get-started/first-run.md) are made without a token.

## The SV type

- `svtype` is `DELETION`, `DUPLICATION`, `INVERSION` or `TRANSLOCATION`.
- The run takes it from the SV table's `SV_Type` column, or else its `svtype` column, when the value is a known type
  ([Input](../reference/input.md#rules)). Otherwise it infers the type from the chromosomes and the read strands.
- The MSK wording and the OncoKB query use the same value.

## Builds

- hg19 and hg38 have a cytoband file, so `cytoband1` and `cytoband2` are filled on both. hg18 has none: the two
  columns are empty, and the log has one warning.
- On hg38, the repeat, DGV and UniProt kinase-domain columns stay empty until roadmap L4 ([Builds](builds.md)). The
  MSK profile's kinase domains are placed on hg38 as on hg19.

## Credit

The wording rules, the MSK profile lists and the hg19 cytobands come from
[sv_annotator](https://github.com/andurill/sv_annotator), commit `de479f1`, under the MIT License
([Third-party licences](../about.md#third-party-licences)).

## For agents

The rule file [`output-contract.md`](https://github.com/rhshah/iAnnotateSV/blob/develop/.agents/rules/output-contract.md)
states the appended columns, and [`security.md`](https://github.com/rhshah/iAnnotateSV/blob/develop/.agents/rules/security.md)
what an OncoKB query sends.
