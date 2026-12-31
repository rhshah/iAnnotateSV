# Profiles

A profile sets what a run uses: the transcript tables, the transcript list and the MSK report wording. Name it with
`--profile`. The default is `msk`.

## Choose a profile

| Profile | Transcript list | MSK wording | Same output as this 1.6.0 run |
|---|---|---|---|
| `msk`, the default | none: [auto mode](transcripts.md#auto-mode) | yes | the default run |
| `msk-legacy` | `profiles/msk/canonical_transcripts.tsv`: sv_annotator's list, with cv6's transcript where the two differ | yes | `--profile msk -c profiles/msk/canonical_transcripts.tsv` |
| `legacy` | none: auto mode | no | `--profile none` |
| `none` | another name for `legacy` | | |

- Use `msk` for sv_annotator's report wording on the transcripts that the run picks.
- Use `msk-legacy` to match sv_annotator: its transcripts and its wording
  ([Match sv_annotator](msk-profile.md#match-sv_annotator)).
- Use `legacy` for the gene, site and fact columns without the MSK wording.
- `none` is 1.6.0's way to leave out the MSK wording. It gives what `legacy` gives.
- Every profile uses the reference set `refseq-2015`: the 2015 transcript tables of hg18, hg19 and hg38
  ([Reference sets](../reference/reference-sets.md)).

Each profile is a small file in the package, `data/profiles/NAME/profile.json`
([The manifests](../reference/reference-sets.md#the-manifests)).

## Override the profile

A flag on the command line wins over the profile. Nothing else does.

| What the run reads | From, the first that applies |
|---|---|
| Transcript table | `-rf`; else the reference set's table for the build that `-r` names |
| Transcript list | `-c`; else none with `-a`; else the profile's list; else none |
| Kinase fallback list | the reference set's list for the build; no flag changes it, `-rf` included |
| MSK wording files | the profile's files; no flag changes them |
| COSMIC files | `-cc` and `-cct`; else the reference set's files |
| Repeat, DGV and UniProt files | `-rr`, `-dgv` and `-u`; else the files of the build |
| Cytoband file | the file of the build; no flag changes it |

### `-a` { #the-a-flag }

- `-a` drops the profile's transcript list, and the run is in auto mode. `--profile msk-legacy -a` gives the output
  of the default run.
- With `-c`, `-a` is ignored. The log has one warning: `iAnnotateSV: -a is ignored: -c gives the transcript list`.
- `msk` and `legacy` have no list, so `-a` changes nothing with them.

### The warning about auto mode

A profile with the MSK wording logs one warning at the start of a run without a transcript list:

- `--profile msk` without `-c`:
  `iAnnotateSV: the MSK columns use auto-selected transcripts; pass -c PATH to match sv_annotator`. `PATH` is the
  installed path of `profiles/msk/canonical_transcripts.tsv`. `--profile msk-legacy` gives the same output as that
  `-c`.
- `--profile msk-legacy -a`:
  `iAnnotateSV: the MSK columns use auto-selected transcripts; drop -a to match sv_annotator`.

## The columns

The MSK wording adds four columns: `Note`, `Annotation`, `Position` and `oncokb_sv_type`. A transcript list adds two:
`kinase_domain1` and `kinase_domain2`. The number of columns in `PREFIX_functional.txt` and in
`PREFIX_Annotated.txt`:

| Profile | No transcript list | A transcript list, the profile's or `-c` |
|---|---|---|
| `legacy`: no MSK wording | 22 and 32 | 24 and 34 |
| `msk` and `msk-legacy`: the MSK wording | 26 and 36 | 28 and 38 |

- `msk` has a list only with `-c`. `msk-legacy` has one unless `-a` drops it.
- Without an OncoKB answer, `oncokb_source` is `fallback-2019-01` with the MSK wording, and empty with `legacy`.
- [Output](../reference/output.md) lists every column.

## 1.6.0's runs

Each of these 1.6.0 runs has a form in 1.8.0 with the same output:

| 1.6.0 | 1.8.0 |
|---|---|
| no `--profile`, or `--profile msk` | the same, or `--profile msk-legacy -a` |
| `--profile msk -c profiles/msk/canonical_transcripts.tsv` | the same, or `--profile msk-legacy` |
| `--profile none` | the same, or `--profile legacy` |

The log differs: a 1.8.0 run also names its profile, its reference set and the files it reads
([The run-start log](../reference/reference-sets.md#the-run-start-log)).
