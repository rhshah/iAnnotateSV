# Profiles

A profile sets what a run uses: the transcript tables, the transcript list and the MSK report wording. Name it with `--profile`. The default is `msk`.

## Choose a profile

| Profile | Transcript list | MSK wording | Same output as this 1.7.0 run |
| --- | --- | --- | --- |
| `msk`, the default | none: [auto mode](<https://rhshah.github.io/iAnnotateSV/1.9/guides/transcripts/index.md#auto-mode>) | yes | the default run |
| `msk-legacy` | `profiles/msk/canonical_transcripts.tsv`: sv\_annotator's list, with cv6's transcript where the two differ | yes | `--profile msk -c profiles/msk/canonical_transcripts.tsv` |
| `legacy` | none: auto mode | no | `--profile none` |
| `none` | another name for `legacy` |  |  |
| `default`, opt-in | MANE Select, the [reference set's default list](<https://rhshah.github.io/iAnnotateSV/1.9/reference/reference-sets/index.md#refseq-2026-12>) for the build | no | new in 1.9.0: no 1.7.0 run |

- Use `msk` for sv\_annotator's report wording on the transcripts that the run picks.
- Use `msk-legacy` to match sv\_annotator: its transcripts and its wording ([Match sv\_annotator](<https://rhshah.github.io/iAnnotateSV/1.9/guides/msk-profile/index.md#match-sv_annotator>)).
- Use `legacy` for the gene, site and fact columns without the MSK wording.
- `none` is the name that 1.6.0 and 1.7.0 used to leave out the MSK wording. It gives what `legacy` gives.
- Use `default` for the RefSeq transcripts of the set `refseq-2026-12` and its MANE Select list, without the MSK wording. It is opt-in until 2.0.0: a run without `--profile` uses `msk`.
- `msk`, `msk-legacy` and `legacy` use the reference set `refseq-2015`: the 2015 transcript tables of hg18, hg19 and hg38. `default` uses `refseq-2026-12`, which has hg19 and hg38 only: on hg18 the run stops ([Reference sets](<https://rhshah.github.io/iAnnotateSV/1.9/reference/reference-sets/index.md>)). Its gene names are the ones of its tables, so they can differ from those of a 2015 run.

Each profile is a small file in the package, `data/profiles/NAME/profile.json` ([The manifests](<https://rhshah.github.io/iAnnotateSV/1.9/reference/reference-sets/index.md#the-manifests>)).

## Override the profile

A flag on the command line wins over the profile; no other option does. A file in `IANNOTATESV_DATA_DIR` replaces the package's copy at the same path, a manifest included ([The manifests](<https://rhshah.github.io/iAnnotateSV/1.9/reference/reference-sets/index.md#the-manifests>)). The default repeat file is a `.npz`, so a `.tsv` of your own there does not replace it ([Repeat file formats](<https://rhshah.github.io/iAnnotateSV/1.9/guides/external/index.md#repeat-file-formats>)).

| What the run reads | From, the first that applies |
| --- | --- |
| Transcript table | `-rf`; else the reference set's table for the build that `-r` names |
| Transcript list | `-c`; else none with `-a`; else the profile's list (`default`'s is the set's default list for the build); else none |
| Kinase fallback list | the reference set's list for the build; no flag changes it, `-rf` included |
| MSK wording files | the profile's files; no flag changes them |
| COSMIC files | `-cc` and `-cct`; else the reference set's files |
| Repeat, DGV and UniProt files | `-rr`, `-dgv` and `-u`; else the files of the build |
| Cytoband file | the file of the build; no flag changes it |

### `-a`

- `-a` drops the profile's transcript list, and the run is in auto mode. `--profile msk-legacy -a` gives the output of the default run.
- With `-c`, `-a` is ignored. The log has one warning: `iAnnotateSV: -a is ignored: -c gives the transcript list`.
- `--profile default -a` runs in auto mode on the tables of `refseq-2026-12`.
- `msk` and `legacy` have no list, so `-a` changes nothing with them.

### The warning about auto mode

A profile with the MSK wording logs one warning at the start of a run without a transcript list:

- `--profile msk` without `-c`: `iAnnotateSV: the MSK columns use auto-selected transcripts; pass -c PATH to match sv_annotator`. `PATH` is the installed path of `profiles/msk/canonical_transcripts.tsv`. `--profile msk-legacy` gives the same output as that `-c`.
- `--profile msk-legacy -a`: `iAnnotateSV: the MSK columns use auto-selected transcripts; drop -a to match sv_annotator`.

## The columns

The MSK wording adds four columns: `Note`, `Annotation`, `Position` and `oncokb_sv_type`. A transcript list, the profile's or `-c`, adds two: `kinase_domain1` and `kinase_domain2`. `msk` and `legacy` have a list only with `-c`; `msk-legacy` and `default` have one unless `-a` drops it.

[Output](<https://rhshah.github.io/iAnnotateSV/1.9/reference/output/index.md>) gives the number of columns in each case, in [`PREFIX_functional.txt`](<https://rhshah.github.io/iAnnotateSV/1.9/reference/output/index.md#functional-columns>) and in [`PREFIX_Annotated.txt`](<https://rhshah.github.io/iAnnotateSV/1.9/reference/output/index.md#external-columns>), and lists every column.

## 1.7.0's runs

Each of these 1.7.0 runs has a form in 1.8.0 that writes the same `PREFIX_functional.txt` and `PREFIX_Annotated.txt`, byte for byte:

| 1.7.0 | 1.8.0 |
| --- | --- |
| no `--profile`, or `--profile msk` | the same, or `--profile msk-legacy -a` |
| `--profile msk -c profiles/msk/canonical_transcripts.tsv` | the same, or `--profile msk-legacy` |
| `--profile none` | the same, or `--profile legacy` |

What differs:

- The log. A 1.8.0 run also names its profile, its reference set and the files it reads, with their sha256 ([The run-start log](<https://rhshah.github.io/iAnnotateSV/1.9/reference/reference-sets/index.md#the-run-start-log>)), and has the fit check's lines ([The fit check](<https://rhshah.github.io/iAnnotateSV/1.9/reference/reference-sets/index.md#the-fit-check>)).
- The warnings. The default run, `--profile msk-legacy` and `--profile legacy` warn as their 1.7.0 forms did. `--profile msk-legacy -a` does too, but its MSK warning says to drop `-a`, where 1.7.0 said to pass `-c`. A run with a `-c` list or an `-rf` table of your own can have fit-check warnings. A file in the package's `data` folder does not count as your own: `-c` with `profiles/msk/canonical_transcripts.tsv` from that folder logs its misfits at INFO level, as `--profile msk-legacy` does.
- A gene list of your own that repeats a gene, or has spaces around a cell: 1.8.0 takes the first row of the gene and trims each cell, so the output can differ (D22, [A gene list](<https://rhshah.github.io/iAnnotateSV/1.9/guides/transcripts/index.md#a-gene-list>)).
- From 1.6.0 or 1.6.1, the repeat and DGV columns of some rows differ as well: 1.6.2 fixed them ([Changelog](<https://rhshah.github.io/iAnnotateSV/1.9/changelog/index.md#v162>)).
