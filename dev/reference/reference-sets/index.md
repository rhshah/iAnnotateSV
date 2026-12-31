# Reference sets

A reference set names, for each build, the transcript table and the files that go with it. Each profile names one set ([Profiles](<https://rhshah.github.io/iAnnotateSV/dev/guides/profiles/index.md>)). The package has one set, `refseq-2015`, and every profile uses it.

## Where the files are

The paths are relative to `iAnnotateSV/data/`:

```text
reference_sets/
  refseq-2015/set.json       the set: its files for hg18, hg19 and hg38
profiles/
  msk/profile.json           the msk profile; the MSK wording files are in this folder
  msk-legacy/profile.json    names the files in profiles/msk/
  legacy/profile.json
references/                  the 2015 transcript tables that refseq-2015 names
canonicalInfo/               the gene lists; refseq-2015 names canonical_transcripts.txt
cosmic/                      the COSMIC files that refseq-2015 names
```

- The 2015 tables are where they were in 1.6.0, so a path given to `-rf` still works.
- The manifests, `set.json` and `profile.json`, are plain git. A clone has them without an LFS download.

## refseq-2015

The set's manifest, as the package holds it:

```json
{
  "format": 1,
  "name": "refseq-2015",
  "description": "RefSeq transcript tables of about 2015, without versions; the owner recalls UCSC's Table Browser as their source.",
  "builds": {
    "hg18": {
      "table": "references/hg18.sv.table.txt",
      "kinase_fallback_list": "canonicalInfo/canonical_transcripts.txt",
      "cosmic_census": "cosmic/cancer_gene_census.tsv",
      "cosmic_fusion_counts": "cosmic/cosmic_fusion_counts.tsv",
      "sha256": {
        "table": "dcafe884e31a4d850c4e3f91d6839a1871b2670ed0b2a3ec469ee9d932614855",
        "kinase_fallback_list": "069bc07961c44b16275c540904efd66db3279b6c06e25672daf860debef6f694",
        "cosmic_census": "9bfcd57090d741e2f0b22a3587d3ffc1c600770afdde9d9b6c0bf6346ce08365",
        "cosmic_fusion_counts": "b10a0e189b6134e6816f472e1d19ef1426683b9fc6556f8a18aa1267fe8c5869"
      },
      "sources": []
    },
    "hg19": {
      "table": "references/hg19.sv.table.txt",
      "kinase_fallback_list": "canonicalInfo/canonical_transcripts.txt",
      "cosmic_census": "cosmic/cancer_gene_census.tsv",
      "cosmic_fusion_counts": "cosmic/cosmic_fusion_counts.tsv",
      "sha256": {
        "table": "e3cb4593f77326b187121a6423f6accce083f2b459713eb878f08f89d6f43b84",
        "kinase_fallback_list": "069bc07961c44b16275c540904efd66db3279b6c06e25672daf860debef6f694",
        "cosmic_census": "9bfcd57090d741e2f0b22a3587d3ffc1c600770afdde9d9b6c0bf6346ce08365",
        "cosmic_fusion_counts": "b10a0e189b6134e6816f472e1d19ef1426683b9fc6556f8a18aa1267fe8c5869"
      },
      "sources": []
    },
    "hg38": {
      "table": "references/hg38.sv.table.txt",
      "kinase_fallback_list": "canonicalInfo/canonical_transcripts.txt",
      "cosmic_census": "cosmic/cancer_gene_census.tsv",
      "cosmic_fusion_counts": "cosmic/cosmic_fusion_counts.tsv",
      "sha256": {
        "table": "837700fc2f43c0174cd5f0e306f056a2217c72d13996ce205d5a5f35ffe5fc08",
        "kinase_fallback_list": "069bc07961c44b16275c540904efd66db3279b6c06e25672daf860debef6f694",
        "cosmic_census": "9bfcd57090d741e2f0b22a3587d3ffc1c600770afdde9d9b6c0bf6346ce08365",
        "cosmic_fusion_counts": "b10a0e189b6134e6816f472e1d19ef1426683b9fc6556f8a18aa1267fe8c5869"
      },
      "sources": []
    }
  }
}
```

- The tables are RefSeq transcript tables of about 2015, without versions. Their source is not recorded ([Data files](<https://rhshah.github.io/iAnnotateSV/dev/reference/data/index.md>)), beyond what the owner recalls in the description.
- The kinase step reads the kinase fallback list for a gene that a gene list does not name ([Kinase domains](<https://rhshah.github.io/iAnnotateSV/dev/guides/external/index.md#kinase-domains>)).
- The set lists no sources and no default transcript list.

## The manifests

A manifest is a JSON file. A run reads the manifest of its profile and of that profile's set at the start.

`set.json` has these fields:

| Field | Value |
| --- | --- |
| `format` | `1` |
| `name` | the folder name |
| `description` | one sentence |
| `builds` | one object per build. Each holds the paths `table`, `kinase_fallback_list`, `cosmic_census` and `cosmic_fusion_counts`; `sha256`, the sha256 of each of those four files; and `sources`, empty in `refseq-2015`. |

`profile.json` has these fields:

| Field | Value |
| --- | --- |
| `format` | `1` |
| `name` | the folder name |
| `description` | one sentence |
| `reference_set` | the name of a set |
| `transcript_list` | a path, or `null` for no list |
| `wording` | `null` for no MSK wording, or an object: `rules`, which is `"msk"`; the paths `transcripts`, `hotspots`, `tumour_suppressors`, `kinase_domains_cds` and `oncokb_fallback_fusions`; and `sha256`, the sha256 of each of those five files |

- Each path is relative to `iAnnotateSV/data/`. When the environment variable `IANNOTATESV_DATA_DIR` is set and holds the file, the run reads that copy.
- Another key, a missing key, a `format` other than `1`, or a file that is not JSON stops the run. The message names the manifest, as in `iAnnotateSV: manifest PATH: unknown key KEY`.
- A file that a manifest names and the run reads must exist, or the run stops: `iAnnotateSV: manifest PATH: FIELD names FILE, which does not exist`. A Git LFS pointer file stops it too (D12).
- The run checks the wording files at the start. It checks the set's files for its own build only, and only those it reads.
- `--profile` takes only the names of the shipped profiles. The manifests are package data, not user files.
- `scripts/check_data.py` checks every manifest before a release: each names files that exist, with the sha256 that it gives.

The `msk-legacy` manifest, as the package holds it:

```json
{
  "format": 1,
  "name": "msk-legacy",
  "description": "The 2015 tables, the MSK list of sv_annotator with cv6 winning, and the MSK wording (sv_annotator parity).",
  "reference_set": "refseq-2015",
  "transcript_list": "profiles/msk/canonical_transcripts.tsv",
  "wording": {
    "rules": "msk",
    "transcripts": "profiles/msk/canonical_transcripts.tsv",
    "hotspots": "profiles/msk/hotspots.txt",
    "tumour_suppressors": "profiles/msk/tumour_suppressors.txt",
    "kinase_domains_cds": "profiles/msk/kinase_domains_cds.tsv",
    "oncokb_fallback_fusions": "profiles/msk/oncokb_fusions_2019-01.tsv",
    "sha256": {
      "transcripts": "ede643d2c143353c6bfb620c9bbfbcb66424b12b59a185a3555e2d7736abb98c",
      "hotspots": "39a5a5501578f3712efbb84a51cf5bd809b01ea8930430d090900d99afd35a8d",
      "tumour_suppressors": "e7fe09eb7a595bb9c0fcd5387ff53f41d3cb1a355d443d8f02de13d87e906ef7",
      "kinase_domains_cds": "8c8addd7833e75a0085f93096304acb3dcfaaa72c4f45cf62160f1257eddff1d",
      "oncokb_fallback_fusions": "b00cd56e2971b264e79c25bf4035c5604c25467b2ac57f2549592a9531a27c56"
    }
  }
}
```

## The run-start log

At the start of a run, the log names the profile, the set and each file that the run reads from them, with its sha256. Each line is at INFO level. The profile and the set come first. Then come the lines of the table, the transcript list, the kinase fallback list, the COSMIC files and the wording files, in that order: a `reads` line for a file from the profile or the set, or the line of the flag that replaced it.

| Line | When |
| --- | --- |
| `iAnnotateSV: profile NAME: MANIFEST` | always |
| `iAnnotateSV: reference set NAME: MANIFEST` | always |
| `iAnnotateSV: reads FIELD PATH, sha256 HEX` | for each file that the run reads from the profile or the set |
| `iAnnotateSV: -rf replaces the set's table: PATH` | with `-rf` |
| `iAnnotateSV: -c replaces the profile's transcript list: PATH` | with `-c` |
| `iAnnotateSV: -a drops the profile's transcript list` | with `-a`, no `-c`, and a profile that has a list |
| `iAnnotateSV: -cc replaces the set's cosmic_census: PATH` | with `-cc` |
| `iAnnotateSV: -cct replaces the set's cosmic_fusion_counts: PATH` | with `-cct` |

`FIELD` is `table`, `transcript_list`, `kinase_fallback_list`, `cosmic_census`, `cosmic_fusion_counts` or `wording.NAME`. The run reads, and logs:

- the set's table, unless `-rf` gives one. With the MSK wording and an `-rf` table that lacks one of the kinase transcripts (an Ensembl table), the kinase-domain step reads the set's table too, with no line in this log;
- the profile's transcript list, unless `-c` or `-a` is given;
- the kinase fallback list, when the run has a transcript list;
- the COSMIC files, unless `--no-external` is given or `-cc` and `-cct` replace them;
- the profile's wording files, when it has the MSK wording.

A file from the package whose sha256 differs from its manifest gets one warning, and the run goes on: `iAnnotateSV: PATH differs from its manifest MANIFEST: sha256 ACTUAL, expected EXPECTED`. A file read from `IANNOTATESV_DATA_DIR` is logged with its sha256, but not compared.

## The fit check

Once a run has read the transcript table and the lists, and before it annotates the first SV, the fit check compares the lists with the table. It reports the names that the table does not have. Each line starts with `iAnnotateSV: fit check, LABEL:`.

| `LABEL` | It checks | The rest of the line |
| --- | --- | --- |
| `transcript list`, `kinase fallback list` | each listed gene's transcript | `N of TOTAL listed transcripts are not in this table: NAMES; CONSEQUENCE` |
| the same | each listed gene whose transcript the table has under another gene name | `N listed genes have another name in this table: NAMES; the list does not reach them` |
| `panel`, `hotspots`, `tumour suppressors`, `fallback fusions`, `kinase domains` | the gene names of the MSK wording | `N of TOTAL genes are not gene names in this table: NAMES` |
| `kinase domains`, `breakpoint file` | the transcripts of the MSK kinase domains, and of a breakpoint transcript file | `N of TOTAL transcripts are not in this table: NAMES` |

- `CONSEQUENCE` is `their genes fall back to the lowest zone` for the transcript list, and `their genes get no kinase domain` for the kinase fallback list.
- Transcripts are compared without their versions (D7).
- A kind with nothing to report writes no line. A misfit never stops the run.

Only your own files get a warning. A file in the package's `data` folder is shipped, also when `-c` or `-rf` names it, by an absolute or a relative path. A file in `IANNOTATESV_DATA_DIR` that you give with `-c` or `-rf` is your own.

- With `-rf` and a table of your own, every kind is a warning, except the transcripts of the MSK kinase domains.
- With `-c` and a list of your own, the transcript list or the breakpoint file is a warning.
- Every other line is at INFO level. It gives the count, with `(names at DEBUG)` in place of the names; on the two lines of a list, `; CONSEQUENCE` or `; the list does not reach them` follows it. These are the known misfits of the shipped files, so a run on shipped files only writes no fit-check warning.
- The transcripts of the MSK kinase domains are always at INFO level. The run places a domain whose transcript the table lacks on the set's table ([Kinase domains](<https://rhshah.github.io/iAnnotateSV/dev/guides/msk-profile/index.md#kinase-domains>)).
- A warning names the first 10 in sorted order, then `...` if there are more. After each line, a DEBUG line in the log file names all of them.

The [first run](<https://rhshah.github.io/iAnnotateSV/dev/get-started/first-run/index.md>) gives `-c` the shipped cv6 list on hg19. Its fit check logs this line at INFO level, and the DEBUG line after it names the two genes, `C15orf55 (NUTM1 here)` and `MYCL1 (MYCL here)`:

```text
iAnnotateSV: fit check, transcript list: 2 listed genes have another name in this table (names at DEBUG); the list does not reach them
```

To reach such a gene, list it under the name that the table uses.
