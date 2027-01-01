# Reference sets

A reference set names, for each build, the transcript table and the files that go with it. Each profile names one
set ([Profiles](../guides/profiles.md)). The package has two sets: `refseq-2015`, which `msk`, `msk-legacy` and
`legacy` use, and `refseq-2026-12`, which `default` uses.

## Where the files are

The paths are relative to `iAnnotateSV/data/`:

```text
reference_sets/
  refseq-2015/set.json       the set: its files for hg18, hg19 and hg38
  refseq-2026-12/
    set.json                 the set: its files for hg19 and hg38
    hg19.sv.table.txt.gz     the transcript tables
    hg38.sv.table.txt.gz
    hg19.transcripts.tsv     the default lists, MANE Select; also the kinase fallback lists
    hg38.transcripts.tsv
    cosmic/                  the COSMIC files, with the gene names of these tables
profiles/
  msk/profile.json           the msk profile; the MSK wording files are in this folder
  msk-legacy/profile.json    names the files in profiles/msk/
  legacy/profile.json
  default/profile.json
references/                  the 2015 transcript tables that refseq-2015 names
canonicalInfo/               the gene lists; refseq-2015 names canonical_transcripts.txt
cosmic/                      the COSMIC files that refseq-2015 names
```

- The 2015 tables are where they were in 1.6.0, so a path given to `-rf` still works.
- The manifests, `set.json` and `profile.json`, are plain git. A clone has them without an LFS download. The two
  tables of `refseq-2026-12` are in Git LFS; its lists and COSMIC files are plain git ([Builds](../guides/builds.md)).

## refseq-2015

The set's manifest, as the package holds it:

```json
--8<-- "iAnnotateSV/data/reference_sets/refseq-2015/set.json"
```

- The tables are RefSeq transcript tables of about 2015, without versions. Their source is not recorded
  ([Data files](data.md)), beyond what the owner recalls in the description.
- The kinase step reads the kinase fallback list for a gene that a gene list does not name
  ([Kinase domains](../guides/external.md#kinase-domains)).
- The set lists no sources and no default transcript list.

## refseq-2026-12

`scripts/build_reference_set.py` builds this set from pinned downloads. It covers hg19 and hg38.

- The tables hold the `NM_` and `NR_` transcripts of UCSC's `ncbiRefSeqCurated` on chr1-22, X and Y. `#name` is the
  accession without its version. Two columns follow the 12 of the 2015 tables: `accession`, with the version, and
  `mane` (`MANE Select`, `MANE Plus Clinical` or empty).
- The default list of a build is its MANE Select transcripts, by the table's gene names. It is the kinase fallback
  list too.
- The COSMIC files are the 2015 set's, with gene names translated to the ones of these tables. No count or other text
  changes. A Census `GeneID` counts only when MANE places that gene on the Census row's chromosome.
- The sources are UCSC's two tables and NCBI's MANE v1.5 summary, pinned in `scripts/pins/refseq-2026-12.json`.
  [Data files](data.md) gives their releases, their terms, how each file was built and the row counts.

The manifest, as the package holds it:

??? note "refseq-2026-12/set.json"

    ```json
    --8<-- "iAnnotateSV/data/reference_sets/refseq-2026-12/set.json"
    ```

- `sources`, per build, names each download (url, release, Last-Modified, download date, size and sha256) and each
  input file of the repository (its path there, size and sha256).
- `built_by` is the builder script and its last commit, 7 characters.
- `counts`, per build, is the build report:

    | Key | Holds |
    |---|---|
    | `rows` | the table's rows, by accession prefix |
    | `dropped_prefix`, `dropped_chromosome` | the source rows left out: another prefix, or off chr1-22, X and Y |
    | `mane_select`, `mane_plus_clinical` | how many rows have each mark |
    | `mane_version_differences` | how many MANE accessions the table has at another version |
    | `mane_left_out` | the MANE Select transcripts that the table lacks |
    | `vs_2015` | how many rows are `identical` to, `changed` from and `new` since the 2015 table, and how many of its rows are `gone` |
    | `renamed_genes` | how many different pairs of an old and a new gene name there are, over the accessions that both tables hold |
    | `required` | per list of transcripts that the build requires (here the MSK kinase table): how many it names (`transcripts`), and how many of those it names with a version are at another one in the table (`version_differences`) |
    | `cosmic_untranslated` | the COSMIC symbols that are not gene names of the table |
    | `cosmic_other_chromosome` | the Census symbols whose `GeneID` MANE places on another chromosome |
    | `cosmic_shared_names` | each name that two or more Census symbols share after translation |

### Rebuild the set

Run the two steps from the root of a clone, with the builder committed and unchanged. The 2015 hg19 table is an LFS
file, so fetch it first ([Builds](../guides/builds.md)). `CACHE` is a folder outside the repository, for the
downloads.

```bash
python scripts/build_reference_set.py fetch --pins scripts/pins/refseq-2026-12.json --cache CACHE  # (1)!
python scripts/build_reference_set.py build --name refseq-2026-12 \
    --pins scripts/pins/refseq-2026-12.json --cache CACHE \
    --table-2015 hg19=iAnnotateSV/data/references/hg19.sv.table.txt \
                 hg38=iAnnotateSV/data/references/hg38.sv.table.txt \
    --kinase-table iAnnotateSV/data/profiles/msk/kinase_domains_hg19_genomic.tsv \
    --census iAnnotateSV/data/cosmic/cancer_gene_census.tsv \
    --fusion-counts iAnnotateSV/data/cosmic/cosmic_fusion_counts.tsv \
    --out iAnnotateSV/data/reference_sets  # (2)!
```

1. Downloads each pinned file that `CACHE` lacks, checks its sha256 and records the download in `CACHE/fetch.json`.
   Run it by hand: in this project, each file not downloaded before needs the owner's OK.
2. Reads only `CACHE` and the files given. It writes the folder `refseq-2026-12/` and prints the build report.

- The build stops when a cached file's sha256 differs from its pin, when the builder differs from its last commit,
  and when an input path is not a file of the repository. `set.json` names each input by its path there.
- It also stops, with one line per problem, in each of these cases:
    - A row fails the checks of its structure.
    - A row has the accession, chromosome, strand, exon starts and ends and coding bounds of a 2015 row, but not its
      `txStart`, `txEnd`, `exonCount` and `exonFrames`. The gene name is not compared.
    - A required transcript is not in the table.
    - On hg38, a MANE Select transcript is not in the UCSC source table.
    - A COSMIC symbol takes different names on the two builds.
- The same inputs give the same lists and COSMIC files byte for byte, and the same tables once decompressed. The
  `.gz` tables are the same bytes only with the same zlib: another zlib can compress them differently, which
  changes their sha256 in `set.json`. `set.json` also records the download dates and the server's Last-Modified
  from your `fetch`, and the builder's commit.
- A Python without a certificate store, such as one that uv installed on macOS, fails `fetch` with
  `CERTIFICATE_VERIFY_FAILED`. Set `SSL_CERT_FILE` to a CA bundle. Do not turn certificate verification off.

## The manifests

A manifest is a JSON file. A run reads the manifest of its profile and of that profile's set at the start.

`set.json` has these fields:

| Field | Value |
|---|---|
| `format` | `1` |
| `name` | the folder name |
| `description` | one sentence |
| `builds` | one object per build. Each holds the paths `table`, `kinase_fallback_list`, `cosmic_census` and `cosmic_fusion_counts`, and in a built set `default_list`; `sha256`, the sha256 of each of those files; and `sources`, empty in `refseq-2015`. |
| `built_by` | in a built set only: the builder script and its commit |
| `counts` | in a built set only: the build report, per build |

A built set is one with `built_by`, such as `refseq-2026-12`. It must have `counts` and a `default_list` for each
build; another set has none of the three.

`profile.json` has these fields:

| Field | Value |
|---|---|
| `format` | `1` |
| `name` | the folder name |
| `description` | one sentence |
| `reference_set` | the name of a set |
| `transcript_list` | a path; `"reference-set"` for the set's default list of the build; or `null` for no list |
| `wording` | `null` for no MSK wording, or an object: `rules`, which is `"msk"`; the paths `transcripts`, `hotspots`, `tumour_suppressors`, `kinase_domains_cds` and `oncokb_fallback_fusions`; and `sha256`, the sha256 of each of those five files |

- Each path is relative to `iAnnotateSV/data/`. When the environment variable `IANNOTATESV_DATA_DIR` is set and holds
  the file, the run reads that copy.
- A profile with `"reference-set"` on a set without a default list stops the run; the message says to give a list with
  `-c`.
- Another key, a missing key, a `format` other than `1`, or a file that is not JSON stops the run. The message
  names the manifest, as in `iAnnotateSV: manifest PATH: unknown key KEY`.
- A file that a manifest names and the run reads must exist, or the run stops:
  `iAnnotateSV: manifest PATH: FIELD names FILE, which does not exist`. A Git LFS pointer file stops it too (D12).
- The run checks the wording files at the start. It checks the set's files for its own build only, and only those
  it reads.
- `--profile` takes only the names of the shipped profiles. The manifests are package data, not user files.
- `scripts/check_data.py` checks every manifest before a release: each names files that exist, with the sha256 that
  it gives.

The `msk-legacy` manifest, as the package holds it:

```json
--8<-- "iAnnotateSV/data/profiles/msk-legacy/profile.json"
```

## The run-start log

At the start of a run, the log names the profile, the set and each file that the run reads from them, with its
sha256. Each line is at INFO level. The profile and the set come first. Then come the lines of the table, the
transcript list, the kinase fallback list, the COSMIC files and the wording files, in that order: a `reads` line for a
file from the profile or the set, or the line of the flag that replaced it.

| Line | When |
|---|---|
| `iAnnotateSV: profile NAME: MANIFEST` | always |
| `iAnnotateSV: reference set NAME: MANIFEST` | always |
| `iAnnotateSV: reads FIELD PATH, sha256 HEX` | for each file that the run reads from the profile or the set |
| `iAnnotateSV: -rf replaces the set's table: PATH` | with `-rf` |
| `iAnnotateSV: -c replaces the profile's transcript list: PATH` | with `-c` |
| `iAnnotateSV: -a drops the profile's transcript list` | with `-a`, no `-c`, and a profile that has a list |
| `iAnnotateSV: -cc replaces the set's cosmic_census: PATH` | with `-cc` |
| `iAnnotateSV: -cct replaces the set's cosmic_fusion_counts: PATH` | with `-cct` |

`FIELD` is `table`, `transcript_list`, `default_list`, `kinase_fallback_list`, `cosmic_census`,
`cosmic_fusion_counts` or `wording.NAME`. With `--profile default`, the list's line is `reads default_list`. The run reads, and logs:

- the set's table, unless `-rf` gives one. With the MSK wording and an `-rf` table that lacks one of the kinase
  transcripts (an Ensembl table), the kinase-domain step reads the set's table too, with no line in this log;
- the profile's transcript list (for `default`, the set's default list), unless `-c` or `-a` is given;
- the kinase fallback list, when the run has a transcript list;
- the COSMIC files, unless `--no-external` is given or `-cc` and `-cct` replace them;
- the profile's wording files, when it has the MSK wording.

A file from the package whose sha256 differs from its manifest gets one warning, and the run goes on:
`iAnnotateSV: PATH differs from its manifest MANIFEST: sha256 ACTUAL, expected EXPECTED`. A file read from
`IANNOTATESV_DATA_DIR` is logged with its sha256, but not compared.

## The fit check

Once a run has read the transcript table and the lists, and before it annotates the first SV, the fit check compares
the lists with the table. It reports the names that the table does not have. Each line starts with
`iAnnotateSV: fit check, LABEL: `.

| `LABEL` | It checks | The rest of the line |
|---|---|---|
| `transcript list`, `kinase fallback list` | each listed gene's transcript | `N of TOTAL listed transcripts are not in this table: NAMES; CONSEQUENCE` |
| the same | each listed gene whose transcript the table has under another gene name | `N listed genes have another name in this table: NAMES; the list does not reach them` |
| `panel`, `hotspots`, `tumour suppressors`, `fallback fusions`, `kinase domains` | the gene names of the MSK wording | `N of TOTAL genes are not gene names in this table: NAMES` |
| `kinase domains`, `breakpoint file` | the transcripts of the MSK kinase domains, and of a breakpoint transcript file | `N of TOTAL transcripts are not in this table: NAMES` |

- `CONSEQUENCE` is `their genes fall back to the lowest zone` for the transcript list, and
  `their genes get no kinase domain` for the kinase fallback list.
- Transcripts are compared without their versions (D7).
- A kind with nothing to report writes no line. A misfit never stops the run.

Only your own files get a warning. A file in the package's `data` folder is shipped, also when `-c` or `-rf` names it,
by an absolute or a relative path. A file in `IANNOTATESV_DATA_DIR` that you give with `-c` or `-rf` is your own.

- With `-rf` and a table of your own, every kind is a warning, except the transcripts of the MSK kinase domains.
- With `-c` and a list of your own, the transcript list or the breakpoint file is a warning.
- Every other line is at INFO level. It gives the count, with `(names at DEBUG)` in place of the names; on the two
  lines of a list, `; CONSEQUENCE` or `; the list does not reach them` follows it. These are the known misfits of the
  shipped files, so a run on shipped files only writes no fit-check warning.
- The transcripts of the MSK kinase domains are always at INFO level. The run places a domain whose transcript the
  table lacks on the set's table ([Kinase domains](../guides/msk-profile.md#kinase-domains)).
- A warning names the first 10 in sorted order, then `...` if there are more. After each line, a DEBUG line in the log
  file names all of them.

The [first run](../get-started/first-run.md) gives `-c` the shipped cv6 list on hg19. Its fit check logs this line at
INFO level, and the DEBUG line after it names the two genes, `C15orf55 (NUTM1 here)` and `MYCL1 (MYCL here)`:

```text
iAnnotateSV: fit check, transcript list: 2 listed genes have another name in this table (names at DEBUG); the list does not reach them
```

To reach such a gene, list it under the name that the table uses.
