# Reference sets and profiles: current transcript tables, chosen per run

Date: 2026-12-23. Status: draft for the owner's review. Nothing in it is built yet.
Base: `develop` at 80d786b (after #79: the sv_annotator merge, D15-D19).
Pattern: `2026-12-03-sv-annotation-findings-and-strategy.md` (the "findings spec"). Its D and S IDs keep their meaning here.
Replaces: the MANE-first auto rule that was planned for 1.7.0 and never written, and the findings spec's row "MANE
Select as the transcript set when the MSK profile is off (GRCh38)" (section 4, "Borrowed", N1). D16 stays the rule when
no list applies (P6).

IDs in this spec:

- **P1-P6**: the owner's decisions of 2026-12-23 (section 2). They are not reopened here.
- **R1-R62**: this spec's requirements. Those marked **Proposed** are this spec's own choices; section 16 lists them
  for the owner to confirm at review.
- **Q1-Q3**: open questions for the owner (section 17), asked one at a time.

Plans that implement this, in order (each gets its own step-level plan after this spec is approved; section 18):

1. Profiles on the 2015 tables (no output change for any existing command).
2. The table builder, the first new reference set and the `default` profile (opt-in).
3. The switch: `default` becomes the default; `msk` moves to the new set and list (Q1); the version (Q2).

## 1. Why

- The shipped tables `references/hg19.sv.table.txt` and `hg38.sv.table.txt` hold RefSeq transcripts of about 2015,
  without versions. Their source and build recipe are not recorded (`iAnnotateSV/data/README.md`: "unknown").
- Without `-c`, each breakpoint takes the D16 pick (lowest zone, nearest site, first in table order), whatever
  transcript is canonical.
- A list passed with `-c` meets the table on gene names and accessions. Where the list is newer than the table, the
  pick falls back, often without a word (section 4).
- A MANE-first auto rule was planned to fix the pick without a list. The owner chose instead to ship current tables
  with a list, and to bundle the table, the list and the wording as a **profile** that a run selects (P1-P6).

## 2. Decisions (owner, 2026-12-23)

| ID | Decision |
|---|---|
| P1 | New reference tables become the default. Today's 2015 tables (`references/hg19.sv.table.txt`, `references/hg38.sv.table.txt`) are kept unchanged, as legacy. |
| P2 | A profile bundles everything a run needs: the reference set, the transcript list and the wording. Reference sets are shared folders, named by release; profiles point at a set and never copy it. Each profile has a small manifest, in JSON: Python 3.10, which iAnnotateSV supports, has no `tomllib` (it came in 3.11). The manifest is resolved at run start; the annotation code does not change. |
| P3 | Four profiles, in the table below. |
| P4 | The four MSK wording columns are MSK-only: `Note`, `Annotation`, `Position`, `oncokb_sv_type`. |
| P5 | The kinase columns stay in the middle wherever a list applies, `default` included (owner: "makes it easy to interpret"). This is the layout `-c` already writes (`kinase_domain1` and `kinase_domain2` inserted at positions 9 and 13 by `AnnotationForKinaseDomain.run`), not a new one. So there are two layouts: with a list and without one. |
| P6 | There is no MANE-first auto rule. D16 stays the rule when no list applies. |

The four profiles (P3):

| Profile | Reference set | Transcript list | Kinase columns | MSK wording | What it matches today |
|---|---|---|---|---|---|
| `default` (the default) | new | MANE Select | yes | no | nothing |
| `msk` | new | a new MSK transcript list, which the owner is getting from a colleague (section 15) | yes | yes | nothing |
| `msk-legacy` | 2015 | `profiles/msk/canonical_transcripts.tsv` (sv_annotator's list, cv6 winning) | yes | yes | `--profile msk -c iAnnotateSV/data/profiles/msk/canonical_transcripts.tsv`: sv_annotator parity |
| `legacy` | 2015 | none: the D16 pick | no | no | `--profile none` without `-c` |

The brief calls `legacy` "1.6.0 output without `-c`". 1.6.0's default is `--profile msk`, so its output without `-c` also
carries the wording. The exact 1.6.0 run that `legacy` reproduces is `--profile none` without `-c` (measured, section 5).

## 3. Terms

- **Reference set**: one folder per release that holds, for each build, the transcript table, the default transcript
  list and the kinase fallback list, with a manifest `set.json`.
- **Transcript list**: the file `FindCanonicalTranscript` reads, in the `-c` format (`Gene`, `Transcripts`, and in the MSK
  list `Reported_Transcript` and `IsPanel`). A list with an `id` column is a breakpoint file (one transcript per SV id).
- **Wording**: the MSK profile's four columns, the rules in `MskReport`, and the files they read (panel, hotspots, tumour
  suppressors, kinase domains, the 2019 OncoKB fusion list).
- **Layout**: the columns of `_functional.txt` and `_Annotated.txt`, by name and order.
- **Per-build shared files**: the repeat, DGV, UniProt and cytoband files. They are read by position, so they do not
  depend on the table's release, and stay outside sets.

## 4. How `develop` works today (80d786b, read from the code)

| Part | Today | Where |
|---|---|---|
| `--profile` | `msk` or `none`, default `msk`. It controls only the four wording columns and the `fallback-2019-01` value of `oncokb_source`. | `iAnnotateSV.main`, `Profile.PROFILE_NAMES` |
| Profile files | `Profile.load_profile` reads `profiles/<name>/`: `canonical_transcripts.tsv` (`Gene Transcripts Reported_Transcript IsPanel`, which give the wording its reported names and the panel), `hotspots.txt`, `tumour_suppressors.txt`, `kinase_domains_cds.tsv`, `oncokb_fusions_2019-01.tsv`. | `Profile.py` |
| `msk` without `-c` | One warning: the MSK columns use auto-selected transcripts; pass `-c` with the path of `profiles/msk/canonical_transcripts.tsv`. | `main` |
| Default files | Picked by path pattern from `-r`: `references/<build>.sv.table.txt`, `repeat_region/<build>_repeatRegion.tsv`, `database_of_genomic_variants/<build>_DGv_Annotation.tsv`, `UcscUniprotdomainInfo/<build>.uniprot.spAnnot.table.txt`, `cosmic/cancer_gene_census.tsv`, `cosmic/cosmic_fusion_counts.tsv`. `canonicalInfo/canonical_transcripts.txt` is the kinase step's fallback list for every build. | `main` |
| Overrides | `-rf`, `-rr`, `-dgv`, `-cc`, `-cct`, `-u`, `-c`. No flag sets the kinase fallback list. | `main` |
| `-a/--autoSelect` | No effect: its default is already on, and `-c` turns it off. Only `docs/reference/cli.md` mentions it. | `main` |
| The `-c` pick | `FindCT` keys the list by the table's gene name (`name2`) and compares accessions without their `.N` version. A gene that is not listed, or is listed under another name than the table's: silent fallback to the lowest zone, then the first candidate in table order (no nearest-site step, unlike D16). A listed accession that is not a candidate: one warning, then the same fallback. | `FindCanonicalTranscript.FindCT` |
| Kinase columns | Only with a list. The gene's transcript comes from the `-c` list, else from `canonicalInfo/canonical_transcripts.txt`, and is looked up in the table by accession. So a table and its lists must come from the same release. | `AnnotationForKinaseDomain.run`, `chosenTranscript` |
| MSK kinase domains | Placed from the c. numbers in `kinase_domains_cds.tsv` on the loaded table; for a transcript it lacks, on `references/<build>.sv.table.txt`, a path written in the code. | `MskReport.place_kinase_domains`, `_shipped_table` |
| Read by position | Repeat, DGV, UniProt domains, cytobands: they do not depend on the table's release. | |
| Read by gene name | **COSMIC**: `AnnotateForCosmic` compares `gene1` and `gene2` with the census `Symbol` and with the fusion-count `Gene1`/`Gene2` pairs. A table with newer gene names loses those matches (section 5). The brief listed COSMIC with the positional files; the code reads it by name. | `AnnotateForCosmic` |
| Table format | `#name chrom strand txStart txEnd cdsStart cdsEnd exonCount exonStarts exonEnds name2 exonFrames`; starts 0-based in the file, ends 1-based; unversioned names; only `NM_` and `NR_` (hg19: 40,894 `NM_` and 11,582 `NR_` rows; hg38: 43,793 and 13,043). A non-coding row has `cdsStart = cdsEnd = txEnd` and every frame `-1`. 2,659 hg19 rows and 6,286 hg38 rows are on contigs other than chr1-22, X and Y, which are never annotated. Rows are not sorted (hg19: 14,513 neighbouring rows out of position order). Every module reads the table's columns by name, so a column added at the end is ignored. | the files; `AnnotateEachBreakpoint`, `AnnotationForKinaseDomain`, `MskReport` |

## 5. Measurements (2026-12-23)

**MANE Select against the 2015 tables.** Source: `MANE.GRCh38.v1.5.summary.txt.gz` from the NCBI RefSeq FTP
(`refseq/MANE/MANE_human/current/`), sha256 `d10ace2720681a3b2e0eefd9da4f551274a6b4141ac9bfd6a2565dfb6e9ad55c`, an
owner-approved download that is not in the repo. 19,363 MANE Select genes. hg19 and hg38 agree within 20 genes.

| What | Share (hg19) | What `-c` does with it today |
|---|---|---|
| Accession in the table, same gene name | 85.6% (16,575) | picks the MANE transcript |
| Accession in the table under an older gene name | 5.3% (1,023) | gene not found: silent fallback |
| Accession newer than the table | 6.2% (1,205) | one warning, then the fallback |
| Neither found | 2.9% (560) | silent fallback |

- 17 of the 446 MSK panel genes that have a MANE Select have a MANE transcript that is in neither table: AKT1, FBXW7,
  ROS1, PBRM1, ARID1B, CIC, BRD4, MEN1, MITF, CASP8, CYLD, TCF7L2, MGA, SZT2, FOXP1, DROSHA, CYSLTR2.
- On hg38, only 922 of the 17,618 accessions that match have MANE's exact span. The tables hold 2015 versions, mostly
  with other UTR ends. Exon structure was not measured.
- MSK's list and MANE disagree on 78 of those 446 panel genes (for example KRAS NM_033360, MANE NM_004985). All 478 MSK
  panel transcripts are in the hg19 table.

**COSMIC gene names.** MANE v1.5 Select symbols stand in for current RefSeq names here:

| File | Symbols | Found in the 2015 hg19 table | Of those, not a MANE symbol |
|---|---|---|---|
| `cosmic/cancer_gene_census.tsv` | 522 | 445 | 17: C2orf44, CARS, FAM46C, FGFR1OP, H3F3A, H3F3B, HIST1H3B, HIST1H4I, LHFP, MDS2, MKL1, MLLT4, MUC1, SEPT6, TCL6, WHSC1, WHSC1L1 |
| `cosmic/cosmic_fusion_counts.tsv` | 292 | 286 | 12: C2orf44, CARS, CASC5, CXorf67, KIAA1524, KIAA1598, LHFP, MLLT4, SEPT2, SEPT5, SEPT6, SEPT9 |

On a table with current names, an SV in one of those genes would lose its COSMIC cells (R6, R35).

**Today's goldens under the new profiles.** Runs of `develop` 80d786b on the full hg19 data (Python 3.10.12, pandas
2.2.2, no OncoKB token), compared with `scripts/golden_diff.py` and `cmp`:

- `testData.txt` with `--profile msk -c iAnnotateSV/data/profiles/msk/canonical_transcripts.tsv` (the `msk-legacy`
  configuration) is byte-identical to `hg19_cv6_functional.tsv` and `hg19_cv6_annotated.tsv`, which come from
  `-c canonicalInfo/canonical_transcripts_cv6.txt`.
- `bigTestData.txt` with `--profile none` (the `legacy` configuration) differs from `hg19_auto_*` in exactly two ways,
  in both files: the four wording columns are gone, and `oncokb_source` is empty instead of `fallback-2019-01` on all
  132 rows. No other cell differs.
- `bigTestData.txt` with the `msk-legacy` list differs from `hg19_auto_functional.tsv` in 30 `transcript1` and 28
  `transcript2` cells, among others, and gains the kinase columns. So `hg19_auto` is the output of none of the four
  profiles (R16 and R38 deal with that).

**Wheel size.** A zip of the tracked files under `iAnnotateSV/`, packed as a wheel packs them, is 86,461,070 bytes
today (an estimate; the release's `check_data.py dist` is the gate). The limit is 90,000,000. Today's tables take
3.2 MB (hg19, 52,475 rows) and 3.4 MB (hg38, 56,835 rows) of it. NCBI's GRCh37 release RS_2024_09 lists 67,255 `NM_`
and 21,642 `NR_` transcripts (section 17), so a new table has about 1.7 times today's rows, and two more columns: both
new tables together add an estimated 10 to 13 MB. That is over the limit (R57).

**Tests.** Fast suite today: 154 passed. Budget: 14.4 s of 60; 750 test lines for 2,418 source lines; 33 test functions
of 40; 32 duplicated source lines of 32 (at the cap).

## 6. Profiles and layouts

| Profile | Set | List | `_functional.txt` | `_Annotated.txt` | `oncokb_source` without a live answer |
|---|---|---|---|---|---|
| `legacy` | `refseq-2015` | none | 22: 13 + 9 facts | 32 | empty |
| `default` | new | MANE Select | 24: 15 + 9 facts | 34 | empty |
| `msk` | new | MSK list | 28: 15 + 9 facts + 4 wording | 38 | `fallback-2019-01` |
| `msk-legacy` | `refseq-2015` | `profiles/msk/canonical_transcripts.tsv` | 28 | 38 | `fallback-2019-01` |

- R1. Two layouts (P5). Without a list the 13 base columns have no kinase columns. With a list, from the profile or
  from `-c`, `kinase_domain1` and `kinase_domain2` sit at positions 9 and 13 (15 base columns).
- R2. The wording's four columns come last, in `msk` and `msk-legacy` only (P4). So there are three column sets: 22, 24
  and 28 functional columns.
- R3. Flags change the layout as they do today: `-c` gives any profile a list and the kinase columns; `-a` (R16,
  **Proposed**) takes the profile's list away and the kinase columns with it.

## 7. Reference sets

```
iAnnotateSV/data/
  reference_sets/
    refseq-2015/set.json          points at references/hg18|hg19|hg38.sv.table.txt, which stay where they are
    refseq-YYYY-MM/               a new set (the first one gets its month when it is built)
      set.json
      hg19.sv.table.txt.gz        LFS
      hg38.sv.table.txt.gz        LFS
      hg19.transcripts.tsv        default list: MANE Select, keyed by this table's gene names
      hg38.transcripts.tsv
      cosmic/cancer_gene_census.tsv, cosmic/cosmic_fusion_counts.tsv   gene names translated to this set's (R35)
  profiles/
    default/profile.json
    legacy/profile.json
    msk-legacy/profile.json       points at today's profiles/msk/* files
    msk/profile.json              and today's msk files, which stay here, plus the new list's dated files
  references/, repeat_region/, database_of_genomic_variants/, UcscUniprotdomainInfo/, cytoband/, cosmic/, canonicalInfo/   unchanged
```

- R4. A set is the folder `iAnnotateSV/data/reference_sets/<name>/` with its manifest `set.json`.
- R5. **Proposed.** A set's name is `<source>-<YYYY-MM>`, the month its sources were pinned (`refseq-2027-01` if built
  in January 2027). The manifest records each build's exact releases. One RefSeq release cannot name both builds: the
  GRCh37 and GRCh38 releases differ (section 17). The 2015 tables form the set `refseq-2015`. A name is never reused: a
  new release is a new folder, and an old set stays until a major release removes it.
- R6. A set holds, for each build it covers: the table; the default list (for a new set, MANE Select keyed by that
  table's `name2` for each accession, which removes the "older gene name" fallback of section 5); the kinase fallback
  list (for a new set, the default list itself: MANE Select covers the kinase genes the UniProt step needs); and the
  two COSMIC files with names translated to the set's (R35). **Proposed** for COSMIC: without it, renamed genes lose
  their COSMIC cells (section 5). The values are not changed.
- R7. **Proposed.** `refseq-2015` is a manifest only. It points at `references/hg18.sv.table.txt`,
  `references/hg19.sv.table.txt` and `references/hg38.sv.table.txt` where they are, names
  `canonicalInfo/canonical_transcripts.txt` as the kinase fallback list and today's `cosmic/` files, and has no default
  list. Their bytes and paths do not change (P1), so the paths that users pass to `-rf`, the LFS line of the hg19 table
  and the plain-git exception of the hg18 and hg38 tables (`data-and-lfs.md` rule 2) all stay. Moving them would need a
  decision record and would break those paths.
- R8. The per-build shared files (repeat, DGV, UniProt, cytoband) stay where they are and outside sets; their flags
  and default paths do not change.
- R9. `MskReport._shipped_table` reads the table of the profile's set for the build, not the fixed path
  `references/<build>.sv.table.txt`.
- R10. `references/ensembl_hg38.sv.table.txt.gz` stays an `-rf` file, outside any set. An Ensembl set is out of scope.

## 8. Manifests

- R11. Manifests are JSON, read with the standard library's `json`, and carry `"format": 1`. An unknown key, a missing
  key or a missing file stops the run with a message that names the manifest and the key. Every path is relative to
  `iAnnotateSV/data/` and is read through `helper.DataPath`, so `IANNOTATESV_DATA_DIR` (the test slices) and the
  refusal of Git LFS pointer files apply as they do to every default file today.
- R12. `set.json` fields:

| Field | Value |
|---|---|
| `format` | `1` |
| `name`, `description` | the folder name; one sentence |
| `builds` | an object per build (`hg19`, `hg38`, and `hg18` in `refseq-2015` only) with: `table`; `default_list` (absent in `refseq-2015`); `kinase_fallback_list`; `cosmic_census`, `cosmic_fusion_counts`; for each of those files its `sha256`; and `sources`, a list of `{name, url, release, date, sha256}` for the inputs that built that build's files (empty in `refseq-2015`: unknown) |
| `built_by` | the script and its commit, for example `scripts/build_reference_set.py at abc1234` (absent in `refseq-2015`) |
| `counts` | the builder's summary per build (R34) |

- R13. `profile.json` fields:

| Field | Value |
|---|---|
| `format` | `1` |
| `name`, `description` | the folder name; one sentence |
| `reference_set` | a set's name |
| `transcript_list` | `"reference-set"` (the set's default list for the run's build), a path, an object of paths per build, or `null` (no list) |
| `wording` | `null`, or `{"rules": "msk", "transcripts", "hotspots", "tumour_suppressors", "kinase_domains_cds", "oncokb_fallback_fusions"}`, each a path, with a `sha256` for each. `transcripts` gives the reported names and the panel, as `canonical_transcripts.tsv` does today; it may be the same file as `transcript_list`. `"msk"` is the one rule set there is (`MskReport`) |

- R14. A profile's own files sit next to its `profile.json`; a file shared with another profile is named by path, never
  copied. `msk-legacy` names today's `profiles/msk/*` files, whose paths do not change (1.6.0's CHANGES entry and its
  warning name `profiles/msk/canonical_transcripts.tsv`). The new `msk` files get dated names in `profiles/msk/`, for
  example `canonical_transcripts_2027-01.tsv` and `kinase_domains_cds_refseq-2027-01.tsv`.
- R15. `--profile` takes the four names (and `none`, R49) from a fixed tuple in `Profile.py`; a test checks that the
  tuple equals the folders that hold a `profile.json`.

Two of the four manifests, as they would read:

```json
{"format": 1, "name": "default",
 "description": "Current RefSeq tables and MANE Select transcripts; no MSK wording.",
 "reference_set": "refseq-YYYY-MM", "transcript_list": "reference-set", "wording": null}
```

```json
{"format": 1, "name": "msk-legacy",
 "description": "The 2015 tables, the MSK list of sv_annotator with cv6 winning, and the MSK wording (sv_annotator parity).",
 "reference_set": "refseq-2015",
 "transcript_list": "profiles/msk/canonical_transcripts.tsv",
 "wording": {"rules": "msk",
             "transcripts": "profiles/msk/canonical_transcripts.tsv",
             "hotspots": "profiles/msk/hotspots.txt",
             "tumour_suppressors": "profiles/msk/tumour_suppressors.txt",
             "kinase_domains_cds": "profiles/msk/kinase_domains_cds.tsv",
             "oncokb_fallback_fusions": "profiles/msk/oncokb_fusions_2019-01.tsv",
             "sha256": {"...": "one entry per file"}}}
```

## 9. Resolution at run start

- R16. Precedence. Explicit flags override the profile; nothing else does.

| Input | From, first that applies |
|---|---|
| table | `-rf`; else the set's table for `-r`. A set without that build stops the run (R21). |
| transcript list | `-c` (a gene list or a breakpoint file); else none when `-a` is given (**Proposed**, below); else the profile's list for the build; else none |
| kinase fallback list | the set's, for the build (there is no flag; `-rf` does not change it) |
| wording files | the profile's (no flags) |
| COSMIC files | `-cc`, `-cct`; else the set's |
| repeat, DGV, UniProt, cytoband | the flags; else today's per-build defaults |

  `-a/--autoSelect` (**Proposed**): drops the profile's list, so the D16 pick applies. `-c` wins over `-a`, as today,
  and one warning says that `-a` was ignored. The flag exists and does nothing today (section 4), so no command that
  works today changes meaning. Two reasons:

  1. It keeps 1.6.0's default run (the wording on an auto pick) reachable as `--profile msk-legacy -a`, so the
     `hg19_auto` golden keeps its bytes (R38).
  2. RNA runs on the Ensembl table keep 1.6.0's pick and wording (`--profile msk-legacy -a -rf ... --rna`). Without
     `-a`, a profile's RefSeq list meets an Ensembl table and matches nothing. Every breakpoint then falls back to
     `FindCT`'s lowest zone and first row, not D16, and the kinase columns appear.

- R17. A fit check runs once per run, after the table and the lists are read and before any annotation. It writes one
  warning per kind of misfit, with counts and up to 10 names, and the full list at DEBUG level in the log file:
  - listed transcripts that are not in the table: "17 of 446 listed transcripts are not in this table: AKT1
    NM_001382430, ...; their genes fall back to the lowest zone";
  - listed genes whose transcript the table has under another gene name: "5 listed genes have another name in this
    table: AARS1 (AARS here), ...; the list does not reach them";
  - for a table with versions (R27) and a list with versions, the count of listed versions that differ from the
    table's, at INFO level: "the pick ignores versions";
  - the same checks for the kinase fallback list, for the wording's gene lists (panel, hotspots, tumour suppressors,
    the fallback fusions) and for the kinase table's genes and transcripts;
  - for a breakpoint file, its transcripts that are not in the table.

  A run that fits writes no warning. A misfit never stops the run.
- R18. Provenance: at run start the log gets one INFO line each for: the profile and its manifest path; the set's name
  and each source pin of the run's build; every file the run reads from the profile or the set (table, lists, wording
  files, COSMIC files) with its path and the sha256 of its bytes; and each flag that replaced a profile value.
- R19. A file read from the package data (not from `IANNOTATESV_DATA_DIR`) whose sha256 differs from its manifest gets
  one warning naming it. The run goes on. The release gate checks every manifest (R60).
- R20. 1.6.0's warning "the MSK columns use auto-selected transcripts; pass -c ... to match sv_annotator" stays, for
  a wording profile run with `-a`; its advice becomes "drop -a".
- R21. These stop the run with a message, before anything is written: an unknown profile (argparse); a broken manifest
  (R11); a set without the run's build (the message names `--profile legacy` and `-rf`); `--profile msk` before its list
  ships (R48, if the answer to Q1 is not to wait).
- R22. Only run-start code changes: `Profile.load_profile` reads the manifest, a small new module reads sets and runs the
  fit check, `main` fills the paths, and `MskReport._shipped_table` takes its path (R9). Zones, picks, site text, fusion
  text, the kinase step and the wording rules do not change (P2).
- R23. hg18: only `refseq-2015` has an hg18 table. `-r hg18` with `default` or `msk` stops and names `--profile legacy`.

## 10. The table builder

`scripts/build_reference_set.py --name refseq-YYYY-MM --mane FILE --hg38-source FILE --hg19-source FILE
[--ucsc-hg38 FILE --ucsc-hg19 FILE] [--msk-list FILE]
[--kinase-table iAnnotateSV/data/profiles/msk/kinase_domains_hg19_genomic.tsv] --out DIR`

- R24. Inputs are local files that the operator downloaded with the owner's OK. The script never downloads. Each
  input's URL, release name, date and sha256 (and NCBI's MD5 from the release's `md5checksums.txt`) go into `set.json`
  (R12).
- R25. Pinned sources, each a named release in NCBI's release folders (`genomes/all/annotation_releases/9606/`), never a
  "latest" link:
  - hg38: the GRCh38.p14 GFF3 of the RefSeq release that the pinned MANE version was built on (MANE v1.5 cites
    `GCF_000001405.40-RS_2025_08`), so table and MANE agree by construction. NCBI also has `RS_2026_11` (evidence freeze
    2026-11-07); a set built on it pins the MANE version made from it, once there is one.
  - hg19: Q3 (section 17). The recommendation is `GCF_000001405.25-RS_2024_09`.
  - MANE: the summary file of the pinned version (v1.5 today).
- R26. Rows: `NM_` and `NR_` accessions only, as in the 2015 tables. No `XM_` or `XR_` (computed models) and no other
  prefix. The brief's "reviewed" is read as this prefix rule; a filter on RefSeq status (REVIEWED, VALIDATED,
  PROVISIONAL and so on) would drop curated records and is not proposed. **Proposed:** chromosomes chr1-22, X and Y
  only, the ones that are annotated, named through the release's `_assembly_report.txt`. A transcript placed on several
  of them keeps one row per placement (the pseudoautosomal copies, multicopy genes), as today. Placements on alternate
  loci, patches and unplaced contigs are dropped and counted (RS_2024_09 places 2,913 genes on more than one assembly
  unit).
- R27. Columns: today's 12, with the same names in the same order, and two more at the end:

| Column | Value |
|---|---|
| `accession` | the versioned accession, `NM_005157.6` |
| `mane` | `MANE Select`, `MANE Plus Clinical` or empty, as in MANE's `MANE_status` |

  `#name` stays unversioned (`NM_005157`), so `transcript1` and `transcript2`, the wording and every lookup see the same
  form as today. Starts are 0-based in the file and ends 1-based; lists end with a comma; a non-coding row has
  `cdsStart = cdsEnd = txEnd` and every frame `-1`; `exonFrames` holds the frame of each exon's first coding base, `-1`
  for an exon with none, as UCSC's genePred tables write it.
- R28. **Proposed.** Row order: chromosome (1-22, X, Y), then `txStart`, `txEnd`, `#name`. Table order decides D16's
  last tie, `FindCT`'s fallback and the gene rule between overlapping listed genes (oracle row 10), so it is fixed and
  documented. There is no MANE-first order (P6).
- R29. Each MANE transcript is marked from the pinned MANE summary, matched by accession. A different version is counted
  in the report, not an error. For hg19, section 17 says how.
- R30. The default list of each build is MANE Select, keyed by that build table's `name2` for the accession, with the
  versioned accession: columns `Gene` and `Transcripts`, which `helper.ReadTranscriptFile` and the kinase step read.
- R31. The build fails (exit 1, naming each transcript and build) when a transcript that must be there is missing from
  the build's table (on chr1-22, X or Y), matched without version. Differing versions are counted, not fatal.
  - Both builds: every transcript of the MSK list (when given) and of the MSK kinase table.
  - hg38: every MANE Select transcript.
  - hg19 (**Proposed**): every MANE Select transcript that the hg19 source places on chr1-22, X or Y. MANE has no
    GRCh37 placement, so some are expected to be missing. In UCSC's hg19 `ncbiRefSeqCurated` (RS_2024_09), 60 MANE
    genes have no transcript at all (mostly gene families: olfactory receptors, KIR, PRAMEF, TBC1D3), and 44 MANE
    transcripts sit only on other contigs (HLA-DRB3 and HLA-DRB4, DUX4, NOTCH2NLB and NOTCH2NLC, ...). Those are left
    out of the hg19 default list and named in the build report and in `set.json`. No SV on those contigs is annotated
    anyway (`coordinates-and-sites.md`).
- R32. Two cross-checks, so that a 0-based/1-based slip or a frame error cannot pass:
  1. **UCSC's conversion of the same release.** UCSC's `ncbiRefSeqCurated` table is NCBI's release converted to
     genePred by UCSC (hg19 and hg38 both hold one; section 17). When it is from the same release and given
     (`--ucsc-hg19`, `--ucsc-hg38`), rows are paired by versioned accession and chromosome, UCSC's `name` against
     `accession`. A pair that differs in any of the 12 shared columns (`#name` without its version) fails the build.
     UCSC's four other columns (`bin`, `score`, `cdsStartStat`, `cdsEndStat`) are ignored. Rows that only one side
     has are counted and listed in the report, not fatal: the two conversions may filter differently.
  2. **The 2015 tables.** A new row whose accession, chromosome, strand, exons and coding bounds equal a `refseq-2015`
     row must equal it in all 12 columns, `name2` excepted (renames are reported). Any other difference fails the
     build.
- R33. The same inputs give the same bytes: sorted rows, gzip without a time stamp. `set.json` records each output's
  sha256.
- R34. The build report is printed, stored in `set.json` (`counts`) and summarised in `iAnnotateSV/data/README.md`:
  rows per prefix; rows dropped by prefix and by chromosome; MANE Select and Plus Clinical marked; rows identical to,
  changed from, new since and gone since `refseq-2015`; gene renames; version differences; MSK list coverage.
- R35. COSMIC translation: a census `Symbol` takes the set's name for its `GeneID` (an NCBI Gene ID, present in the
  census). A fusion-count gene, which has no ID, takes the new name of its 2015 accessions: a symbol whose 2015
  transcripts carry another `name2` in the new table takes that name. A symbol that neither route translates stays as
  it is and is listed in the report. No count or text changes.
- R36. **Proposed.** The versioned accession does not go out as a new output column now. Three reasons:
  1. Any column added at the end of every profile's output would change `legacy` and `msk-legacy` output, which P1
     keeps as is. Adding it for the new sets only would make four column sets instead of three.
  2. Roadmap N1 (HGVS) already plans versioned transcripts in the output, with c. and g. descriptions; that is the
     column's natural home.
  3. The log names the set and the sha256 of its table (R18), and the table holds `accession`, so `transcript1`'s
     version can be found for any run.

  If the owner wants it now: `accession1` and `accession2`, after the wording columns, in the profiles on a set with
  versions only.

## 11. Goldens and tests

| Golden | SVs | Command | Bytes |
|---|---|---|---|
| `hg19_cv6` (today's) | `testData.txt` (30) | `--profile msk-legacy -c iAnnotateSV/data/canonicalInfo/canonical_transcripts_cv6.txt` | unchanged; `--profile msk-legacy` without `-c` gives the same bytes on these 30 SVs (measured) |
| `hg19_auto` (today's) | `bigTestData.txt` (132) | `--profile msk-legacy -a` (R16) | unchanged: the 1.6.0 default run |
| `hg19_legacy` (new) | `bigTestData.txt` | `--profile legacy` | `hg19_auto` without the four wording columns and with `oncokb_source` empty (measured); frozen from then on |
| `hg19_default` (new) | `bigTestData.txt` | `--profile default` | new; changes with the set |
| `hg19_msk` (new) | `bigTestData.txt` | `--profile msk` | new, when the MSK list ships; changes with the set or the list |

- R37. The goldens of the 2015 set (`hg19_cv6`, `hg19_auto`, `hg19_legacy`) never change because of a set, a list or a
  profile. Like every golden today, they change only for a listed defect fix in shared code, with its defect ID.
- R38. If R16's `-a` is not taken, no command writes `hg19_auto` any more. It is then replaced by `hg19_legacy` once:
  `golden_diff.py` shows the four `removed column` lines and the `oncokb_source` cells, nothing else. That is an
  exception to gate 4's rule against removed columns, recorded in a decision record.
- R39. The goldens of new sets (`hg19_default`, `hg19_msk`) change only through `scripts/regen_golden.sh`, and the commit
  names the set or list release behind each change instead of a defect ID (`validation-gates.md`: "or the decision it
  follows").
- R40. No hg38 golden yet: there is no hg38 SV input. hg38 is covered by the builder's checks (R31, R32) and a
  resolution case row; an hg38 golden comes with roadmap L4's hg38 data.
- R41. Slices: `scripts/make_test_slices.py` gains the set tables (hg19 and hg38, gzip) at their package-relative paths
  under `tests/fixtures/slices/<build>/`; `--check` runs in the full-assets tier as today.
- R42. Test budget: the new goldens are rows of `test_golden.py` (no new function). New functions: one case table for
  resolution (each profile and build to its files, and each flag override), one failure-mode test for the fit check's
  counts, one case table for the builder on a small input. That is about 3 functions, 36 of 40. The fast suite stays
  well under 60 s (14.4 s today; a `bigTestData.txt` golden run on the slices adds a few seconds). The new code adds no
  duplicated lines: the count is at its cap of 32.
- R43. `scripts/regen_golden.sh` gets one line per golden with its command. `scripts/docs_sync.py` moves the example
  tables of pages that show a bare run (the home page, the first run) to `hg19_default`; the other blocks keep their
  golden.

## 12. Output contract

- R44. `output-contract.md` gets the column sets of section 6. "13 columns without `-c`, 15 with `-c`" becomes "without a
  list, or with a list (the profile's or `-c`)", and "unless `--profile none`" becomes "with `--profile msk` or
  `msk-legacy`".
- R45. The wording's four columns are written by `msk` and `msk-legacy` only (P4).
- R46. Every profile keeps the existing columns' names and order. Between profiles, values differ only through the set
  and the list, never through the code.

## 13. Migration

- R47. The default changes from `msk` to `default`. A run without `--profile` then changes: other tables and
  transcripts (MANE), site text on newer transcript models, the kinase columns inserted at positions 9 and 13 (later
  columns move), no wording, and `oncokb_source` empty. A pipeline that must keep its 1.6.0 output pins
  `--profile msk-legacy` (MSK runs, with their own `-c` if they pass one) or `--profile legacy` before it upgrades. The
  release notes say this first.
- R48. `--profile msk` changes meaning: the new set and the new MSK list. In the first release that ships it, each run
  writes one warning: "`--profile msk` now uses reference set refseq-YYYY-MM and the MSK list of DATE;
  `--profile msk-legacy` gives the 1.6.0 MSK output". If the release does not wait for the list (Q1), `--profile msk`
  stops with a message that names `msk-legacy`.
- R49. **Proposed.** `--profile none` becomes a deprecated alias of `legacy` for one major release, with one warning per
  run, then goes. 1.6.0's `--profile none` without `-c` gives exactly `legacy`'s output (measured), so existing callers
  get the same output. The brief's two options are worse:
  - retiring it now makes those callers fail at once;
  - making it another name for `default` would change their tables and add the kinase columns without a word.
- R50. hg18 runs pass `--profile legacy` (R23).
- R51. RNA runs (`-rf references/ensembl_hg38.sv.table.txt.gz --rna`) pass `--profile legacy`, or
  `--profile msk-legacy -a` for 1.6.0's wording (R16). `docs/guides/rna.md` says so; the fit check warns about any other
  choice.
- R52. The version number: Q2.
- R53. `CHANGES.md`, under `## Unreleased`, in the commits that make the changes: profiles and sets; the default change
  and how to keep 1.6.0's output; `--profile msk`; `--profile none`; `-a`; the builder; each new data file with its
  sources and licences.
- R54. Docs, in the same commits:
  - New pages: `docs/guides/profiles.md` (choosing a profile, the four profiles, flags that override them, the column
    sets, moving from 1.6.0) and `docs/reference/reference-sets.md` (the folder layout, the manifest fields, the
    builder, the fit-check and provenance lines).
  - Updated pages: `docs/guides/msk-profile.md` ("Choose the profile", "Match sv_annotator"), `transcripts.md`,
    `builds.md`, `rna.md`, `docs/reference/output.md`, `docs/concepts/run-flow.md`, `docs/includes/abbreviations.md`
    (MANE). `docs/reference/cli.md` and the example tables through `scripts/docs_sync.py --write`;
    `docs/reference/data.md` through `iAnnotateSV/data/README.md`.
  - Rules: `AGENTS.md` (layout, invariant 4 on canonical lists), `architecture.md` (step 1 resolves the profile),
    `output-contract.md`, `data-and-lfs.md`, `validation-gates.md` (the golden list), `docs.md` (manifests as the
    source of the profile facts); then the rules check in `.agents/evals/rules-qa.md`.
  - Decision records in `.agents/memory/decisions/`: P1-P6, and each **Proposed** item the owner accepts.

## 14. Data rules

- R55. LFS: the two new tables (1 MB or more) get their own path lines in `.gitattributes`, for example
  `iAnnotateSV/data/reference_sets/refseq-YYYY-MM/hg19.sv.table.txt.gz`, and `data-and-lfs.md` rule 2 lists them. The
  lists (about 0.5 MB each), the manifests and the translated COSMIC files stay plain git. The 2015 tables neither move
  nor change (R7), so their LFS line and the plain-git exception stay as they are.
- R56. The source files (NCBI GFF3, UCSC tables, MANE summary) are never committed. Only the builder's outputs are.
- R57. Size: every file in `dist/` is at most 90,000,000 bytes. Today's estimated 86.5 MB plus the new tables (an
  estimated 10 to 13 MB, section 5) passes that. Following the rules of 2026-12-19 and 2026-12-20, room is made first
  without changing output: roadmap L3's compact repeat file (the repeat file takes 59.0 MB of today's zip; L3's form
  measured 59.1 to 36.0 MB) lands before the new set, or with it. If the check still fails after that, the per-build
  split (`iannotatesv-data-hg19`, `iannotatesv-data-hg38`, decided 2026-12-20) comes first.
- R58. The new tables ship gzip-compressed, as `references/ensembl_hg38.sv.table.txt.gz` does. That does not help the
  size check: the wheel is a zip and already compresses each table (hg19: 13.7 MB plain, 3.2 MB in the zip, 3.2 MB as
  `.gz`). It cuts the LFS storage and download, and the installed size, about four times. pandas infers gzip from the
  `.gz` suffix (`compression='infer'`, checked for pandas 2.2); every script that opens a table itself (the slicer,
  `kinase_to_cds.py`) handles `.gz` too.
- R59. The wheel and the image ship the data, as decided on 2026-12-19. Poetry's `packages = [{include = "iAnnotateSV"}]`
  puts every tracked file under `iAnnotateSV/` in the wheel. An `include` entry without a format applies to the sdist
  only (Poetry's docs, checked), so `iAnnotateSV/data/reference_sets/**` joins `profiles/**` in `include` and the sdist
  matches the wheel. The `Dockerfile` installs the wheel, so the image carries the same files.
- R60. `scripts/check_data.py` `tree` and `dist` check every manifest: each named file exists and its sha256 equals the
  manifest's.
- R61. Licences go into `iAnnotateSV/data/README.md` before the data lands (`data-and-lfs.md` rule 7), each checked
  against its page when the data is built. NCBI places no restrictions of its own on using or redistributing its data,
  and warns that some submitted data may carry third-party rights (https://www.ncbi.nlm.nih.gov/home/about/policies/).
  UCSC, if its files are used beyond the cross-check: almost all of its data is free for any use, and a few datasets
  carry their source's restrictions (https://genome.ucsc.edu/conditions.html). MANE's README states no terms; it is
  NCBI and EMBL-EBI data. The translated COSMIC copies are COSMIC data with the same status as the 2014 files beside
  them, and the README says so.
- R62. MSK-internal data is never shipped (`data-and-lfs.md` rule 7). The colleague's list goes into the public wheel and
  image only if it may be published (section 15).

## 15. The colleague's MSK list

`msk` needs a new MSK transcript list. Ask the colleague for:

1. **Build.** One list for both builds, or one per build.
2. **Versioned accessions** (`NM_005157.6`), and the RefSeq release they were checked against. On hg19 every listed
   transcript must exist in the GRCh37 release (R31), which is older than GRCh38's (section 17). For scale: today's
   list has 477 of its 478 panel accessions in current RefSeq on hg19 (`ncbiRefSeqCurated`, RS_2024_09; ARID1B
   NM_020732 is gone), but only 8 at the list's version.
3. **Today's columns**: `Gene`, `Transcripts`, `Reported_Transcript`, `IsPanel` (as in
   `profiles/msk/canonical_transcripts.tsv`), with gene symbols as of a stated date.
4. **Basis and date**: what the list is based on (MANE version, MSK or OncoKB isoform choices, panel version), its date,
   who keeps it and how often it changes.
5. **Coverage**: the panel genes only (about 500), or genome-wide like sv_annotator's (18,238 rows).
6. **The other MSK files**: whether the hotspots, tumour suppressors, kinase domains and the OncoKB fallback fusion list
   change too. `kinase_domains_cds.tsv` was built from the hg19 genomic ranges by `scripts/kinase_to_cds.py`; it needs
   rebuilding for every changed kinase transcript, and a changed transcript may need its hg19 range curated again.
   The hard-coded ERG note (NM_004449) and the CDKN2A isoform handling in `MskReport` assume today's transcripts.
7. **Publication**: whether it may ship in the public PyPI wheel and GHCR image (R62).

The builder then checks it against the new tables (R31), and the fit check reports what it does not reach (R17).

## 16. Proposed here, to confirm at review

| Item | Proposal | Why |
|---|---|---|
| R5 | sets named `<source>-<YYYY-MM>` | one release cannot name both builds |
| R6, R35 | COSMIC files translated to each set's gene names | otherwise renamed genes lose their COSMIC cells (section 5) |
| R7 | `refseq-2015` points at the tables where they are | keeps `-rf` paths, LFS lines and the plain-git exception |
| R16 | `-a` drops the profile's list | keeps `hg19_auto` and 1.6.0's RNA wording reachable; the flag does nothing today |
| R26 | chr1-22, X, Y only; "reviewed" read as `NM_`/`NR_` | the other contigs are never annotated |
| R28 | rows sorted by position | table order decides ties and the gene rule |
| R31 | hg19: MANE transcripts that GRCh37 does not place on chr1-22, X, Y are left out of the list and named | MANE has no GRCh37 placement; those contigs are never annotated |
| R36 | no versioned output column until roadmap N1 | keeps three column sets; N1 owns versioned output |
| R49 | `--profile none` a deprecated alias of `legacy` | same output for existing callers |

## 17. Open questions (for the owner, one at a time)

- **Q1.** Does the release wait for the colleague's list? The alternative: ship `default`, `legacy` and `msk-legacy`
  first, with `--profile msk` stopping with a clear message, naming `msk-legacy`, until the list arrives (R48).
- **Q2.** Is this 2.0.0? Both the default profile and the default output change (R47).
- **Q3.** Where do hg19's current transcripts come from? There is no MANE for GRCh37. Nothing below has been downloaded;
  each download needs the owner's OK.

What NCBI and UCSC publish for current RefSeq on GRCh37 (pages and directory listings read 2026-12-23):

| Source | What it is | For this builder |
|---|---|---|
| NCBI `GCF_000001405.25-RS_2024_09` (`genomes/all/annotation_releases/9606/GCF_000001405.25-RS_2024_09/`) | The latest RefSeq annotation of GRCh37.p13: evidence freeze 2024-09-02, files dated 2024-09-07. "Best-placed RefSeq": 67,255 `NM_`, 21,642 `NR_`, 0 `XM_`, 0 `XR_` (https://www.ncbi.nlm.nih.gov/refseq/annotation_euk/Homo_sapiens/GCF_000001405.25-RS_2024_09/). GFF3 `GCF_000001405.25_GRCh37.p13_genomic.gff.gz` (46 MB), GTF, `_assembly_report.txt`, `md5checksums.txt`. Earlier GRCh37 updates: 105.20190906, 105.20201022, 105.20220307. No schedule: about every one or two years; NCBI commits to GRCh38 only. | the recommended source, pinned by release name and checksum |
| NCBI `refseq/H_sapiens/annotation/GRCh37_latest/` | A "latest" link that still points at 105.20220307 (files of 2022-03-12) | not to be pinned |
| UCSC hg19 `ncbiRefSeqCurated` (`goldenPath/hg19/database/ncbiRefSeqCurated.txt.gz`) | UCSC's conversion of RS_2024_09 (2024-09-07) to genePred: the 16 columns of `refGene`, versioned names | the cross-check of R32 |
| UCSC hg19 `refGene` | UCSC's own alignment, unversioned names, last updated 2020-08-17 | not used |
| UCSC hg19 `ncbiRefSeqSelect` | RefSeq Select and MANE Select together; it cannot tell them apart | not used |
| MANE on GRCh37 | UCSC has no MANE track on hg19. NCBI's MANE page links RS_2024_09 as "Mappings of MANE transcripts to GRCh37.p13". Ensembl says it will not add MANE to GRCh37 (seen in a search result only: ensembl.org did not answer on 2026-12-23). | see the recommendation |

How GRCh37 placement differs: NCBI places each RefSeq by its best alignment to GRCh37 (BLAST, then Splign; rank 1
kept), and warns that a RefSeq may align only in part or with differences. In 2020 NCBI counted about 5% of RefSeq
Select transcripts that differ in sequence from GRCh37, flagged by a note on the feature
(https://ncbiinsights.ncbi.nlm.nih.gov/2020/11/12/human-grch37-hg19-refseq-annotation-update/). UCSC notes that on
hg19 some genes now sit off the main chromosomes (https://genome.ucsc.edu/FAQ/FAQgenes.html). NCBI does not say what
happens to a transcript that does not place.

Recommendation for Q3:

1. Build hg19 from the NCBI release `GCF_000001405.25-RS_2024_09`: its GFF3, `_assembly_report.txt` and
   `md5checksums.txt` from the release folder. Pin "GCF_000001405.25-RS_2024_09, evidence freeze 2024-09-02", with
   NCBI's MD5 and our sha256.
2. Check it against UCSC's hg19 `ncbiRefSeqCurated` of the same release (R32).
3. The hg19 MANE mark and default list: the transcripts that the release itself tags `MANE Select`, if its GFF carries
   that tag (not confirmed; the first check after download is a count of `tag=MANE Select`). Else MANE v1.5 matched by
   accession. MANE v1.5 was built on GRCh38's RS_2025_08, a year after the GRCh37 freeze, but the gap is small: a
   research note of 2026-12-23 (not in the repo) found 19,296 of the 19,363 MANE Select transcripts at their exact
   version in UCSC's hg19 `ncbiRefSeqCurated` of RS_2024_09, and 7 more at an older version only. The ones that are
   missing or placed only off chr1-22, X and Y are left out of the hg19 list and named (R31).
4. hg19 and hg38 lists can then differ for about a hundred genes. The fit check and the build report name them.

## 18. Order of work

1. **Profiles on the 2015 tables.** Manifests for `refseq-2015`, `legacy` and `msk-legacy`; resolution, `-a`, the fit
   check and the provenance log; `--profile msk` and `none` keep their 1.6.0 meaning; `MskReport._shipped_table` takes
   its path; the `hg19_legacy` golden. No existing command's output changes, and `hg19_cv6` and `hg19_auto` keep their
   bytes.
2. **The builder and the first new set.** `scripts/build_reference_set.py`, the hg38 and hg19 tables (after Q3 and the
   owner's OK for each download), the translated COSMIC files, the `default` profile as an opt-in, the `hg19_default`
   golden, slices, data README and licences. Roadmap L3's compact repeat file first, or the per-build split (R57).
3. **The switch.** `default` becomes the default; `msk` moves to the new set and list, or stops until the list ships
   (Q1); `none` becomes the deprecated alias; the warning of R48; release notes, docs and the version (Q2).
