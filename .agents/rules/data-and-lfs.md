# Data and Git LFS

Sources: spec section 1 "Bundled data" and section 4 "Data"; phase 0 plan Global Constraints and Tasks 2, 3, 5, 6;
DEC-004 and DEC-010.

## Rules

1. **Data stays in the repo, in Git LFS** (decided 2026-12-19). The PyPI wheel and the GHCR image are both built from
   the repo and both carry the data; nothing is downloaded at run time. Release assets and Zenodo were rejected.
2. **Only data files of 1 MB or more are in LFS**, listed by path in `.gitattributes`. The list is
   exactly five paths: `iAnnotateSV/data/references/hg19.sv.table.txt`, `iAnnotateSV/data/repeat_region/**`,
   `iAnnotateSV/data/database_of_genomic_variants/**`, `iAnnotateSV/data/UcscUniprotdomainInfo/**`,
   `iAnnotateSV/data/references/ensembl_hg38.sv.table.txt.gz` (added in 1.4.0). A new data file of
   1 MB or more needs its own path line; the pre-commit hook blocks a large staged file that is not LFS.
   **Exceptions:** `references/hg18.sv.table.txt` and `references/hg38.sv.table.txt` (13-14 MB) are the only files of
   1 MB or more that stay plain git. They were never LFS objects, git history already holds them, and moving them
   would cost LFS bandwidth and push hg38 tests onto slices. The rule governs files that are added or changed, and
   the pre-commit hook enforces it on staged files; changing either table needs a new entry in
   `.agents/decisions.md` (DEC-014).
3. **Never run a full `git lfs pull`** (agents and ordinary CI). Use `git lfs pull --include <path>`, or use the LFS
   files already in the main checkout's `.git/lfs/objects`, which every worktree shares. The free LFS bandwidth is
   10 GiB a month for the whole account, and CI used 9 GB of it in December 2026. So no workflow checks out with
   `lfs: true`: the full-assets check and the release take the LFS files from the release image pinned in
   `.github/data-image.txt` (`scripts/data_from_image.sh`, a free GHCR pull) and download from Git LFS only a file that
   changed after that release (decision 2026-12-24).
4. **Every file in `dist/` is at most 90,000,000 bytes** (PyPI's default limit is 100 MB per file).
5. **Split per build only when the size check fails** (decided 2026-12-20). Then the large per-build files move into
   `iannotatesv-data-hg19` and `iannotatesv-data-hg38` PyPI packages, built from the same repo and required by the
   code package. Adding the hg38 data (roadmap L4) is expected to trip the check. It does not happen in phase 0.
6. hg38 gets the same repeat, DGV and UniProt annotations as hg19 (roadmap L4, decided 2026-12-20). Until then an
   hg38 run lacks those files: `main` warns once per missing default file and writes its columns empty
   (D10, fixed in 1.4.0).
7. COSMIC files stay; their versions are recorded in `iAnnotateSV/data/README.md`. MSK-internal data is never
   shipped. A new data source needs its licence checked and recorded in that README first.

## Data files (paths under `iAnnotateSV/data/`)

| File | Size today | LFS after Task 2 | Content and how it is built |
|---|---|---|---|
| `references/hg19.sv.table.txt` | 14 MB | yes | genePred-style transcript table (`#name chrom strand txStart txEnd cdsStart cdsEnd exonCount exonStarts exonEnds name2 exonFrames`), unversioned ids (`NM_032291`); source and build recipe not recorded |
| `references/ensembl_hg38.sv.table.txt.gz` | 9,454,044 bytes | yes | Ensembl hg38 transcript table in the genePred-style columns (unversioned `ENST` ids, `ENST00000318522`), gzip; copied from the `msk-target` branch; use with `-rf` and `--rna` |
| `references/hg18.sv.table.txt`, `hg38.sv.table.txt` | 13 MB, 14 MB | no (plain git; the two exceptions in rule 2) | same format; source and build recipe not recorded |
| `repeat_region/hg19_repeatRegion.tsv` | 178 MB | yes | no header; `chrom start end repName score strand`; roadmap L3 ships it in compact form (59.1 to 36.0 MB) |
| `database_of_genomic_variants/hg19_DGv_Annotation.tsv` | 7.7 MB | yes | five columns, `chrom chromStart chromEnd name varType`, built from UCSC's 22-column file with `scripts/slim_dgv.py` and read by `AnnotateForDGv.ReadDGvFile` by header name; `--dgvFile` still accepts a full UCSC file |
| `UcscUniprotdomainInfo/hg19.uniprot.spAnnot.table.txt` | 27 MB | yes | UCSC UniProt annotation track (`annotationType` includes `domain`) |
| `cosmic/CosmicConsensus_transFeb2014.tsv`, `cancer_gene_census.tsv`, `cosmic_fusion_counts.tsv` | under 1 MB | no (plain git) | 2014-era COSMIC releases |
| `canonicalInfo/canonical_transcripts.txt`, `_cv5.txt`, `_cv6.txt` | under 1 MB | no (plain git) | `Gene` and `Transcripts` columns, tab-separated; cv6 wins over sv_annotator's list where they disagree (AGENTS.md invariant 4) |
| `profiles/msk/*` (`canonical_transcripts.tsv`, `refseq_canonical_transcripts.tsv`, `canonical_differences.tsv`, `hotspots.txt`, `tumour_suppressors.txt`, `kinase_domains_hg19_genomic.tsv`, `kinase_domains_cds.tsv`, `oncokb_fusions_2019-01.tsv`) | under 1 MB each | no (plain git) | the MSK wording and lists, named by `profiles/msk/profile.json` and read by `Profile.load_wording`: canonical transcripts (cv6 wins; `--profile msk-legacy`'s list, also usable with `-c`), panel, hotspot and tumour-suppressor genes, kinase domains in c. numbers, the January 2019 OncoKB fusion list; from sv_annotator `de479f1` (MIT) or built by `scripts/build_msk_canonical.py` and `scripts/kinase_to_cds.py` |
| `profiles/*/profile.json` (`msk`, `msk-legacy`, `legacy`), `reference_sets/refseq-2015/set.json` | under 1 MB each | no (plain git) | the manifests (1.8.0): each profile names its reference set, its transcript list and its wording; the set names each build's table, kinase fallback list and two COSMIC files, with their sha256. Read by `Profile.read_manifest` and `ReferenceSet.resolve`; `scripts/check_data.py tree` and `dist` check that each file they name exists and, where the manifest gives a sha256, matches it |
| `cytoband/cytoband_hg19.tsv`, `cytoband_hg38.tsv` | under 1 MB each | no (plain git) | cytobands read by `Cytoband.load`: hg19 from sv_annotator `de479f1` (NCBI ideogram), hg38 built from UCSC by `scripts/build_hg38_cytoband.py` |
| `test/testData.txt`, `bigTestData.txt` | 30 and 133 lines | no | SV input files for the goldens |

`iAnnotateSV/data/README.md` (Task 5) is the place for each file's source, version and build; where unknown it
says "unknown". Do not guess a source in a rule.

## Slices and `helper.DataPath`

- Ordinary tests run on small plain-git slices of the four LFS files in `tests/fixtures/slices/hg19/`, at their
  package-relative paths, built by `scripts/make_test_slices.py --build hg19 --svs FILE... --out DIR` (today's
  `--svs`: `testData.txt`, `bigTestData.txt` and `tests/fixtures/sv_annotator/oracle.tsv`). `--check`
  rebuilds from the full data and names every file that differs. Run it whenever a test SV or data file changes.
- `helper.DataPath(rel)` is the one lookup for default data. If `IANNOTATESV_DATA_DIR` is set and `<dir>/<rel>`
  exists it is used, else `<package>/data/<rel>`. A file that begins with `version https://git-lfs.github.com/spec/v1`
  raises `RuntimeError` naming the path and the `git lfs pull --include "iAnnotateSV/data/<rel>"` command. A run never
  annotates with pointer text (the 1.3.0 failure, D12). Paths given on the command line are used as given.
- Tests set the data folder to the slices (`use_test_data`); `IANNOTATESV_TEST_DATA=full` uses the package data.

## Release checks (`.github/workflows/release.yml`, `scripts/check_data.py`)

On a tag `*.*.*` (the owner creates it) or a manual dispatch: check out without LFS and fill the LFS files with
`scripts/data_from_image.sh` (rule 3); `check_data.py tree` (every LFS file equals its pointer oid); fail unless the
tag equals `poetry version -s`; `poetry build`; `check_data.py dist dist/*` (each file at most 90,000,000 bytes, no
LFS pointer under `iAnnotateSV/data/`, LFS members hash-equal); build the image from the wheel and `cmp` its `_Annotated.txt` with the golden. The publish job runs on every
tag push `*.*.*`, or on a manual run with `publish: true` on a tag ref, and never from a branch. It logs in to GHCR and
pushes the tested image first, then uploads to PyPI last, because PyPI refuses a second upload of one version. After
it, the `github-release` job creates the GitHub Release with the version's `## vX.Y.Z` section of `CHANGES.md` as its
notes, and fails when that section is missing; it is a job of its own, so it can be rerun alone without touching GHCR
or PyPI. The `Dockerfile` installs the wheel, so `.git` and `.git/lfs` never enter the image. Agents do not tag, push
or publish; the release steps are in `git-flow.md`.
