# Reference sets and profiles: current transcript tables, chosen per run

Date: 2026-12-23. Status: draft for the owner's review. Nothing in it is built yet.
Base: `develop` at 80d786b (after #79: the sv_annotator merge, D15-D19).
Amended 2026-12-25: step 1 is the interval index in 1.6.1 (its spec was deleted when done), not the polars port in
1.7.0, and the pandas 3 move takes 1.7.0.
Amended 2026-12-31 (owner): step 3 is the compact hg19 repeat file (P27; R8, R57, R82), 1.9.0 also fixes D23
(P28), and the builder's case table takes the test-function cap to 42 (R42, DEC-051). DEC-050 replaces DEC-033, so
that the decisions this spec holds are P1-P28 (owner, 2026-12-31: "Replace DEC-033").
Pattern: `2026-12-03-sv-annotation-findings-and-strategy.md` (the "findings spec"). Its D and S IDs keep their meaning here.
Replaces: the MANE-first auto rule that was planned for 1.7.0 and never written, and the findings spec's row "MANE
Select as the transcript set when the MSK profile is off (GRCh38)" (section 4, "Borrowed", N1). D16 stays the rule when
no list applies (P6).

IDs in this spec:

- **P1-P28**: the owner's decisions (section 2). P1-P6 came with the brief on 2026-12-23 and P7-P19 later that day; P20
  to P25 came on 2026-12-24, P26 on 2026-12-28, and P27 and P28 on 2026-12-31. P7-P25 were passed on by the
  GenomeNexus integration session. They are not reopened here.
- **R1-R82**: this spec's requirements. Those marked **Proposed** are this spec's own choices, or the integration
  session's; section 16 lists them for the owner to confirm at review.
- **Q1-Q12**: questions for the owner (section 17). All are answered (P7, P10, P9, P15, P13, P16, P14, P17, P19, P18,
  P21, P22).

Steps, in order, each a pull request with its own step-level plan after this spec is approved (section 18):

1. Speed: an interval index for the lookups (shipped in 1.6.1; its spec was deleted when done).
2. Profiles and reference-set plumbing on the 2015 tables.
3. Room in the wheel, if the size check needs it (roadmap L4).
4. The table builder, the new tables, and `default` as an opt-in profile.
5. The switch of the default, and of `--profile none`; the new separators inside cells, in every profile (P23).
6. The `msk` profile and its golden, with the colleague's list (P7): the `mskcc_canonical_transcript` column of
   Genome Nexus's importer files, one per build (P13, P14).

**Proposed** (R52, P10, P11; amended 2026-12-25): step 1 ships as the patch 1.6.1 and the pandas 3 move takes 1.7.0;
steps 2 to 4 ship as the minor releases 1.8.0 and 1.9.0, as they add only opt-in features
and leave the defaults and every current golden byte-for-byte identical; steps 5 and 6 make 2.0.0. `legacy` and
`msk-legacy` output stays byte-for-byte identical throughout, except that from 2.0.0 every profile writes `|` and `:`
inside cells (P1 as amended by P23; R79, R80).

## 1. Why

- The shipped tables `references/hg19.sv.table.txt` and `hg38.sv.table.txt` hold RefSeq transcripts of about 2015,
  without versions. `iAnnotateSV/data/README.md` gives their source as unknown. The owner recalls that the tables and
  the original canonical list came from UCSC's Table Browser (UCSC's RefSeq tables and its canonical transcripts), so
  a refresh follows the same route, from UCSC's table files (P9, R24).
- Without `-c`, each breakpoint takes the D16 pick (lowest zone, nearest site, first in table order), whatever
  transcript is canonical.
- A list passed with `-c` meets the table on gene names and accessions. Where the list is newer than the table, the
  pick falls back, often without a word (section 4).
- A MANE-first auto rule was planned to fix the pick without a list. The owner chose instead to ship current tables
  with a list, and to bundle the table, the list and the wording as a **profile** that a run selects (P1-P14).

## 2. Decisions (owner, 2026-12-23 and 2026-12-24)

| ID | Decision |
|---|---|
| P1 | New reference tables become the default. Today's 2015 tables (`references/hg19.sv.table.txt`, `references/hg38.sv.table.txt`) are kept unchanged, as legacy. Amended by P23 (2026-12-24): from 2.0.0 `legacy` and `msk-legacy` write the new separators like every profile, so their output keeps 1.6.0's bytes except the separators in R79's nine columns (R80). |
| P2 | A profile bundles everything a run needs: the reference set, the transcript list and the wording. Reference sets are shared folders, named by release; profiles point at a set and never copy it. Each profile has a small manifest, in JSON: Python 3.10, which iAnnotateSV supports, has no `tomllib` (it came in 3.11). The manifest is resolved at run start; the annotation code does not change. |
| P3 | Four profiles, in the table below. |
| P4 | The four MSK wording columns are MSK-only: `Note`, `Annotation`, `Position`, `oncokb_sv_type`. |
| P5 | The kinase columns stay in the middle wherever a list applies, `default` included (owner: "makes it easy to interpret"). This is the layout `-c` already writes (`kinase_domain1` and `kinase_domain2` inserted at positions 9 and 13 by `AnnotationForKinaseDomain.run`), not a new one. So there are two layouts: with a list and without one. |
| P6 | There is no MANE-first auto rule. D16 stays the rule when no list applies. |
| P7 | Build everything now. 2.0.0 (P10) ships all four profiles. The colleague's MSK list arrives before 2.0.0, and `msk` and its golden land when it does, before 2.0.0 is cut. There is no stopgap: `--profile msk` never stops for a missing list (owner: "ship rest other than msk, we will have it before we make the 2.0.0 release"). |
| P8 | `--profile none` stays, as another name for `default` (owner: "profile none is kept as another name for default"). |
| P9 | hg19's new table comes from UCSC's `ncbiRefSeqCurated` (owner: "Yes, ncbiRefSeqCurated", after the measurement in section 5). UCSC's `refGene` is rejected: it has no versions, and it misses CIC, MGA and PBRM1. |
| P10 | 2.0.0 is the target, reached in steps (owner: "It will be but we can grow towards it, we can do the 1.6 as planned"). 1.6.0 ships as already planned and is outside this spec. R52 proposes the split between 1.x and 2.0.0. |
| P11 | Every version after 1.6.0 carries semver meaning (owner: "after 1.6.0 to any in between version till 2.0.0 make sure the version bumps are meaningfull"). A patch carries fixes only: output unchanged, or changed only by a listed defect fix. A minor adds opt-in features, with the defaults and the current goldens unchanged. 2.0.0 is the release that makes `default` the default. No release for docs or CI changes alone, and no skipped numbers. Each planned release says in one line why it is a patch, a minor or a major (R52). |
| P12 | For genes the MSK override list does not name, `msk` uses MANE Select where there is one, then the Ensembl canonical or the longest transcript (owner: "For other genes we use MANE if possible, and then fall back to ensembl canonical / longest transcript"). This is the rule of Genome Nexus's GRCh38 file; its GRCh37 file goes from the overrides straight to Ensembl's longest (section 15). P14 makes this hg38's rule: on hg19, `msk` follows the GRCh37 file. `default` does not: its list stays MANE Select alone (P17). |
| P13 | The colleague's list is the `mskcc_canonical_transcript` column of Genome Nexus's importer file, `genome-nexus/genome-nexus-importer` `data/grch38_ensembl111/export/ensembl_biomart_canonical_transcripts_per_hgnc.txt`, with its version and explanation columns (owner: "This file has all genes and their transcripts across different isoforms, the transcript list we worked on is in column mskcc_canonical_transcript (transcript id), mskcc_canonical_transcript_version (transcript id version e.g. ".3" ".5"), mskcc_canonical_transcript_explanation (comments for this transcript)"). This answers Q5: `genome-nexus/transcripts` holds the overrides that the column carries (section 15). |
| P14 | On each build, `msk` follows Genome Nexus for that build: hg38 takes the GRCh38 importer file's column (P13), and hg19 takes the GRCh37 importer file's column, whose overrides go straight to Ensembl's longest or only transcript, with no MANE step (owner: "For grch37 keep what genome nexus does"). So `msk` has two lists, and genes whose GRCh37 and GRCh38 picks differ (25 overrides, and about 2,150 other protein-coding genes) differ between hg19 and hg38 output on purpose, as they do in Genome Nexus. The exchange, in order: the integration session asked "For the hg19 MSK list, which source should it use? GRCh38 picks: carry the GRCh38 list to hg19 by RefSeq ID, MANE-first, consistent with hg38. GRCh37 picks: use the GRCh37 list, which matches what Genome Nexus serves on GRCh37 today."; the owner answered "Yes agree"; the session read that as the first option and said so: "I took your "Yes agree" as choosing the first option, carrying the GRCh38 picks over to hg19. If you meant the GRCh37 list, tell me and I'll change it."; the owner then wrote "For grch37 keep what genome nexus does". The last answer decides. This answers Q7. How the hg19 picks reach a run is P19. |
| P15 | hg38's new table, like hg19's, is UCSC's `ncbiRefSeqCurated` (R25), for parity between builds (owner: "I am ok for Q4 unless there is reason not to"). No reason against it has come up. This answers Q4. |
| P16 | A converted copy of the importer's lists ships in the public wheel and the GHCR image, and the docs need not mention a licence (owner: "Q5, its ok no need to mention any license the transcripts are all open source its upto an institution to decide how they use it"). The message numbers it Q5, which P13 had already answered; the integration session read it as Q6, the licence question, and told the owner so. This answers Q6. P18 says how it meets the repo's data rule. |
| P18 | The data README, `iAnnotateSV/data/README.md`, gets one line for the importer, for maintainers: the source repo, the pinned commits and its MIT licence. Rule 7 of `.agents/rules/data-and-lfs.md` stays as written, and the user docs say nothing of a licence (P16). Asked "For Q10, how should the importer's licence be handled?", with the choices "Line in data README" and "Exception in the rule" (rule 7 names the importer as an exception, and nothing records the licence), the owner answered "Line in data README". This answers Q10. |
| P19 | On hg19, `msk` runs on Ensembl's GRCh37 release-87 models of the GRCh37 file's picks (Q9's option B, R74): `transcript1` and `transcript2` hold `ENST` IDs there, the keyed files take `ENST` keys or current names (R75), and hg19 has no twin step. hg38 `msk` keeps its plan: `default`'s RefSeq set, plus Ensembl rows where an override has no twin (R63, R64, R72). One transcript source per profile was weighed and declined (Q9). The exchange, in order: the owner asked "are we doing hybrid for msk-legacy? I am leaning towards B, but want to get your opinion"; the integration session answered that `msk-legacy` is untouched (P1) and recommended B; the owner asked "discuss what is this package doing : https://github.com/pzweuj/ManeSelectBed and if it even makes sense to have both Refseq and Ensemble togather?"; the integration session proposed one source per profile and offered "Yes, propose it" or "Keep current plan" (record B for hg19 only and keep the hg38 mix); the owner answered "Keep current plan". The integration session read that as recording B for hg19 and told the owner so. This answers Q9. |
| P20 | The hg19 `msk` table holds every transcript of Ensembl's GRCh37 release 87, not only the picks, and the `msk` list (the GRCh37 column, passed as `-c`) picks one per gene: every other table works that way, the 2015 tables, `ncbiRefSeqCurated` and `ensembl_hg38.sv.table.txt.gz` (R74). Owner, 2026-12-24: "I feel the tables should have all the information people can choose what transcript they want discuss". Asked "Which table should the spec propose for hg19 msk?", with the choices "Full table" (all 196,354 transcripts in GTF 87) and "Basic subset" (the 99,778 tagged basic), the owner answered "Full table". The spec applies the builder's chromosome rule to it, so the 37 transcripts on `MT` are dropped (R26, R76). How the fallback treats non-coding models was not ruled on then (Q11, answered by P21). |
| P21 | `FindCT`'s fallback stays as it is, the same rule on every table: no biotype or tag columns and no code change (Q11). Owner, 2026-12-24, through the integration session, which showed Q11 and Q12 with this spec's counts and options and then gave its leanings, quoted: "Q11: keep it as it is. The zone rule already handles the main case, and the rest is a few hundred genes, mostly non-coding." Asked "Do you agree with my leanings on Q11 and Q12?", with the choices "Agree with both" and "Discuss first", the owner answered "Yes I agree"; the integration session read that as agreeing with both. This answers Q11. |
| P22 | Under `msk` the gene rule prefers a listed gene whose pick codes, as a profile setting (R77; `default` too is proposed there), and two end columns in `default` and `msk` name the other listed genes a breakpoint hits (R78): Q12's options 2 and 4 together. The integration session's leaning, quoted: "Q12: options 2 and 4 together. The coding gene's pick wins, and the end columns name any other listed genes the breakpoint hits, so nothing is hidden. Calling a CDKN2B or SOX2 breakpoint by its antisense gene would mislead people, and neither option changes msk-legacy or legacy output." The owner's answer is P21's. This answers Q12. Amended on 2026-12-24: `default` takes the gene rule too (P24), and the end columns name every other gene with a body hit at the breakpoint, listed or not (P25, R78). |
| P23 | From 2.0.0 every profile, `legacy` and `msk-legacy` included, writes `\|` between the values in a cell and `:` between the fields of one entry: one rule in the code, with no profile setting, while the 1.x releases keep `<=>` and `-` (R79). It amends P1 (R80). Owner, 2026-12-24, through the integration session: "We need to find a better separator within columns". The integration session showed today's separators (`<=>` between values; `-` inside a repeat or DGV entry, so that a minus-strand repeat reads `AluSp-2147--`) and which characters the data files hold, and proposed `\|` and `:` in `default` and `msk` only, with `legacy` and `msk-legacy` keeping `<=>` and `-`. The owner answered: "Yes use those, but we should make it consistent from 2.0.0 onwards for legacy as well, we don't need to Maintain two routes". The integration session read "legacy as well" with "no two routes" as covering `msk-legacy` too; asked whether that reading was right, the owner confirmed it: "yes from 2.0.0 onwards we only don't need to maintain legacy separator seprately" (P24). No separate legacy separator is kept. |
| P24 | The owner's answers to three of section 16's items, 2026-12-24, through the integration session, which listed four: the coding-first gene rule for `default` (R77); the names `other_genes1` and `other_genes2` (R78); R80's `--map-separators`; and its reading that "legacy as well" includes `msk-legacy` (P23). The owner answered: "Default is ok, I think we should call overlapping genes, I am not sure why would we need a map separator discuss, yes from 2.0.0 onwards we only don't need to maintain legacy separator seprately". So `default` takes `"coding-first"` (R77); the columns are named for the overlapping genes, `overlapping_genes1` and `overlapping_genes2` in the integration session's reading (R78); and from 2.0.0 every profile, `msk-legacy` included, writes `\|` and `:` (P23). `--map-separators` was still being discussed; P25 settles it. The integration session and R77 had said the rule changes nothing under `default`; it changes five genes there, as MANE Select names 70 non-coding genes (R77). |
| P25 | R78's content and R80's check, 2026-12-24, through the integration session, which put two items to the owner after P24: R78's content as this spec proposed it, and for R80 a one-off check in place of `--map-separators`. The owner answered: "Yes to both". So `overlapping_genes1` and `overlapping_genes2` name every gene with an exon, intron or UTR hit at that breakpoint other than the chosen gene, listed or not, each once, in table order, joined with `\|`, and they fill under `-a` and with breakpoint files too (R78). The integration session's example for the owner: an hg38 SOX2 breakpoint under `default` gives `SOX2-OT`, where the listed genes alone would give an empty cell. And `golden_diff.py` gets no option: the 2.0.0 commit that switches the separators changes only the separators, and its message carries a one-off check that maps them back and shows no changed cell against the 1.x goldens (R80). This widens P22's "other listed genes" and settles P24's open point. |
| P17 | `default`'s list stays MANE Select alone (R30), and `msk` follows Genome Nexus (P12 to P14) (owner: "Q8 A only but for msk it should do what genome nexus does"). The integration session read A as `default` keeping MANE Select alone, and told the owner so. This answers Q8. |
| P26 | The `-rr` repeat file gets one format at 2.0.0 (R81). The owner, 2026-12-28: "The format of the file depends on us and we can be consistent going forward"; "So what you get when making the repeat file from the source does not have a header and if that is true then we should add it to the 2.0.0"; and "we should be flexible about chr vs no chr specifically for hg19". Checked the same day: the shipped hg19 file is UCSC's hg19 `rmsk` table cut to six fields, and neither has a header line (R81). |
| P27 | Room in the wheel (step 3) is the compact hg19 repeat file, in 1.9.0 (R8, R57, R82). The owner, 2026-12-31, answered "Yes" to the main session's proposal: one module reads the repeat and DGV files as text or as `.npz`; only the hg19 repeat file ships as `.npz`; text stays the input format for `-rr`, `-dgv` and a user's own profile; an explicit path to the old `repeat_region/hg19_repeatRegion.tsv` reads the `.npz` beside it with a warning until 2.0.0 removes that bridge; and the per-build packages (DEC-010) come with roadmap L4's hg38 repeat, DGV and UniProt files. The owner had asked in turn for "a standard index for these files like we have for bam and vcf", for "npz all files", and for "the whole resource is turned into a tar.xz or gz"; each was measured and set aside (R57). |
| P28 | D23 (the findings spec: with `--rna`, the read strand is ignored when transcripts of genes on opposite strands cover a breakpoint, issue #62) is fixed in 1.9.0. The owner, 2026-12-31: "lets add it as part of 1.9.0", then "Yes, strand picks the gene" for the rule in the findings spec's D23 row. Runs without `--rna` do not change, so no golden changes. Only a row whose body (txStart to txEnd) holds the breakpoint takes part; a row that holds it only in its promoter offers no state and is never dropped, as the gene rule counts only body hits and D19 makes a matching promoter row no fusion partner (the owner, 2026-12-31, chose "Body hits only", the main session's reading of "transcripts of different genes cover a breakpoint"). |

The four profiles (P3):

| Profile | Reference set | Transcript list | Kinase columns | MSK wording | What it matches today |
|---|---|---|---|---|---|
| `default` (the default) | new | MANE Select | yes | no | nothing |
| `msk` | new | the working group's list, Genome Nexus's `mskcc_canonical_transcript` column (P13): its overrides, then MANE, then Ensembl's longest or only transcript (P12), mapped to RefSeq (section 15); on hg19, the GRCh37 file's column, on Ensembl's release-87 table (P14, P19, P20) | yes | yes | nothing |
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

**MANE Select against UCSC's hg19 `ncbiRefSeqCurated`**, the P9 source (measured 2026-12-23 with the owner's OK; the
file's pins are in R25):

| | 2015 hg19 table | UCSC `refGene` (2020-08-18) | UCSC `ncbiRefSeqCurated` (2024-09-18) |
|---|---|---|---|
| Rows (off chr1-22, X, Y, M) | 52,475 (2,659) | 81,407 (3,301) | 99,517 (9,073) |
| Accessions / gene names | 48,730 / 26,010 | 76,482 / 28,295 | 90,529 / 29,766 |
| Versioned IDs | no | no | yes |
| MANE accession present, same gene name | 85.6% | 95.6% | 99.3% |
| MANE at its exact version | n/a | n/a | 19,296 of 19,363 (99.7%) |
| Panel genes with a MANE Select (446): MANE accession present | 429 | 443 (no CIC, MGA, PBRM1) | 446, all at the exact version |

- `ncbiRefSeqCurated` lacks 60 MANE genes, mostly gene families (olfactory receptors, KIR, PRAMEF, TBC1D3). 44 MANE
  transcripts sit only on hap, alt, fix or Un contigs (HLA-DRB3 and HLA-DRB4 on haps, DUX4 on chrUn, NOTCH2NLB and
  NOTCH2NLC on fix patches).
- 1,173 of the 2015 table's accessions are gone from it. That has no effect: `legacy` and `msk-legacy` keep the 2015
  table.
- Today's MSK list against it: 477 of the 478 panel accessions are present (ARID1B NM_020732 is gone), 8 of them at the
  list's version. That has no effect on `msk-legacy` either.

**hg38, and the Ensembl side** (downloaded and measured 2026-12-23 with the owner's OK; the pins are in R25 and R64):

- UCSC's hg38 `ncbiRefSeqCurated` (105,019 rows, 93,442 on chr1-22, X and Y) holds all 19,363 MANE Select transcripts
  at MANE's version, all 446 panel genes included; 46 of them sit only on alt or fix contigs. On the main chromosomes,
  every MANE transcript's span equals MANE's GRCh38 coordinates (19,299 rows).
- GENCODE V50, from UCSC in the same genePredExt format, holds MANE's Ensembl transcripts at their exact version on
  the main chromosomes: hg38 (`wgEncodeGencodeCompV50`) 19,299 (99.7%); hg19 (`wgEncodeGencodeCompV50lift37`,
  GENCODE's mapping to GRCh37, whose IDs carry a `_N` liftover suffix) 19,154 (98.9%). Each build has 445 of the 446
  panel genes: RYBP's MANE Ensembl transcript sits only on a fix patch.
- MANE pairs (`NM_` and `ENST`): on hg38 all 19,299 have identical exons and coding regions. On hg19
  (`ncbiRefSeqCurated` against lift37), 19,108 pairs are both present; 18,891 have identical exons, UTRs included, and
  18,940 (99.1%) identical coding exons. Among panel genes 443 of 445 are identical; MAP3K14 and CRLF2 differ. So
  Ensembl rows add nothing for MANE genes; they matter only for the working group's picks that are not MANE.
- Ensembl's own GRCh37 annotation (release 87, frozen in 2017) holds 17,285 (89.3%) of MANE's Ensembl transcripts by
  ID but only 447 (2.3%) at their version, and lacks the MANE transcripts of 41 panel genes, among them BRAF, ATM, MYC,
  NOTCH1, AKT1, RUNX1, KDM6A, PBRM1, ARID1B and CIC. GRCh37 tools built on release 87 therefore often use transcripts
  other than MANE's.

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
3.2 MB (hg19, 52,475 rows) and 3.4 MB (hg38, 56,835 rows) of it. UCSC's `ncbiRefSeqCurated` has 90,444 rows on
hg19's chr1-22, X, Y and M and 93,442 on hg38's chr1-22, X and Y (above), so a new table has about 1.7 times today's
rows, and two more columns: both new tables together add an estimated 10 to 13 MB. That is over the limit (R57).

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
- R2. The wording's four columns follow the fact columns, in `msk` and `msk-legacy` only (P4); only the new end columns
  of `default` and `msk` (R66, R78) come after them. So there are three column sets: 22, 24 and 28 functional columns
  before the end columns. R78's two (P22) make four sets: `default` 26, `msk` 30; with R66's two as well, 28 and 32.
- R3. Flags change the layout as they do today: `-c` gives any profile a list and the kinase columns; `-a` (R16)
  takes the profile's list away and the kinase columns with it. `-a`: **Accepted** (the owner's go on the 1.8.0 plan,
  relayed 2026-12-30: "Yes start").

## 7. Reference sets

```
iAnnotateSV/data/
  reference_sets/
    refseq-2015/set.json          points at references/hg18|hg19|hg38.sv.table.txt, which stay where they are
                                  (in 1.8.0 and 1.9.0; they move in 2.0.0, see R7)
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
- R7. **Holds until 2.0.0; the owner changed it for 2.0.0** (below). `refseq-2015` is a manifest only. It points at
  `references/hg18.sv.table.txt`, `references/hg19.sv.table.txt` and `references/hg38.sv.table.txt` where they are,
  names `canonicalInfo/canonical_transcripts.txt` as the kinase fallback list and today's `cosmic/` files, and has no
  default list. Their bytes and paths do not change (P1), so the paths that users pass to `-rf`, the LFS line of the
  hg19 table and the plain-git exception of the hg18 and hg38 tables (`data-and-lfs.md` rule 2) all stay. Moving them
  would need an entry in `.agents/decisions.md` and would break those paths.

  **Decision: the 2015 tables move into `reference_sets/refseq-2015/` in 2.0.0** (owner, 2026-12-29: "B"; owner,
  2026-12-30: "A"). "B" chose to move the tables into `reference_sets/refseq-2015/`. "A" chose when: the move waits for
  2.0.0 and its other breaking changes. So 1.8.0's `refseq-2015/set.json` points at today's paths, which is R7 as
  written above, and the move changes R7 at 2.0.0. Why 2.0.0: the move breaks documented `-rf` paths, and no bridge
  keeps every reader of the old path working. The move must carry all of the following:
  - `.gitattributes` line 1 (the hg19 LFS path), in the same commit as the move;
  - `data-and-lfs.md` rule 2, the hg18/hg38 plain-git exception named by path;
  - a two-path exception in `.githooks/pre-commit`, which blocks any staged non-LFS file of 1 MB or more, or else
    hg18 and hg38 moved into LFS;
  - `scripts/data_from_image.sh`, which needs an old-path fallback until an image of 1.8.0 or later is pinned;
  - the defaults in `iAnnotateSV.py` and `MskReport.py`, through `set.json`;
  - the slices layout (`scripts/make_test_slices.py`);
  - `test_index.py`, `test_data_path.py`, `test_check_data.py`, `test_hg38_facts.py`;
  - `kinase_to_cds.py`, `make_benchmark_svs.py`;
  - the `explain-sv` and `qa-check` skills, and `AGENTS.md`'s `git lfs pull` include list;
  - eight docs pages (`development/docs.md`, `first-run.md`, `install.md`, `builds.md`, `dna.md`,
    `msk-profile.md`, `cli.md`, and `reference/reference-sets.md`, new in 1.8.0);
  - a CHANGES line for users who pass the old path to `-rf`.

  Under DEC-050 (DEC-033 until 2026-12-31) this decision stays in this spec; its entry in `.agents/decisions.md` comes
  when the spec is deleted.
- R8. The per-build shared files (repeat, DGV, UniProt, cytoband) stay where they are and outside sets; their flags
  and default paths do not change.
  **Amended 2026-12-31 (owner, P27):** one default path changes in 1.9.0. The default `-rr` file becomes
  `repeat_region/<build>_repeatRegion.npz`, and hg19's is the compact form of today's `hg19_repeatRegion.tsv`, which
  leaves the package (R57, R82). Until 2.0.0, a `-rr` (or `AddExternalAnnotations.py -r`) path whose file name is
  `hg19_repeatRegion.tsv`, that does not exist and has `hg19_repeatRegion.npz` beside it, reads that `.npz` and logs
  one warning naming it; 2.0.0 removes this bridge. Every other path, flag and default stays.
- R9. `MskReport._shipped_table` reads the table of the profile's set for the build, not the fixed path
  `references/<build>.sv.table.txt`.
- R10. `references/ensembl_hg38.sv.table.txt.gz` stays an `-rf` file, outside any set. An Ensembl-only set is out of
  scope; Ensembl or GENCODE rows may join the `msk` set (R63, R64).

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
| `builds` | an object per build (`hg19`, `hg38`, and `hg18` in `refseq-2015` only) with: `table`; `default_list` (absent in `refseq-2015`); `kinase_fallback_list`; `cosmic_census`, `cosmic_fusion_counts`; for each of those files its `sha256`; and `sources`, a list of `{name, url, release, last_modified, downloaded, size, sha256}` for the inputs that built that build's files (empty in `refseq-2015`, whose `description` gives the owner's account of its origin: UCSC's Table Browser, about 2015) |
| `built_by` | the script and its commit, for example `scripts/build_reference_set.py at abc1234` (absent in `refseq-2015`) |
| `counts` | the builder's summary per build (R34) |

- R13. `profile.json` fields:

| Field | Value |
|---|---|
| `format` | `1` |
| `name`, `description` | the folder name; one sentence |
| `reference_set` | a set's name |
| `transcript_list` | `"reference-set"` (the set's default list for the run's build), a path, an object of paths per build, or `null` (no list) |
| `wording` | `null`, or `{"rules": "msk", "transcripts", "hotspots", "tumour_suppressors", "kinase_domains_cds", "oncokb_fallback_fusions"}`, each a path, with a `sha256` for each. `transcripts` gives the reported names and the panel, as `canonical_transcripts.tsv` does today; it may be the same file as `transcript_list`. `"msk"` is the one rule set there is (`MskReport`). `special_transcripts` names the transcripts the rules test for (R70) |
| `transcript_list_source` | optional, for a list kept outside this repo: `{name, url, commit, file, date, sha256}`, with a tag or version in place of the commit if the source has one (R65) |
| `gene_rule` | `"table-order"` (D17: the first listed gene in table order) or `"coding-first"` (R77); a missing field means `"table-order"` |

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
 "reference_set": "refseq-YYYY-MM", "transcript_list": "reference-set", "gene_rule": "coding-first",
 "wording": null}
```

```json
{"format": 1, "name": "msk-legacy",
 "description": "The 2015 tables, the MSK list of sv_annotator with cv6 winning, and the MSK wording (sv_annotator parity).",
 "reference_set": "refseq-2015",
 "transcript_list": "profiles/msk/canonical_transcripts.tsv",
 "gene_rule": "table-order",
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
| transcript list | `-c` (a gene list or a breakpoint file); else none when `-a` is given (**Accepted**, below); else the profile's list for the build; else none |
| kinase fallback list | the set's, for the build (there is no flag; `-rf` does not change it) |
| wording files | the profile's (no flags) |
| COSMIC files | `-cc`, `-cct`; else the set's |
| repeat, DGV, UniProt, cytoband | the flags; else today's per-build defaults |

  `-a/--autoSelect`, **Accepted** (the owner's go on the 1.8.0 plan, relayed 2026-12-30: "Yes start"): drops the
  profile's list, so the D16 pick applies. `-c` wins over `-a`, as today, and one warning says that `-a` was ignored.
  With no list to drop (`msk`, `legacy`), `-a` does nothing. Built in 1.8.0 (`ReferenceSet.resolve`). The flag exists
  and does nothing today (section 4), so no command that works today changes meaning. Two reasons:

  1. It keeps 1.6.0's default run (the wording on an auto pick) reachable as `--profile msk-legacy -a`, so the
     `hg19_auto` golden keeps its bytes (R38) until 2.0.0's separators change its annotated file (R80).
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

  **Decision: the fit check's scope; it changes R17** (owner, 2026-12-29: "B"). Warnings go only to what the user
  supplied: their own `-c` list, or their `-rf` table. When a run uses only shipped files, the known misfits are logged
  once, as counts at INFO, with the names at DEBUG. Default runs warn no more than they did in 1.6.0. As built in
  1.8.0 (`ReferenceSet.fit_check`): with `-rf` every kind warns; with `-c` the transcript list and the breakpoint file
  warn; a `-c` or `-rf` path inside the package data counts as shipped, not as supplied (owner, 2026-12-31: "Shipped
  lists: INFO"); the kinase table's transcripts are always INFO, since `MskReport` places a domain that the table lacks
  on the set's table (R9). The version line above waits for versioned tables (step 4).
- R18. Provenance: at run start the log gets one INFO line each for: the profile and its manifest path; the set's name
  and each source pin of the run's build; every file the run reads from the profile or the set (table, lists, wording
  files, COSMIC files) with its path and the sha256 of its bytes; and each flag that replaced a profile value.
- R19. A file read from the package data (not from `IANNOTATESV_DATA_DIR`) whose sha256 differs from its manifest gets
  one warning naming it. The run goes on. The release gate checks every manifest (R60).
- R20. 1.6.0's warning "the MSK columns use auto-selected transcripts; pass -c ... to match sv_annotator" stays, for
  a wording profile run with `-a`; its advice becomes "drop -a".
- R21. These stop the run with a message, before anything is written: an unknown profile (argparse); a broken manifest
  (R11); a set without the run's build (the message names `--profile legacy` and `-rf`). Nothing stops for a missing
  list: `msk` gets its new meaning only together with its list (P7, R48).
- R22. Only run-start code changes: `Profile.load_profile` reads the manifest, a small new module reads sets and runs the
  fit check, `main` fills the paths, and `MskReport._shipped_table` takes its path (R9). Zones, picks, site text, fusion
  text, the kinase step and the wording rules do not change (P2). Two exceptions, both **Proposed** in section 15:
  the list loader trims cells and keeps a repeated gene's first row (R69, a listed defect fix), and `MskReport` takes
  the transcripts its rules test for from the profile (R70). Neither changes a shipped golden.
- R23. hg18: only `refseq-2015` has an hg18 table. `-r hg18` with `default` (or `none`, P8) or `msk` stops and names
  `--profile legacy`.

## 10. The table builder

`scripts/build_reference_set.py fetch --pins PINS.json --cache DIR`, then
`scripts/build_reference_set.py build --name refseq-YYYY-MM --pins PINS.json --cache DIR [--msk-list FILE]
[--kinase-table iAnnotateSV/data/profiles/msk/kinase_domains_hg19_genomic.tsv] --out DIR`

- R24. **Proposed.** Two steps, as the owner's route was UCSC's Table Browser (section 1) and UCSC replaces some tables
  in place:
  - `fetch` downloads the pinned files (R25) into a cache folder outside the repo, in place of clicking through the
    Table Browser. It records for each file its URL, the download date, the server's `Last-Modified`, the size and the
    sha256. It is run by hand, and only with the owner's OK for each file that has not been downloaded before.
  - `build` reads only the cached files, and stops when a file's sha256 differs from its pin. Every pin goes into
    `set.json` (R12).
- R25. Pinned sources:
  - hg19 (P9): UCSC `https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/ncbiRefSeqCurated.txt.gz`, 4,607,912
    bytes, `Last-Modified` 2024-09-18, sha256 `daf41b6c1a7465f71e0de1e680b973249b9345bab6adad15b48acd620ea30062`. It is
    UCSC's conversion of NCBI's GRCh37 RefSeq release `GCF_000001405.25-RS_2024_09` (evidence freeze 2024-09-02), the
    latest RefSeq annotation of GRCh37 (section 17).
  - hg38 (P15), the same table as hg19's, for parity between builds: UCSC
    `https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/ncbiRefSeqCurated.txt.gz`, 4,801,131 bytes,
    `Last-Modified` 2025-08-13, sha256 `67090326b606658bdabdfe5f8dcb97b7943ac802c7945399522be7174ec021ca`. It holds
    every MANE v1.5 Select transcript at MANE's version and span (section 5), which fits research of 2026-12-23 that
    found it built from `RS_2025_08`, the RefSeq release MANE v1.5 was built on. UCSC's hg38 `ncbiRefSeq` also holds
    `XM_` and `XR_` models, so it is not the source.
  - MANE: `MANE.GRCh38.v1.5.summary.txt.gz`, sha256 in section 5. UCSC also has a MANE track on hg38 (`mane.bb`,
    v1.5); hg19 has none.
- R26. Rows: `NM_` and `NR_` accessions only, as in the 2015 tables. `ncbiRefSeqCurated` holds no `XM_` or `XR_`
  (computed models); the builder checks that, and drops any other prefix. The brief's "reviewed" is read as this prefix
  rule; a filter on RefSeq status (REVIEWED, VALIDATED, PROVISIONAL and so on) would drop curated records and is not
  proposed. **Proposed:** chromosomes chr1-22, X and Y only, the ones that are annotated (`coordinates-and-sites.md`).
  A transcript placed on several of them keeps one row per placement (the pseudoautosomal copies, multicopy genes), as
  today. Rows on chrM and on hap, alt, fix and Un contigs are dropped and counted (hg19: 9,073 rows). The 2015 table
  kept 2,659 hap rows, which no run could reach.
- R27. Columns: today's 12, with the same names in the same order, and two more at the end:

| Column | Value |
|---|---|
| `accession` | the versioned accession, `NM_005157.6` |
| `mane` | `MANE Select`, `MANE Plus Clinical` or empty, as in MANE's `MANE_status` |

  From UCSC's 16 columns the builder drops `bin`, `score`, `cdsStartStat` and `cdsEndStat`, keeps the other 12 in
  today's order, and splits `name` into `#name` and `accession`. `#name` stays unversioned (`NM_005157`), so
  `transcript1` and `transcript2`, the wording and every lookup see the same form as today. Starts are 0-based in the
  file and ends 1-based; lists end with a comma; a non-coding row has
  `cdsStart = cdsEnd = txEnd` and every frame `-1`; `exonFrames` holds the frame of each exon's first coding base, `-1`
  for an exon with none, as UCSC's genePred tables write it.
- R28. **Proposed.** Row order: chromosome (1-22, X, Y), then `txStart`, `txEnd`, `#name`. Table order decides D16's
  last tie, `FindCT`'s fallback and the gene rule between overlapping listed genes (oracle row 10), so it is fixed and
  documented. There is no MANE-first order (P6).
- R29. Each MANE transcript is marked from the pinned MANE summary, matched by accession. A different version is counted
  in the report, not an error. MANE has no GRCh37 placement, so on hg19 the mark goes by accession alone.
- R30. The default list of each build is MANE Select, keyed by that build table's `name2` for the accession, with the
  versioned accession: columns `Gene` and `Transcripts`, which `helper.ReadTranscriptFile` and the kinase step read.
  `default` does not take `msk`'s rule for other genes (P17): a gene without MANE Select gets `FindCT`'s fallback.
- R31. The build fails (exit 1, naming each transcript and build) when a transcript that must be there is missing from
  the build's table (on chr1-22, X or Y), matched without version. Differing versions are counted, not fatal.
  - Both builds: every transcript of the MSK list (when given) and of the MSK kinase table.
  - hg38: every MANE Select transcript that the hg38 source places on chr1-22, X or Y. The source holds all 19,363,
    but 46 only on alt or fix contigs, whose rows R26 drops; those are left out of the hg38 default list and named, as
    on hg19.
  - hg19 (**Proposed**): every MANE Select transcript that the hg19 source places on chr1-22, X or Y. MANE has no
    GRCh37 placement, so some are expected to be missing: the hg19 source lacks 60 MANE genes and places 44 MANE
    transcripts only on other contigs (section 5). Those are left out of the hg19 default list and named in the build
    report and in `set.json`. No SV on those contigs is annotated anyway (`coordinates-and-sites.md`).
- R32. Two checks fail the build, so that a 0-based/1-based slip, a column shift or a frame error cannot pass:
  1. **Structure**, on every row: `exonCount` equals the number of starts and of ends; each exon starts before it
     ends, and exons are in order without overlap; `txStart <= cdsStart <= cdsEnd <= txEnd`; a non-coding row has
     `cdsStart = cdsEnd` and every frame `-1`; a coding row has a frame other than `-1` on each exon that overlaps the
     coding range, and `-1` on the others.
  2. **The 2015 tables.** UCSC's route was the same in 2015 (section 1), so a new row whose accession, chromosome,
     strand, exons and coding bounds equal a `refseq-2015` row must equal it in all 12 columns, `name2` excepted
     (renames are reported). Any other difference fails the build.
- R33. The same inputs give the same bytes: sorted rows, gzip without a time stamp. `set.json` records each output's
  sha256.
- R34. The build report is printed, stored in `set.json` (`counts`) and summarised in `iAnnotateSV/data/README.md`:
  rows per prefix; rows dropped by prefix and by chromosome; MANE Select and Plus Clinical marked; rows identical to,
  changed from, new since and gone since `refseq-2015`; gene renames; version differences; MSK list coverage; and
  R35's COSMIC lists: the symbols left as they are, the census symbols whose Gene ID MANE places on another
  chromosome, and the names that two or more census symbols share.
- R35. COSMIC translation: a census `Symbol` takes the MANE `symbol` of its `GeneID` (the census has an NCBI Gene ID
  column; the MANE summary maps `#NCBI_GeneID` to `symbol`), when the set's table uses that name. A fusion-count gene,
  which has no ID, takes the new name of its 2015 accessions: a symbol whose 2015 transcripts carry another `name2` in
  the new table takes that name. A symbol that neither route translates stays as
  it is and is listed in the report. No count or text changes.
  **Amended 2027-01-01 (owner, Q13): the chromosome check.** A census `GeneID` counts only when MANE places that gene
  on the census row's chromosome: MANE's `GRCh38_chr` (`NC_000001` to `NC_000022` as 1 to 22, `NC_000023` as X,
  `NC_000024` as Y) is one of the row's `Chr` values (`X,Y` names both); a gene MANE places on a patch matches none.
  Otherwise the symbol takes the 2015 route, as a fusion-count gene does, and the report lists it
  (`cosmic_other_chromosome`): HIST1H3B, on chromosome 6, carries H3F3A's Gene ID 3020, on chromosome 1, and becomes
  H3C2, not H3-3A. A fusion-count gene that is not in the census has no chromosome and is translated as before. Census
  symbols that share a name after translation stay, as each pair is one gene under an old and a new name (CCDC6 and
  D10S170 as CCDC6, CDKN2A and CDKN2a(p14) as CDKN2A, EVI1 and MDS1 as MECOM), and the report lists each shared name
  with its symbols (`cosmic_shared_names`).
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
  profile. Like every golden today, they change only for a listed defect fix in shared code, with its defect ID. The one
  exception is 2.0.0's separators, which change their annotated goldens once (P23, R80).
- R38. If R16's `-a` is not taken, no command writes `hg19_auto` any more. It is then replaced by `hg19_legacy` once:
  `golden_diff.py` shows the four `removed column` lines and the `oncokb_source` cells, nothing else. That is an
  exception to gate 4's rule against removed columns, recorded in an entry in `.agents/decisions.md`.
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
  **Amended 2026-12-31 (owner):** 1.8.0 built the first two (`test_resolve`, `test_fit_check`) and left 41 test
  functions of 41 (DEC-045). In 1.9.0 the builder's case table is the one new function, and the cap rises to
  42 for it (DEC-051, which replaces DEC-045; the owner answered "Yes" to raising it for the builder's checks).
  Everything else 1.9.0 tests is a row of an existing table: R82's formats and bridge, D23's runs, `--profile
  default`'s resolution and the built-set keys, the new manifest in `check_data`, and the `hg19_default` golden.
  Duplicated lines were 26 of 32 at f64adc6, after 1.8.0; 1.9.0's code adds none.
- R43. `scripts/regen_golden.sh` gets one line per golden with its command. `scripts/docs_sync.py` moves the example
  tables of pages that show a bare run (the home page, the first run) to `hg19_default`; the other blocks keep their
  golden.

## 12. Output contract

- R44. `output-contract.md` gets the column sets of section 6. "13 columns without `-c`, 15 with `-c`" becomes "without a
  list, or with a list (the profile's or `-c`)", and "unless `--profile none`" becomes "with `--profile msk` or
  `msk-legacy`".
- R45. The wording's four columns are written by `msk` and `msk-legacy` only (P4).
- R46. Every profile keeps the existing columns' names and order. Between profiles, values differ only through the set
  and the list, never through the code, with one exception, the owner's: the profile's `gene_rule` (R77, P22).
- R79. Separators from 2.0.0 (P23). In every profile, a cell with several values joins them with `|`, and an entry with
  several fields joins them with `:`. One rule in the code, with no profile setting; 1.x keeps `<=>` and `-`, since a
  minor changes no output (R52). `output-contract.md`'s rule that existing cells keep their values gains this one
  exception, the owner's.
  - The nine columns, all in `_Annotated.txt` and its `.xlsx` and `.json` (the functional file has none), as the code on
    `develop` at 80d786b writes them:
    - `repName-repClass-repFamily:-site1` and `-site2`: values joined with `<=>` at `AddExternalAnnotations.py:138-139`
      and `:171-172`; each entry is the repeat file's name, score and strand joined with `-`
      (`AnnotateForRepeatRegion.py:51`, `:64`). `ERVL-E-int-980--` becomes `ERVL-E-int:980:-`.
    - `DGv_Name-DGv_VarType-site1` and `-site2`: values at `AddExternalAnnotations.py:159-160` and `:186-187`; each
      entry is name and type joined with `-` (`AnnotateForDGv.py:57`, `:65`). `nsv871610-Gain<=>nsv832203-Loss` becomes
      `nsv871610:Gain|nsv832203:Loss`.
    - `CC_Chr_Band`, `CC_Tumour_Types(Somatic)`, `CC_Cancer_Syndrome`, `CC_Mutation_Type` and
      `CC_Translocation_Partner`: values at `AddExternalAnnotations.py:152-156` and `:181-185`. Each entry is already
      `site1:` or `site2:` and the Census value (`AnnotateForCosmic.py:28`, `:39`), so only `<=>` changes:
      `site1:7q34<=>site2:7q34` becomes `site1:7q34|site2:7q34`. An empty Census value stays one space (`:31`, `:42`),
      and the `,` and `;` inside Census values stay.
    - New columns of 2.0.0 with several values follow the rule: R78's `overlapping_genes1` and `overlapping_genes2`.
  - Not changed: every column name (the output rule), including the `-` and `:` inside names such as
    `repName-repClass-repFamily:-site1`; `Cosmic_Fusion_Counts`, one number (the `gene1-gene2` key at
    `AnnotateForCosmic.py:53-61` is internal); and the text cells, which are not lists: `site1`, `site2`, `fusion` with
    its `{A:B}`, `kinase_domain1` and `kinase_domain2`, the fact columns (`cdna1` as `chrN:g.POS`), and the MSK
    wording's `Note`, `Annotation` and `Position`, copied from sv_annotator at de479f1. Input files (tables, lists, `-c`
    files) keep their formats.
  - Nothing in the package reads these cells back. The wording (`MskReport.py`) and the OncoKB query (`OncoKB.py`) run
    in `processSV` (`AnnotateFactsAndProfile.run`, `iAnnotateSV.py:399`), before `AddExternalAnnotations.main` adds the
    external columns to the written functional file (`iAnnotateSV.py:271`, `:279`); the OncoKB query reads `fusion`'s
    `{A:B}`, and `Profile.py` reads no output. `scripts/golden_diff.py` compares cells as text, and
    `scripts/docs_sync.py` copies the example cells of `docs/reference/output.md` from the goldens. What changes with
    the code: `tests/test_intervals.py:37` (`['nsv467961-Gain']` becomes `['nsv467961:Gain']`), the annotated goldens (R80)
    and the docs and rules (R54).
  - The shipped data hold neither character, measured 2026-12-24. The hg19 repeat file (5,298,130 rows) has no `|` or
    `:` in name, score or strand, while 189,233 names (210 distinct, such as `GA-rich` and `ERVL-E-int`) and 2,256,029
    strands hold `-`, so today's entries cannot be split back. The DGV file (202,430 rows) has no `|`, `:` or `-` in
    name or type. The Census's five columns have no `|` or `:`. The gene names of the 2015 hg18, hg19 and hg38 tables,
    `ensembl_hg38.sv.table.txt.gz`, hg38 `ncbiRefSeqCurated` and R74's table have no `|` or `:`. So every cell splits
    exactly on `|`, then `:`. **Proposed:** the builder stops if a gene name of its tables or a value of its translated
    COSMIC files holds either (R31); a file passed with `-rr`, `-dgv` or `-cc` is the user's and is not checked.
  - A cell's first character does not change, so the XLSX formula rule (`output-contract.md`) is not affected.
- R80. `legacy` and `msk-legacy` from 2.0.0 (P1 as amended by P23). Their output is 1.6.0's byte for byte except in
  R79's nine columns, where only the separators differ.
  - The check (P25). One 2.0.0 commit switches the separators, and it changes nothing but the separators. Its message
    carries a one-off check, with its commands and `golden_diff.py`'s output: map each cell of those columns in the new
    goldens back, `|` to `<=>` in all nine and `:` to `-` in the four repeat and DGV columns only (the Census entries'
    `site1:` and `site2:` already used `:`); `golden_diff.py` then shows no changed cell against the 1.x goldens. Every
    other cell matches without mapping. The mapping works only in that direction: it is exact because no value holds
    `|` or `:` (R79), while 1.6.0's `-` cannot be split, as repeat names hold `-`. `golden_diff.py` gets no option for
    it; after that commit the goldens hold the new separators and compare as usual.
  - The goldens of the 2015 set change once, at 2.0.0, in those columns only: on today's goldens, every row of
    `hg19_cv6_annotated.tsv` (30 rows, 145 cells) and 128 of `hg19_auto_annotated.tsv`'s 132 rows (500 cells), and
    `hg19_legacy`'s annotated golden likewise once step 2 adds it. The functional goldens do not change. The commit
    names P23 for each changed row, the decision it follows (`validation-gates.md`). This amends R37.
    `validation-gates.md:31` lets external columns change only in rows whose `gene1` or `gene2` changed, so the same
    commit adds a line there for this exception (R54).

## 13. Migration

- R47. In 2.0.0 (R52) the default changes from `msk` to `default`. A run without `--profile` then changes: other tables
  and transcripts (MANE), site text on newer transcript models, the kinase columns inserted at positions 9 and 13 (later
  columns move), no wording, and `oncokb_source` empty. A pipeline that must keep its 1.6.0 output pins `--profile
  msk-legacy` (MSK runs, with their own `-c` if they pass one) or `--profile legacy` before it upgrades. From 2.0.0
  these keep 1.6.0's output except the separators inside nine external columns, which every profile changes: a pipeline
  that splits those cells on `<=>`, or a repeat or DGV entry on `-`, splits on `|` and `:` instead (P23, R79, R80). The
  release notes say this first.
- R48. `--profile msk` changes meaning in 2.0.0: the new set and the new MSK list (P7, R52). Until then `msk` keeps its
  1.6.0 meaning, in the 1.x releases and on `develop`: the 2015 tables, no list (the D16 pick, with 1.6.0's warning) and
  the wording, which is what `--profile msk-legacy -a` gives. In 2.0.0, each `msk` run writes one warning: "`--profile
  msk` now uses reference set NAME and the MSK list of DATE; `--profile msk-legacy` gives the 1.6.0 MSK output, apart
  from the cell separators". `msk` follows Genome Nexus on each build (P14), so hg19 and hg38 output name different
  transcripts for 2,177 protein-coding genes, 25 of them overrides (24 once RAD51B's list error is set aside: FGFR1,
  NF1, ROS1, ...; section 15). On hg19 they are Ensembl transcripts (`ENST`), and on hg38 mostly RefSeq ones (P19). The
  release notes say so and name the overrides.
- R49. `--profile none` stays, as another name for `default` (P8). It keeps its 1.6.0 meaning until `default` becomes
  the default in 2.0.0 (R52). 1.6.0's `--profile none` without `-c` gives exactly what `legacy` gives (measured), so
  callers that pass it get the new tables, the MANE list and the kinase columns from the switch on. **Proposed:** the
  release notes say so next to R47 and name `--profile legacy` as the way to keep 1.6.0's output, and in 2.0.0 each
  `none` run writes one warning: "`--profile none` is now another name for `default`; `--profile legacy` gives the 1.6.0
  output, apart from the cell separators".
- R50. hg18 runs pass `--profile legacy` (R23).
- R51. RNA runs (`-rf references/ensembl_hg38.sv.table.txt.gz --rna`) pass `--profile legacy`, or
  `--profile msk-legacy -a` for 1.6.0's wording (R16). `docs/guides/rna.md` says so; the fit check warns about any other
  choice when the list or table is the user's own (a package file logs at INFO).
- R52. The versions (P10, P11). **Proposed:** the work reaches 2.0.0 in these releases, numbered in the order they are
  cut. If a step slips, the next release takes the next number; none is skipped.

| Release | Carries (section 18) | Why this bump |
|---|---|---|
| 1.6.0 | the sv_annotator merge (#79), cut now from `develop` at 80d786b | outside this spec |
| 1.6.x, 1.7.x, ... | fixes to a released version, only if needed | patch: fixes only; output unchanged, or changed only by a listed defect fix |
| 1.6.1 | the interval index (step 1, its spec deleted when done; amended 2026-12-25, it replaces the polars port) | patch: it fixes how the code scales; no output change, no new option, no new dependency |
| 1.6.2 | the D13, D20 and D21 fixes | patch: listed defects; golden rows change only by D20 and D21 (D13 changes none, as no golden SV falls in that repeat) |
| 1.7.0 | pandas 3, with Python 3.11 or newer (owner, 2026-12-25) | minor: Python 3.10 users can no longer install it; the defaults and every golden unchanged |
| 1.8.0 | profiles and reference-set plumbing (step 2): `--profile legacy` and `msk-legacy`, the manifests, `-a` dropping a profile's list, the fit check and the provenance log; the list loader's fix (R69) | minor: new opt-in profiles and a flag that now does something; the defaults, `--profile msk` and `none`, and every golden unchanged (`hg19_legacy` is added, not changed) |
| 1.9.0 | the builder, the new reference sets and `default` as an opt-in, `--profile default` (step 4), with the room in the wheel (step 3) unless that shipped earlier; amended 2026-12-31 (owner): step 3 is the compact hg19 repeat file (P27), and the D23 fix joins (P28) | minor: a new opt-in profile and its data; the defaults and every golden unchanged (`hg19_default` is added). The profile is named for its 2.0.0 role. D23 is a listed defect fix, as D22 was in 1.8.0: it changes only `--rna` runs whose breakpoint has transcripts of genes on opposite strands, and no golden runs `--rna`. The `-rr` default path changes (R8), with a bridge for the old path; no output change with the package's files; a `.tsv` of your own in `IANNOTATESV_DATA_DIR` is no longer the default. |
| 2.0.0 | `default` becomes the default, `none` follows it, and `msk` gets the new set and the colleague's list (steps 5 and 6); every profile's new separators (step 5, P23); one `-rr` repeat file format, with no header guess (R81) | major: a run without `--profile`, and runs with `--profile msk` or `none`, give other output and other columns; every profile, `legacy` and `msk-legacy` included, writes other separators inside nine external columns (R79) |

  - A minor adds only opt-in features: the defaults and every current golden stay byte-for-byte identical, and new
    goldens may be added. A patch carries only fixes, and each output change in it names its defect ID.
  - Changes to docs or CI alone get no release; they ship with the next one. So does step 3 alone, which changes no
    output (roadmap L4).
  - Steps 5 and 6 merge into `develop` only after the last 1.x minor's `release/X.Y.Z` branch is cut, so `develop`
    never holds 2.0.0 changes while a 1.x minor is still planned. A 1.x fix after that goes through
    `hotfix/X.Y.Z` from `master` (`git-flow.md`).
  - Until 2.0.0 the package default stays `msk` with its 1.6.0 meaning.
- R53. `CHANGES.md`, under `## Unreleased`, in the commits that make the changes: profiles and sets; the default change
  and how to keep 1.6.0's output; `--profile msk`; `--profile none`; `-a`; the builder; at 2.0.0, the separators: `|`
  between the values in a cell and `:` between an entry's fields, in every profile, naming the nine columns and saying
  that a cell split on `<=>`, or a repeat or DGV entry split on `-`, is now split on `|` and `:` (R79, R80); each new
  data file with its sources and licences (for the `msk` lists, the source only: P16).
- R54. Docs, in the same commits:
  - New pages: `docs/guides/profiles.md` (choosing a profile, the four profiles, flags that override them, the column
    sets, moving from 1.6.0) and `docs/reference/reference-sets.md` (the folder layout, the manifest fields, the
    builder, the fit-check and provenance lines).
  - Updated pages: `docs/guides/msk-profile.md` ("Choose the profile", "Match sv_annotator"), `transcripts.md`,
    `builds.md`, `rna.md`, `docs/reference/output.md` (at 2.0.0 also its notes on `<=>` and on `AluSx-2175-+`, R79),
    `docs/concepts/run-flow.md`, `docs/includes/abbreviations.md` (MANE). `docs/reference/cli.md` and the example tables
    through `scripts/docs_sync.py --write`; `docs/reference/data.md` through `iAnnotateSV/data/README.md`.
  - Rules: `AGENTS.md` (layout, invariant 4 on canonical lists, and at 2.0.0 the repeat cells' `repName:score:strand`),
    `architecture.md` (step 1 resolves the profile), `output-contract.md` (with R79's separators and their exception to
    the rule), `data-and-lfs.md`, `validation-gates.md` (the golden list, and at 2.0.0 a line for the separators'
    exception to its rule on external columns, R80), `docs.md` (manifests as the source of the profile facts); then
    the rules check in `.agents/evals/rules-qa.md`.
  - Entries in `.agents/decisions.md`: P1-P28, and each **Proposed** item the owner accepts.

## 14. Data rules

- R55. LFS: the two new tables (1 MB or more) get their own path lines in `.gitattributes`, for example
  `iAnnotateSV/data/reference_sets/refseq-YYYY-MM/hg19.sv.table.txt.gz`, and `data-and-lfs.md` rule 2 lists them. The
  lists (about 0.5 MB each), the manifests and the translated COSMIC files stay plain git. The 2015 tables neither move
  nor change (R7), so their LFS line and the plain-git exception stay as they are (in 1.8.0 and 1.9.0; they move in
  2.0.0, see R7).
- R56. The source files (UCSC tables, the MANE summary, any Ensembl or GENCODE file, the importer file as
  downloaded) are never committed. Only the builder's outputs and the profiles' own files are.
- R57. Size: every file in `dist/` is at most 90,000,000 bytes. Today's estimated 86.5 MB plus the new tables (an
  estimated 10 to 13 MB, section 5, and hg19 `msk`'s Ensembl table, 8.6 MB measured: R74, P20) passes that. Following
  the rules of 2026-12-19 and 2026-12-20, room is made first without changing output: roadmap L4's compact repeat file
  (the repeat file takes 59.0 MB of today's zip; L3's form measured 59.1 to 36.0 MB) lands before the new set, or with
  it. If the check still fails after that, the per-build split (`iannotatesv-data-hg19`, `iannotatesv-data-hg38`,
  decided 2026-12-20) comes first. With that saving, the estimate is about 82 to 85 MB. (Amended 2026-12-25: the compact
  file moved from L3 to L4 when the index shipped in 1.6.1; its spec was deleted when done.)
  **Amended 2026-12-31 (owner, P27): the room route.** Step 3 ships in 1.9.0 as R82's compact hg19 repeat file, in its
  own pull request before the new set. Measured 2026-12-31 on the shipped file: 177,598,492 bytes of text become a
  36,012,410-byte `.npz` (35.9 MB in a zip, against 59.1 MB for the text); its arrays load in 0.12 s (an estimated 0.3 s with
  the index built), where the text reader takes 1.6 s; and the text comes back byte for byte. The wheel then drops from
  about 86.5 MB to about 63 MB, and to about 74 to 76 MB with the new set's two tables. The per-build packages
  (DEC-010) wait for roadmap L4, when the hg38 repeat, DGV and UniProt files come and the size check decides. Measured
  and not taken:
  - bgzip with a tabix index (58.2 MB): barely smaller than today's 59.1 MB, and it needs htslib or pysam, a new
    dependency, for a lookup the interval index already does in memory.
  - `.npz` for every data file: the other files are small beside the repeat file, and text stays the format users
    give and read.
  - The whole data folder as one `tar.xz` (63.2 MB) or `tar.gz` (86.2 MB, no gain): the package would unpack its
    data before a run could read it, and the data paths users pass (`-rf`, `-rr` and the others) would stop pointing
    at files.
- R58. The new tables ship gzip-compressed, as `references/ensembl_hg38.sv.table.txt.gz` does. That does not help the
  size check: the wheel is a zip and already compresses each table (hg19: 13.7 MB plain, 3.2 MB in the zip, 3.2 MB as
  `.gz`). It cuts the LFS storage and download, and the installed size, about four times. pandas infers gzip from the
  `.gz` suffix (`compression='infer'`, checked for pandas 2.2); every script that opens a table itself (the slicer,
  `kinase_to_cds.py`) handles `.gz` too.
- R59. The wheel and the image ship the data, as decided on 2026-12-19. Poetry's `packages = [{include = "iAnnotateSV"}]`
  puts every tracked file under `iAnnotateSV/` in the wheel. An `include` entry without a format applies to the sdist
  only (Poetry's docs, checked), so `iAnnotateSV/data/reference_sets/**` joins `profiles/**` in `include` and the sdist
  matches the wheel. The `Dockerfile` installs the wheel, so the image carries the same files. As built in 1.8.0:
  `reference_sets/**` is not added to `include`, since `packages` already ships the manifests in the sdist and the wheel
  (it ships `canonicalInfo/`, which `include` does not name, in both). `scripts/check_data.py dist` checks the
  manifests an archive holds but does not require any, so it cannot show one missing.
- R60. `scripts/check_data.py` `tree` and `dist` check every manifest: each named file exists and its sha256 equals the
  manifest's.
- R61. Licences go into `iAnnotateSV/data/README.md` before the data lands (`data-and-lfs.md` rule 7), each checked
  against its page when the data is built. NCBI places no restrictions of its own on using or redistributing its data,
  and warns that some submitted data may carry third-party rights (https://www.ncbi.nlm.nih.gov/home/about/policies/).
  UCSC, whose `ncbiRefSeqCurated` tables are the source (P9): almost all of its data is free for any use, and a few
  datasets carry their source's restrictions (https://genome.ucsc.edu/conditions.html); these tables are NCBI's RefSeq.
  MANE's README states no terms; it is NCBI and EMBL-EBI data. Ensembl's terms are checked the same way, since its
  release-87 models form hg19 `msk`'s set (P19, R74), and GENCODE's if its rows join hg38's (R64). The translated COSMIC
  copies are COSMIC data with the same status as the 2014 files beside them, and the README says so. The importer's MIT
  licence gets its one line too (P18, R73).
- R62. MSK-internal data is never shipped (`data-and-lfs.md` rule 7). The colleague's lists come from Genome Nexus's
  public importer, and a converted copy ships (P16, R73). The `genome-nexus/transcripts` repo, which holds the
  overrides, is not read, and nothing ships from it.
- R81. One `-rr` repeat file format from 2.0.0 (P26): the format the shipped files are made in. The reader checks it
  instead of guessing.
  - No header line: the first line is a repeat. `FirstLineIsHeader` (the D13 fix) goes, so a file that starts with a
    header stops the run with the message for start and end columns that cannot be read, naming the file. That breaks
    a custom `-rr` file with a header line, so it waits for 2.0.0; `CHANGES.md` says to delete the line.
  - Six tab-separated fields, `chrom start end repName score strand`: UCSC's `rmsk` columns `genoName genoStart
    genoEnd repName swScore strand`. The chromosome may be written with or without `chr`, as in the input (D15); the
    reader drops it. On hg19, `M` (UCSC's `chrM`) and `MT` (GRCh37's) are different sequences, not two spellings, so
    they are not matched to each other.
  - Measured 2026-12-28: the shipped `hg19_repeatRegion.tsv` is that cut of UCSC's hg19 `rmsk.txt.gz`, `chr` dropped:
    all 5,298,130 rows are UCSC rows with the same values, and neither file has a header line. UCSC's table has
    183,211 more rows, all on sequences it added to hg19 later: 147,074 on `_fix` patches, 36,132 on `_alt`
    sequences and 5 on `chrMT`.
  - Starts are UCSC's `genoStart`, which is 0-based, and stay so in the file; the reader adds 1 to each (D20, fixed
    in 1.6.2).
  - The builder writes roadmap L4's compact hg19 file and the hg38 file in this format; `docs/guides/external.md` and
    `iAnnotateSV/data/README.md` describe it. **Amended 2026-12-31 (owner, P27):** the compact hg19 file is R82's
    `.npz`, made from a text file in this format and turned back into one byte for byte; this format stays the text
    that `-rr` takes.
- R82. **Added 2026-12-31 (owner, P27).** One module, `iAnnotateSV/ResourceIntervals.py`, serves both interval
  files, the repeat file (`-rr`) and the DGV file (`-dgv`), as text or as `.npz`:
  - `AnnotateForRepeatRegion.ReadRepeatFile` and `AnnotateForDGv.ReadDGvFile` stay the readers. A path ending in
    `.npz` is read as the compact form; any other path as text by that file's own parser (the repeat file's header
    guess and field checks, D13; the DGV file's header-named columns). A missing file gives an empty index, as today.
  - The module is the one place that adds 1 to every 0-based start (D20, D21) and builds the index and the labels, so
    the two forms cannot drift. Both files' labels join their fields with `-`, as today. A start that the +1 would
    take past int64 stops the run for both files with the DGV reader's message of today; the repeat reader wraps it
    today (W-017, fixed with the owner's OK).
  - The `.npz` holds the text's values in file row order, not the index: the chromosome and each label field as codes
    into a list of names (numpy unicode arrays), starts as the gaps between consecutive starts, and ends as lengths,
    each in the smallest integer type that holds them. It is read with `allow_pickle=False`.
  - `python iAnnotateSV/ResourceIntervals.py to-npz KIND IN OUT` and `to-text KIND IN OUT` (`KIND` is `repeat` or
    `dgv`) convert an interval file both ways, with that file's own parser: the shared module both makes and reads
    the files (owner, 2026-12-31). A repeat file in R81's format, or a slim DGV file, comes back byte for byte. It runs as a file
    inside the package, so it edits no import path (DEC-049).
  - Text stays the input format: `-rr` and `-dgv` take text as they do today, and a file passed with them or named by
    a profile needs no conversion. A `BUILD_repeatRegion.tsv` placed in `IANNOTATESV_DATA_DIR` is no longer picked up
    by name. Only `repeat_region/hg19_repeatRegion.npz` ships as `.npz`; `hg19_repeatRegion.tsv` leaves the
    package, and `to-text` gives it back. The slices keep the same rows, as `.npz` at the new default path.

## 15. The new MSK list and the `msk` set

**The list** (P13, which answers Q5). The colleague's list is the `mskcc_canonical_transcript` column of Genome
Nexus's importer file, with its version, explanation and additional-transcript columns. The `genome-nexus/transcripts`
repo, which the owner pointed to first, holds only the working group's overrides; the importer's column carries them
and fills every other gene by P12's rule. The integration session downloaded the file and measured it. This spec
rechecked the file's sha256, its rows, the column's kinds, the overrides against MANE, and the panel's symbols.

What the owner said about the list (2026-12-23):

- It was built from Ensembl and MANE together: mostly MANE, with some genes that differ.
- It comes from a working group of OncoKB, Genome Nexus and MSK members, so it is the transcript standard those tools
  share.
- It is the importer file's `mskcc_canonical_transcript` column, with its version and explanation (P13).

The file:

| Item | Value |
|---|---|
| Repo, path | `genome-nexus/genome-nexus-importer`, `data/grch38_ensembl111/export/ensembl_biomart_canonical_transcripts_per_hgnc.txt` |
| Commit | abe8208b639954987d28837f7d97af4daa9ad64d, 2026-12-23, "Change RAD51B transcript to clinical". The file's previous commit, 3082369 of 2026-11-28, is "Use MANE as default for genes not manually curated". |
| Size, sha256 | 24,851,673 bytes, `8a0cd9ef14fef4be89ac6a41f54000724f13e611e28d0aa167dc432ce4fe593d` |
| Rows | 44,537, one per HGNC symbol, none repeated; 69 tab-separated columns |
| Basis | GRCh38, Ensembl 111, HGNC symbols of 2025-10-07, MANE v1.2 (`default` uses v1.5, R25) |
| Licence | MIT (the repo's licence file) |
| Columns the builder reads | `hgnc_symbol`, `mskcc_canonical_transcript`, `mskcc_canonical_transcript_version`, `mskcc_canonical_transcript_explanation`, `mskcc_canonical_transcript_additional`, `mskcc_canonical_transcript_additional_version`, `mane_select` (for example `ENST00000263100.8, NM_130786.4`), `previous_symbols`, `locus_group` |

The MSK column, by the first part of its explanation:

| Kind | Explanation starts | Rows | Protein-coding |
|---|---|---|---|
| Override | "mskcc isoform override;", then the transcripts repo's note | 881 | 880 |
| MANE | "MANE Select (MANE v1.2)" | 18,324 | 18,258 |
| Longest | "ensembl longest" | 3,615 | 40 |
| Only one | "ensembl only one transcript" | 18,983 | 80 |
| HemePACT | as longest or only one, then a note that the gene is in HemePACT_v3 (MIR17HG, RMRP, TMSB4XP8) | 3 | 0 |
| Empty | no transcript; none of these rows has an Ensembl gene | 2,731 | 39 |
| All | | 44,537 | 19,297 |

- So 19,138 of the 19,297 protein-coding genes (99.2%) get an override or MANE. The longest and only-one rules reach
  120 of them.
- 852 of the 881 overrides are the file's own MANE Select (`mane_select`) at the same version. 27 are another
  transcript (CDKN2A, MITF, NTHL1, RAD51B, RYBP, SMARCA4, TMPRSS2, ...), and 2 are genes without a MANE Select.
- CDKN2A is the one row with an additional transcript: the pick is ENST00000579755.2 (p14ARF, the default), and
  `mskcc_canonical_transcript_additional` holds ENST00000304494.10 (p16INK4A).
- Against MANE v1.5, of the 18,324 MANE picks: 18,302 are the same transcript and version, 3 have a newer version in
  v1.5, 14 have another v1.5 Select (ACYP2, GP6, IL36B, NLRP5, NLRP8, NOBOX, RGS20, SELENON, TGFBR3L, TMEM230, TXNDC8,
  UFSP1, CCL4L2, CTBP2), and 5 have none (PRY, PRY2, SLC22A10, SMIM2, TSTD3). 110 genes picked as longest or only one
  (58 and 52) have a v1.5 Select. Of the 879 override genes with a v1.5 Select, 852 pick its transcript (any version).

**The panel's 478 genes** (today's `IsPanel`) in the file: 446 are there under the panel's symbol, 444 as overrides
and 2 as MANE picks (KCNAB2: ENST00000378083.8 and NM_001199862.2; SZT2: ENST00000634258.3 and NM_001365999.1). 30 are
2015 names that `previous_symbols` maps one-to-one (H3F3A to H3-3A, HIST1H3B to H3C2, WHSC1 to NSD2, STK19 to WHR1,
PARK2 to PRKN, ...). The last 2 are CDKN2A's isoform names, CDKN2Ap14ARF and CDKN2Ap16INK4A.

**The overrides' home, `genome-nexus/transcripts`** (no licence file; not read, R65). The integration session read
the repo at commit 3966935. Its two lists, under `transcript_list/`:

| File | Rows, genes | Columns, in order | Basis |
|---|---|---|---|
| `isoform_overrides_at_mskcc_grch37.txt` | 521, 519 | `gene_name`, `entrez_id`, `hgnc_id`, `refseq_id`, `enst_id`, `note` | Ensembl release 75 and HGNC symbols of October 2025 (its README); RefSeq IDs at older versions |
| `isoform_overrides_at_mskcc_grch38.txt` | 889, 888 | `gene_name`, `refseq_id`, `enst_id`, `hgnc_id`, `note` | MANE first: 854 MANE Select and 4 MANE Plus Clinical at the exact version, 2 MANE accessions at an older version (NTHL1, RYBP), 20 deliberate picks that are not MANE (each with a note), 9 genes without a RefSeq ID (TR loci, MIR17HG, ...) |

- The importer's 881 overrides are the GRCh38 list's picks, all with the same Ensembl ID and version. The list's other
  7 genes are the 3 HemePACT rows above and TRA, TRB, TRD and TRG, which are empty in the importer. So the importer
  file alone gives the list (R65).

What was measured on the repo's lists before P13 (still true; the GRCh37 list's overrides are hg19 `msk`'s, P14):

- **The GRCh38 list's RefSeq cells on the new tables** (UCSC `ncbiRefSeqCurated`), the same on hg38 and hg19: 863
  RefSeq IDs at the exact version, 17 only at a newer version, none absent. Gene names equal the table's, except on
  hg19, where the list's WHR1 is still STK19. For 18 of the 21 rows not at an exact version, the table's newer RefSeq
  version has the same coding exons as the newer Ensembl version, not MANE's, so the table still carries the group's
  pick. A row's two IDs have identical coding exons in 859 rows (30 cannot be tested).
- **Three GRCh38 RefSeq cells do not fit their Ensembl picks.** RAD51B: the cell (NM_133510.4) is MANE, but the
  Ensembl pick is the clinical transcript, ENST00000487270.5, which matches NM_133509.5 on coding exons; the importer's
  commit abe8208 makes the same clinical pick, so the cell is likely an error. NTHL1 and RYBP: the Ensembl pick has no
  RefSeq twin, so a RefSeq run gets MANE's exons. The builder maps the importer's Ensembl picks itself (R72), so these
  cells matter only as an upstream report.
- **The GRCh37 list's Ensembl IDs are release 75's**: all 521 are in Ensembl's GRCh37 release 87 at the exact version,
  and 3 in GENCODE V50lift37. That answers the earlier question to the colleague. Its RefSeq accessions are all in the
  2015 hg19 table; in hg19 `ncbiRefSeqCurated` 9 are at the exact version, 510 only at a newer one, and ARID1B
  NM_020732 is absent. 30 of its symbols are HGNC 2025 names that differ from the 2015 table's `name2` (H3C1 and
  HIST1H3A, NSD2 and WHSC1, PRKN and PARK2, WHR1 and STK19, ...). For 10 of its accessions the current
  `ncbiRefSeqCurated` model's coding exons differ from the 2015 table's: TAP1, MYD88, NTHL1, WHR1, MAP3K14, ASXL1,
  ASXL2, CRLF2, WT1 and CCNQ.
- **The GRCh37 list against today's `profiles/msk/canonical_transcripts.tsv`** (cv6 winning): 468 of 483 shared genes
  agree. 14 differ: MITF, NF1, MUTYH, SMARCA4, RAD51D, RECQL, KRAS (NM_033360 to NM_004985), HRAS, TMEM127, RTEL1,
  MEN1, DICER1, ERG (NM_004449 to NM_182918) and TGFBR2; CDKN2A has both of its rows. Of the 478 panel genes, the
  lists hold 444 under the same name; the rest are renamed (HIST*, FAM*, WHSC1, ...), CDKN2A's two isoform names, or
  absent (KCNAB2, SZT2).
- **GRCh37 against GRCh38**: of 511 shared genes, 58 change accession, mostly to MANE (AKT1, ARID1B, BRD4, CIC, PBRM1,
  ROS1, NF1, MEN1, FBXW7, ...). 8 genes are only in the GRCh37 list and 377 only in the GRCh38 list (the heme panels).
- **CDKN2A** has two rows in both lists. The note says row order sets the default: p14ARF (NM_058195) first, and
  p16INK4A (NM_000077) as an additional canonical. The importer gives the same picks on one row (above).
- **Data errors to report upstream**: the TMPRSS2 RefSeq cell ends in a space; BCL2L11 appears twice in the GRCh37
  list; RAD51B's RefSeq cell (above). In the importer, RAD51B's explanation keeps the "MANE Select (MANE v1.2)" label
  beside the clinical pick, and records a germline-sheet comment asking for MANE.

**The importer's GRCh37 file**, `msk`'s source on hg19 (P14):
`data/grch37_ensembl111/export/ensembl_biomart_canonical_transcripts_per_hgnc.txt` at commit
30823695401321a35fffaeedd89d731ba82c9593 (2026-11-28, its latest change), 23,111,582 bytes, sha256
`0a4955a9fc2fb392fca2d34e357dfdfd0a16fd4cbbe3f27af7593eba7490fe2e`. It has 44,537 rows, with the same 69 columns and the
same `hgnc_id`s as the GRCh38 file. Its MSK column has no MANE step: it goes from the overrides straight to Ensembl's
longest.

| Kind | Rows | Protein-coding |
|---|---|---|
| Override | 519 | 518 |
| Longest | 20,188 | 16,060 |
| Only one | 19,886 | 2,543 |
| Empty | 3,944 | 176 |

- Its 519 overrides are the transcripts repo's GRCh37 list, with the same Ensembl ID and version. CDKN2A carries
  ENST00000579755.1 and ENST00000304494.5. Every pick but 216 is in Ensembl's GRCh37 release 87 at the exact version;
  the 216, and their genes, are not there at all (R76).
- Against the GRCh38 file's picks for the same gene: 392 GRCh37 overrides are GRCh38 overrides with the same Ensembl
  ID, 119 with another; 5 are GRCh38 MANE picks with the same ID, 2 with another; 1 is a GRCh38 longest pick. 370
  GRCh38 overrides are not GRCh37 overrides.
- Option A, the GRCh37 picks mapped to hg19 `ncbiRefSeqCurated` by twin, for the protein-coding picks. P14 chose these
  picks; P19 runs them on their own release-87 models, so these twins were weighed for Q9 and are not used.

  | Pick | Genes | Full twin | Coding-exon twin only | No twin | Not in release 87 | Off chr1-22, X, Y |
  |---|---|---|---|---|---|---|
  | Override | 518 | 9 | 497 | 12 | 0 | 0 |
  | Longest | 16,060 | 566 | 14,654 | 765 | 75 | 0 |
  | Only one | 2,543 | 347 | 1,928 | 221 | 34 | 13 |

  So on hg19 a twin with identical UTRs is rare. Against the 2015 hg19 table, the overrides have 63 full twins, 448
  coding-exon twins only and 7 none.
- Exon numbers on the twins, the check the owner asked for in Q9 ("for Q9 run the check"; the integration session,
  2026-12-23). iAnnotateSV numbers every exon of a row along the transcript, UTR-only exons included
  (`SiteDescription._exon_number`). Intron numbers follow them, and so do the `msk` wording's exon ranges
  (`MskReport.exons_involved`). So a twin on coding exons gives Genome Nexus's numbers only when it has as many 5'
  UTR-only exons as the pick. The GRCh37 picks as Ensembl release-87 models, against hg19 `ncbiRefSeqCurated` on
  chr1-22, X and Y:

  | Pick | Picks | Full twin | Same numbers, every twin | Same numbers, some twins only | Numbers shift | No coding twin | Not coding in release 87 |
  |---|---|---|---|---|---|---|---|
  | Override | 519 | 9 | 416 | 57 | 24 | 12 | 1 |
  | Longest, protein-coding | 16,060 | 546 | 12,400 | 1,565 | 694 | 593 | 262 |
  | Only one, protein-coding | 2,543 | 313 | 1,683 | 36 | 209 | 160 | 142 |

  - Of the overrides, 482 keep Genome Nexus's numbers and 37 do not. The 13 without a coding twin are ARID1B, MYD88,
    NTHL1, PGBD5, BIVM-ERCC5, RECQL4, RYBP, TAP1, WHR1, WT1, CCNQ, CRLF2, and MAP3K14, not found as a coding
    transcript in release 87.
  - The 24 shifts, RefSeq minus Ensembl: +1 for 16 genes, +2 for 3, +11 for 1, -1 for 2, -2 for 1, -4 for 1. 20 are
    panel genes: AKT3, CSDE1, CSF3R, CYSLTR2, DROSHA, EGFL7, ELF3, FGFR3, FYN, KMT2D, LATS1, MEF2B (-4), NTRK3,
    NUTM1, PIK3C2G, PIK3CB, PIK3R1, PTPRD (+11), RUNX1, SRC. FGFR3's ENST00000260795.2 has no 5' UTR-only exon and
    NM_000142.5 has one, so every FGFR3 exon is one higher on the twin. With the 9 panel genes among the 13 above, 29
    panel genes would not match Genome Nexus on RefSeq twins alone.
  - Zones differ even where the numbers match. Over the overrides' 497 coding twins, the transcript starts lie a
    median 40 bp apart, more than 1 kb for 22 and more than 3 kb for 15, and the count of 3' UTR-only exons differs
    for 8. Longest picks: 37 bp, 563 and 361 of 14,659, and 120. Only-one picks: 34 bp, 206 and 128 of 1,928, and 4.
  - The classes differ a little from option A's table above, which this does not replace: here a pick that is not
    coding in release 87 has its own class.
- Option B, weighed for Q7 and not chosen: the GRCh38 picks carried to hg19 by accession. Of the protein-coding picks,
  18,172 MANE and 862 override accessions are in hg19 `ncbiRefSeqCurated` at the exact version (the overrides' taken
  from the transcripts repo's GRCh38 cells, R72), 17 overrides only at another version, and 86 MANE accessions are
  absent from chr1-22, X and Y.
- A against B, for the 19,121 protein-coding genes with a GRCh37 pick: 15,794 (82.6%) name the same `NM_`, 2,177
  (11.4%) another (2,073 of them GRCh37 longest against GRCh38 MANE, such as A1CF: NM_001198820 or NM_138933 against
  MANE's NM_014576), 1,034 (5.4%) have no option-A twin or are not in release 87, and 116 have no option-B accession.
  Under P14, hg19 and hg38 `msk` name different transcripts for the 2,177, as Genome Nexus does on its two builds.
- Of the 511 genes that are overrides on both builds, 474 agree, 12 have no option-A twin, and 25 differ: FGFR1, FYN,
  GATA3, INPP4A, KDM6A, MGA, MUTYH, NF1, NUTM1, PBRM1, PIK3C2G, RAC1, RAD51B, RBM10, ROS1, SETDB1, STAT5A, TAP2, VEGFA,
  CIC, CYLD, DAXX, DNMT1, EIF4E, ETV1. NF1 is NM_000267.3 on GRCh37 and NM_001042492.3 on GRCh38; ROS1 is NM_002944.3
  against NM_001378902.1. RAD51B's difference comes from the transcripts repo's GRCh38 cell (above): both builds pick
  the clinical transcript, so 24 genes really differ, between hg19 and hg38 `msk` output too (P14).
- Panel: KCNAB2 and SZT2 are longest picks on GRCh37. KCNAB2's twin is NM_001199862.2, GRCh38's MANE; SZT2's is
  NM_015284.4, against GRCh38's MANE NM_001365999.1.

What the code allows (read from `develop`):

- `-c` reads a gene list by position (`helper.ReadTranscriptFile`): the first column is the gene, and every other
  column becomes one of the gene's listed transcripts, unless the header names `Reported_Transcript` (then only the
  second column is read). With more than one listed transcript, `FindCT` takes the lowest zone ("several listed
  transcripts"). So no upstream file passed with `-c` as it is gives the working group's pick: the importer's other 68
  columns would all become listed transcripts, and the GRCh37 list's second column is `entrez_id`.
- A gene on several rows keeps its last row, and cells are not trimmed. The transcripts repo's lists would meet both:
  CDKN2A would get p16INK4A, against the note, and TMPRSS2's trailing space defeats the version strip, so its row never
  matches. No list shipped today repeats a gene.
- `FindCT` and the kinase step compare transcripts after `helper.StripVersion`, which drops a trailing `.N` from any
  ID, `ENST` included (D7); matching an accession across versions (R72) depends on that. Nothing in the pick reads the
  ID's type. Today's MSK profile already looks PRIM2 up by an Ensembl ID (`ENST00000607273.1`) and reports the RefSeq
  one (`MskReport`).
- A listed transcript must still be a row of the table: an `ENST` ID matches nothing in a RefSeq table.
- `MskReport` writes RefSeq IDs into its rules: the ERG note fires on `NM_004449`, the EGFR rule reads the annotation
  `EGFR (NM_005228) rearrangement:`, and the CDKN2A sentences name `NM_058195` and `NM_000077`. The importer's ERG pick
  is its MANE Select, ENST00000288319.12 (NM_182918.4), so the ERG rule would never fire (R70).

Requirements for `msk`, all from the integration session's proposals:

- R63. **Proposed.** The twin check, on hg38 only: hg19 `msk` runs on its picks' own models (P19, R74). For each pick
  that has no `NM_` or `NR_` partner in hg38's RefSeq table, the builder looks for a RefSeq row with the same
  chromosome, strand, exons (UTRs included, since zones depend on them) and coding bounds: a twin. Measured on MANE
  pairs (section 5): every pair is a twin on hg38; on hg19, 18,891 of 19,108 are, and among panel genes MAP3K14 and
  CRLF2 are not. R72 says which picks need the check. The builder names the picks without a twin on every list update,
  in its report and in `profile.json`, and every run that uses the profile logs them once (R17).
- R64. **Proposed.** On hg38, where an override has no twin, the `msk` set is `default`'s RefSeq table plus the Ensembl
  or GENCODE rows of those picks, in the same 14 columns, from the Ensembl release the importer used (111). Known so
  far: NTHL1 and RYBP, if the working group wants their Ensembl picks in a RefSeq run (question below), and RAD51B,
  unless a coding-exon match is accepted (R72). The other 26 overrides that are not the file's MANE Select are checked
  when the builder runs.
  - Adding only those rows keeps one row per transcript. A whole Ensembl table would duplicate every MANE gene: harmless
    with a list, which `msk` always has, but not with `-a` (R16).
  - `default` stays RefSeq-only.
  - The rows come from UCSC's GENCODE tables, in the same genePredExt format as the RefSeq source. Measured release
    V50 (both files dated 2026-04-24):
    - hg38 `goldenPath/hg38/database/wgEncodeGencodeCompV50.txt.gz`, 20,005,982 bytes, sha256
      `acbd23955a7c042c1d4dd047996e7f49487fd19759ae209bcd7072cf58feac59`;
    - hg19 `goldenPath/hg19/database/wgEncodeGencodeCompV50lift37.txt.gz`, GENCODE's mapping of the same release to
      GRCh37, 19,412,379 bytes, sha256 `5b68bb890aa2509be331e8b1fd0c6e8f6f7b6e8e3a444991a1b24edb79d63a4f`. Its IDs carry
      a `_N` liftover suffix, which the builder strips.
  - V50 is a later release than the importer's: it lacks some of the importer's picks and holds other versions of
    some (R72). The rows, and the exons for the twin check, come from the GENCODE release that matches Ensembl 111.
  - On hg19, GENCODE rows are not needed: hg19 `msk` runs on Ensembl's own GRCh37 annotation, release 87 (P19, R74).
    Release 87, frozen in 2017, is no source for MANE picks (it holds 2.3% of MANE's Ensembl transcripts at their
    version and lacks the MANE transcripts of 41 panel genes; section 5), but the GRCh37 column has no MANE picks, all
    but 216 of its picks are in release 87 at their version, and GENCODE V50lift37 holds 3 of the GRCh37 list's 521.
  - Any further Ensembl or GENCODE download needs the owner's OK.
- R65. **Proposed.** One pinned source repo, the importer: its GRCh38 file at commit abe8208 for hg38 and its GRCh37
  file at commit 3082369 for hg19 (P14), with the paths, sizes and sha256s above. A tag or release, if the group
  makes one, replaces the commits. The builder does not read `genome-nexus/transcripts`: the importer's columns
  carry its overrides.
  - `profile.json` records the source, commit, file and sha256 (`transcript_list_source`, R13), and every run logs them
    (R18).
  - The `msk` set's own rows, if any (R64), come from the importer's Ensembl release, so exon numbers match what OncoKB
    and Genome Nexus show. If those differ from `default`'s, `msk` gets its own set, named as in R5.
  - Each update of the column is a small data release: the new pin, the converted list (R67), the twin check, a new
    `hg19_msk` golden and a `CHANGES.md` line. It is a minor release if it changes `msk` output (P11).
- R66. **Proposed.** Output. Under hg38 `msk` with Ensembl rows, `transcript1` and `transcript2` may hold `ENST` for
  some genes and `NM_` for others; on hg19 `msk` they hold `ENST` for every gene (P19). Two end columns, `mane_pair1`
  and `mane_pair2`, in `default` and `msk`, give the matching ID from the other system where MANE gives one (the
  versioned `ENST` of a MANE `NM_`, the `NM_` of a MANE `ENST`), else nothing; for hg38 `msk`, the importer's
  `mane_select` pair can fill them. On hg19 `msk` they stay empty (R76): GRCh37 has no MANE, and the GRCh37 file's
  `mane_select` is GRCh38's pair, not always the pick's. Genome Nexus works in Ensembl IDs. The pair is an ID only: on
  hg19 it does not claim that the two transcripts have the same exons. The cost: four column sets (R2), and R36's
  reasoning is reopened for these two profiles. `legacy` and `msk-legacy` stay as they are (P1).
- R67. **Proposed.** The list ships converted. The builder reads the pinned file by its column names, not their
  positions, and writes the `msk` profile's list in today's format, one row per gene:
  - `Gene` (R68);
  - `Transcripts`: the pick, mapped to the set (R72) on hg38 and taken as it is on hg19 (R74), versioned;
  - `Reported_Transcript`: the same ID without its version;
  - `IsPanel`: from the panel list the wording uses (today's `IsPanel` column until the working group answers). The
    panel's symbols meet the file's `hgnc_symbol`, then its `previous_symbols` where that maps one-to-one (30 of the
    478 today), and CDKN2A's two isoform names meet CDKN2A. A panel symbol that meets no row, or several, is named in
    the build report and stops the build;
  - `Additional_Transcripts` (R69).

  Nothing reads the upstream format at run time, and the run-time loader does not change for it (R22). The builder
  reads each build's file: the GRCh38 file for hg38, the GRCh37 file for hg19 (P14). A gene whose pick R72 or R74
  cannot place, and each empty row, is left out and counted in the build report.
- R68. **Proposed.** The gene comes from the accession. The builder takes each row's `Gene` from the set's table: the
  `name2` of the row whose accession matches the mapped RefSeq ID, version stripped (D7), not the file's symbol. That
  holds through renames (STK19 and WHR1 on the new hg19 table; 30 genes on the 2015 tables) and needs no HGNC table. A
  row whose accession is not in the table keeps its symbol and is named in the build report. A user's `-c` list keeps
  today's matching by gene name, and the fit check names its renamed genes (R17). Resolving every list this way at run
  time would also work, but it could change `msk-legacy`'s keys, so it is left out to keep P1 certain. On hg19 `msk` the
  table's `name2` already carries the importer's symbols (R74), so `Gene` is the same either way.
- R69. Additional transcripts and repeated genes. The additional transcripts are **Proposed**; they come with the
  list's conversion (step 6). The column's additional transcripts
  (`mskcc_canonical_transcript_additional`, with its version; today only CDKN2A's p16INK4A, ENST00000304494.10, or
  ENST00000304494.5 on GRCh37) are mapped as R72 maps a pick (taken as they are on hg19, R74) and kept in
  `Additional_Transcripts`, which `ReadTranscriptFile` does not read; the wording may name them. The loader is
  **Accepted** (the owner's go on the 1.8.0 plan, relayed 2026-12-30: "Yes start"). For any `-c` list, the loader
  trims each cell and keeps the first row of a repeated gene instead of the last, with one warning naming the
  repeated genes. No shipped list repeats a gene or has padded cells, so no golden changes. It is a defect fix for
  users' own lists (today a repeated gene silently keeps its last row, and a padded cell never matches; the transcripts
  repo's lists show both), so its `CHANGES.md` line names a defect ID (P11). It ships with the plumbing (section 18,
  step 2). One loader serves the transcript pick and the kinase step: before 1.8.0 the kinase step read the list again,
  keeping a repeated gene's first row with no trim, so the two could disagree. The defect is D22, fixed in 1.8.0.
- R70. **Proposed.** The wording's transcripts come from the profile. The transcripts that `MskReport`'s rules name (ERG
  `NM_004449`, EGFR `NM_005228`, CDKN2A `NM_058195` and `NM_000077`) move into the profile's wording entry
  (`special_transcripts`, R13). `msk-legacy` carries today's values, so its output stays as it is (P1); `msk` carries
  values reviewed against its list, where ERG's pick is NM_182918.4. At run start each is checked against the profile's
  list: a rule whose transcript is neither the pick nor an additional transcript of its gene gets one warning, since it
  would never fire. This is a code change outside R22's run-start scope, made with `msk` (section 18, step 6);
  `msk-legacy`'s golden shows that its output does not change. hg19 `msk` carries `ENST` IDs (R75).
- R71. **Proposed.** `msk`'s list covers every gene (P12), as `msk-legacy`'s list already does (18,233 rows): each
  gene's pick is the `mskcc_canonical_transcript` of the build's importer file (P14), mapped to the set (R72) on hg38
  and run on its own model on hg19 (R74).
  - Taking the column, rather than rebuilding the chain here, gives the transcripts Genome Nexus serves, MANE v1.2
    included. The overrides are part of the column (P13), so there is nothing to merge.
  - The build report counts the genes whose MANE Select differs between v1.2 and `default`'s v1.5 (22 of the MANE
    picks today, and 110 longest or only-one genes that have a v1.5 Select), since `msk` and `default` pick
    differently there. On hg19 the column has no MANE step, so the two differ wherever Ensembl's longest is not
    MANE's transcript (2,073 protein-coding genes have a GRCh37 longest pick against a GRCh38 MANE pick).
  - P6 stands: this is a list, not an auto rule. A gene the list cannot place, and each empty row (2,731 on GRCh38, 39
    of them protein-coding genes; 3,944 on GRCh37, 176), gets `FindCT`'s fallback (the lowest zone, then the first
    candidate in table order; section 3), as an unlisted gene does under any list today. On hg19 `msk` the table holds
    all of release 87 (R74, P20), so the fallback runs among release 87's transcripts, which may not code. P21 keeps it
    as it is: its zones already put any coding exon or intron hit first (Q11).
- R72. **Proposed.** Mapping to a RefSeq set, on hg38 (P19). The picks are Ensembl IDs; the set is RefSeq (R25). The
  counts below are the integration session's, on hg38 `ncbiRefSeqCurated` on chr1-22, X and Y.
  - A MANE pick, and an override that is the file's MANE Select (852 of 881), takes the `NM_` of its `mane_select`
    pair, matched in the set by accession without its version (D7). Of the 18,324 MANE picks, 18,285 are in the table
    at that version; 32 sit only on alt or fix contigs (GSTT1, HLA-DRB3, HLA-DRB4, the KIR genes, ...), which the set
    leaves out (R26); 7 are not in the table at that version. The build report names the 39.
  - Any other pick takes its RefSeq twin, found by R63's check. The file's `refseq_ids` may name candidates; the check
    decides. That covers the other 29 overrides (R64) and the longest and only-one picks.
  - The 120 protein-coding genes picked as longest or only one, checked against GENCODE V50:

    | Pick | Genes | Full twin | Coding-exon twin only | No twin | Not in V50 |
    |---|---|---|---|---|---|
    | Longest | 40 | 11 | 6 | 19 | 4 |
    | Only one | 80 | 20 | 4 | 28 | 28 |
    | Both | 120 | 31 | 10 | 47 | 32 |

    79 of the 120 have some `ncbiRefSeqCurated` transcript under the same symbol. 20 were checked at V50's version of
    the transcript, not the importer's.
  - Of the 22,478 picks in other locus groups (non-coding RNA, pseudogenes, other), 2,905 have a full twin (mostly
    `NR_`) and 79 a coding-exon twin only. 10,652 are not in V50's comprehensive table (GENCODE keeps pseudogenes in
    another table), so these counts understate the twins.
  - A pick with no twin is left out of the list, so its gene gets `FindCT`'s fallback (R71). The build report and
    `profile.json` count these genes, and a run logs the count once (R17). With full twins only, 31 of the 120
    protein-coding fallback genes are placed and 89 are left out.
  - R63 matches UTRs as well, since zones depend on them. Accepting coding-exon twins would place 10 more of those
    genes, and RAD51B's override; the report counts them separately, so the owner can see what the looser rule gains.
  - The check needs each pick's exons at its own version. V50 lacks 32 of the 120 and holds another version of 20, so
    the builder reads the GENCODE release that matches the importer's Ensembl 111 (R64): a download that needs the
    owner's OK.
  - The transcripts repo's GRCh38 `refseq_id` cells, which the integration session used to measure option B (section
    15), name the same accession as `mane_select` for all 852 MANE overrides. Of the other 29, 26 cells name another
    `NM_` (the group's RefSeq for the pick, which the twin check should confirm), RAD51B's names MANE's NM_133510.4
    against the clinical pick (the known error), and H3P6's and AKR7L's are empty. Mapping from the importer's Ensembl
    pick avoids RAD51B's error, so the cells stay unread (R65); the build report lists the 29 with their accessions.
  - On hg19 there is no mapping: the picks run on their own release-87 models (P19, R74), and section 15 keeps the
    RefSeq measurements weighed for Q9. For the record, through the transcripts repo's GRCh37 `refseq_id`: the listed
    `NM_` is a coding-exon twin of the override's pick for 493 genes and a full twin for 9, and 13 have no hg19 twin.
    For 4 the listed `NM_` is not the twin: EWSR1 lists NM_013986.3 and the twin is NM_005243.4; HLA-A, NM_001242758.1
    and NM_002116.8; RBM10, NM_001204468.1 and NM_005676.5; DAXX, NM_001141970.1 and two twins, NM_001141969.2 and
    NM_001350.5. They go to the working group (question 9 below).
  - GENCODE rows (R64) stay limited to the overrides: adding them for every fallback gene would put Ensembl rows into
    the set for many genes and mix IDs widely (R66).
- R73. What ships, and from which file.
  - A converted copy of each build's list ships in the wheel and the GHCR image (P16). The data README and the docs
    name its source (R65). The data README adds one line for maintainers with the source repo, the pinned commits
    and the MIT licence (P18); the user docs say nothing of a licence (P16).
  - **Proposed:** the shipped list holds IDs and the panel flag, not the column's explanations.
  - The GRCh38 file serves hg38 and the GRCh37 file serves hg19 (P14, R65). The transcripts repo's lists are not read;
    `msk-legacy` keeps the 2015 tables and today's list (P3).
- R74. The hg19 `msk` table (P19, P20).
  - It holds every transcript of Ensembl's GRCh37 release 87 on chr1-22, X and Y, as every other table holds all of its
    source (P20): 196,317 transcripts in 57,736 genes, of which 81,732 are `protein_coding`, 99,741 are tagged `basic`,
    and 56,899 are both. The source is the main-chromosome GTF `Homo_sapiens.GRCh37.87.chr.gtf.gz` (42,389,459 bytes,
    sha256 `12b852b93a7fdb35e0faa749caa50e0cc2408c6d299fb018b27bd0051f2e199d`, the copy the integration session
    measured), with 196,354 transcripts in 57,773 genes; R26 drops the 37 on `MT` (R76). The builder pins the GTF like
    R25's sources, with its URL and `Last-Modified`, and checks its terms as R61 says.
  - The builder builds it as it builds every table (R26 to R28), in R27's 14 columns: the 12 of
    `references/ensembl_hg38.sv.table.txt.gz`, with `#name` the unversioned `ENST` as there, then `accession`, the
    versioned `ENST`, and `mane`, empty, since GRCh37 has no MANE. Exons come from the `exon` lines and coding bounds
    from the `CDS` and `stop_codon` lines; a non-coding row has `cdsStart = cdsEnd = txEnd`. **Proposed** file name:
    `references/ensembl_hg19.sv.table.txt.gz`, beside the hg38 one. It is a set of its own, named as in R5, and `msk`'s
    hg19 entry points at it.
  - Measured: built from that GTF in that form, the table is 42,848,061 bytes, and 8,568,190 bytes gzip-compressed at
    the default level (8,544,292 at level 9). It ships compressed (R58) and adds about 8.6 MB to the wheel (R57).
  - The `msk` list on hg19 is the GRCh37 file's `mskcc_canonical_transcript` column, converted as R67 says and passed as
    any `-c` list is. 40,340 of its 40,593 picks are rows of the table at the importer's version (18,999 of the 19,121
    picks of protein-coding genes), so their exon numbers and zones are those of Genome Nexus's transcript, with none of
    section 15's shifts. The other 253 have no row (R76). The table's other transcripts are there for users' own lists
    (P20); a gene without a pick, and a breakpoint that its gene's pick does not cover, get `FindCT`'s fallback among
    them (R71, P21). Where several listed genes overlap, the gene rule takes one whose pick codes first, then table
    order (R77, P22), and the row names the others (R78).
  - Two overrides are not coding transcripts in release 87: APLNR's ENST00000257254.3 is `nonsense_mediated_decay`, and
    MAP3K14's ENST00000344686.2 is a `processed_transcript`. MAP3K14 has no coding transcript there at all: release 87
    types the gene itself as `processed_transcript`, and its five transcripts are three `processed_transcript`s and two
    `retained_intron`s, so the full table offers no coding model to move its pick to. 327 longest or only-one picks of
    protein-coding genes (204 and 123) have a biotype other than `protein_coding` too. The build report names them.
  - **Proposed:** `name2` is the importer's `hgnc_symbol` for every transcript of a gene the file names (by
    `ensembl_canonical_gene`), and release 87's `gene_name` for the rest; 22,960 transcripts take a newer symbol that
    way. So `Gene` (R68), the wording's gene lists and the translated COSMIC files meet the same current symbols as
    `default`'s MANE names (R35), and a user's list by current symbol finds its genes. 86 Ensembl genes carry two or
    more symbols in the file (179 rows, mostly microRNA, non-coding and pseudogene loci, MIR29A and MIR29B1 for one):
    each of their transcripts takes the symbol of the row that picks it, else the first row's, and the build report
    names the 86.
- R75. **Proposed.** Files keyed by transcript, on hg19 `msk` (P19).
  - Kinase domains: the builder writes an hg19 `msk` copy of `kinase_domains_cds.tsv` keyed by the picks' `ENST` IDs. A
    kinase gene's c. ranges carry over where its pick has the same coding exons as the listed `NM_`; otherwise the build
    report names the gene, and its range is curated again before 2.0.0 (working-group question 5). MAP3K14 has no coding
    transcript in release 87 at all (R74), so no list change places its domain on hg19 `msk` (question 9 below). R31's
    check holds the copy's transcripts to the set.
  - Wording (R70): the profile's `special_transcripts` hold one value per build, and hg19 `msk`'s are the GRCh37
    column's IDs: ERG ENST00000288319.7, EGFR ENST00000275493.2, CDKN2A ENST00000579755.1 (p14ARF) and ENST00000304494.5
    (p16INK4A). R70's run-start check covers them.
  - COSMIC: with R74's `name2`, hg19 `msk` uses the translated COSMIC files of `default`'s hg19 set (R35). They are
    keyed by gene, so they need no `ENST` keys.
- R76. **Proposed.** Gaps on hg19 `msk` (P19).
  - 253 picks have no row. Release 87 lacks 216 of them: neither the pick nor its gene (`ensembl_canonical_gene`) is in
    the main-chromosome GTF. 109 are protein-coding genes (AGAP9, AKR1C8, F8A1, FAM25C, ...); none is an override. The
    other 37 are the mitochondrial genes' picks (13 of them protein-coding): release 87 has them, but R26 drops chrM
    rows from every table, and UCSC's hg19 `chrM` is not GRCh37's `MT` (the revised Cambridge sequence), so their
    coordinates would not fit hg19 anyway. In 2.0.0 the 253 are left out, named in the build report and `profile.json`,
    and counted once per run (R17), and their genes have no row. Genome Nexus's own GRCh37 models could fill the 216,
    but that is another download, which needs the owner's OK, from a source not yet pinned; a later minor release can
    add it (P11, R65).
  - No RefSeq label in 2.0.0: R66's pair columns stay empty on hg19 `msk`. The file's `refseq_ids` would not be a safe
    label: for 2,724 protein-coding picks it holds GRCh38 MANE's `NM_` while the pick is another Ensembl transcript
    (A1CF: NM_014576 against the longest pick ENST00000373995.3), so it could name a transcript the run did not use. If
    the owner wants a label, it is the pick's coding-exon twin in hg19 `ncbiRefSeqCurated` (section 15), in a column of
    its own named for what it is.
- R77. The gene rule under `default` and `msk` (P22, P24).
  - Among the listed genes the gene rule weighs (those with a body hit, else those with a promoter hit:
    `FindCanonicalTranscript.py:55`), the genes whose listed transcript has a coding region come first, then table order
    as today (`:56`). A listed transcript has a coding region when its row in the table has `cdsStart < cdsEnd`, which
    every table's columns carry (R27): a `nonsense_mediated_decay` pick counts as coding, and no biotype column is
    needed (P21). The run works this out once per run, for each listed gene from its listed transcript's row (version
    stripped, D7); a gene with several listed transcripts (CDKN2A) codes if one of them does, and a gene whose listed
    transcript is not in the table counts as not coding. The rest of `FindCT` stays: the chosen gene's listed transcript
    wins (`:61`), else the lowest zone (`:62-64`).
  - A profile setting, `gene_rule` (R13): `"coding-first"` for `msk` (P22) and `default` (P24), `"table-order"` for
    `legacy` and `msk-legacy`, whose output does not move (P1). A user's own `-c` list under `default`, the default
    profile from 2.0.0, gets `msk`'s rule. A run under `legacy` or `msk-legacy` with `-c` keeps D17.
  - A code change at `FindCanonicalTranscript.py:55-56`, with rows in its case table (R42). After it, a listed
    non-coding gene names a breakpoint only where no listed gene whose pick codes is hit, so of Q12's measured cases
    CDKN2B and SOX2 keep their names; a breakpoint in CDKN2B-AS1 outside CDKN2B still names CDKN2B-AS1. The
    `hg19_default` and `hg19_msk` goldens show it.
  - Under `default` the setting changes output too. MANE Select v1.5 names 70 non-coding (`NR_`) transcripts among its
    19,363 Select rows, CDKN2B-AS1's NR_003529.4 among them. Measured in scratch with the picks placed by versioned
    accession on `ncbiRefSeqCurated` (19,317 on hg38, 19,252 on hg19), table order would let one of them name
    breakpoints in the picks of five coding genes, the same on both builds: all of CDKN2B's (to CDKN2B-AS1; CDKN2B is a
    panel gene) and of CCR5's (to CCR5AS), 1,829 of HOXC11's 4,518 bp (HOTAIR), 12,218 of FBP2's 35,105 bp (PCAT7) and
    654 of SORL1's 181,450 bp (SORL1-AS1). `"coding-first"` keeps those genes named. Until 2026-12-24 this requirement
    said the setting changed nothing under `default`, and the owner answered P24 on that statement; the answer favours
    the coding gene either way.
- R78. The overlapping genes at each breakpoint (P22, P24, P25).
  - Two end columns, `overlapping_genes1` and `overlapping_genes2`, in `default` and `msk` only (R2). The owner named
    them ("I think we should call overlapping genes", P24). The spelling follows `cdna1`, `cytoband1`, `kinase_domain1`
    and R66's `mane_pair1`: lower case, words joined with `_`, the breakpoint's number last. No other spelling fits
    better.
  - The content (P25): every gene (the table's `name2`) with a body hit at the breakpoint, that is a candidate row
    whose zone is 1 to 4 (exon, intron or UTR), other than the gene in `gene1` or `gene2`, listed or not: each gene
    once, in table order, joined with `|` (R79, P23). A promoter hit alone does not count, as the promoter lies outside
    the gene.
  - Why not the listed genes the gene rule weighed, which P22's wording ("other listed genes") gave: the name promises
    every overlapping gene, and the listed genes alone leave out each gene the list does not name. Example: at a
    breakpoint in SOX2 on hg38, inside SOX2-OT, `default`'s cell holds `SOX2-OT` with this content and is empty with
    listed genes alone, as MANE Select names no SOX2-OT transcript. This content is also the same with or without a
    list, so the columns fill under `-a` and with a breakpoint file, where the listed genes would be none
    (`iAnnotateSV.py:347-348`). On hg19 `msk`'s full release-87 table the cells hold more names, as 17,486 of its genes
    have no pick (Q11), most of them non-coding. It departs from P22's wording; the owner agreed to it (P25).
  - Empty where no other gene has a body hit, and at an intergenic or `-` site.
  - Place: after every existing column, in both files, as the output rule says (`output-contract.md`, "Where new columns
    go"): after the fact columns in `default`, after the wording's four in `msk`, and after R66's `mane_pair1` and
    `mane_pair2` if those are taken. `legacy` and `msk-legacy` do not write them (P1). `output-contract.md` gains them
    in the same change (R44).
  - A code change: `AnnotateEachBreakpoint` finds each breakpoint's candidates (`:40-46`) and their zones (`:50-116`)
    before any pick, so it returns, with its pick, the genes of the candidates in zones 1 to 4, whatever picks the
    transcript after it (the D16 pick, `FindCT` or a breakpoint file); `FindCT` does not change for it. The wording
    reads `gene1` and `gene2` only, so its four columns do not change.

Deployments: a Genome Nexus deployment that wants `msk` passes `--profile msk`, while the package default stays
`default`. That needs no code.

Answered by the repos: the IDs, the GRCh37 Ensembl source of the override list (release 75), the coverage (every HGNC
gene in the importer; 519 and 888 genes in the override lists), the columns and their basis, and that the importer's
column carries the GRCh38 overrides, so one source is enough. Still to ask the working group:

1. **Errors**: the TMPRSS2 trailing space and the repeated BCL2L11 row in the transcripts repo, and RAD51B's RefSeq
   cell there (above). RAD51B's explanation in the importer keeps the MANE label and a germline comment asking for
   MANE: which transcript does the group mean?
2. **NTHL1, RYBP and RAD51B**: should a RefSeq run use their Ensembl picks (GENCODE rows, R64) or MANE's transcripts?
   For RAD51B, is NM_133509.5, which matches on coding exons only, close enough?
3. **The 14 genes** where the GRCh37 list differs from today's MSK list: intended? KRAS and ERG change the wording,
   and the importer's GRCh38 column picks MANE for both.
4. **Panel and reported names**: the importer has no `IsPanel` or `Reported_Transcript`. Which panel version and which
   reported names should `msk`'s wording use? The panel's 2015 names map through `previous_symbols` (R67).
5. **The other MSK files**: whether the hotspots, tumour suppressors, kinase domains and the OncoKB fallback fusion list
   change too. `kinase_domains_cds.tsv` was built from the hg19 genomic ranges by `scripts/kinase_to_cds.py`; it needs
   rebuilding for every changed kinase transcript, and a changed transcript may need its hg19 range curated again.
6. **Versions and sources**: whether the group will tag releases of the importer, and how often the column changes;
   whether it will move past MANE v1.2 (22 of its MANE picks differ from v1.5, and 110 longest or only-one genes have
   a v1.5 Select).
7. **Use**: whether OncoKB and Genome Nexus use the column for small variants too.
8. **Licence**: none to ask; the owner decided that a converted copy ships (P16).
9. **GRCh37**: `msk` on hg19 follows the GRCh37 column on Ensembl's release-87 models (P14, P19). Will that column stay
   without a MANE step? MAP3K14 has no coding transcript in release 87 (the gene is a `processed_transcript` there, and
   its override, ENST00000344686.2, one of five non-coding models): how should hg19 `msk` treat it (R74, R75)? Are the 4
   GRCh37 RefSeq IDs that are not their pick's twin (EWSR1, HLA-A, RBM10, DAXX; R72) list errors?

The builder checks the converted list against the new tables (R31, R63), and the fit check reports what it does not
reach (R17).

## 16. Proposed here, to confirm at review

| Item | Proposal | Why |
|---|---|---|
| R5 | sets named `<source>-<YYYY-MM>` | one release cannot name both builds |
| R6, R35 | COSMIC files translated to each set's gene names | otherwise renamed genes lose their COSMIC cells (section 5) |
| R7 | `refseq-2015` points at the tables where they are; until 2.0.0, which moves them (owner, 2026-12-29 and 2026-12-30; R7) | keeps `-rf` paths, LFS lines and the plain-git exception |
| R16 | `-a` drops the profile's list (**Accepted**, 2026-12-30) | keeps `hg19_auto` and 1.6.0's RNA wording reachable; the flag does nothing today |
| R24 | the builder downloads (`fetch`, with the owner's OK) and builds (`build`, offline) in two steps | the Table Browser route as a script; UCSC replaces tables in place, so each download is pinned |
| R26 | chr1-22, X, Y only; "reviewed" read as `NM_`/`NR_` | the other contigs are never annotated |
| R28 | rows sorted by position | table order decides ties and the gene rule |
| R31 | MANE transcripts placed only off chr1-22, X, Y (hg19 also: not placed) are left out of the list and named | MANE has no GRCh37 placement; those contigs are never annotated |
| R36 | no versioned output column until roadmap N1 | keeps three column sets; N1 owns versioned output |
| R49 | release notes and a one-release warning for `--profile none` | its output changes at the switch (P8) |
| R52 | 1.6.1 the index and 1.7.0 pandas 3 (amended 2026-12-25 from 1.7.0 polars), 1.8.0 plumbing, 1.9.0 new tables with `default` as an opt-in, 2.0.0 the switch and `msk`; each with its reason | the owner's "grow towards it" (P10) and semver meaning (P11) |
| R63, R64 | the twin check; GENCODE rows, from the release that matches Ensembl 111, only for hg38 overrides without a RefSeq twin (NTHL1, RYBP, and RAD51B unless coding-exon twins count); none on hg19, which has its own set (P19); `default` RefSeq-only | one row per transcript; release 87 lacks most MANE versions but holds the GRCh37 picks |
| R65 | one source repo: the importer's GRCh38 file at commit abe8208 and GRCh37 file at commit 3082369, each with its sha256, recorded and logged; `genome-nexus/transcripts` not read; the `msk` set from the importer's Ensembl release; each update a small data release | the column carries the overrides (P13); exon numbers as OncoKB and Genome Nexus show them; the list is kept elsewhere and changes |
| R66 | `mane_pair1`, `mane_pair2` at the end of `default` and `msk` | mixed IDs under `msk`; Genome Nexus works in Ensembl IDs |
| R67 | the builder converts the importer's column, by column name, to today's four columns plus `Additional_Transcripts`; panel names meet the file through `previous_symbols` | the file passed with `-c` as it is never gives the column's pick; 30 panel names are 2015's |
| R68 | each converted row's gene is the table's `name2` for its accession, not the list's symbol | 30 renamed genes on the 2015 tables, STK19 and WHR1 on the new hg19 table; no HGNC table needed |
| R69 | additional transcripts from the column's additional field; for `-c` lists the loader trims cells and keeps a repeated gene's first row, as a listed defect fix (the loader **Accepted**, 2026-12-30; D22) | CDKN2A's p16INK4A; users' lists repeat genes and pad cells, as the transcripts repo's lists do |
| R70 | the transcripts the MSK rules test for come from the profile and are checked against its list | under the importer's column ERG's pick is NM_182918, so today's ERG rule would never fire |
| R71 | `msk`'s list is the importer's `mskcc_canonical_transcript` for every gene; empty rows and unplaced picks get `FindCT`'s fallback | the transcripts Genome Nexus serves (P12, P13) |
| R72 | MANE picks by their `NM_` pair; other picks by an R63 twin on exons from the importer's Ensembl release, else left out (`FindCT`'s fallback) and counted; no GENCODE rows for fallback genes | the set is RefSeq; one row per transcript; zones depend on UTRs; 31 of 120 protein-coding fallback genes have a full twin; hg38 only (P19) |
| R73 | the shipped lists hold the IDs and the panel flag, not the column's explanations | a run reads only the IDs and the flag |
| R74 | the hg19 `msk` table is `references/ensembl_hg19.sv.table.txt.gz`, in R27's columns; its `name2` is the importer's `hgnc_symbol` for genes the file names, else release 87's `gene_name` (86 genes with several symbols take their picking row's) | the same form as every built table; `Gene`, the wording and the COSMIC files meet current symbols (22,960 transcripts renamed) |
| R75 | an `ENST`-keyed copy of the kinase-domain file for hg19 `msk`, its ranges carried over where coding exons match; wording transcripts per build | the kinase step and the rules look transcripts up by ID |
| R76 | the 216 picks release 87 lacks and the 37 `MT` picks R26 drops are left out and named; no RefSeq label on hg19 `msk` | another source needs the owner's OK; hg19's `chrM` is not GRCh37's `MT`; `refseq_ids` could mislabel 2,724 picks |
| R79 | the builder stops if a gene name of its tables or a value of its translated COSMIC files holds `\|` or `:`; files passed with `-rr`, `-dgv` or `-cc` are not checked | the shipped data hold neither (measured), so every cell splits exactly |

## 17. Questions for the owner

- **Q1.** Answered (P7): 2.0.0 waits for the colleague's list, and there is no stopgap.
- **Q2.** Answered (P10): 2.0.0 is the target, reached in steps. R52 proposes which steps go into 1.x minor releases.
- **Q3.** Answered (P9): hg19's new table comes from UCSC's `ncbiRefSeqCurated`. What was weighed (pages and server
  headers read 2026-12-23; the measurement is in section 5):

| Source | What it is | Role |
|---|---|---|
| NCBI `GCF_000001405.25-RS_2024_09` (`genomes/all/annotation_releases/9606/GCF_000001405.25-RS_2024_09/`) | The latest RefSeq annotation of GRCh37.p13: evidence freeze 2024-09-02, files dated 2024-09-07. "Best-placed RefSeq": 67,255 `NM_`, 21,642 `NR_`, 0 `XM_`, 0 `XR_` (https://www.ncbi.nlm.nih.gov/refseq/annotation_euk/Homo_sapiens/GCF_000001405.25-RS_2024_09/). GFF3 `GCF_000001405.25_GRCh37.p13_genomic.gff.gz` (46 MB), GTF, `_assembly_report.txt`, `md5checksums.txt`. Earlier GRCh37 updates: 105.20190906, 105.20201022, 105.20220307. No schedule: about every one or two years; NCBI commits to GRCh38 only. | the release that UCSC's hg19 `ncbiRefSeqCurated` converts; not read directly |
| NCBI `refseq/H_sapiens/annotation/GRCh37_latest/` | A "latest" link that still points at 105.20220307 (files of 2022-03-12) | not used |
| UCSC hg19 `ncbiRefSeqCurated` (`goldenPath/hg19/database/ncbiRefSeqCurated.txt.gz`) | UCSC's conversion of RS_2024_09 to genePred: the 16 columns of `refGene`, versioned names; `Last-Modified` 2024-09-18 | the source (P9, R25) |
| UCSC hg19 `refGene` | UCSC's own alignment, unversioned names, last updated 2020-08-17 | rejected (P9) |
| UCSC hg19 `ncbiRefSeqSelect` | RefSeq Select and MANE Select together; it cannot tell them apart | not used |
| MANE on GRCh37 | UCSC has no MANE track on hg19. NCBI's MANE page links RS_2024_09 as "Mappings of MANE transcripts to GRCh37.p13". Ensembl says it will not add MANE to GRCh37 (seen in a search result only: ensembl.org did not answer on 2026-12-23). | the mark goes by accession (R29, R31) |

How GRCh37 placement differs: NCBI places each RefSeq by its best alignment to GRCh37 (BLAST, then Splign; rank 1
kept), and warns that a RefSeq may align only in part or with differences. In 2020 NCBI counted about 5% of RefSeq
Select transcripts that differ in sequence from GRCh37, flagged by a note on the feature
(https://ncbiinsights.ncbi.nlm.nih.gov/2020/11/12/human-grch37-hg19-refseq-annotation-update/). UCSC notes that on
hg19 some genes now sit off the main chromosomes (https://genome.ucsc.edu/FAQ/FAQgenes.html). NCBI does not say what
happens to a transcript that does not place.

- **Q4.** Answered (P15): hg38 takes UCSC's `ncbiRefSeqCurated` like hg19 (R25). Measured in section 5, with the
  files downloaded on the owner's OK.
- **Q5.** Answered (P13): the colleague's list is the `mskcc_canonical_transcript` column of Genome Nexus's importer
  file. `genome-nexus/transcripts` holds the overrides that the column carries (section 15).
- **Q6.** Answered (P16): a converted copy of the importer's lists ships in the public PyPI wheel and GHCR image,
  and the docs need not mention a licence (R62, R73). What was weighed: the importer has an MIT licence;
  `genome-nexus/transcripts` has none and is not read (R65); without a shipped copy, the builder would have
  converted the list at build time and the release would have shipped only what may be published.
- **Q7.** Answered (P14): on each build `msk` follows Genome Nexus, so hg19 takes the GRCh37 importer file's column.
  What was weighed (section 15):
  - The GRCh37 picks (option A, chosen): what Genome Nexus serves on GRCh37, with no MANE step. On hg19 their RefSeq
    twins are mostly on coding exons only, and 1,034 protein-coding genes have none (Q9).
  - The GRCh38 picks carried to hg19 by accession (option B): MANE-first on both builds, with almost every accession
    in hg19 `ncbiRefSeqCurated`.
  - The transcripts repo's GRCh37 list: the same 519 overrides as option A, without the other genes.
- **Q8.** Answered (P17): `default`'s list stays MANE Select alone (R30), and `msk` follows Genome Nexus (P12 to
  P14). What was weighed:
  - R30 as written: a gene without MANE Select gets `FindCT`'s fallback (the lowest zone, then the first candidate in
    table order; section 3).
  - The rule of `msk`'s other genes would have given `default` a list for every gene, mapped to RefSeq as R72 maps
    `msk`'s, and the two profiles would have differed by the overrides, the wording and the MANE version (v1.5 against
    the importer's v1.2: 22 MANE picks differ, and 110 longest or only-one genes have a v1.5 Select).
- **Q9.** Answered (P19): hg19 `msk` runs on Ensembl's release-87 models of its picks (option B), and hg38 `msk`
  keeps its RefSeq set with Ensembl rows where an override has no twin. What was weighed (section 15 has the
  exon-number check the owner asked for):
  - **A, RefSeq twins alone:** fits the code as it is and keeps `NM_` IDs, but of the 519 overrides 24 shift their exon
    numbers and 13 have no coding twin, 29 panel genes would not match Genome Nexus, UTR and promoter zones differ even
    where the numbers match, and 1,157 other protein-coding picks fall back.
  - **B, Ensembl's GRCh37 models (chosen):** runs annotate on Genome Nexus's GRCh37 transcripts at their versions, with
    one ID type per run on hg19. Its costs: `ENST` IDs on hg19 against mostly `NM_` on hg38, keyed files that need
    `ENST` keys or current names (R75), 216 picks missing from release 87 (R76), and more in the wheel: 8.6 MB measured,
    once P20 made the table all of release 87 (R74).
  - **Hybrid:** RefSeq twins whose exon numbers match, Ensembl rows for the 37 overrides that have none. It still
    differs at UTR and promoter edges, about 1,650 other protein-coding picks fall back, its Ensembl rows include kinase
    and fusion genes (FGFR3, NTRK3, SRC, FYN, AKT3, PIK3CB), so it needs B's plumbing anyway, and it mixes ID types in
    one run.
  - **One transcript source per profile**, raised after the owner's question about ManeSelectBed: `default` on RefSeq
    for both builds, `msk` on Ensembl for both builds (B on hg19, and in place of R64 and R72's mix on hg38), the other
    ID as a label. Declined ("Keep current plan"): hg38 `msk` keeps R64 and R72.
- **Q10.** Answered (P18): the data README gets one line for the importer (source repo, pinned commits, MIT
  licence), and rule 7 of `.agents/rules/data-and-lfs.md` stays as written. What was weighed:
  - A line in the data README, for maintainers: it keeps rule 7 as written, covers the MIT licence's condition that
    its notice go with copies or substantial portions of the software, and leaves the user docs silent (P16).
  - An exception in rule 7 for the importer: nothing would record the licence.
- **Q11.** Answered (P21): the fallback stays as it is, the same rule on every table, with no biotype or tag columns and
  no code change. The question was how the fallback should treat non-coding models on hg19 `msk`. The table holds all of
  release 87 (P20), and only 81,732 of its 196,317 transcripts are `protein_coding`. `FindCT` takes the lowest zone,
  then the first row in table order, among every row the breakpoint hits, when none of the genes hit has a pick, and
  when the pick does not cover the breakpoint (it logs a warning then; `FindCanonicalTranscript.py:59-66`). `-a` applies
  D16 to every row (R16). Both compare zones first, and a row without a coding region is zone 4 on `+` and 3 on `-` at
  every base: the UTR test runs before the exon test (`AnnotateEachBreakpoint.py:76-116`), and `helper.ToOneBased` makes
  such a row's `cdsStart` `txEnd + 1` (`helper.py:129`). So a `retained_intron` or `processed_transcript` model loses to
  any exon or intron hit of a row with a coding region; it wins only against UTR hits, among other non-coding rows, or
  where no coding row is hit. A `nonsense_mediated_decay` model has a coding region, so it meets `protein_coding` models
  at zones 1 and 2, where table order decides. Q12 is the same problem one step earlier, where zones do not count. Of
  the table's 57,736 genes, 17,486 have no pick: 16,552 of them have no `protein_coding` transcript, so their fallback
  is non-coding under either option, 783 have only `protein_coding` ones, and 151 have both. What was weighed:
  - Keep the fallback as it is, the same rule on every table (chosen).
  - Prefer `protein_coding` transcripts, then `basic` ones, then today's order. R27's columns carry neither: a coding
    region shows as `cdsStart < cdsEnd`, but a `nonsense_mediated_decay` model has one too. So the builder would add the
    biotype and the tag to the table, and the pick needs a code change, applied only where a table carries them, so that
    `legacy` and `msk-legacy` keep their bytes (P1). Not taken.
- **Q12.** Answered (P22): options 2 and 4 together, carried by R77 and R78. The question was which gene a row should
  name when several listed genes overlap a breakpoint. Added at the owner's request on 2026-12-24: asked "Should the
  spec add the overlapping-gene question?" ("Yes, add it" or "Not now"), the owner answered "Yes, add it". The code on
  `develop` at 80d786b:
  - With `-c`, `-a` is off (`iAnnotateSV.py:225-226`), the list is read into a dict from gene name to transcripts
    (`iAnnotateSV.py:344-345`, `helper.py:70-74`), and every breakpoint goes to `FindCT` (`iAnnotateSV.py:299-301`). A
    run without a list never reaches it.
  - The candidates are the rows on the chromosome whose span plus promoter (`helper.py:143-145`) holds the breakpoint,
    in table order (`AnnotateEachBreakpoint.py:40-46`); `FindAllTranscripts` keeps that order
    (`FindTranscript.py:26-34`).
  - The gene rule (D17) takes the first gene, in that order, among the candidates with a body hit (zone 1 to 4) that the
    list names (`FindCanonicalTranscript.py:55-56`), then that gene's listed transcript, whatever its zone and whatever
    the other genes' (`:61`). Only if that transcript is not a candidate does the lowest zone among all candidates
    decide (`:62-64`). Whether a pick codes plays no part, and a row without a coding region is a body hit like any
    other (zone 3 or 4; Q11).
  - In the new tables, table order is R28's, so the row that starts first wins: a long antisense or host transcript that
    starts upstream of a coding gene and spans it names the breakpoint whenever its gene is listed. Today's shipped
    lists name no non-coding pick (`msk-legacy`'s has 18,232 `NM_` rows and one `ENST` that its RefSeq table lacks; cv5
    and cv6 have none), so this does not arise today. `msk`'s lists cover every gene, non-coding ones included (R71).
  - Measured in scratch, on R74's table for hg19 and on `ncbiRefSeqCurated` for hg38 with the picks mapped as R72
    measured them (MANE pairs, then full twins in GENCODE V50; the 19,737 picks left unmapped are not listed, so they
    cannot win). The counts take only the bases where the non-coding gene's own pick holds the breakpoint, so `:61`
    applies:

    | | hg19 `msk` | hg38 `msk` |
    |---|---|---|
    | Listed genes | 40,250 | 22,068 |
    | Of them, with a non-coding pick | 21,044 | 2,904 |
    | Of those, overlapping a gene whose pick codes | 8,102 | 1,628 |
    | Of those, first in table order somewhere such a gene is hit | 811 | 94 |
    | Genes whose pick codes and loses part of its span to them | 740 | 99 |
    | Of those, half or more of the span; all of it | 282; 164 | 30; 21 |
    | Panel genes among them (`msk-legacy`'s `IsPanel`) | 21 | 2 |

    Panel genes on hg19: CDKN2B loses its whole pick to CDKN2B-AS1 and SOX2 its whole pick to SOX2-OT; MYCN 1,160 of
    6,444 bp to MYCNOS; PAX8 4,155 of 62,954 bp to PAX8-AS1; ZFHX3 4,360 bp to ZFHX3-AS1; ELF3, CCND2, HNF1A, GREM1,
    MALT1, SPEN and STAG2 to their own antisense genes; TAP1 to PSMB8-AS1; MAP2K4 523 bp to RPL21P122, a pseudogene;
    HOXB13, KMT2D, NEGR1, NF1, RNF43, TNFAIP3 and XPO1 smaller parts to other non-coding genes. On hg38: TAP1 1,292 of
    8,496 bp to PSMB8-AS1, and YAP1 11 bp to YAP1-DT. Where the non-coding gene comes first but its own pick does not
    hold the breakpoint, the lowest zone decides (`:62-64`): 349 more genes whose pick codes on hg19 (11 panel genes), 3
    on hg38.
  - What was weighed:
    - **Table order, as today.** No code change and nothing moves. The counts above stand; the build report could name
      the genes.
    - **The gene whose pick codes first** (chosen, R77): among the listed genes with a body hit, those whose listed
      transcript has a coding region (`cdsStart < cdsEnd`, which R27's columns carry; a `nonsense_mediated_decay` pick
      counts as coding), then table order. A code change at `:55-56`. `msk-legacy`'s list, cv5 and cv6 name no
      non-coding pick, so their output would not move even if the rule applied to every list; a user's own list with
      `NR_` picks would, so it is a profile setting, on for `msk`. `default`'s MANE Select list names 70 non-coding
      genes, so the rule moves five genes there (R77), and `legacy` has no list.
    - **The gene whose pick holds the breakpoint in the lowest zone**, then table order. A code change at `:55-64`. A
      non-coding pick is zone 3 or 4 throughout, so a coding pick's exon or intron hit always beats it, though a UTR hit
      may not. It also changes which of two listed coding genes wins where the later one's pick has the lower zone, so
      it can move `msk-legacy`'s output, and runs with cv5 or cv6, wherever that happens, unless it is a profile
      setting.
    - **Every overlapping gene reported** (chosen, R78): the row keeps the chosen gene and adds end columns naming the
      other listed genes hit at each breakpoint. A code change in the output, not in the pick, and it combines with any
      of the others. The columns go only into `default`'s and `msk`'s column sets (R2), so `legacy` and `msk-legacy`
      keep their bytes. P25 widened the columns to every gene with a body hit, listed or not (R78).
    - **Non-coding genes left out of `msk`'s list**: no code change, since an unlisted gene never wins the gene rule. It
      departs from R71 and from Genome Nexus's column for those genes, which would then get `FindCT`'s fallback (Q11).
  - How it relates to Q11: both are non-coding models winning because table order decides, at two separate steps. Q12
    chooses the gene before any zone is compared (`:55-56`), so a listed non-coding gene wins whatever its zone, on both
    builds. Q11's fallback (`:59`, `:64`, `:66`) and `-a`'s D16 pick compare zones first, so there a coding row's exon
    or intron hit already beats a model without a coding region, and the problem is mostly hg19's. P21 and P22 answer
    them differently: the fallback keeps its zones, and the gene rule prefers coding picks by the coding-region test
    R27's columns already carry, so no column is added to any table.
- **Q13.** Answered 2027-01-01: "Check chromosome" (R35). The question was which name a census symbol takes when its
  Gene ID belongs to another gene. The review of the first build of `refseq-2026-12` found that COSMIC's census row for
  HIST1H3B (chromosome 6) carries Gene ID 3020, which is H3F3A's: MANE v1.5 names it H3-3A, on chromosome 1. R35 as
  first written took the Gene ID, so HIST1H3B became H3-3A, like H3F3A. Its 2015 accession, NM_003537, is `H3C2` in the
  new table, and MANE's H3C2 is Gene ID 8358, on chromosome 6. The same build gave three pairs of census symbols one
  name each, correctly, as each pair is one gene: D10S170 and CCDC6 (Gene ID 8030), CDKN2a(p14) and CDKN2A (1029),
  EVI1 and MDS1 as MECOM (2122); the report did not list them. What was weighed:
  - **Check chromosome** (chosen): trust a census Gene ID only when MANE puts that gene on the census row's
    chromosome; otherwise use the 2015-accession route (HIST1H3B becomes H3C2). Rows that share a name after
    translation stay, since each is the same gene under an old name, and `set.json`'s counts list them.
  - **The accession route only**: every census symbol takes the new name of its 2015 accessions, as a fusion-count
    gene does, and the census Gene ID is not read.
  - **Stop on disagreement**: the build stops when a census symbol's Gene ID and its 2015 accessions give different
    names.

## 18. Order of work

Each step is its own pull request into `develop`, with its own step-level plan. Through steps 1 to 4 every current
golden keeps its bytes (`hg19_cv6`, `hg19_auto`, and `hg19_legacy` from step 2 on), so they guard the index, the plumbing
and the new data. **Proposed** (R52, amended 2026-12-25): step 1 is 1.6.1, the pandas 3 move is 1.7.0, step 2 is 1.8.0, steps 3 and 4 are 1.9.0, and steps 5 and 6
are 2.0.0; steps 5 and 6 merge only after 1.9.0's release branch is cut.

1. **Speed.** A sorted interval index for the per-breakpoint lookups, shipped in 1.6.1; its spec was deleted when
   done. Polars and a Rust core were measured and not taken (DEC-036).
2. **Profiles and reference-set plumbing.** Manifests for `refseq-2015`, `legacy` and `msk-legacy`; resolution, `-a`,
   the fit check and the provenance log; `--profile msk` and `none` keep their 1.6.0 meaning (R48, R49);
   `MskReport._shipped_table` takes its path; the `hg19_legacy` golden. The list loader's fix (R69) comes with it.
   No shipped golden changes.
3. **Room in the wheel**, if the size check needs it: roadmap L4's compact repeat file, or the per-build split (R57).
   Its own pull request, before step 4. **Amended 2026-12-31 (owner, P27):** the compact hg19 repeat file and its
   module (R82), with the new `-rr` default path and the old path's bridge (R8); the per-build split waits for
   roadmap L4's hg38 data. The D23 fix (P28) is its own pull request between steps 3 and 4.
4. **The new tables and `default` as an opt-in.** `scripts/build_reference_set.py`; the hg19 and hg38 tables from
   UCSC's `ncbiRefSeqCurated` (P9, P15, R25); the translated COSMIC files; the `default` profile, reached with
   `--profile default`; the `hg19_default` golden; slices, data README, licences and docs.
5. **The switch** (2.0.0): `default` becomes the default (R47), and `none` with it (P8, R49); the separators inside
   cells, in every profile, with the 2015 set's annotated goldens and their one-off mapped check (P23, P25, R79,
   R80); release notes and docs.
6. **`msk`** (2.0.0), with the colleague's lists, before 2.0.0 is cut (P7, P12 to P14, P16 to P22, P24, P25): the
   importer's pins (R65); their conversion (R67 to R69, R71); on hg38 the mapping, the twin check and GENCODE rows if
   needed (R63, R64, R72); on hg19 the full Ensembl release-87 table and its keyed files (R74 to R76); the gene rule's
   `coding-first` setting and the `overlapping_genes` columns, for `default` too (R77, R78); the data README's line for
   the importer (R73, P18); the wording files and the rules' transcripts from the profile (R70); the `hg19_msk` golden;
   and the warning of R48.
7. **2.0.0**: all four profiles.
