# Glossary

The terms that the pages, the output files and the rules use.

## Breakpoints and sites

**Breakpoint**

One of the two ends of an SV: a chromosome, a 1-based position and a read strand. See [Input](<https://rhshah.github.io/iAnnotateSV/1.9/reference/input/index.md#columns>).

**Site**

Where a breakpoint falls: in an exon, an intron, a UTR or a promoter of a transcript, or in an intergenic region. See [Sites and zones](<https://rhshah.github.io/iAnnotateSV/1.9/concepts/sites-and-zones/index.md>).

**Site text**

The text in `site1` and `site2` that states the site, with the gene, the transcript strand, and an exon number, a distance or both, as in `Intron of ETV6(+):4Kb after exon 5`. See [Site text](<https://rhshah.github.io/iAnnotateSV/1.9/concepts/sites-and-zones/index.md#site-text>) and [`describe_site`](<https://rhshah.github.io/iAnnotateSV/1.9/reference/api/index.md#SiteDescription.describe_site> "<code class=\"doc-symbol doc-symbol-heading doc-symbol-function\"></code>            <span class=\"doc doc-object-name doc-function-name\">describe_site</span>").

**Zone**

The code of the region that holds a breakpoint. `describe_site` uses 1 exon, 2 intron, 3 3′-UTR, 4 5′-UTR and 5 promoter; 0 is intergenic. See [Zones](<https://rhshah.github.io/iAnnotateSV/1.9/concepts/sites-and-zones/index.md#zones>).

**Intergenic (IGR)**

A breakpoint outside every transcript and every promoter. Its site text names the gene of the nearest transcript, with `before` when that transcript starts after the breakpoint and `after` when it ends before it. A tie gives `before`. See [Intergenic](<https://rhshah.github.io/iAnnotateSV/1.9/concepts/sites-and-zones/index.md#intergenic>).

**Promoter (`-d`)**

The `-d` bases upstream of a transcript's transcription start, 3000 by default: before `txStart` on a `+` transcript, after `txEnd` on a `-` one. A breakpoint there is in zone 5, and its site text gives the distance from the transcription start. `-d 0` turns promoters off. See [Promoters](<https://rhshah.github.io/iAnnotateSV/1.9/concepts/sites-and-zones/index.md#promoters>).

**Junction (RNA)**

With `--rna`, a breakpoint in the coding region, on the edge of an exon that faces an intron. It is in zone 2, takes the frame of that intron, and its site text starts with `Junction of`. See [RNA junctions](<https://rhshah.github.io/iAnnotateSV/1.9/concepts/sites-and-zones/index.md#rna-junctions>) and the guide [RNA fusions](<https://rhshah.github.io/iAnnotateSV/1.9/guides/rna/index.md>).

## Transcripts and frame

**Transcript pick (auto mode)**

Without a transcript list, the run describes each breakpoint on one of the transcripts that cover it: the one with the lowest zone code, then the smallest distance in that zone, then the first in the table (D16). See [Run flow](<https://rhshah.github.io/iAnnotateSV/1.9/concepts/run-flow/index.md#each-breakpoint>) and the guide [Transcripts](<https://rhshah.github.io/iAnnotateSV/1.9/guides/transcripts/index.md#auto-mode>).

**Canonical list (`-c`, cv6)**

A file that lists the transcript of each gene, or one transcript per breakpoint. It is given with `-c`, or named by the profile, as `msk-legacy` names `data/profiles/msk/canonical_transcripts.tsv`. cv6 is the bundled gene list `data/canonicalInfo/canonical_transcripts_cv6.txt`. See [Command line](<https://rhshah.github.io/iAnnotateSV/1.9/reference/cli/index.md#notes>) and the guide [Transcripts](<https://rhshah.github.io/iAnnotateSV/1.9/guides/transcripts/index.md>).

**Frame (in frame, out of frame)**

The frame of an intron comes from the `exonFrames` column of the transcript table. A pair of intron breakpoints is `in frame` when the two frames are equal, and `out of frame` when they differ. The `fusion` column reports it for a protein fusion, and for a deletion or duplication of exons. See [Frame](<https://rhshah.github.io/iAnnotateSV/1.9/concepts/fusions-and-frame/index.md#frame>).

**Profile (`--profile`)**

What a run uses: a reference set, a transcript list and the MSK wording. `msk`, the default, has no list and the MSK wording. `msk-legacy` adds sv\_annotator's list. `legacy` has neither; `none` is another name for it. `default`, opt-in until 2.0.0, has the MANE Select list and no wording. See the guide [Profiles](<https://rhshah.github.io/iAnnotateSV/1.9/guides/profiles/index.md>).

**MSK wording**

sv\_annotator's report wording, written as the columns `Note`, `Annotation`, `Position` and `oncokb_sv_type`, by the profiles `msk` and `msk-legacy`. See the guide [MSK profile and OncoKB](<https://rhshah.github.io/iAnnotateSV/1.9/guides/msk-profile/index.md>).

**Reference set**

The transcript table of each build, with its kinase fallback list and COSMIC files, named in a manifest, `data/reference_sets/NAME/set.json`. `msk`, `msk-legacy` and `legacy` use `refseq-2015`, the 2015 tables; `default` uses `refseq-2026-12`, which has a default transcript list too. See [Reference sets](<https://rhshah.github.io/iAnnotateSV/1.9/reference/reference-sets/index.md>).

**OncoKB token**

The API token that the OncoKB lookup needs, from `--oncokb-token` or `ONCOKB_TOKEN`. Without it, the OncoKB columns are empty. The run never logs it. See [Give an OncoKB token](<https://rhshah.github.io/iAnnotateSV/1.9/guides/msk-profile/index.md#give-an-oncokb-token>).

## Strands and coordinates

**Read strand**

`str1` or `str2`: the read direction at a breakpoint, `0` for top (plus, reference) or `1` for bottom (minus). See [Read strands](<https://rhshah.github.io/iAnnotateSV/1.9/concepts/strands/index.md#read-strands>).

**Transcript strand**

The strand of a transcript, `+` or `-`, from the transcript table. The site text shows it, as in `ETV6(+)`. See [Transcript strands](<https://rhshah.github.io/iAnnotateSV/1.9/concepts/strands/index.md#transcript-strands>).

**genePred**

The column format of the transcript tables, one transcript per row. `txStart`, `cdsStart` and `exonStarts` are 0-based in the file, and `main` adds 1 to them at load. See [genePred starts](<https://rhshah.github.io/iAnnotateSV/1.9/concepts/coordinates/index.md#genepred-starts>).

## Development

**Golden**

An expected output file in `tests/fixtures/golden/`. A test compares the output of a run with it, and only `scripts/regen_golden.sh` writes it.

**Slice**

A small plain-git copy of an hg19 LFS data file that holds only the rows the test SVs can reach, in `tests/fixtures/slices/hg19/`. The ordinary tests read slices, so they need no LFS download.

**LFS pointer file**

The small text file that stands in for a Git LFS file that is not downloaded. It starts with `version https://git-lfs.github.com/spec/v1`. iAnnotateSV refuses it as data (D12). The guide [Builds](<https://rhshah.github.io/iAnnotateSV/1.9/guides/builds/index.md>) lists the LFS files of each build.

**Defect ID**

The label of a confirmed defect, D1 to D22; there is no D14. A commit that changes a golden names a defect ID, or the decision it follows, for every changed row.
