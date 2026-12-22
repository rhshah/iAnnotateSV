# Glossary

The terms that the pages, the output files and the rules use.

## Breakpoints and sites

**Breakpoint**

One of the two ends of an SV: a chromosome, a 1-based position and a read strand. See [Input](<https://rhshah.github.io/iAnnotateSV/stable/reference/input/index.md#columns>).

**Site**

Where a breakpoint falls: in an exon, an intron, a UTR or a promoter of a transcript, or in an intergenic region. See [Sites and zones](<https://rhshah.github.io/iAnnotateSV/stable/concepts/sites-and-zones/index.md>).

**Site text**

The text in `site1` and `site2` that states the site, with the gene, the transcript strand, and an exon number, a distance or both, as in `Intron of ETV6(+):4Kb after exon 5`. See [Site text](<https://rhshah.github.io/iAnnotateSV/stable/concepts/sites-and-zones/index.md#site-text>) and [`describe_site`](<https://rhshah.github.io/iAnnotateSV/stable/reference/api/index.md#SiteDescription.describe_site> "<code class=\"doc-symbol doc-symbol-heading doc-symbol-function\"></code>            <span class=\"doc doc-object-name doc-function-name\">describe_site</span>").

**Zone**

The code of the region that holds a breakpoint. `describe_site` uses 1 exon, 2 intron, 3 3′-UTR, 4 5′-UTR and 5 promoter; 0 is intergenic. See [Zones](<https://rhshah.github.io/iAnnotateSV/stable/concepts/sites-and-zones/index.md#zones>).

**Intergenic (IGR)**

A breakpoint outside every transcript. Its site text names the gene of the nearest transcript, with `before` when that transcript starts after the breakpoint and `after` when it ends before it. A tie gives `before`. See [Intergenic](<https://rhshah.github.io/iAnnotateSV/stable/concepts/sites-and-zones/index.md#intergenic>).

**Promoter region (`-d`)**

The region that `-d` is meant to add to a transcript as its promoter, 3000 bases by default. `-d` has no effect: the extension is switched off, so no breakpoint falls in a promoter. See [Zones](<https://rhshah.github.io/iAnnotateSV/stable/concepts/sites-and-zones/index.md#zones>).

**Junction (RNA)**

With `--rna`, a breakpoint in the coding region, on the edge of an exon that faces an intron. It is in zone 2, takes the frame of that intron, and its site text starts with `Junction of`. See [RNA junctions](<https://rhshah.github.io/iAnnotateSV/stable/concepts/sites-and-zones/index.md#rna-junctions>) and the guide [RNA fusions](<https://rhshah.github.io/iAnnotateSV/stable/guides/rna/index.md>).

## Transcripts and frame

**Transcript pick (auto mode)**

Without `-c`, the run describes each breakpoint on one of the transcripts that overlap it. It takes the first of them; the rule that should take the one with the smallest distance fails, which is an open defect. See [Run flow](<https://rhshah.github.io/iAnnotateSV/stable/concepts/run-flow/index.md#each-breakpoint>) and the guide [Transcripts](<https://rhshah.github.io/iAnnotateSV/stable/guides/transcripts/index.md>).

**Canonical list (`-c`, cv6)**

A file, given with `-c`, that lists the transcript of each gene, or one transcript per breakpoint. cv6 is the bundled gene list `data/canonicalInfo/canonical_transcripts_cv6.txt`. See [Command line](<https://rhshah.github.io/iAnnotateSV/stable/reference/cli/index.md#notes>) and the guide [Transcripts](<https://rhshah.github.io/iAnnotateSV/stable/guides/transcripts/index.md>).

**Frame (in frame, out of frame)**

The frame of an intron comes from the `exonFrames` column of the transcript table. A pair of intron breakpoints is `in frame` when the two frames are equal, and `out of frame` when they differ. The `fusion` column reports it for a protein fusion, and for a deletion or duplication of exons. See [Frame](<https://rhshah.github.io/iAnnotateSV/stable/concepts/fusions-and-frame/index.md#frame>).

## Strands and coordinates

**Read strand**

`str1` or `str2`: the read direction at a breakpoint, `0` for top (plus, reference) or `1` for bottom (minus). See [Read strands](<https://rhshah.github.io/iAnnotateSV/stable/concepts/strands/index.md#read-strands>).

**Transcript strand**

The strand of a transcript, `+` or `-`, from the transcript table. The site text shows it, as in `ETV6(+)`. See [Transcript strands](<https://rhshah.github.io/iAnnotateSV/stable/concepts/strands/index.md#transcript-strands>).

**genePred**

The column format of the transcript tables, one transcript per row. `txStart`, `cdsStart` and `exonStarts` are 0-based in the file, and `main` adds 1 to them at load. See [genePred starts](<https://rhshah.github.io/iAnnotateSV/stable/concepts/coordinates/index.md#genepred-starts>).

## Development

**Golden**

An expected output file in `tests/fixtures/golden/`. A test compares the output of a run with it, and only `scripts/regen_golden.sh` writes it.

**Slice**

A small plain-git copy of an hg19 LFS data file that holds only the rows the test SVs can reach, in `tests/fixtures/slices/hg19/`. The ordinary tests read slices, so they need no LFS download.

**LFS pointer file**

The small text file that stands in for a Git LFS file that is not downloaded. It starts with `version https://git-lfs.github.com/spec/v1`. iAnnotateSV refuses it as data (D12). The guide [Builds](<https://rhshah.github.io/iAnnotateSV/stable/guides/builds/index.md>) lists the LFS files of each build.

**Defect ID**

The label of a confirmed defect, D1 to D13. A commit that changes a golden names a defect ID, or the decision it follows, for every changed row.
