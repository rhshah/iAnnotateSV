# Glossary

The terms that the pages, the output files and the rules use.

## Breakpoints and sites

Breakpoint { #breakpoint }
:   One of the two ends of an SV: a chromosome, a 1-based position and a read strand. See
    [Input](input.md#columns).

Site { #site }
:   Where a breakpoint falls: in an exon, an intron, a UTR or a promoter of a transcript, or in an intergenic
    region. See [Sites and zones](../concepts/sites-and-zones.md).

Site text { #site-text }
:   The text in `site1` and `site2` that states the site, with the gene, the transcript strand, and an exon number,
    a distance or both, as in `Intron of ETV6(+):4Kb after exon 5`. See
    [Site text](../concepts/sites-and-zones.md#site-text) and [`describe_site`][SiteDescription.describe_site].

Zone { #zone }
:   The code of the region that holds a breakpoint. `describe_site` uses 1 exon, 2 intron, 3 3′-UTR, 4 5′-UTR and
    5 promoter; 0 is intergenic. See [Zones](../concepts/sites-and-zones.md#zones).

Intergenic (IGR) { #intergenic }
:   A breakpoint outside every transcript and every promoter. Its site text names the gene of the nearest
    transcript, with `before` when that transcript starts after the breakpoint and `after` when it ends before it. A
    tie gives `before`. See [Intergenic](../concepts/sites-and-zones.md#intergenic).

Promoter (`-d`) { #promoter-region }
:   The `-d` bases upstream of a transcript's transcription start, 3000 by default: before `txStart` on a `+`
    transcript, after `txEnd` on a `-` one. A breakpoint there is in zone 5, and its site text gives the distance from
    the transcription start. `-d 0` turns promoters off. See [Promoters](../concepts/sites-and-zones.md#promoters).

Junction (RNA) { #junction }
:   With `--rna`, a breakpoint in the coding region, on the edge of an exon that faces an intron. It is in zone 2,
    takes the frame of that intron, and its site text starts with `Junction of`. See
    [RNA junctions](../concepts/sites-and-zones.md#rna-junctions) and the guide [RNA fusions](../guides/rna.md).

## Transcripts and frame

Transcript pick (auto mode) { #transcript-pick }
:   Without `-c`, the run describes each breakpoint on one of the transcripts that cover it: the one with the lowest
    zone code, then the smallest distance in that zone, then the first in the table (D16). See
    [Run flow](../concepts/run-flow.md#each-breakpoint) and the guide [Transcripts](../guides/transcripts.md#auto-mode).

Canonical list (`-c`, cv6) { #canonical-list }
:   A file, given with `-c`, that lists the transcript of each gene, or one transcript per breakpoint. cv6 is the
    bundled gene list `data/canonicalInfo/canonical_transcripts_cv6.txt`. See [Command line](cli.md#notes) and the
    guide [Transcripts](../guides/transcripts.md).

Frame (in frame, out of frame) { #frame }
:   The frame of an intron comes from the `exonFrames` column of the transcript table. A pair of intron breakpoints
    is `in frame` when the two frames are equal, and `out of frame` when they differ. The `fusion` column reports
    it for a protein fusion, and for a deletion or duplication of exons. See
    [Frame](../concepts/fusions-and-frame.md#frame).

MSK profile (`--profile`) { #msk-profile }
:   sv_annotator's report wording, written as the columns `Note`, `Annotation`, `Position` and `oncokb_sv_type`. It is
    on by default; `--profile none` leaves the four columns out. See the guide
    [MSK profile and OncoKB](../guides/msk-profile.md).

OncoKB token { #oncokb-token }
:   The API token that the OncoKB lookup needs, from `--oncokb-token` or `ONCOKB_TOKEN`. Without it, the OncoKB
    columns are empty. The run never logs it. See [Give an OncoKB token](../guides/msk-profile.md#give-an-oncokb-token).

## Strands and coordinates

Read strand { #read-strand }
:   `str1` or `str2`: the read direction at a breakpoint, `0` for top (plus, reference) or `1` for bottom (minus).
    See [Read strands](../concepts/strands.md#read-strands).

Transcript strand { #transcript-strand }
:   The strand of a transcript, `+` or `-`, from the transcript table. The site text shows it, as in `ETV6(+)`. See
    [Transcript strands](../concepts/strands.md#transcript-strands).

genePred { #genepred }
:   The column format of the transcript tables, one transcript per row. `txStart`, `cdsStart` and `exonStarts` are
    0-based in the file, and `main` adds 1 to them at load. See
    [genePred starts](../concepts/coordinates.md#genepred-starts).

## Development

Golden { #golden }
:   An expected output file in `tests/fixtures/golden/`. A test compares the output of a run with it, and only
    `scripts/regen_golden.sh` writes it.

Slice { #slice }
:   A small plain-git copy of an hg19 LFS data file that holds only the rows the test SVs can reach, in
    `tests/fixtures/slices/hg19/`. The ordinary tests read slices, so they need no LFS download.

LFS pointer file { #lfs-pointer-file }
:   The small text file that stands in for a Git LFS file that is not downloaded. It starts with
    `version https://git-lfs.github.com/spec/v1`. iAnnotateSV refuses it as data (D12). The guide
    [Builds](../guides/builds.md) lists the LFS files of each build.

Defect ID { #defect-id }
:   The label of a confirmed defect, D1 to D19; there is no D14. A commit that changes a golden names a defect ID,
    or the decision it follows, for every changed row.
