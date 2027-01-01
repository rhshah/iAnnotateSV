# Command line

Every option of the two scripts, as `-h` prints it, and notes on the options whose help text is not enough.

## Call the CLI

The CLI is the script `iAnnotateSV.py` in the installed package. Find the package folder with Python, then run the script:

```bash
pkg=$(python -c "import os, iAnnotateSV; print(os.path.dirname(iAnnotateSV.__file__))")  # (1)!
mkdir -p out  # (2)!
python "$pkg/iAnnotateSV.py" -r hg19 -i "$pkg/data/test/testData.txt" \
    -c "$pkg/data/canonicalInfo/canonical_transcripts_cv6.txt" -ofp cv6 -o out  # (3)!
```

1. The folder of the installed package. Its `data/` folder holds the reference tables and the test SVs.
2. The output folder must exist: the run opens its log file there first.
3. The release workflow runs this command in the Docker image. It compares `cv6_Annotated.txt` with the golden `tests/fixtures/golden/hg19_cv6_annotated.tsv`.

The `igv` command that the package installs does not work: it names `iAnnotateSV.iAnnotateSV:app`, which does not exist (D11, open until roadmap L1).

## iAnnotateSV.py

The help texts on this page are the `-h` output of each script, copied by `scripts/docs_sync.py`.

```text
usage: iAnnotateSV.py [options]

Annotate SV based on a specific human reference

options:
  -h, --help            show this help message and exit
  -v, --verbose         make lots of noise [default]
  -r hg19, --refFileVersion hg19
                        Which human reference file to be used, hg18,hg19 or hg38
  -rf hg19.sv.table.txt, --refFile hg19.sv.table.txt
                        Human reference file location to be used
  -ofp test, --outputFilePrefix test
                        Prefix for the output file
  -o /somedir, --outputDir /somedir
                        Full Path to the output dir
  -i svfile.txt, --svFile svfile.txt
                        Location of the structural variants file to annotate
  -d 3000, --distance 3000
                        Promoter length: the bases upstream of each transcript's transcription
                        start (before txStart on +, after txEnd on -) that count as its promoter;
                        0 turns promoter sites off [3000]
  -a, --autoSelect      Drop the profile's transcript list, so each breakpoint takes the auto
                        pick; -c wins over it
  -c canonicalExons.txt, --canonicalTranscripts canonicalExons.txt
                        Location of canonical transcript list for each gene. Use only if you want
                        the output for specific transcripts for each gene. A file with an id
                        column lists one transcript per breakpoint instead (the SV file then needs
                        id1 and id2 columns).
  -u uniprot.txt, --uniprotFile uniprot.txt
                        Location of the UniProt protein-domain table, read for the kinase-domain
                        columns (with a transcript list, from -c or the profile)
  -rr RepeatRegionFile, --repeatFile RepeatRegionFile
                        Repeat file: six tab-separated fields (chrom start end repName score
                        strand), 0-based starts, or its .npz (iAnnotateSV/ResourceIntervals.py to-
                        npz repeat)
  -dgv DGvFile, --dgvFile DGvFile
                        DGV file: tab-separated, the chromosome in the first field and a header
                        line naming chromStart, chromEnd, name and varType, 0-based starts, or its
                        .npz (iAnnotateSV/ResourceIntervals.py to-npz dgv)
  -cc CosmicConsensus.tsv, --cosmicConsensusFile CosmicConsensus.tsv
                        Location of the Cosmic Consensus TSV file
  -cct cosmic_fusion_counts.tsv, --cosmicCountsFile cosmic_fusion_counts.tsv
                        Location of the Cosmic Counts TSV file
  --rna                 RNA breakpoints: a breakpoint on an exon boundary is reported as a
                        junction (use with an Ensembl reference). Where genes on both strands
                        cover a breakpoint in their bodies, the read strands narrow its
                        transcripts to the gene that can pair
  --no-external         Skip the repeat, DGV, COSMIC and kinase-domain annotations; write only the
                        _functional.txt file
  --profile {msk,msk-legacy,legacy,default,none}
                        Profile: the reference set, transcript list and wording a run uses [msk]:
                        msk (2015 tables, no list, MSK wording), msk-legacy (msk with
                        sv_annotator's list), legacy (2015 tables, no list, no wording), default
                        (refseq-2026-12 tables, MANE Select list, no wording); none is legacy
  --oncokb-token TOKEN  OncoKB API token for the OncoKB columns [the ONCOKB_TOKEN environment
                        variable]; never logged
  --oncokb-url URL      OncoKB structural-variant annotation endpoint, https only
                        [https://www.oncokb.org/api/v1/annotate/structuralVariants]
```

## AddExternalAnnotations.py

`AddExternalAnnotations.py` adds the repeat, DGV and COSMIC columns to a `_functional.txt` file. `iAnnotateSV.py` runs it after it writes `_functional.txt`, unless `--no-external` is given, and passes `--missing-ok`. It does not add the kinase-domain columns: `iAnnotateSV.py` adds those with a transcript list, from the profile or `-c`.

```text
usage: AddExternalAnnotations.py [options]

Add External Annotation to the Structural Variants

options:
  -h, --help            show this help message and exit
  -r RepeatRegionFile, --repeatFile RepeatRegionFile
                        Repeat file: six tab-separated fields (chrom start end repName score
                        strand), 0-based starts, or its .npz (iAnnotateSV/ResourceIntervals.py to-
                        npz repeat)
  -d DGvFile, --dgvFile DGvFile
                        DGV file: tab-separated, the chromosome in the first field and a header
                        line naming chromStart, chromEnd, name and varType, 0-based starts, or its
                        .npz (iAnnotateSV/ResourceIntervals.py to-npz dgv)
  -c CosmicConsensus.tsv, --cosmicConsensusFile CosmicConsensus.tsv
                        Location of the Cosmic Consensus TSV file
  -cct cosmic_fusion_counts.tsv, --cosmicCountsFile cosmic_fusion_counts.tsv
                        Location of the Cosmic Counts TSV file
  --missing-ok          Read a missing -r or -d file as empty (iAnnotateSV passes this for a build
                        without those files)
  -v, --verbose         make lots of noise [default]
  -s SVfile.txt, --svFile SVfile.txt
                        Location of the structural variant file to be annotated
  -ofp AnnotatedSV, --outputFilePrefix AnnotatedSV
                        Full path with prefix name for the output file
  -o /somedir, --outputDir /somedir
                        Full Path to the output dir
```

## Notes

Notes on the options of `iAnnotateSV.py` whose help text is not enough:

| Option | Note |
| --- | --- |
| `-r`, `-rf` | `-r` names the build: `hg18`, `hg19` or `hg38`. Another value stops the run with `iAnnotateSV: Please enter correct reference file version. Values can be: hg18 or hg19 or hg38` and exit status 1. Without `-rf`, the run reads the transcript table that the profile's reference set names for the build: `data/references/BUILD.sv.table.txt` of the package for `msk`, `msk-legacy` and `legacy`, and `data/reference_sets/refseq-2026-12/BUILD.sv.table.txt.gz` (hg19 and hg38 only) for `default` ([Reference sets](<https://rhshah.github.io/iAnnotateSV/dev/reference/reference-sets/index.md>)). `-rf` names another transcript table, such as `"$pkg/data/references/ensembl_hg38.sv.table.txt.gz"`. The repeat, DGV, UniProt and cytoband files still follow `-r`; the COSMIC files are the same for every build of a set. Only hg19 has repeat, DGV and UniProt files: on hg18 and hg38 their columns are empty, and the run logs one warning per missing file (UniProt only with a transcript list; no warnings with `--no-external`). hg18 has no cytoband file: `cytoband1` and `cytoband2` are empty, with one warning. [Builds](<https://rhshah.github.io/iAnnotateSV/dev/guides/builds/index.md>) says which files each build reads. |
| `-d` | The promoter length, in bases: the bases upstream of each transcript's transcription start, before `txStart` on a `+` transcript and after `txEnd` on a `-` one. A breakpoint there gets the site text `Promoter of GENE(s):X from tx start`, where `X` is the distance from the transcription start ([Promoters](<https://rhshah.github.io/iAnnotateSV/dev/concepts/sites-and-zones/index.md#promoters>)). The downstream flank, past a transcript's 3′ end, is never a promoter. `-d 0` turns promoters off. A negative or fractional value stops the run with a usage error. From 2017 to 1.5.0, `-d` had no effect (D17). |
| `-a` | Drops the profile's transcript list, so the run is in auto mode: `--profile msk-legacy -a` gives the output of the default run. With `-c`, `-a` is ignored, and the log has one warning. With `msk` or `legacy`, which have no list, it changes nothing ([Profiles](<https://rhshah.github.io/iAnnotateSV/dev/guides/profiles/index.md#the-a-flag>)). |
| `-c` | Switches auto mode off: the run uses the transcripts that the file lists. It replaces the profile's list. A breakpoint whose gene or id the file does not list, or whose listed transcript does not cover it, gets the overlapping transcript with the lowest [zone code](<https://rhshah.github.io/iAnnotateSV/dev/concepts/sites-and-zones/index.md#zones>) (exon 1, intron 2, 3′-UTR 3, 5′-UTR 4, promoter 5); the run logs a warning for a listed transcript that does not cover it. A listed gene whose only hit is a promoter is taken only when no candidate has an exon, intron or UTR hit ([A gene list](<https://rhshah.github.io/iAnnotateSV/dev/guides/transcripts/index.md#a-gene-list>)). A file with the columns `Gene` and `Transcripts` lists the transcript of each gene, as `data/canonicalInfo/canonical_transcripts_cv6.txt` does. A file with an `id` column (any case), a `gene` column and a `transcript` column lists one transcript per breakpoint; the SV file then needs the columns `id1` and `id2`. A trailing version (`.14`) is ignored on both sides (D7). With `-c`, as with a profile's list, both output files gain `kinase_domain1` and `kinase_domain2` ([Output](<https://rhshah.github.io/iAnnotateSV/dev/reference/output/index.md>)). [Transcripts](<https://rhshah.github.io/iAnnotateSV/dev/guides/transcripts/index.md>) shows both kinds of file. |
| `--rna` | A breakpoint in the coding region, on the edge of an exon that faces an intron, is a [junction](<https://rhshah.github.io/iAnnotateSV/dev/concepts/sites-and-zones/index.md#rna-junctions>): `Junction of GENE(s): after exon N` or `before exon N`. It takes the frame of that intron. The edge of a UTR exon keeps its UTR text, and the outer edges of the first and last exon are not junctions. Without `--rna`, such a breakpoint is in the exon. With `--rna`, the read strands also narrow the transcripts where genes on both strands cover a breakpoint in their bodies ([RNA fusions](<https://rhshah.github.io/iAnnotateSV/dev/concepts/strands/index.md#rna-fusions>)). Use `--rna` with the Ensembl table: `-r hg38 -rf "$pkg/data/references/ensembl_hg38.sv.table.txt.gz"`. [RNA fusions](<https://rhshah.github.io/iAnnotateSV/dev/guides/rna/index.md>) shows a run. |
| `--no-external` | Skips the repeat, DGV, COSMIC and kinase-domain annotations. The run writes `_functional.txt` and its log only. With a transcript list, the two kinase-domain columns are present and empty. [External annotations](<https://rhshah.github.io/iAnnotateSV/dev/guides/external/index.md#add-them-later>) adds them later. |
| `--profile` | `msk`, the default, `msk-legacy`, `legacy` or `default` (opt-in until 2.0.0); `none` is another name for `legacy`. The profile names the reference set, the transcript list and the MSK wording of the run, and a flag wins over it ([Profiles](<https://rhshah.github.io/iAnnotateSV/dev/guides/profiles/index.md>)). |
| `--oncokb-token` | The OncoKB API token. Without it, the run reads the environment variable `ONCOKB_TOKEN`. The run never logs the token. Without a token, the three OncoKB value columns are empty, the log has one warning, and the MSK wording reads the OncoKB list of January 2019 ([Give an OncoKB token](<https://rhshah.github.io/iAnnotateSV/dev/guides/msk-profile/index.md#give-an-oncokb-token>)). |
| `--oncokb-url` | The OncoKB endpoint. It must start with `https://`: any other URL stops the run before it writes anything, and the message quotes neither the URL nor the token. Each query sends only the two gene names, the SV type, whether the SV is a functional fusion, and the query's index in its request ([What a query sends](<https://rhshah.github.io/iAnnotateSV/dev/guides/msk-profile/index.md#what-a-query-sends>)). |
