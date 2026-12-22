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
                        Distance used to extend the promoter region
  -a, --autoSelect      Auto Select which transcript to be used[default]
  -c canonicalExons.txt, --canonicalTranscripts canonicalExons.txt
                        Location of canonical transcript list for each gene. Use only if you want
                        the output for specific transcripts for each gene. A file with an id
                        column lists one transcript per breakpoint instead (the SV file then needs
                        id1 and id2 columns).
  -u uniprot.txt, --uniprotFile uniprot.txt
                        Location of the UniProt protein-domain table, read for the kinase-domain
                        columns (with -c)
  -rr RepeatRegionFile.tsv, --repeatFile RepeatRegionFile.tsv
                        Location of the Repeat Region Bed File
  -dgv DGvFile.tsv, --dgvFile DGvFile.tsv
                        Location of the Database of Genomic Variants Bed File
  -cc CosmicConsensus.tsv, --cosmicConsensusFile CosmicConsensus.tsv
                        Location of the Cosmic Consensus TSV file
  -cct cosmic_fusion_counts.tsv, --cosmicCountsFile cosmic_fusion_counts.tsv
                        Location of the Cosmic Counts TSV file
  --rna                 RNA breakpoints: a breakpoint on an exon boundary is reported as a
                        junction (use with an Ensembl reference)
  --no-external         Skip the repeat, DGV, COSMIC and kinase-domain annotations; write only the
                        _functional.txt file
```

## AddExternalAnnotations.py

`AddExternalAnnotations.py` adds the repeat, DGV and COSMIC columns to a `_functional.txt` file. `iAnnotateSV.py` runs it after it writes `_functional.txt`, unless `--no-external` is given, and passes `--missing-ok`. It does not add the kinase-domain columns: `iAnnotateSV.py` adds those with `-c`.

```text
usage: AddExternalAnnotations.py [options]

Add External Annotation to the Structural Variants

options:
  -h, --help            show this help message and exit
  -r RepeatRegionFile.tsv, --repeatFile RepeatRegionFile.tsv
                        Location of the Repeat Region Bed File
  -d DGvFile.tsv, --dgvFile DGvFile.tsv
                        Location of the Database of Genomic Variants Bed File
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
| `-r`, `-rf` | `-r` names the build: `hg18`, `hg19` or `hg38`. Without `-rf`, the run reads the transcript table `data/references/BUILD.sv.table.txt` of the package. `-rf` names another transcript table, such as `"$pkg/data/references/ensembl_hg38.sv.table.txt.gz"`. The repeat, DGV and UniProt files still follow `-r`; the COSMIC files are the same for every build. Only hg19 has repeat, DGV and UniProt files: on hg18 and hg38 their columns are empty, and the run logs one warning per missing file (UniProt only with `-c`; no warnings with `--no-external`). [Builds](<https://rhshah.github.io/iAnnotateSV/stable/guides/builds/index.md>) says which files each build reads. |
| `-d` | Has no effect. The promoter extension in `helper.ExtendPromoterRegion` is switched off, so no breakpoint falls in a promoter ([Zones](<https://rhshah.github.io/iAnnotateSV/stable/concepts/sites-and-zones/index.md#zones>)). |
| `-c` | Switches auto mode off: the run uses the transcripts that the file lists. A breakpoint whose gene or id the file does not list, or whose listed transcript does not cover it, gets the overlapping transcript with the lowest [zone code](<https://rhshah.github.io/iAnnotateSV/stable/concepts/sites-and-zones/index.md#zones>) (exon 1, intron 2, 3′-UTR 3, 5′-UTR 4); the run logs a warning for a listed transcript that does not cover it. A file with the columns `Gene` and `Transcripts` lists the transcript of each gene, as `data/canonicalInfo/canonical_transcripts_cv6.txt` does. A file with an `id` column (any case), a `gene` column and a `transcript` column lists one transcript per breakpoint; the SV file then needs the columns `id1` and `id2`. A trailing version (`.14`) is ignored on both sides (D7). With `-c`, both output files gain `kinase_domain1` and `kinase_domain2` ([Output](<https://rhshah.github.io/iAnnotateSV/stable/reference/output/index.md>)). [Transcripts](<https://rhshah.github.io/iAnnotateSV/stable/guides/transcripts/index.md>) shows both kinds of file. |
| `--rna` | A breakpoint in the coding region, on the edge of an exon that faces an intron, is a [junction](<https://rhshah.github.io/iAnnotateSV/stable/concepts/sites-and-zones/index.md#rna-junctions>): `Junction of GENE(s): after exon N` or `before exon N`. It takes the frame of that intron. The edge of a UTR exon keeps its UTR text, and the outer edges of the first and last exon are not junctions. Without `--rna`, such a breakpoint is in the exon. Use `--rna` with the Ensembl table: `-r hg38 -rf "$pkg/data/references/ensembl_hg38.sv.table.txt.gz"`. [RNA fusions](<https://rhshah.github.io/iAnnotateSV/stable/guides/rna/index.md>) shows a run. |
| `--no-external` | Skips the repeat, DGV, COSMIC and kinase-domain annotations. The run writes `_functional.txt` and its log only. With `-c`, the two kinase-domain columns are present and empty. [External annotations](<https://rhshah.github.io/iAnnotateSV/stable/guides/external/index.md#add-them-later>) adds them later. |
