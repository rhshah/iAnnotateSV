# iAnnotateSV

iAnnotateSV annotates structural variants (SVs) with genes, transcripts, sites, fusions and frame. Each run also
writes the SV type, c. positions, cytobands and OncoKB status, and by default the MSK profile's report wording.

[![PyPI](https://img.shields.io/pypi/v/iAnnotateSV.svg)](https://pypi.org/project/iAnnotateSV/)
[![CI](https://github.com/rhshah/iAnnotateSV/actions/workflows/ci.yml/badge.svg)](https://github.com/rhshah/iAnnotateSV/actions/workflows/ci.yml)
[![Docs](https://github.com/rhshah/iAnnotateSV/actions/workflows/docs.yml/badge.svg)](https://rhshah.github.io/iAnnotateSV/)

## Install

```bash
pip install iAnnotateSV                              # Python 3.10, 3.11 or 3.12; the wheel holds the data
docker pull ghcr.io/rhshah/iannotatesv:latest        # or a version tag
```

To run iAnnotateSV, install it with pip or pull the image: both carry the reference data. Clone the repository only to
work on the code. Its data files are in Git LFS, and every download of them counts against the repository's free LFS
bandwidth (10 GiB a month); a plain clone with Git LFS installed downloads all of them, about 236 MB. Clone with
`GIT_LFS_SKIP_SMUDGE=1` and fetch only the files you need, as
[Install](https://rhshah.github.io/iAnnotateSV/stable/get-started/install/) shows.

## Run

```bash
pkg=$(python -c "import os, iAnnotateSV; print(os.path.dirname(iAnnotateSV.__file__))")
mkdir -p out
python "$pkg/iAnnotateSV.py" -r hg19 -i "$pkg/data/test/testData.txt" \
    -c "$pkg/data/canonicalInfo/canonical_transcripts_cv6.txt" -ofp cv6 -o out
```

The run writes `out/cv6_functional.txt` and `out/cv6_Annotated.txt`, `.xlsx` and `.json`.

## Documentation

Guides, the column reference and how it works: [rhshah.github.io/iAnnotateSV](https://rhshah.github.io/iAnnotateSV/).

## Citation and licence

To cite iAnnotateSV, see [About](https://rhshah.github.io/iAnnotateSV/stable/about/). iAnnotateSV is under the
[Apache License 2.0](https://github.com/rhshah/iAnnotateSV/blob/develop/LICENSE.txt). The MSK profile's wording rules
and data come from [sv_annotator](https://github.com/andurill/sv_annotator) (commit `de479f1`), under the
[MIT License](https://github.com/rhshah/iAnnotateSV/blob/develop/licenses/sv_annotator-LICENSE.txt).
