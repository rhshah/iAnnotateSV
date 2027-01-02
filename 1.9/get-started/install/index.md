# Install

Install iAnnotateSV with pip, as a Docker image or from a clone of the repository, then check that the command line runs.

## Get the package

```bash
pip install iAnnotateSV
```

- The package needs Python 3.11 or newer. `pyproject.toml` sets no upper bound, but the pinned numpy 2.4.6 has wheels for Python 3.14 at most (pandas 3.1.2 has them up to 3.15). CI tests Python 3.11, 3.12, 3.13 and 3.14.
- The wheel holds the data folder, `iAnnotateSV/data/`: the transcript tables, the repeat, DGV, COSMIC and UniProt files, the cytobands, the profiles and the reference sets ([Reference sets](<https://rhshah.github.io/iAnnotateSV/1.9/reference/reference-sets/index.md>)), the transcript lists and the test SVs. A run downloads no data. Its only network call is the OncoKB lookup, and only with a token ([MSK profile and OncoKB](<https://rhshah.github.io/iAnnotateSV/1.9/guides/msk-profile/index.md#give-an-oncokb-token>)).
- The wheel holds sv\_annotator's licence as `iAnnotateSV/licenses/sv_annotator-LICENSE.txt`.
- The release workflow checks that the wheel is at most 90,000,000 bytes.

```bash
docker pull ghcr.io/rhshah/iannotatesv:latest
```

- `latest` is the last release. Each release is also tagged with its version: `ghcr.io/rhshah/iannotatesv:X.Y.Z`.
- The image installs the wheel of the release, so it holds the same data folder.
- The image is built for `linux/amd64`, on Python 3.12.

```bash
GIT_LFS_SKIP_SMUDGE=1 git clone https://github.com/rhshah/iAnnotateSV.git  # (1)!
cd iAnnotateSV
pip install poetry && poetry install  # (2)!
git lfs pull --include "iAnnotateSV/data/references/hg19.sv.table.txt,iAnnotateSV/data/repeat_region/*,iAnnotateSV/data/database_of_genomic_variants/*,iAnnotateSV/data/UcscUniprotdomainInfo/*,iAnnotateSV/data/reference_sets/refseq-2026-12/hg19.sv.table.txt.gz"  # (3)!
```

1. The large data files are in Git LFS. `GIT_LFS_SKIP_SMUDGE=1` keeps the clone from downloading them: each one stays a small pointer file.
2. Installs the package, its dependencies and the development tools in a Poetry environment.
3. Downloads the five hg19 files: the transcript table, the repeat, DGV and UniProt files, and the table that `--profile default` reads. [Builds](<https://rhshah.github.io/iAnnotateSV/1.9/guides/builds/index.md>) lists the files of each build. Never run a full `git lfs pull`: every download of the data counts against the repository's free LFS bandwidth, 10 GiB a month, and a full pull fetches every build's files.

> [!WARNING]
>
> A file that is still a pointer starts with `version https://git-lfs.github.com/spec/v1`. A run stops when a data file of its build, or a file given on the command line, is a pointer. The error names the file and the `git lfs pull --include` command that fetches it (D12).

## Call the command line

The command line is the script `iAnnotateSV.py` in the installed package. Find the package folder with Python, then run the script:

```bash
pkg=$(python -c "import os, iAnnotateSV; print(os.path.dirname(iAnnotateSV.__file__))")  # (1)!
python "$pkg/iAnnotateSV.py" -h  # (2)!
```

1. The folder of the installed package. Its `data/` folder holds the data files and the test SVs.
2. Prints every option. [Command line](<https://rhshah.github.io/iAnnotateSV/1.9/reference/cli/index.md>) lists them, with notes.

```bash
docker run --rm ghcr.io/rhshah/iannotatesv:latest sh -c \
  'pkg=$(python -c "import os,iAnnotateSV;print(os.path.dirname(iAnnotateSV.__file__))") &&
   python "$pkg/iAnnotateSV.py" -h'
```

The release workflow calls the image the same way in its smoke test. [First run](<https://rhshah.github.io/iAnnotateSV/1.9/get-started/first-run/index.md>) mounts a folder for the output.

```bash
pkg=$(poetry run python -c "import os, iAnnotateSV; print(os.path.dirname(iAnnotateSV.__file__))")
poetry run python "$pkg/iAnnotateSV.py" -h
```

In a clone, `$pkg` is the folder `iAnnotateSV/` of the clone. Start each `python` command with `poetry run`.

> [!WARNING]
>
> The `igv` command that the package installs does not work (D11). Call the script as above ([Command line](<https://rhshah.github.io/iAnnotateSV/1.9/reference/cli/index.md#call-the-cli>)).

Next: [First run](<https://rhshah.github.io/iAnnotateSV/1.9/get-started/first-run/index.md>).
