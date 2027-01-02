#!/usr/bin/env bash
# Fill the Git LFS files of a checkout made without LFS (actions/checkout with lfs: false) while spending as
# little LFS bandwidth as possible. GitHub Free includes 10 GiB a month for the whole account, and CI checkouts with
# lfs: true used 9 GB of it in December 2026.
#
# Each LFS file is taken from the release image pinned in .github/data-image.txt. The image is a public GHCR
# package, so pulling it is free, and it carries the data inside the installed package. A file the image lacks, or
# holds with other bytes (the data changed after that release), comes from Git LFS, and only that file. The image
# only carries the bytes; the LFS pointers in git decide what is correct: a file is used only when its sha256
# equals its pointer's oid, and the caller then runs `scripts/check_data.py tree` on the whole tree.
#
# Usage, from the repo root: bash scripts/data_from_image.sh   (needs docker, git-lfs and sha256sum)
set -euo pipefail

pin=$(grep -v '^#' .github/data-image.txt | tr -d '[:space:]')
image="ghcr.io/rhshah/iannotatesv@${pin}"

git lfs install --local >/dev/null

if ! docker pull -q "$image" >/dev/null; then
  echo "::error::Could not pull $image. Check the digest in .github/data-image.txt." >&2
  exit 1
fi

# The Dockerfile's final stage pip-installs the wheel into python:<version>-slim, whose PYTHON_VERSION (3.12.16 in
# the 1.9.0 image) names the site-packages folder. Reading it from the pinned image keeps the path right when a
# later release moves to another Python.
py=$(docker image inspect --format '{{range .Config.Env}}{{println .}}{{end}}' "$image" |
  sed -n 's/^PYTHON_VERSION=\([0-9]*\.[0-9]*\).*/\1/p')
site=/usr/local/lib/python${py}/site-packages
cid=$(docker create "$image")
tmp=$(mktemp)
trap 'docker rm -f "$cid" >/dev/null 2>&1 || true; rm -f "$tmp"' EXIT

# A missing package means a wrong pin or a moved Python, not changed data: stop rather than download everything.
if ! docker cp "$cid:$site/iAnnotateSV/__init__.py" "$tmp" 2>/dev/null; then
  echo "::error::$image has no iAnnotateSV package under $site. Check the pin and the Dockerfile's Python." >&2
  exit 1
fi

from_image=()
from_lfs=""
while read -r oid _ path; do
  if docker cp "$cid:$site/$path" "$tmp" 2>/dev/null && [ "$(sha256sum <"$tmp" | cut -d' ' -f1)" = "$oid" ]; then
    cp "$tmp" "$path"
    from_image+=("$path")
  else
    from_lfs="${from_lfs:+$from_lfs,}$path"
  fi
done < <(git lfs ls-files -l)

# The index still holds the pointers' sizes, so git status would call the filled files modified. Staging them
# stores the same blobs (the clean filter turns each file back into its pointer) and leaves the tree clean.
if [ ${#from_image[@]} -gt 0 ]; then
  git add -- "${from_image[@]}"
fi
if [ -n "$from_lfs" ]; then
  echo "::notice::Not in the pinned image, so taken from Git LFS: $from_lfs"
  git lfs pull --include="$from_lfs"
fi
echo "LFS files from the image: ${#from_image[@]}. From Git LFS: ${from_lfs:-none}."
