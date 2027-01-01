#!/usr/bin/env bash
# Regenerate the eight golden files from the full LFS data. Run from the repo root.
# Goldens change only through this script (AGENTS.md, invariant "Goldens").
set -euo pipefail

cd "$(dirname "$0")/.."
golden=tests/fixtures/golden
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT

# The goldens come from the package data, never from the slices, and never from a live OncoKB call: without a token
# the OncoKB columns are empty and the MSK wording reads the bundled fallback list.
unset IANNOTATESV_DATA_DIR ONCOKB_TOKEN

python iAnnotateSV/iAnnotateSV.py -r hg19 -i iAnnotateSV/data/test/testData.txt \
    -c iAnnotateSV/data/canonicalInfo/canonical_transcripts_cv6.txt -ofp cv6 -o "$out"
python iAnnotateSV/iAnnotateSV.py -r hg19 -i iAnnotateSV/data/test/bigTestData.txt \
    -ofp auto -o "$out"
python iAnnotateSV/iAnnotateSV.py -r hg19 -i iAnnotateSV/data/test/bigTestData.txt \
    --profile legacy -ofp legacy -o "$out"
python iAnnotateSV/iAnnotateSV.py -r hg19 -i iAnnotateSV/data/test/bigTestData.txt \
    --profile default -ofp default -o "$out"

mkdir -p "$golden"
cp "$out/cv6_functional.txt" "$golden/hg19_cv6_functional.tsv"
cp "$out/cv6_Annotated.txt" "$golden/hg19_cv6_annotated.tsv"
cp "$out/auto_functional.txt" "$golden/hg19_auto_functional.tsv"
cp "$out/auto_Annotated.txt" "$golden/hg19_auto_annotated.tsv"
cp "$out/legacy_functional.txt" "$golden/hg19_legacy_functional.tsv"
cp "$out/legacy_Annotated.txt" "$golden/hg19_legacy_annotated.tsv"
cp "$out/default_functional.txt" "$golden/hg19_default_functional.tsv"
cp "$out/default_Annotated.txt" "$golden/hg19_default_annotated.tsv"
