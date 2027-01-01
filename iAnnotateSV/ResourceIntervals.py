"""The repeat and DGV files, read into an IntervalIndex and the label of each row (R82), as text or as `.npz`.

A file's parser returns its values as written, as FromColumns takes them; the `.npz` form stores those values
(`WriteNpz`, `NpzColumns`). Everything done to them after that (the 'chr' prefix, the +1 on starts, the index and the
labels) is done here, once for both files.

Run as a file, it converts either file, KIND `repeat` or `dgv`, both ways:

    python iAnnotateSV/ResourceIntervals.py to-npz KIND IN OUT
    python iAnnotateSV/ResourceIntervals.py to-text KIND IN OUT
"""

import argparse
import logging
import os

import numpy as np
import pandas as pd

import helper as hp
from IntervalIndex import IntervalIndex, as_int64

logger = logging.getLogger(__name__)

# The arrays of the `.npz` form, besides each label field's `label{i}_codes` and `label{i}_names`.
NPZ_ARRAYS = ("format", "chrom_codes", "chrom_names", "start_gaps", "lengths")
NPZ_FORMAT = 1


def Coded(values):
    """`values`, one string per row, as (codes, names): row i holds names[codes[i]]."""
    column = pd.Categorical(values)
    return column.codes, column.categories.tolist()


class Labels:
    """Labels by row: label i joins row i's fields with '-'.

    Each field is kept as (codes, names), so a label costs a few bytes until a hit asks for its text.
    """

    def __init__(self, columns: list[tuple[np.ndarray, list[str]]]):
        """`columns`: the label fields, as (codes, names) pairs, in label order."""
        self._columns = columns

    def __getitem__(self, row: int) -> str:
        return '-'.join(names[codes[row]] for codes, names in self._columns)


def FromColumns(chroms, starts, ends, labels) -> tuple[IntervalIndex, Labels]:
    """The index and labels of an interval file from its values as written.

    `chroms` and each of `labels` are (codes, names) pairs; chromosome names lose 'chr'. `starts`, 0-based in the file,
    as in UCSC's tables, get 1 added, so every interval is 1-based closed, like the input positions (D20, D21); ends are
    the file's values. A start or end outside int64's range, or a start of int64's maximum, which the +1 would wrap,
    raises ValueError (`as_int64`'s message).
    """
    codes, names = chroms
    starts = as_int64(starts)
    as_int64([int(starts.max(initial=0)) + 1])  # as a Python int, so a start the +1 would wrap is refused (W-017)
    index = IntervalIndex(pd.Categorical.from_codes(codes, names).map(hp.StripChr), starts + 1, ends)
    return index, Labels(labels)


def Read(path: str, read_text, name: str) -> tuple[IntervalIndex, Labels]:
    """The index and labels of the interval file at `path`; a missing file gives an empty index.

    A path ending in `.npz` is read by NpzColumns; any other path is text, which `read_text(path)` parses into
    FromColumns' arguments. A number FromColumns refuses stops the run with a message giving `name` and `path`.
    """
    if not os.path.isfile(path):
        return IntervalIndex([], [], []), Labels([])
    columns = NpzColumns(path) if path.endswith(".npz") else read_text(path)
    try:
        return FromColumns(*columns)
    except ValueError as error:
        raise SystemExit("iAnnotateSV: %s has %s: %s" % (name, error, path))


def BridgeRepeatPath(path: str | None) -> str | None:
    """Until 2.0.0 (R8): a path named hg19_repeatRegion.tsv that does not exist, with hg19_repeatRegion.npz beside it,
    becomes that .npz, with one warning naming it; any other path comes back as given."""
    if not path or os.path.basename(path) != "hg19_repeatRegion.tsv" or os.path.exists(path):
        return path
    npz = path.removesuffix(".tsv") + ".npz"
    if not os.path.isfile(npz):
        return path
    logger.warning("iAnnotateSV: repeat file %s does not exist; reading %s in its place (until 2.0.0)", path, npz)
    return npz


def _smallest(values: np.ndarray) -> np.ndarray:
    """Integer `values` in the smallest integer type that holds them all."""
    low, high = values.min(initial=0), values.max(initial=0)
    for dtype in (np.uint8, np.int8, np.uint16, np.int16, np.uint32, np.int32):
        if np.iinfo(dtype).min <= low and high <= np.iinfo(dtype).max:
            return values.astype(dtype)
    return values


def WriteNpz(path, chroms, starts, ends, labels, compress=True) -> None:
    """FromColumns' inputs in file row order: `chrom_codes`/`chrom_names`; `start_gaps` (the first start, then each
    start minus the one before, signed) and `lengths` (end - start); per label field `label{i}_codes`/`label{i}_names`;
    names as numpy unicode arrays; `format` = 1. The gaps, the lengths and every codes array are each stored in the
    smallest integer type that holds it.
    np.savez_compressed (np.savez when `compress` is False).
    """
    starts = as_int64(starts)
    arrays = dict(format=NPZ_FORMAT, start_gaps=_smallest(np.diff(starts, prepend=0)),
                  lengths=_smallest(as_int64(ends) - starts))
    for column, (codes, names) in [("chrom", chroms), *(("label%d" % i, label) for i, label in enumerate(labels))]:
        arrays[column + "_codes"] = _smallest(np.asarray(codes))
        arrays[column + "_names"] = np.asarray(names, dtype=str)
    save = np.savez_compressed if compress else np.savez
    with open(path, "wb") as handle:  # given a name, numpy would add '.npz' to one without it
        save(handle, **arrays)


def NpzColumns(path) -> tuple:
    """The values WriteNpz stored, as FromColumns takes them. One check: a file that np.load(allow_pickle=False)
    cannot read, whose arrays are not exactly WriteNpz's, or whose `format` is not 1 stops the run with a message
    naming the file.
    """
    try:
        with np.load(path, allow_pickle=False) as stored:
            arrays = dict(stored)
        labels = ["label%d" % i for i in range((len(arrays) - len(NPZ_ARRAYS)) // 2)]
        expected = {*NPZ_ARRAYS, *(label + suffix for label in labels for suffix in ("_codes", "_names"))}
        if set(arrays) != expected or not np.array_equal(arrays["format"], NPZ_FORMAT):
            raise ValueError("its arrays or its format number are not those of format %d" % NPZ_FORMAT)
    except Exception as error:  # a damaged file raises errors of many types from numpy, zipfile and zlib
        raise SystemExit("iAnnotateSV: interval file could not be read as .npz (%s): %s" % (error, path))
    chroms, *columns = [(arrays[column + "_codes"], arrays[column + "_names"].tolist())
                        for column in ["chrom", *labels]]
    starts = np.cumsum(arrays["start_gaps"], dtype=np.int64)
    return chroms, starts, starts + arrays["lengths"].astype(np.int64), columns


def main() -> None:
    """The converter: `to-npz KIND IN OUT` and `to-text KIND IN OUT`.

    `to-text` writes the values stored, tab-separated, one line per row: with no header line for `repeat` (R81), and for
    `dgv` under the header of the slim form (`scripts/slim_dgv.py`).
    """
    import AnnotateForDGv as afd  # here, as both readers import this module
    import AnnotateForRepeatRegion as afr
    kinds = {"repeat": (afr.RepeatColumns, None), "dgv": (afd.DgvColumns, ("chrom",) + afd.DGV_COLUMNS)}
    parser = argparse.ArgumentParser(description="Convert a repeat or DGV file between text and .npz.")
    commands = parser.add_subparsers(dest="command", required=True)
    for command in ("to-npz", "to-text"):
        subparser = commands.add_parser(command)
        subparser.add_argument("kind", metavar="KIND", choices=kinds, help="repeat or dgv")
        subparser.add_argument("source", metavar="IN")
        subparser.add_argument("target", metavar="OUT")
    args = parser.parse_args()
    read_text, header = kinds[args.kind]
    if args.command == "to-npz":
        WriteNpz(args.target, *read_text(args.source))
        return
    chroms, starts, ends, labels = NpzColumns(args.source)
    columns = [[names[code] for code in codes.tolist()] for codes, names in (chroms, *labels)]
    columns[1:1] = [starts.tolist(), ends.tolist()]
    with open(args.target, "w", newline="") as handle:
        if header:
            handle.write("\t".join(header) + "\n")
        handle.writelines("\t".join(map(str, row)) + "\n" for row in zip(*columns))


if __name__ == "__main__":
    main()
