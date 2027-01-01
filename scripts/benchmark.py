"""Time one checkout's annotation of an SV file, and compare the outputs of two checkouts.

    python scripts/benchmark.py run --code DIR --input FILE --outdir DIR [--canonical FILE] [--label TEXT]
    python scripts/benchmark.py compare OLD_DIR NEW_DIR --prefix P

`run` runs DIR/iAnnotateSV/iAnnotateSV.py (hg19) with this checkout's data (DIR's own copy of a file this checkout
lacks), without an OncoKB token, and prints one line (tab-separated): label, SVs, mode (`auto`, or `cv6` with
--canonical), seconds, peak MB (MiB). The output prefix is the input file's name without its suffix; the run's console
output goes to OUTDIR/PREFIX_console.txt.
`compare` prints `same` or `differs` for each output file of prefix P and exits 1 when any differs.
"""
import argparse
import os
import resource
import subprocess
import sys
import time
from pathlib import Path

import pandas as pd

DATA = Path(__file__).resolve().parent.parent / "iAnnotateSV" / "data"
BYTE_FILES = ("_functional.txt", "_Annotated.txt", "_Annotated.json")
WORKBOOK = "_Annotated.xlsx"


def clear_outputs(outdir, prefix):
    """Remove an earlier run's output files of this prefix, so `compare` never reads a stale copy."""
    for suffix in (*BYTE_FILES, WORKBOOK):
        (outdir / (prefix + suffix)).unlink(missing_ok=True)


def run(args):
    source = Path(args.input).resolve()
    outdir = Path(args.outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    clear_outputs(outdir, source.stem)
    code = Path(args.code).resolve()
    command = [sys.executable, str(code / "iAnnotateSV" / "iAnnotateSV.py"), "-r", "hg19", "-i", str(source),
               "-ofp", source.stem, "-o", str(outdir)]
    if args.canonical:
        command += ["-c", str(Path(args.canonical).resolve())]
    env = dict(os.environ, IANNOTATESV_DATA_DIR=str(DATA))
    env.pop("ONCOKB_TOKEN", None)  # no network call in a timed run
    console = outdir / (source.stem + "_console.txt")
    with open(console, "wb") as log:
        start = time.perf_counter()
        status = subprocess.run(command, env=env, stdout=log, stderr=subprocess.STDOUT).returncode
        seconds = time.perf_counter() - start
    if status:
        sys.exit("benchmark: the run exited %d; see %s" % (status, console))
    # the largest child so far, and this process has one child; bytes on macOS, KiB on Linux
    peak = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    megabytes = peak / (1024 * 1024 if sys.platform == "darwin" else 1024)
    with open(source) as fin:
        svs = sum(1 for _ in fin) - 1
    print("%s\t%d\t%s\t%.2f\t%.0f" % (args.label or code.name, svs, "cv6" if args.canonical else "auto", seconds,
                                      megabytes))
    return 0


def same_bytes(old, new):
    return old.read_bytes() == new.read_bytes()


def same_cells(old, new):
    old_sheets, new_sheets = (pd.read_excel(path, sheet_name=None, dtype=str, keep_default_na=False)
                              for path in (old, new))
    return list(old_sheets) == list(new_sheets) and all(old_sheets[name].equals(new_sheets[name])
                                                        for name in old_sheets)


def compare(args):
    status = 0
    for suffix in (*BYTE_FILES, WORKBOOK):
        name = args.prefix + suffix
        old, new = Path(args.old_dir) / name, Path(args.new_dir) / name
        check = same_cells if suffix == WORKBOOK else same_bytes
        same = old.is_file() and new.is_file() and check(old, new)
        print("%s\t%s" % ("same" if same else "differs", name))
        status |= not same
    return int(status)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    commands = parser.add_subparsers(required=True)
    timed = commands.add_parser("run", help="time one annotation run")
    timed.add_argument("--code", required=True, help="checkout whose iAnnotateSV/ is run")
    timed.add_argument("--input", required=True)
    timed.add_argument("--outdir", required=True)
    timed.add_argument("--canonical")
    timed.add_argument("--label")
    timed.set_defaults(action=run)
    compared = commands.add_parser("compare", help="compare two runs' output files")
    compared.add_argument("old_dir")
    compared.add_argument("new_dir")
    compared.add_argument("--prefix", required=True)
    compared.set_defaults(action=compare)
    args = parser.parse_args(argv)
    return args.action(args)


if __name__ == "__main__":
    sys.exit(main())
