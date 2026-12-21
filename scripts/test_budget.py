"""Check the test budget (`.agents/rules/testing.md`); exit 1 when a cap is exceeded.

    python scripts/test_budget.py [--junit FILE] [--report-only]

Without --junit the fast-suite time is "not measured" and does not fail. --report-only prints
the numbers and always exits 0.
"""
import argparse
import ast
import re
import subprocess
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
MAX_SECONDS = 60
MAX_TEST_FUNCTIONS = 40
BANNED_NAME = re.compile(r"(?i)(v\d|task|round|review|plan)")
# Baseline 2026-12-20: 72 after Task 3b, lowered to 61 after Task 5 (decision record 2026-12-20-code-hygiene.md),
# then to 32 when plotting (VisualizeSV.py) was removed in 1.5.0.
# Lowering is free; raising needs a dated record in .agents/memory/decisions/.
MAX_DUPLICATE_LINES = 32
SYMILAR_ARGS = ["-d", "4", "--ignore-comments", "--ignore-docstrings", "--ignore-imports", "--ignore-signatures"]


def python_files(folder):
    return sorted((ROOT / folder).rglob("*.py"))


def count_lines(files):
    """Non-blank lines in the files."""
    return sum(1 for f in files for line in f.read_text().splitlines() if line.strip())


def count_test_functions(files):
    """Module-level and class-level `def test_*`."""
    total = 0
    for f in files:
        tree = ast.parse(f.read_text())
        bodies = [tree.body] + [n.body for n in tree.body if isinstance(n, ast.ClassDef)]
        total += sum(
            isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef)) and n.name.startswith("test_")
            for body in bodies
            for n in body
        )
    return total


def suite_seconds(junit):
    """Seconds of the fast suite: the `time` attribute of the junit file (None without a file)."""
    if junit is None:
        return None
    root = ET.parse(junit).getroot()
    suites = [root] if root.tag == "testsuite" else root.iter("testsuite")
    return sum(float(s.get("time", 0)) for s in suites)


def duplicated_lines(files):
    """`duplicates=` of symilar's TOTAL line. Runs pylint's own entry point with this interpreter,
    so it works the same locally, under `poetry run` and in CI, with no PATH lookup."""
    cmd = [sys.executable, "-c", "from pylint import run_symilar; run_symilar()", *SYMILAR_ARGS, *map(str, files)]
    out = subprocess.run(cmd, capture_output=True, text=True, check=True).stdout
    match = re.search(r"^TOTAL lines=\d+ duplicates=(\d+)", out, re.M)
    if match is None:
        sys.exit("symilar printed no TOTAL line; its output was:\n" + out)
    return int(match.group(1))


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--junit", help="junit XML of the fast suite, for its run time")
    parser.add_argument("--report-only", action="store_true", help="print the numbers; always exit 0")
    args = parser.parse_args()

    test_files = python_files("tests")
    source_files = python_files("iAnnotateSV")
    seconds = suite_seconds(args.junit)
    test_lines = count_lines(test_files)
    source_lines = count_lines(source_files)
    functions = count_test_functions(test_files)
    banned = [f.name for f in test_files if BANNED_NAME.search(f.name)]
    duplicates = duplicated_lines(source_files)

    results = [
        ("fast suite seconds", "not measured" if seconds is None else f"{seconds:.1f}", f"<= {MAX_SECONDS}",
         seconds is None or seconds <= MAX_SECONDS,
         "mark slow tests `full` or shrink the cases"),
        ("test lines (non-blank)", test_lines, f"<= {source_lines} (source lines)", test_lines <= source_lines,
         "delete tests a table row or golden already covers"),
        ("test functions", functions, f"<= {MAX_TEST_FUNCTIONS}", functions <= MAX_TEST_FUNCTIONS,
         "add a row to a case table instead of a function"),
        ("duplicated source lines", duplicates, f"<= {MAX_DUPLICATE_LINES}", duplicates <= MAX_DUPLICATE_LINES,
         "remove the new duplicate; raising the cap needs a decision record"),
        ("banned test file names", ", ".join(banned) or "none", "none", not banned,
         "rename the file by module or behaviour, not by version, task, round, review or plan"),
    ]
    failed = False
    for name, value, cap, ok, advice in results:
        print(f"{'ok  ' if ok else 'FAIL'} {name}: {value} (cap {cap})")
        if not ok:
            failed = True
            print(f"     fix: {advice}")
    return 1 if failed and not args.report_only else 0


if __name__ == "__main__":
    sys.exit(main())
