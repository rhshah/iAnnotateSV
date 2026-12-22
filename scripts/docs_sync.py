"""Keep the generated parts of the reference pages equal to the code and the goldens.

    python scripts/docs_sync.py --write     rewrite every generated block
    python scripts/docs_sync.py --check     exit 1 when a block is stale or missing, or a column table differs

A block sits between `<!-- docs_sync:begin NAME -->` and `<!-- docs_sync:end NAME -->`.
- `iAnnotateSV` and `AddExternalAnnotations` (docs/reference/cli.md) hold the module's `-h` output in a text fence.
- An `example-*` block holds a Markdown table of the first three rows of a golden, or of the rows its page entry
  names, as is. The reference pages use the first rows; the home page, the first-run page and the concept pages
  (docs/concepts) name rows that show a case.
- `budget` (docs/development/testing.md) holds a Markdown table of the caps in scripts/test_budget.py.
- `functional` and `annotated` (docs/reference/output.md) are column tables written by hand. --check compares their
  columns, in order, with the golden headers; --write does not touch them.
Run it in the package venv with Python 3.10, as CI does: argparse help text differs between Python versions.
"""
import argparse
import contextlib
import csv
import importlib.util
import io
import itertools
import os
import platform
import sys
from pathlib import Path

import test_budget as budget

ROOT = Path(__file__).resolve().parent.parent
PACKAGE = ROOT / "iAnnotateSV"
GOLDEN = ROOT / "tests" / "fixtures" / "golden"
DOCS = ROOT / "docs"
REFERENCE = DOCS / "reference"
CONCEPTS = DOCS / "concepts"
EXAMPLE = "example-"
EXAMPLE_ROWS = 3
TABLES = (EXAMPLE, "budget")  # blocks that hold a Markdown table; the others hold -h output in a text fence
CLI_MODULES = ["iAnnotateSV", "AddExternalAnnotations"]
INPUT_COLUMNS = ["chr1", "pos1", "str1", "chr2", "pos2", "str2"]
FUNCTIONAL_EXAMPLE = ["gene1", "site1", "gene2", "site2", "fusion"]
EXTERNAL_EXAMPLE = ["repName-repClass-repFamily:-site1", "repName-repClass-repFamily:-site2", "CC_Chr_Band",
                    "CC_Mutation_Type", "DGv_Name-DGv_VarType-site1"]


def cli_help(module: str) -> str:
    """The `-h` output of iAnnotateSV/<module>.py, loaded by path with its folder on sys.path (flat imports)."""
    if str(PACKAGE) not in sys.path:
        sys.path.insert(0, str(PACKAGE))
    spec = importlib.util.spec_from_file_location(f"docs_sync_{module}", PACKAGE / f"{module}.py")
    loaded = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(loaded)
    os.environ["COLUMNS"] = "100"
    sys.argv[0] = f"{module}.py"
    printed = io.StringIO()
    with contextlib.redirect_stdout(printed):
        try:
            loaded.main("-h")
        except SystemExit:
            pass
    return printed.getvalue().rstrip("\n")


def _span(text, name):
    """Start and end of the text between the two markers of block `name`."""
    begin, end = f"<!-- docs_sync:begin {name} -->", f"<!-- docs_sync:end {name} -->"
    start = text.find(begin)
    stop = text.find(end, start) if start >= 0 else -1
    if stop < 0:
        raise ValueError(f"no docs_sync block: {name}")
    return start + len(begin), stop


def replace_block(text: str, name: str, body: str) -> str:
    """Put `body` between the markers of block `name`: in a text fence, or as is for a table block."""
    start, stop = _span(text, name)
    inner = body if name.startswith(TABLES) else f"```text\n{body}\n```"
    return f"{text[:start]}\n{inner}\n{text[stop:]}"


def block_problems(page: str, text: str, blocks: dict[str, str]) -> list[str]:
    """One line per block of `blocks` ({name: body}) that is missing from `text` or differs from its body."""
    problems = []
    for name, body in blocks.items():
        try:
            fresh = replace_block(text, name, body) == text
        except ValueError:
            problems.append(f"{page}: block {name} is missing")
            continue
        if fresh:
            continue
        if name.startswith(TABLES):
            source = "the golden rows" if name.startswith(EXAMPLE) else "the caps in scripts/test_budget.py"
            advice = f"it differs from {source}; run `python scripts/docs_sync.py --write`"
        else:
            advice = (f"it differs from the -h output on Python {platform.python_version()}; regenerate it with "
                      "`python scripts/docs_sync.py --write` on Python 3.10, the version CI checks with")
        problems.append(f"{page}: block {name} is stale: {advice}")
    return problems


def table_rows(text: str, name: str) -> list[tuple[str, str]]:
    """The (column, with) pairs of the Markdown table in block `name`, without its header, separator and backticks."""
    start, stop = _span(text, name)
    rows = []
    for line in text[start:stop].splitlines():
        if line.startswith("|"):
            cells = [cell.strip().replace("`", "") for cell in line.strip("| ").split("|")]
            rows.append((cells[0], cells[1]))
    return rows[2:]


def _order_problems(label, page_columns, golden_columns):
    """Missing and extra columns; when there are none, the first position where the order differs."""
    problems = [f"{label}: missing column {c}" for c in golden_columns if c not in page_columns]
    problems += [f"{label}: extra column {c}" for c in page_columns if c not in golden_columns]
    if not problems:
        pairs = itertools.zip_longest(page_columns, golden_columns, fillvalue="nothing")
        for position, (have, want) in enumerate(pairs, 1):
            if have != want:
                problems.append(f"{label}: column {position} is {have} on the page and {want} in the golden header")
                break
    return problems


def column_problems(rows: list[tuple[str, str]], with_c: list[str], without_c: list[str]) -> list[str]:
    """Compare every row's column with `with_c`, and the `always` rows with `without_c`; [] when both match."""
    always = [column for column, used in rows if used == "always"]
    return (_order_problems("with -c", [column for column, _ in rows], with_c)
            + _order_problems("without -c", always, without_c))


def _golden(name, count=0):
    """Header and the first `count` rows of a golden; csv reads its quoted cells."""
    with open(GOLDEN / name, newline="") as fin:
        reader = csv.reader(fin, delimiter="\t")
        return next(reader), list(itertools.islice(reader, count))


def example_table(name: str, columns: list[str], numbers: list[int] | None = None) -> str:
    """A Markdown table of `columns` in golden `name`: its first EXAMPLE_ROWS rows, or the rows `numbers` in that
    order (1 is the first row under the header)."""
    header, rows = _golden(name, max(numbers) if numbers else EXAMPLE_ROWS)
    if numbers:
        rows = [rows[number - 1] for number in numbers]
    picks = [header.index(column) for column in columns]
    lines = ["| " + " | ".join(f"`{column}`" for column in columns) + " |", "|" + "---|" * len(columns)]
    lines += ["| " + " | ".join(_cell(row[i]) for i in picks) + " |" for row in rows]
    return "\n".join(lines)


def _cell(value: str) -> str:
    """A golden value as a table cell. Escaped braces keep attr_list from reading `{EWSR1:ERG}` as attributes."""
    return value.strip().replace("|", "\\|").replace("{", "\\{").replace("}", "\\}")


def budget_table() -> str:
    """A Markdown table of the test budget, with the caps that scripts/test_budget.py enforces."""
    rows = [("Time of the fast suite", f"at most {budget.MAX_SECONDS} s"),
            ("Non-blank lines in `tests/**/*.py`", "at most the non-blank lines in `iAnnotateSV/**/*.py`"),
            ("Test functions", f"at most {budget.MAX_TEST_FUNCTIONS}"),
            ("Duplicated lines in `iAnnotateSV/**/*.py`", f"at most {budget.MAX_DUPLICATE_LINES}"),
            (f"Test file names that match `{budget.BANNED_NAME.pattern}`", "none")]
    lines = ["| Measure | Cap |", "|---|---|"]
    return "\n".join(lines + [f"| {_cell(measure)} | {cap} |" for measure, cap in rows])


def generated_blocks():
    """{page path: {block name: body}} for every block that --write writes."""
    functional, cv6 = "hg19_auto_functional.tsv", "hg19_cv6_functional.tsv"
    pair = ["str1", "site1", "str2", "site2", "fusion"]
    picked, picked1 = ["transcript1", "site1", "transcript2", "site2", "fusion"], ["gene1", "transcript1", "site1"]
    return {
        # Row 41 is a fusion of two genes, row 43 a deletion of one exon.
        DOCS / "index.md": {"example-home": example_table(functional, FUNCTIONAL_EXAMPLE, [41, 43])},
        # Row 30 of the cv6 golden is the EWSR1 to ERG fusion of the first run (data/test/testData.txt with -c cv6).
        DOCS / "get-started" / "first-run.md": {
            "example-first-run": example_table(
                cv6, ["gene1", "transcript1", "site1", "gene2", "transcript2", "site2", "fusion"], [30]),
            "example-first-run-external": example_table(
                "hg19_cv6_annotated.tsv", ["gene1", "gene2", "Cosmic_Fusion_Counts"], [30])},
        DOCS / "development" / "testing.md": {"budget": budget_table()},
        REFERENCE / "cli.md": {module: cli_help(module) for module in CLI_MODULES},
        REFERENCE / "input.md": {"example-input": example_table(functional, INPUT_COLUMNS)},
        REFERENCE / "output.md": {"example-functional": example_table(functional, FUNCTIONAL_EXAMPLE),
                                  "example-annotated": example_table("hg19_auto_annotated.tsv", EXTERNAL_EXAMPLE)},
        # Row 41 of the auto golden and row 30 of the cv6 golden are the same SV, EWSR1 to ERG.
        CONCEPTS / "run-flow.md": {"example-pick-auto": example_table(functional, picked, [41]),
                                   "example-pick-cv6": example_table(cv6, picked, [30])},
        DOCS / "guides" / "transcripts.md": {"example-transcripts-auto": example_table(functional, picked1, [41]),
                                             "example-transcripts-cv6": example_table(cv6, picked1, [30])},
        CONCEPTS / "coordinates.md": {
            "example-coordinates": example_table(functional, ["chr1", "pos1", "site1", "pos2", "site2"], [16])},
        CONCEPTS / "sites-and-zones.md": {"example-sites": example_table(
            functional, ["pos1", "gene1", "transcript1", "site1"], [24, 1, 16, 12, 99, 96, 15, 28, 53])},
        CONCEPTS / "strands.md": {"example-strands": example_table(functional, pair, [41, 23])},
        CONCEPTS / "fusions-and-frame.md": {
            "example-fusions": example_table(functional, pair, [41, 23, 44, 29, 2, 1, 43, 26, 3])},
    }


def column_table_problems():
    """Problems of the column tables `functional` and `annotated` in docs/reference/output.md."""
    page = REFERENCE / "output.md"
    text, label = page.read_text(), page.relative_to(ROOT)
    with_c, without_c = _golden("hg19_cv6_functional.tsv")[0], _golden("hg19_auto_functional.tsv")[0]
    tables = [("functional", with_c, without_c),
              ("annotated", [c for c in _golden("hg19_cv6_annotated.tsv")[0] if c not in with_c],
               [c for c in _golden("hg19_auto_annotated.tsv")[0] if c not in without_c])]
    problems = []
    for name, golden_c, golden in tables:
        try:
            rows = table_rows(text, name)
        except ValueError:
            problems.append(f"{label}: block {name} is missing")
            continue
        problems += [f"{label}: block {name}: {p}" for p in column_problems(rows, golden_c, golden)]
    return problems


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true", help="rewrite the generated blocks")
    mode.add_argument("--check", action="store_true", help="exit 1 when a block or column table is out of date")
    args = parser.parse_args(argv)
    pages = generated_blocks()
    if args.write:
        for page, blocks in pages.items():
            text = page.read_text()
            for name, body in blocks.items():
                text = replace_block(text, name, body)
            page.write_text(text)
        return 0
    problems = [line for page, blocks in pages.items()
                for line in block_problems(str(page.relative_to(ROOT)), page.read_text(), blocks)]
    problems += column_table_problems()
    for line in problems:
        print(line)
    if not problems:
        print("docs_sync: every block and column table matches the code and the goldens")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
