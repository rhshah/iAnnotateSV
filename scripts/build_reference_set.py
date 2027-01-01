"""Build a reference set (the reference-sets spec, R24-R35) from pinned downloads: UCSC's `ncbiRefSeqCurated` table of
each build and NCBI's MANE summary, with the 2015 tables, the MSK kinase table and the two COSMIC files.

    python scripts/build_reference_set.py fetch --pins PINS.json --cache DIR
    python scripts/build_reference_set.py build --name refseq-YYYY-MM --pins PINS.json --cache DIR \\
        --table-2015 hg19=PATH hg38=PATH --kinase-table PATH --census PATH --fusion-counts PATH \\
        --out iAnnotateSV/data/reference_sets [--msk-list FILE]

PINS.json is {"format": 1, "sources": [...]}, one entry per download: `name` (`ncbiRefSeqCurated` for a build's table,
`MANE` for the MANE summary), `file` (its name in the cache), `builds`, `url`, `release`, `last_modified`, `size` and
`sha256`.

`fetch` downloads each pinned file the cache lacks; run it by hand, and only with the owner's OK for each file not
downloaded before (R24). It checks every file's sha256 against its pin and writes the cache's `fetch.json`: per file
its `url`, `downloaded` (the date; for a file already cached, its modification date), the server's `last_modified`,
its `size` and `sha256`.

`build` reads only the cache and the paths given, and stops when a cached file's sha256 differs from its pin. It writes
OUT/NAME/: per build the table `BUILD.sv.table.txt.gz` (R26-R29, R33) and the default list `BUILD.transcripts.tsv`
(R30), which is also the kinase fallback list (R6); the COSMIC files with this set's gene names in `cosmic/` (R35);
and `set.json` (R12), whose paths are relative to the data folder, so OUT is its `reference_sets` folder. A row that
fails R32's checks, a transcript that must be there and is not (R31), or a COSMIC symbol that takes different names on
two builds stops the build with a line for each. The report (R34) is printed and kept in set.json as `counts`.
"""
import argparse
import gzip
import hashlib
import json
import re
import shutil
import subprocess
import urllib.request
from collections import Counter
from datetime import date
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
SCRIPT = "scripts/build_reference_set.py"
SETS = "reference_sets"  # the data folder's folder of sets, which set.json's paths start with
TABLE_SOURCE, MANE_SOURCE = "ncbiRefSeqCurated", "MANE"
MANE_BUILD = "hg38"  # MANE places its transcripts on GRCh38 only (R31)
UCSC_COLUMNS = ("bin", "name", "chrom", "strand", "txStart", "txEnd", "cdsStart", "cdsEnd", "exonCount", "exonStarts",
                "exonEnds", "score", "name2", "cdsStartStat", "cdsEndStat", "exonFrames")
# The 2015 tables' 12 columns, then two (R27).
TABLE_COLUMNS = ("#name", "chrom", "strand", "txStart", "txEnd", "cdsStart", "cdsEnd", "exonCount", "exonStarts",
                 "exonEnds", "name2", "exonFrames", "accession", "mane")
OLD_COLUMNS = TABLE_COLUMNS[:12]
MATCH_2015 = ("#name", "chrom", "strand", "exonStarts", "exonEnds", "cdsStart", "cdsEnd")  # R32.2
CHROMOSOMES = {"chr%s" % c: i for i, c in enumerate([*range(1, 23), "X", "Y"])}  # the annotated ones, in order (R26)
COSMIC = {"cosmic_census": ("cosmic/cancer_gene_census.tsv", ("Symbol",)),
          "cosmic_fusion_counts": ("cosmic/cosmic_fusion_counts.tsv", ("Gene1", "Gene2"))}
DESCRIPTION = ("RefSeq NM_ and NR_ transcripts of UCSC's ncbiRefSeqCurated on chr1-22, X and Y, with MANE Select as "
               "the default list, built from pinned sources.")


def _sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _unversioned(accession):
    """An accession without its trailing .N, as iAnnotateSV's helper.StripVersion gives it."""
    return re.sub(r"\.\d+$", "", accession)


def _ints(text):
    """A genePred list, which ends with a comma, as ints."""
    return [int(value) for value in text.rstrip(",").split(",")]


def _read_tsv(path, opener=open):
    """The rows of a tab-separated file with a header line, as dicts."""
    with opener(path, "rt") as fin:
        header = fin.readline().rstrip("\n").split("\t")
        return [dict(zip(header, line.rstrip("\n").split("\t"))) for line in fin]


def _check_pin(path, pin):
    """Stop unless the file at `path` has its pin's sha256 (R24)."""
    actual = _sha256(path)
    if actual != pin["sha256"]:
        raise SystemExit("build_reference_set: %s: sha256 %s, pinned %s" % (path, actual, pin["sha256"]))


def _fetched(pin, path, day, last_modified):
    return {"url": pin["url"], "downloaded": day.isoformat(), "last_modified": last_modified,
            "size": path.stat().st_size, "sha256": pin["sha256"]}


def fetch(args):
    pins, cache = json.loads(Path(args.pins).read_text())["sources"], Path(args.cache)
    cache.mkdir(parents=True, exist_ok=True)
    record_path = cache / "fetch.json"
    record = json.loads(record_path.read_text()) if record_path.exists() else {}
    for pin in pins:
        path = cache / pin["file"]
        if not path.exists():
            print("build_reference_set: downloading %s" % pin["url"])
            part = path.with_name(path.name + ".part")  # a download whose sha256 differs stays here
            with urllib.request.urlopen(pin["url"]) as response, open(part, "wb") as fout:
                shutil.copyfileobj(response, fout)
                last_modified = response.headers.get("Last-Modified")
            _check_pin(part, pin)
            part.rename(path)
            record[pin["file"]] = _fetched(pin, path, date.today(), last_modified)
            continue
        _check_pin(path, pin)
        if record.get(pin["file"], {}).get("sha256") != pin["sha256"]:  # cached before: no server answer to record
            record[pin["file"]] = _fetched(pin, path, date.fromtimestamp(path.stat().st_mtime), None)
    record_path.write_text(json.dumps(record, indent=2) + "\n")


def _structure(row):
    """R32.1's problems with a row of the new table, each as text."""
    starts, ends, frames = (_ints(row[column]) for column in ("exonStarts", "exonEnds", "exonFrames"))
    if not int(row["exonCount"]) == len(starts) == len(ends) == len(frames):
        return ["exonCount %s, with %d starts, %d ends and %d frames"
                % (row["exonCount"], len(starts), len(ends), len(frames))]
    tx_start, tx_end, cds_start, cds_end = (int(row[c]) for c in ("txStart", "txEnd", "cdsStart", "cdsEnd"))
    problems = []
    if any(start >= end for start, end in zip(starts, ends)) or any(e > s for e, s in zip(ends, starts[1:])):
        problems.append("exons out of order or overlapping")
    if not tx_start <= cds_start <= cds_end <= tx_end:
        problems.append("not txStart <= cdsStart <= cdsEnd <= txEnd")
    if row["#name"].startswith("NR_"):
        if cds_start != cds_end or set(frames) != {-1}:
            problems.append("an NR_ row needs cdsStart = cdsEnd and every frame -1")
    else:  # an exon has a frame exactly when it overlaps the coding range
        for number, (start, end, frame) in enumerate(zip(starts, ends, frames), 1):
            coding = start < cds_end and end > cds_start
            if coding != (frame != -1):
                where = "in" if coding else "outside"
                problems.append("exon %d: frame %d %s the coding range" % (number, frame, where))
    return problems


def _vs_2015(rows, olds):
    """R32.2: the rows that equal a 2015 row in MATCH_2015's columns but differ from it in another column than name2."""
    others = [column for column in OLD_COLUMNS if column != "name2"]
    same = {}
    for old in olds:
        same.setdefault(tuple(old[c] for c in MATCH_2015), set()).add(tuple(old[c] for c in others))
    differing = []
    for row in rows:
        matched = same.get(tuple(row[c] for c in MATCH_2015))
        if matched and tuple(row[c] for c in others) not in matched:
            differing.append(row)
    return differing


def _table(build, source, mane, olds, required):
    """The new table of `build` from its UCSC rows `source`, as (rows, counts, problems). `mane` maps each MANE
    accession, without version, to (the versioned accession, MANE_status); `olds` are the build's 2015 rows;
    `required` maps a list's label to the transcripts that must be in the table (R31)."""
    rows, dropped_prefix, dropped_chromosome = [], Counter(), 0
    for row in source:
        if row["name"][:3] not in ("NM_", "NR_"):
            dropped_prefix[row["name"][:3]] += 1
        elif row["chrom"] not in CHROMOSOMES:
            dropped_chromosome += 1
        else:
            name = _unversioned(row["name"])
            rows.append({**{c: row[c] for c in OLD_COLUMNS[1:]}, "#name": name, "accession": row["name"],
                         "mane": mane.get(name, ("", ""))[1]})
    rows.sort(key=lambda r: (CHROMOSOMES[r["chrom"]], int(r["txStart"]), int(r["txEnd"]), r["#name"]))
    problems = ["%s %s: %s" % (build, row["accession"], problem) for row in rows for problem in _structure(row)]
    problems += ["%s %s: differs from the refseq-2015 row with its exons and coding bounds" % (build, row["accession"])
                 for row in _vs_2015(rows, olds)]
    accession, name2 = {}, {}
    for row in rows:
        accession.setdefault(row["#name"], row["accession"])
        name2.setdefault(row["#name"], row["name2"])
    select = {name: versioned for name, (versioned, status) in mane.items() if status == "MANE Select"}
    if build == MANE_BUILD:
        in_source = {_unversioned(row["name"]) for row in source}
        problems += ["%s %s: MANE Select, in neither the table nor its source" % (build, versioned)
                     for name, versioned in sorted(select.items()) if name not in in_source]
    coverage = {}
    for label, transcripts in required.items():
        problems += ["%s %s: in the %s, not in the table" % (build, transcript, label)
                     for transcript in sorted(transcripts) if _unversioned(transcript) not in accession]
        coverage[label] = {"transcripts": len(transcripts), "version_differences": sum(
            accession.get(_unversioned(t), t) != t for t in transcripts if t != _unversioned(t))}
    old_names = {old["#name"] for old in olds}
    identical = {tuple(old[c] for c in OLD_COLUMNS) for old in olds}
    old_name2 = {}
    for old in olds:
        old_name2.setdefault(old["#name"], old["name2"])
    vs_2015 = {"identical": sum(tuple(row[c] for c in OLD_COLUMNS) in identical for row in rows),
               "new": sum(row["#name"] not in old_names for row in rows)}
    counts = {
        "rows": dict(sorted(Counter(row["#name"][:3] for row in rows).items())),
        "dropped_prefix": dict(sorted(dropped_prefix.items())), "dropped_chromosome": dropped_chromosome,
        "mane_select": sum(row["mane"] == "MANE Select" for row in rows),
        "mane_plus_clinical": sum(row["mane"] == "MANE Plus Clinical" for row in rows),
        "mane_version_differences": sum(name in accession and accession[name] != versioned
                                        for name, (versioned, _) in mane.items()),
        "mane_left_out": sorted(versioned for name, versioned in select.items() if name not in accession),
        "vs_2015": {"identical": vs_2015["identical"], "changed": len(rows) - vs_2015["identical"] - vs_2015["new"],
                    "new": vs_2015["new"], "gone": sum(old["#name"] not in accession for old in olds)},
        "renamed_genes": len({(old_name2[name], new) for name, new in name2.items()
                              if old_name2.get(name, new) != new}),
        "required": coverage,
    }
    return rows, counts, problems


def _stop(problems):
    """Stop the build, with a line for each problem."""
    raise SystemExit("build_reference_set: %d problems:\n%s" % (len(problems), "\n".join(problems)))


def _translations(symbols, gene_ids, mane_symbols, rows, olds):
    """Each COSMIC symbol's name on one build (R35): the MANE symbol of its census Gene ID, when the table uses it;
    else the one name2 that the table gives its 2015 accessions; else the symbol itself."""
    names = {row["name2"] for row in rows}
    name2 = {row["#name"]: row["name2"] for row in rows}
    accessions = {}
    for old in olds:
        accessions.setdefault(old["name2"], set()).add(old["#name"])

    def translate(symbol):
        new = mane_symbols.get(gene_ids.get(symbol))
        if new in names:
            return new
        news = {name2[accession] for accession in accessions.get(symbol, ()) if accession in name2}
        return news.pop() if len(news) == 1 else symbol
    return {symbol: translate(symbol) for symbol in symbols}


def _cosmic(census, fusion_counts, built, olds, mane_symbols):
    """The COSMIC symbols' one set of names (R35), and per build the symbols that are not its table's gene names. A
    symbol that takes different names on two builds stops the build: the set holds one COSMIC pair."""
    gene_ids = {row["Symbol"]: row["GeneID"] for row in _read_tsv(census)}
    symbols = set(gene_ids) | {row[c] for row in _read_tsv(fusion_counts) for c in ("Gene1", "Gene2")}
    translated = {build: _translations(symbols, gene_ids, mane_symbols, rows, olds[build])
                  for build, (rows, _) in built.items()}
    clashes = ["COSMIC symbol %s: %s; the set holds one COSMIC pair"
               % (symbol, ", ".join("%s on %s" % (translated[build][symbol], build) for build in translated))
               for symbol in sorted(symbols) if len({names[symbol] for names in translated.values()}) > 1]
    if clashes:
        _stop(clashes)
    untranslated = {build: sorted(symbol for symbol in symbols if translated[build][symbol] not in
                                  {row["name2"] for row in rows}) for build, (rows, _) in built.items()}
    return next(iter(translated.values())), untranslated


def _renamed(path, columns, mapping):
    """The file's text with the values of `columns` mapped; every other byte as it was (R35)."""
    with open(path, newline="") as fin:
        lines = fin.readlines()
    header = lines[0].rstrip("\r\n").split("\t")
    at = [header.index(column) for column in columns]
    out = [lines[0]]
    for line in lines[1:]:
        body = line.rstrip("\r\n")
        fields = body.split("\t")
        for i in at:
            fields[i] = mapping.get(fields[i], fields[i])
        out.append("\t".join(fields) + line[len(body):])
    return "".join(out)


def _source(name, url, release, last_modified, downloaded, path):
    """One entry of a build's `sources` (R12)."""
    return {"name": name, "url": url, "release": release, "last_modified": last_modified, "downloaded": downloaded,
            "size": Path(path).stat().st_size, "sha256": _sha256(path)}


def _commit():
    """The builder's own last commit (R12: the script and its commit), not HEAD, so that a rebuild after another
    commit writes the same set.json (R33)."""
    return subprocess.run(["git", "log", "-1", "--format=%h", "--", SCRIPT], cwd=REPO, capture_output=True,
                          text=True, check=True).stdout.strip()


def build(args):
    pins, cache = json.loads(Path(args.pins).read_text())["sources"], Path(args.cache)
    for pin in pins:
        _check_pin(cache / pin["file"], pin)
    record = json.loads((cache / "fetch.json").read_text()) if (cache / "fetch.json").exists() else {}
    tables = {build: pin for pin in pins if pin["name"] == TABLE_SOURCE for build in pin["builds"]}
    (mane_pin,) = (pin for pin in pins if pin["name"] == MANE_SOURCE)
    paths = dict(item.split("=", 1) for item in args.table_2015)
    olds = {build: _read_tsv(path) for build, path in paths.items()}
    summary = _read_tsv(cache / mane_pin["file"], gzip.open)
    mane = {_unversioned(row["RefSeq_nuc"]): (row["RefSeq_nuc"], row["MANE_status"]) for row in summary}
    mane_symbols = {row["#NCBI_GeneID"].removeprefix("GeneID:"): row["symbol"] for row in summary}
    required = {"kinase table": {row["Refseq_transcriptID"] for row in _read_tsv(args.kinase_table)}}
    if args.msk_list:
        required["MSK list"] = {row["Transcripts"] for row in _read_tsv(args.msk_list)}
    built = {}
    for build in sorted(tables):
        with gzip.open(cache / tables[build]["file"], "rt") as fin:
            source = [dict(zip(UCSC_COLUMNS, line.rstrip("\n").split("\t"), strict=True)) for line in fin]
        rows, counts, problems = _table(build, source, mane, olds[build], required)
        if problems:
            _stop(problems)
        built[build] = rows, counts
    mapping, untranslated = _cosmic(args.census, args.fusion_counts, built, olds, mane_symbols)

    out = Path(args.out) / args.name
    (out / "cosmic").mkdir(parents=True, exist_ok=True)
    for field, path in (("cosmic_census", args.census), ("cosmic_fusion_counts", args.fusion_counts)):
        file, columns = COSMIC[field]
        (out / file).write_text(_renamed(path, columns, mapping), newline="")
    given = [args.kinase_table, args.census, args.fusion_counts] + [args.msk_list] * bool(args.msk_list)
    manifest_builds, report = {}, {}
    for build, (rows, counts) in built.items():
        table, listed = "%s.sv.table.txt.gz" % build, "%s.transcripts.tsv" % build
        with gzip.GzipFile(out / table, "wb", mtime=0) as fout:
            fout.write("".join("\t".join(row) + "\n" for row in [TABLE_COLUMNS] + [
                [row[c] for c in TABLE_COLUMNS] for row in rows]).encode())
        (out / listed).write_text("Gene\tTranscripts\n" + "".join("%s\t%s\n" % pair for pair in sorted(
            {(row["name2"], row["accession"]) for row in rows if row["mane"] == "MANE Select"})))
        files = {"table": table, "default_list": listed, "kinase_fallback_list": listed,
                 **{field: file for field, (file, _) in COSMIC.items()}}
        pinned = [(pin, record.get(pin["file"], {})) for pin in pins if build in pin["builds"]]
        manifest_builds[build] = {
            **{field: "%s/%s/%s" % (SETS, args.name, file) for field, file in files.items()},
            "sha256": {field: _sha256(out / file) for field, file in files.items()},
            "sources": [_source(pin["name"], pin["url"], pin["release"], fetched.get("last_modified"),
                                fetched.get("downloaded"), cache / pin["file"]) for pin, fetched in pinned]
            + [_source(path, None, None, None, None, path) for path in [paths[build]] + given],
        }
        report[build] = {**counts, "cosmic_untranslated": untranslated[build]}
    manifest = {"format": 1, "name": args.name, "description": DESCRIPTION, "builds": manifest_builds,
                "built_by": "%s at %s" % (SCRIPT, _commit()), "counts": report}
    (out / "set.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps(report, indent=2))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    commands = parser.add_subparsers(dest="command", required=True)
    fetcher = commands.add_parser("fetch", help="download the pinned files the cache lacks")
    builder = commands.add_parser("build", help="build the set from the cache and the paths given")
    for command in (fetcher, builder):
        command.add_argument("--pins", required=True, help="PINS.json")
        command.add_argument("--cache", required=True, help="the folder of downloads, outside the repo")
    builder.add_argument("--name", required=True, help="the set's name, refseq-YYYY-MM (R5)")
    builder.add_argument("--table-2015", nargs="+", required=True, metavar="BUILD=PATH",
                         help="each build's refseq-2015 table, for R32.2 and the report")
    builder.add_argument("--kinase-table", required=True, help="the MSK kinase table (Refseq_transcriptID)")
    builder.add_argument("--census", required=True, help="COSMIC's cancer gene census (Symbol, GeneID)")
    builder.add_argument("--fusion-counts", required=True, help="COSMIC's fusion counts (Gene1, Gene2)")
    builder.add_argument("--msk-list", help="an MSK transcript list (Transcripts) whose transcripts must be there")
    builder.add_argument("--out", required=True, help="the data folder's reference_sets folder")
    args = parser.parse_args(argv)
    (fetch if args.command == "fetch" else build)(args)


if __name__ == "__main__":
    main()
