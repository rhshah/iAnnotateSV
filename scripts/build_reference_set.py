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
its `size` and `sha256`. It writes `fetch.json` even when a later file fails, so no record is lost.

`build` reads only the cache and the paths given, and stops when a cached file's sha256 differs from its pin. Each
path given must be a file in this repository: set.json names it by its path there, so the set's bytes do not depend on
the working folder. A download's `downloaded` and `last_modified` there are those of fetch.json's record, and null
unless the record's sha256 is the pin's. The builder must match its last commit, which set.json's `built_by` names. It
writes OUT/NAME/: per build the table `BUILD.sv.table.txt.gz` (R26-R29, R33) and the default list
`BUILD.transcripts.tsv` (R30), which is also the kinase fallback list (R6); the COSMIC files with this set's gene
names in `cosmic/` (R35); and `set.json` (R12), whose paths are relative to the data folder, so OUT is its
`reference_sets` folder. A row that fails R32's checks or a transcript that must be there and is not (R31), on either
build, or a COSMIC symbol that takes different names on two builds stops the build with a line for each. The report
(R34) is printed and kept in set.json as `counts`; it names the census symbols whose Gene ID MANE places on another
chromosome, and the names that two or more census symbols share after translation.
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
TIMEOUT = 60  # seconds a download may wait for the server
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
    if not path.is_file():
        raise SystemExit("build_reference_set: %s: not in the cache; run fetch first" % path)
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
    try:
        for pin in pins:
            path = cache / pin["file"]
            if not path.exists():
                print("build_reference_set: downloading %s" % pin["url"])
                part = path.with_name(path.name + ".part")  # a download whose sha256 differs stays here
                with urllib.request.urlopen(pin["url"], timeout=TIMEOUT) as response, open(part, "wb") as fout:
                    shutil.copyfileobj(response, fout)
                    last_modified = response.headers.get("Last-Modified")
                _check_pin(part, pin)
                part.rename(path)
                record[pin["file"]] = _fetched(pin, path, date.today(), last_modified)
                continue
            _check_pin(path, pin)
            if record.get(pin["file"], {}).get("sha256") != pin["sha256"]:  # cached before: no server answer
                record[pin["file"]] = _fetched(pin, path, date.fromtimestamp(path.stat().st_mtime), None)
    finally:  # a later file's failure keeps the records of the files before it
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


def _chromosome(accession):
    """MANE's GRCh38_chr as the census writes a chromosome: NC_000001 to NC_000022 as 1 to 22, NC_000023 as X and
    NC_000024 as Y; any other sequence (a patch) as None."""
    match = re.fullmatch(r"NC_0000(\d\d)\.\d+", accession)
    return {23: "X", 24: "Y"}.get(int(match[1]), str(int(match[1]))) if match else None


def _translations(symbols, by_gene_id, rows, olds):
    """Each COSMIC symbol's name on one build (R35): the MANE symbol that `by_gene_id` gives it (its census Gene ID,
    on the census row's chromosome), when the table uses it; else the one name2 that the table gives its 2015
    accessions; else the symbol itself."""
    names = {row["name2"] for row in rows}
    name2 = {row["#name"]: row["name2"] for row in rows}
    accessions = {}
    for old in olds:
        accessions.setdefault(old["name2"], set()).add(old["#name"])

    def translate(symbol):
        new = by_gene_id.get(symbol)
        if new in names:
            return new
        news = {name2[accession] for accession in accessions.get(symbol, ()) if accession in name2}
        return news.pop() if len(news) == 1 else symbol
    return {symbol: translate(symbol) for symbol in symbols}


def _cosmic(census, fusion_counts, built, olds, mane_genes):
    """The COSMIC symbols' one set of names (R35), and per build its report: the symbols that are not its table's gene
    names, the census symbols whose Gene ID MANE places on another chromosome than the census row's (they take the
    2015 route), and each name that two or more census symbols share. `mane_genes` maps a Gene ID to its MANE symbol
    and chromosome. A symbol that takes different names on two builds stops the build: the set holds one COSMIC
    pair."""
    census_rows, by_gene_id, other_chromosome = _read_tsv(census), {}, set()
    for row in census_rows:
        symbol, chromosomes = row["Symbol"], row["Chr"].strip('"').split(",")  # "X,Y" for a pseudoautosomal gene
        if row["GeneID"] in mane_genes:
            mane_symbol, chromosome = mane_genes[row["GeneID"]]
            if chromosome in chromosomes:
                by_gene_id[symbol] = mane_symbol
            else:
                other_chromosome.add(symbol)
    census_symbols = {row["Symbol"] for row in census_rows}
    symbols = census_symbols | {row[c] for row in _read_tsv(fusion_counts) for c in ("Gene1", "Gene2")}
    translated = {build: _translations(symbols, by_gene_id, rows, olds[build]) for build, (rows, _) in built.items()}
    clashes = ["COSMIC symbol %s: %s; the set holds one COSMIC pair"
               % (symbol, ", ".join("%s on %s" % (translated[build][symbol], build) for build in translated))
               for symbol in sorted(symbols) if len({names[symbol] for names in translated.values()}) > 1]
    if clashes:
        _stop(clashes)
    report = {}
    for build, (rows, _) in built.items():
        names, shared = {row["name2"] for row in rows}, {}
        for symbol in census_symbols:
            shared.setdefault(translated[build][symbol], set()).add(symbol)
        report[build] = {
            "cosmic_untranslated": sorted(symbol for symbol in symbols if translated[build][symbol] not in names),
            "cosmic_other_chromosome": sorted(other_chromosome),
            "cosmic_shared_names": {name: sorted(sources) for name, sources in sorted(shared.items())
                                    if len(sources) > 1},
        }
    return next(iter(translated.values())), report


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


def _in_repo(path):
    """A path given to `build`, as its path in this repository, which set.json's sources name it by. Stops for a
    missing file or one outside the repository."""
    resolved = Path(path).resolve()
    if not resolved.is_file():
        raise SystemExit("build_reference_set: %s: no such file" % path)
    if not resolved.is_relative_to(REPO):
        raise SystemExit("build_reference_set: %s: outside the repository; set.json names each input by its path "
                         "in it" % path)
    return resolved.relative_to(REPO).as_posix()


def _source(name, url, release, last_modified, downloaded, path):
    """One entry of a build's `sources` (R12)."""
    return {"name": name, "url": url, "release": release, "last_modified": last_modified, "downloaded": downloaded,
            "size": Path(path).stat().st_size, "sha256": _sha256(path)}


def _commit():
    """The first seven hex digits of the builder's own last commit (R12: the script and its commit). Not HEAD, and not
    `%h`, whose length grows with a clone's object count: either would give a rebuild other bytes (R33). Stops when
    the builder differs from that commit, as `built_by` would then misname the code that ran."""
    sha = subprocess.run(["git", "log", "-1", "--format=%H", "--", SCRIPT], cwd=REPO, capture_output=True,
                         text=True).stdout.strip()
    if not sha or subprocess.run(["git", "diff", "--quiet", "HEAD", "--", SCRIPT], cwd=REPO).returncode:
        raise SystemExit("build_reference_set: %s differs from its last commit, or has none; commit it first, as "
                         "set.json's built_by names that commit" % SCRIPT)
    return sha[:7]


def build(args):
    commit = _commit()
    pins, cache = json.loads(Path(args.pins).read_text())["sources"], Path(args.cache)
    for pin in pins:
        _check_pin(cache / pin["file"], pin)
    record = json.loads((cache / "fetch.json").read_text()) if (cache / "fetch.json").exists() else {}
    tables = {build: pin for pin in pins if pin["name"] == TABLE_SOURCE for build in pin["builds"]}
    mane_pins = [pin for pin in pins if pin["name"] == MANE_SOURCE]
    if len(mane_pins) != 1:
        raise SystemExit("build_reference_set: %s has %d pins named %s; it needs one"
                         % (args.pins, len(mane_pins), MANE_SOURCE))
    paths = {build: _in_repo(path) for build, path in (item.split("=", 1) for item in args.table_2015)}
    if set(tables) - set(paths):
        raise SystemExit("build_reference_set: no --table-2015 for %s" % ", ".join(sorted(set(tables) - set(paths))))
    kinase, census, fusion_counts = (_in_repo(path) for path in (args.kinase_table, args.census, args.fusion_counts))
    msk = _in_repo(args.msk_list) if args.msk_list else None
    olds = {build: _read_tsv(REPO / path) for build, path in paths.items()}
    summary = _read_tsv(cache / mane_pins[0]["file"], gzip.open)
    mane = {_unversioned(row["RefSeq_nuc"]): (row["RefSeq_nuc"], row["MANE_status"]) for row in summary}
    mane_genes = {row["#NCBI_GeneID"].removeprefix("GeneID:"): (row["symbol"], _chromosome(row["GRCh38_chr"]))
                  for row in summary}
    required = {"kinase table": {row["Refseq_transcriptID"] for row in _read_tsv(REPO / kinase)}}
    if msk:
        required["MSK list"] = {row["Transcripts"] for row in _read_tsv(REPO / msk)}
    built, problems = {}, []
    for build in sorted(tables):
        with gzip.open(cache / tables[build]["file"], "rt") as fin:
            source = [dict(zip(UCSC_COLUMNS, line.rstrip("\n").split("\t"), strict=True)) for line in fin]
        rows, counts, found = _table(build, source, mane, olds[build], required)
        built[build] = rows, counts
        problems += found
    if problems:  # every build's, so one run names them all
        _stop(problems)
    mapping, cosmic_report = _cosmic(REPO / census, REPO / fusion_counts, built, olds, mane_genes)

    out = Path(args.out) / args.name
    (out / "cosmic").mkdir(parents=True, exist_ok=True)
    for field, path in (("cosmic_census", census), ("cosmic_fusion_counts", fusion_counts)):
        file, columns = COSMIC[field]
        (out / file).write_text(_renamed(REPO / path, columns, mapping), newline="")
    given = [kinase, census, fusion_counts] + [msk] * bool(msk)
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
        # A record with another sha256 is of a file that was replaced by hand: its dates are not this file's.
        pinned = [(pin, fetched if fetched.get("sha256") == pin["sha256"] else {}) for pin, fetched in pinned]
        manifest_builds[build] = {
            **{field: "%s/%s/%s" % (SETS, args.name, file) for field, file in files.items()},
            "sha256": {field: _sha256(out / file) for field, file in files.items()},
            "sources": [_source(pin["name"], pin["url"], pin["release"], fetched.get("last_modified"),
                                fetched.get("downloaded"), cache / pin["file"]) for pin, fetched in pinned]
            + [_source(path, None, None, None, None, REPO / path) for path in [paths[build]] + given],
        }
        report[build] = {**counts, **cosmic_report[build]}
    manifest = {"format": 1, "name": args.name, "description": DESCRIPTION, "builds": manifest_builds,
                "built_by": "%s at %s" % (SCRIPT, commit), "counts": report}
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
                         help="each build's refseq-2015 table, for R32.2 and the report; like every path given, a "
                              "file in this repository")
    builder.add_argument("--kinase-table", required=True, help="the MSK kinase table (Refseq_transcriptID)")
    builder.add_argument("--census", required=True, help="COSMIC's cancer gene census (Symbol, GeneID)")
    builder.add_argument("--fusion-counts", required=True, help="COSMIC's fusion counts (Gene1, Gene2)")
    builder.add_argument("--msk-list", help="an MSK transcript list (Transcripts) whose transcripts must be there")
    builder.add_argument("--out", required=True, help="the data folder's reference_sets folder")
    args = parser.parse_args(argv)
    (fetch if args.command == "fetch" else build)(args)


if __name__ == "__main__":
    main()
