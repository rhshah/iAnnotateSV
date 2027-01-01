"""Reference sets and run-start resolution. A set is a manifest, `reference_sets/NAME/set.json` (R12), that gives for
each build a table, a kinase fallback list and the two COSMIC files; a set that scripts/build_reference_set.py built
gives a default list too, and its `built_by` and `counts`. `resolve` decides once, at run start, which files
a run reads: a flag wins, else the profile or its set (R16). It logs the profile, the set, each file it gives the run
with its sha256 and each flag that set a value (R18), warns when a package file differs from its manifest (R19), gives
the run-start warnings about the transcript list (R16, R20), and stops for a set without the run's build (R21) or without the default list that its profile takes.
`fit_check` reports the listed transcripts and genes that the run's table lacks (R17)."""
import hashlib
import logging
from typing import NamedTuple

import helper as hp
from Profile import WORDING_FILES

logger = logging.getLogger(__name__)

SET_KEYS = frozenset({"format", "name", "description", "builds"})
SET_FILES = ("table", "kinase_fallback_list", "cosmic_census", "cosmic_fusion_counts")
BUILT_KEYS = SET_KEYS | {"built_by", "counts"}
BUILT_FILES = SET_FILES + ("default_list",)


class Resolved(NamedTuple):
    """What `resolve` gives a run. `table`, `transcript_list` (None: no list), `kinase_fallback_list` and the two
    COSMIC files are the paths the run reads. `set_table` is the set's table for the build as its manifest writes it,
    relative to the data folder and not checked: MskReport reads it only when it needs it (R9). `flags` holds the
    flags, out of -rf -c -a -cc -cct, that set a value; -a only when it dropped the profile's list."""

    table: str
    set_table: str
    transcript_list: str | None
    kinase_fallback_list: str
    cosmic_census: str
    cosmic_fusion_counts: str
    flags: tuple[str, ...]


def _sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as fin:
        for block in iter(lambda: fin.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def _read(field, path, manifest, expected):
    """`path`, a file that the manifest at `manifest` names and the run reads as `field`, hashed and logged (R18). A
    file in the package data (not one from IANNOTATESV_DATA_DIR) gets a warning when its sha256 differs from
    `expected` (R19); `expected` None has nothing to compare."""
    actual = _sha256(path)
    logger.info("iAnnotateSV: reads %s %s, sha256 %s", field, path, actual)
    if expected and hp.InPackageData(path) and actual != expected:
        logger.warning("iAnnotateSV: %s differs from its manifest %s: sha256 %s, expected %s",
                       path, manifest, actual, expected)
    return path


def read_set(name):
    """The named reference set's manifest as (path, data), with its keys and every build's checked; no file it names
    is checked. A set with `built_by` is a built set, which has `counts` too and a default list in each build (R12);
    any other set has neither, as `refseq-2015`."""
    path, data = hp.ReadManifest("reference_sets/%s/set.json" % name, None)
    built = isinstance(data, dict) and "built_by" in data
    hp.CheckKeys(data, BUILT_KEYS if built else SET_KEYS, path)
    for build, files in data["builds"].items():
        hp.CheckFileKeys(files, BUILT_FILES if built else SET_FILES, ("sources",), path, "builds." + build)
    return path, data


def resolve(manifest, build, table=None, transcript_list=None, drop_list=False, cosmic_census=None,
            cosmic_fusion_counts=None, external=True):
    """The files a run on `build` reads, from a profile's `manifest` (Profile.read_manifest), its set, and the values
    of -rf (`table`), -c (`transcript_list`), -a (`drop_list`), -cc and -cct; `external` is whether the run writes
    the external columns. Only the files the run reads from the profile or the set are checked and hashed: the set's
    table unless -rf, the profile's list unless -c or -a, the kinase fallback list when a list applies, and the COSMIC
    files when `external` and no flag replaced them; the wording files, which read_manifest checked, are hashed. Only
    the run's build is looked at."""
    set_name = manifest.data["reference_set"]
    set_path, set_data = read_set(set_name)
    logger.info("iAnnotateSV: profile %s: %s", manifest.name, manifest.path)
    logger.info("iAnnotateSV: reference set %s: %s", set_name, set_path)
    if build not in set_data["builds"]:
        raise SystemExit("iAnnotateSV: profile %s uses reference set %s, which has no %s table; choose a profile whose "
                         "set has %s (--profile legacy has hg18, hg19 and hg38), with -rf for another table"
                         % (manifest.name, set_name, build, build))
    files = set_data["builds"][build]
    flags = []

    def from_set(field):
        path = hp.ManifestFile(set_path, "builds.%s.%s" % (build, field), files[field])
        return _read(field, path, set_path, files["sha256"][field])

    def from_flag(flag, replaces, path):
        flags.append(flag)
        logger.info("iAnnotateSV: %s replaces %s: %s", flag, replaces, path)
        return path

    table = from_flag("-rf", "the set's table", table) if table else from_set("table")
    listed = manifest.data["transcript_list"]
    if transcript_list:
        from_flag("-c", "the profile's transcript list", transcript_list)
        if drop_list:
            logger.warning("iAnnotateSV: -a is ignored: -c gives the transcript list")
    elif listed and drop_list:
        flags.append("-a")
        logger.info("iAnnotateSV: -a drops the profile's transcript list")
    elif listed == "reference-set":
        if "default_list" not in files:
            raise SystemExit("iAnnotateSV: profile %s takes the reference-set transcript list, but reference set %s has "
                             "no default list; give a list with -c" % (manifest.name, set_name))
        transcript_list = from_set("default_list")
    elif listed:
        transcript_list = _read("transcript_list", hp.ManifestFile(manifest.path, "transcript_list", listed),
                                manifest.path, None)
    fallback = (from_set("kinase_fallback_list") if transcript_list
                else hp.DataPath(files["kinase_fallback_list"]))
    cosmic = {}
    for field, flag, given in (("cosmic_census", "-cc", cosmic_census),
                               ("cosmic_fusion_counts", "-cct", cosmic_fusion_counts)):
        if given:
            cosmic[field] = from_flag(flag, "the set's " + field, given)
        else:
            cosmic[field] = from_set(field) if external else hp.DataPath(files[field])
    wording = manifest.data["wording"]
    if wording is not None:  # read_manifest has checked that each wording file exists
        for field in WORDING_FILES:
            _read("wording." + field, hp.DataPath(wording[field]), manifest.path, wording["sha256"][field])
        if transcript_list is None and "-a" in flags:
            logger.warning("iAnnotateSV: the MSK columns use auto-selected transcripts; drop -a to match sv_annotator")
        elif transcript_list is None:
            logger.warning("iAnnotateSV: the MSK columns use auto-selected transcripts; pass -c %s to match "
                           "sv_annotator", hp.DataPath(wording["transcripts"]))
    return Resolved(table, files["table"], transcript_list, fallback, cosmic["cosmic_census"],
                    cosmic["cosmic_fusion_counts"], tuple(flags))


def _report(label, level, head, names, tail=""):
    """One kind's lines of the fit check, none when `names` is empty. A WARNING names the first 10 in sorted order,
    another level names none; a DEBUG line then names all."""
    if not names:
        return
    line = "iAnnotateSV: fit check, %s: %s" % (label, head)
    names = sorted(names)
    if level == logging.WARNING:
        logger.warning("%s: %s%s", line, ", ".join(names[:10] + ["..."] * (len(names) > 10)), tail)
    else:
        logger.log(level, "%s (names at DEBUG)%s", line, tail)
    logger.debug("%s: %s%s", line, ", ".join(names), tail)


def _check_list(label, level, listed, genes_of, consequence):
    """Report the rows of the gene list `listed` whose first transcript the table lacks, or has under other gene names
    only; `genes_of` is the table's transcript, without version, -> its gene names. A header row and a row with no
    transcript are left out."""
    absent, renamed, total = [], [], 0
    for gene, fields in listed.items():
        if gene.lower() == "gene" or not fields or not fields[0]:
            continue
        total += 1
        here = genes_of.get(hp.StripVersion(fields[0]))
        if here is None:
            absent.append("%s %s" % (gene, fields[0]))
        elif gene not in here:
            renamed.append("%s (%s here)" % (gene, here[0]))
    _report(label, level, "%d of %d listed transcripts are not in this table" % (len(absent), total), absent,
            "; " + consequence)
    _report(label, level, "%d listed genes have another name in this table" % len(renamed), renamed,
            "; the list does not reach them")


def _check_names(label, level, what, names, known, key=str):
    """Report those of the set `names` whose `key` is not in `known`; `what` words the count's sentence."""
    missing = [name for name in names if key(name) not in known]
    _report(label, level, "%d of %d %s in this table" % (len(missing), len(names), what), missing)


def fit_check(ref, listed, breakpoints, fallback, wording, user_list, user_table):
    """Report what misfits the table `ref` (columns `#name`, `name2`) of: `listed`, the transcript list's gene dict;
    `breakpoints`, the breakpoint file's id -> (gene, transcript), or None; `fallback`, the kinase fallback list's gene
    dict; and `wording`, a Profile or None. Transcripts are compared without versions (D7). Only what the user brought
    warns (the owner's change to R17): every kind with `user_table` (-rf), the transcript list and the breakpoint file
    with `user_list` (-c), each False for a file in the package data. The kinase domains' transcripts never warn, since place_kinase_domains places them on the
    set's table (R9)."""
    genes_of = {}
    for transcript, gene in zip(ref["#name"], ref["name2"]):
        genes_of.setdefault(hp.StripVersion(transcript), []).append(gene)
    genes = set(ref["name2"])
    table_level = logging.WARNING if user_table else logging.INFO
    own_level = logging.WARNING if user_table or user_list else logging.INFO
    _check_list("transcript list", own_level, listed, genes_of, "their genes fall back to the lowest zone")
    _check_list("kinase fallback list", table_level, fallback, genes_of, "their genes get no kinase domain")
    not_genes, not_transcripts = "genes are not gene names", "transcripts are not"
    if wording:
        fused = {gene for fusion in wording.fallback_fusions for gene in fusion.split(":")}
        for label, names in (("panel", wording.panel), ("hotspots", wording.hotspots),
                             ("tumour suppressors", wording.tumour_suppressors), ("fallback fusions", fused),
                             ("kinase domains", set(wording.kinase_cds["gene"]))):
            _check_names(label, table_level, not_genes, names, genes)
        _check_names("kinase domains", logging.INFO, not_transcripts, set(wording.kinase_cds["transcript"]), genes_of,
                     hp.StripVersion)
    if breakpoints:
        _check_names("breakpoint file", own_level, not_transcripts,
                     {transcript for _, transcript in breakpoints.values() if transcript}, genes_of, hp.StripVersion)
