"""Reference sets and run-start resolution. A set is a manifest, `reference_sets/NAME/set.json` (R12), that gives for
each build a table, a kinase fallback list and the two COSMIC files. `resolve` decides once, at run start, which files
a run reads: a flag wins, else the profile or its set (R16). It logs the profile, the set, each file it gives the run
with its sha256 and each flag that set a value (R18), warns when a package file differs from its manifest (R19), gives
the run-start warnings about the transcript list (R16, R20), and stops for a set without the run's build (R21)."""
import hashlib
import logging
import os
from typing import NamedTuple

import helper as hp
from Profile import WORDING_FILES

logger = logging.getLogger(__name__)

SET_KEYS = frozenset({"format", "name", "description", "builds"})
SET_FILES = ("table", "kinase_fallback_list", "cosmic_census", "cosmic_fusion_counts")
BUILD_KEYS = frozenset(SET_FILES + ("sha256", "sources"))


class Resolved(NamedTuple):
    """What `resolve` gives a run. `table`, `transcript_list` (None: no list), `kinase_fallback_list`, the two COSMIC
    files and the `wording` files (field -> path; None for a profile without wording) are the paths the run reads.
    `set_table` is the set's table for the build as its manifest writes it, relative to the data folder and not
    checked: MskReport reads it only when it needs it (R9). `flags` holds the flags, out of -rf -c -a -cc -cct, that
    set a value; -a only when it dropped the profile's list."""

    profile: str
    manifest: str
    set_name: str
    set_manifest: str
    table: str
    set_table: str
    transcript_list: str | None
    kinase_fallback_list: str
    cosmic_census: str
    cosmic_fusion_counts: str
    wording: dict | None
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
    if expected and path.startswith(hp.PACKAGE_DATA + os.sep) and actual != expected:
        logger.warning("iAnnotateSV: %s differs from its manifest %s: sha256 %s, expected %s",
                       path, manifest, actual, expected)
    return path


def read_set(name):
    """The named reference set's manifest as (path, data), with its keys and every build's checked; no file it names
    is checked."""
    path, data = hp.ReadManifest("reference_sets/%s/set.json" % name, SET_KEYS)
    for build, files in data["builds"].items():
        hp.CheckKeys(files, BUILD_KEYS, path, "builds." + build)
        hp.CheckKeys(files["sha256"], frozenset(SET_FILES), path, "builds.%s.sha256" % build)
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
    wording, paths = manifest.data["wording"], None
    if wording is not None:  # read_manifest has checked that each wording file exists
        paths = {field: _read("wording." + field, hp.DataPath(wording[field]), manifest.path, wording["sha256"][field])
                 for field in WORDING_FILES}
        if transcript_list is None and "-a" in flags:
            logger.warning("iAnnotateSV: the MSK columns use auto-selected transcripts; drop -a to match sv_annotator")
        elif transcript_list is None:
            logger.warning("iAnnotateSV: the MSK columns use auto-selected transcripts; pass -c %s to match "
                           "sv_annotator", paths["transcripts"])
    return Resolved(manifest.name, manifest.path, set_name, set_path, table, files["table"], transcript_list,
                    fallback, cosmic["cosmic_census"], cosmic["cosmic_fusion_counts"], paths, tuple(flags))
