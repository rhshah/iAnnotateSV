"""Profiles: each is a manifest, `profiles/NAME/profile.json` (R13), naming its reference set, its transcript list and
its wording. The wording's files are the gene lists and canonical transcripts that sv_annotator's wording depends on."""
from pathlib import Path
from typing import NamedTuple

import pandas as pd

import helper as hp

PROFILE_NAMES = ("msk", "msk-legacy", "legacy")
PROFILE_ALIASES = {"none": "legacy"}  # 1.6.0's --profile none gives what legacy gives (R49)
CHOICES = PROFILE_NAMES + tuple(PROFILE_ALIASES)
MANIFEST_KEYS = frozenset({"format", "name", "description", "reference_set", "transcript_list", "wording"})
WORDING_FILES = ("transcripts", "hotspots", "tumour_suppressors", "kinase_domains_cds", "oncokb_fallback_fusions")


class Manifest(NamedTuple):
    """A profile's manifest: `name` is the profile's name with any alias resolved, `path` the file read and `data` its
    fields."""

    name: str
    path: str
    data: dict


class Profile(NamedTuple):
    """One profile's wording data. `canonical` is gene -> (transcript, reported transcript); `kinase_cds` holds the
    kinase domains in c. numbers (columns `gene transcript cds_from cds_to`, the numbers as ints, built from the hg19
    ranges by scripts/kinase_to_cds.py); `fallback_fusions` holds `A:B` names."""

    name: str
    canonical: dict
    panel: set
    hotspots: set
    tumour_suppressors: set
    kinase_cds: pd.DataFrame
    fallback_fusions: set


def read_list(path):
    """A list file with one name per line and no header, as the profile's gene lists are written."""
    return Path(path).read_text().splitlines()


def _table(rel):
    return pd.read_csv(hp.DataPath(rel), sep="\t", dtype=str, keep_default_na=False)


def read_manifest(name):
    """The named profile's manifest (an alias gives its profile's); an unknown name raises ValueError. A broken
    manifest (R11), or a wording file that does not exist, stops the run: `load_wording` reads every wording file, so
    checking them here keeps a run from meeting a missing one later."""
    if name not in CHOICES:
        raise ValueError("unknown profile %r; known profiles: %s" % (name, ", ".join(PROFILE_NAMES)))
    name = PROFILE_ALIASES.get(name, name)
    path, data = hp.ReadManifest("profiles/%s/profile.json" % name, MANIFEST_KEYS)
    if not (data["transcript_list"] is None or isinstance(data["transcript_list"], str)):
        raise SystemExit("iAnnotateSV: manifest %s: transcript_list is %r, expected null or a path"
                         % (path, data["transcript_list"]))
    wording = data["wording"]
    if wording is not None:
        hp.CheckKeys(wording, frozenset(("rules", "sha256") + WORDING_FILES), path, "wording")
        hp.CheckKeys(wording["sha256"], frozenset(WORDING_FILES), path, "wording.sha256")
        if wording["rules"] != "msk":
            raise SystemExit("iAnnotateSV: manifest %s: wording.rules is %r, expected 'msk'" % (path, wording["rules"]))
        for field in WORDING_FILES:
            hp.ManifestFile(path, "wording." + field, wording[field])
    return Manifest(name, path, data)


def load_wording(manifest):
    """The wording data of a profile's manifest (from `read_manifest`), None for a profile without wording."""
    wording = manifest.data["wording"]
    if wording is None:
        return None
    transcripts = _table(wording["transcripts"])
    return Profile(
        name=manifest.name,
        canonical=dict(zip(transcripts["Gene"],
                           zip(transcripts["Transcripts"], transcripts["Reported_Transcript"]))),
        panel=set(transcripts["Gene"][transcripts["IsPanel"] == "1"]),
        hotspots=set(read_list(hp.DataPath(wording["hotspots"]))),
        tumour_suppressors=set(read_list(hp.DataPath(wording["tumour_suppressors"]))),
        kinase_cds=_table(wording["kinase_domains_cds"]).astype({"cds_from": int, "cds_to": int}),
        fallback_fusions=set(_table(wording["oncokb_fallback_fusions"])["fusion"]),
    )


def load_profile(name):
    """The named profile's wording data, None for a profile without wording; an unknown name raises ValueError."""
    return load_wording(read_manifest(name))
