"""The MSK profile: the gene lists and canonical transcripts that sv_annotator's wording depends on."""
from pathlib import Path
from typing import NamedTuple

import pandas as pd

import helper as hp

PROFILE_NAMES = ("msk", "none")


class Profile(NamedTuple):
    """One profile's data. `canonical` is gene -> (transcript, reported transcript); `kinase_cds` holds the kinase
    domains in c. numbers (columns `gene transcript cds_from cds_to`, the numbers as ints, built from the hg19 ranges
    by scripts/kinase_to_cds.py); `fallback_fusions` holds `A:B` names."""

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


def load_profile(name):
    """The named profile, None for `none`; an unknown name raises ValueError."""
    if name not in PROFILE_NAMES:
        raise ValueError("unknown profile %r; known profiles: %s" % (name, ", ".join(PROFILE_NAMES)))
    if name == "none":
        return None
    folder = "profiles/%s/" % name
    transcripts = _table(folder + "canonical_transcripts.tsv")
    return Profile(
        name=name,
        canonical=dict(zip(transcripts["Gene"],
                           zip(transcripts["Transcripts"], transcripts["Reported_Transcript"]))),
        panel=set(transcripts["Gene"][transcripts["IsPanel"] == "1"]),
        hotspots=set(read_list(hp.DataPath(folder + "hotspots.txt"))),
        tumour_suppressors=set(read_list(hp.DataPath(folder + "tumour_suppressors.txt"))),
        kinase_cds=_table(folder + "kinase_domains_cds.tsv").astype({"cds_from": int, "cds_to": int}),
        fallback_fusions=set(_table(folder + "oncokb_fusions_2019-01.tsv")["fusion"]),
    )
