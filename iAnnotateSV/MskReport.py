"""The MSK profile's wording for one SV: sv_annotator's Note, Annotation, Position and oncokb_sv_type.

Ported from andurill/sv_annotator (commit de479f1, MIT, Copyright 2019 GowthamJ; the licence is in
licenses/sv_annotator-LICENSE.txt): `main/models.py` (`bkp.expand`, `sv.expand`), `main/annotation.py` and
`main/notes.py`. The wording is copied exactly, odd spacing included. What changed (spec section 2): every fact of a
breakpoint comes from one transcript and from fields, not from iAnnotateSV's site text (S1, S2); there is no VEP (S3);
kinase status is computed in a plain loop (S4), on kinase domains placed on the build in use (S5); EGFR vIII,
CTD and KDD come from the exon numbers (S6). Where sv_annotator raises, `report` returns four empty strings and logs
one warning.
"""
import logging
import os
import re
from dataclasses import dataclass

import Cytoband
import helper as hp
import SiteFacts as sf

logger = logging.getLogger(__name__)

EMPTY = ("", "", "", "")
SHORT_TYPE = {"DUPLICATION": "dup", "DELETION": "del", "INVERSION": "inv"}
ERG_NON_CANONICAL = "NM_004449"
SPECIAL_NOTES = {
    "KDD": "The EGFR rearrangement is a kinase domain duplication (KDD) alteration.",
    "vIII": "The EGFR rearrangement is a vIII alteration.",
    "CTD": "The EGFR rearrangement is a C-terminal domain (CTD) alteration.",
    "ERG": "The structural variant involves the ERG non-canonical transcript (NM_004449).",
}
CLINICAL_WARNING = (
    " Functional significance is undetermined and further testing to determine the presence or absence of a targetable"
    " oncogenic fusion involving %s is required. This sample has been nominated for further analysis using the Archer"
    " targeted RNAseq assay. Archer will be performed and reported under a separate accession number if additional"
    " material is available."
)


@dataclass
class Breakpoint:
    """One breakpoint on one transcript (S1): exon and intron numbers, `cdna`, `last_exon` (the last exon holding
    coding bases) and the coding bounds `cds_start` < `cds_end` (genomic) all come from that transcript; `kinase` is
    the gene's kinase domain (low, high) from `place_kinase_domains`, whatever the transcript (None: unknown, or not
    a kinase gene). `chrom` has no `chr`; `transcript` is the reported, unversioned name (None when the profile lists no
    transcript for the gene); `strand` is the transcript's (`''` without one); `zone` is iAnnotateSV's (0 intergenic,
    1 exon, 2 intron, 3 3'-UTR, 4 5'-UTR, 5 promoter); `cytoband` is `''` when no single band holds the position."""

    chrom: str
    pos: int
    gene: str
    transcript: str | None
    strand: str
    zone: int
    exon: int | None
    intron: int | None
    cdna: str
    cytoband: str
    last_exon: int | None
    cds_start: int | None
    cds_end: int | None
    kinase: tuple[int, int] | None


@dataclass
class Event:
    """One SV: `svtype` as `SiteFacts.sv_type` names it, `fusion` iAnnotateSV's fusion column text, `known_fusion`
    whether OncoKB (or the profile's fallback list) knows the `{A:B}` fusion."""

    svtype: str
    bkp1: Breakpoint
    bkp2: Breakpoint
    fusion: str
    known_fusion: bool


def make_breakpoint(chrom, pos, gene, tx, zone, bands, profile, kinases):
    """The Breakpoint at `chrom`:`pos` named after `gene`, on `tx` (one row of a reference table passed through
    `helper.ToOneBased`) with iAnnotateSV's `zone` on it, `bands` from `Cytoband.load`, `kinases` from
    `place_kinase_domains` on the same reference. With no `tx` (an intergenic breakpoint) or a gene the profile does
    not list, the breakpoint has no transcript model and its cDNA is the g. form; as in sv_annotator, its transcript is
    then the gene's reported canonical one (None for an unlisted gene). An RNA junction (zone 2 on an exon edge) gets
    the intron the edge faces."""
    chrom = hp.StripChr(chrom)
    canonical, reported = profile.canonical.get(gene, ("", None))
    kinase = kinases.get((gene, chrom))
    if tx is None or reported is None:
        return Breakpoint(chrom, pos, gene, reported, "", zone, None, None, sf.genomic(chrom, pos),
                          Cytoband.band_or_empty(bands, chrom, pos), None, None, None, kinase)
    name = hp.StripVersion(tx["#name"])
    exon, intron = sf.exon_intron(tx, pos)
    if zone == 2 and intron is None:
        # iAnnotateSV tests the genomic right edge first (AnnotateEachBreakpoint._edge_intron).
        intron = sf.exon_intron(tx, pos + 1)[1] or sf.exon_intron(tx, pos - 1)[1]
    try:
        last_exon, cds_start, cds_end = sf.coding_bounds(tx)
    except ValueError:  # a non-coding transcript
        last_exon = cds_start = cds_end = None
    # The profile looks a few genes up by another id (PRIM2: ENST00000607273.1) and reports the RefSeq one.
    transcript = reported if name in (hp.StripVersion(canonical), reported) else name
    cdna = sf.breakpoint_cdna(tx, chrom, pos)
    return Breakpoint(chrom, pos, gene, transcript, tx["strand"], zone, exon, intron, cdna,
                      Cytoband.band_or_empty(bands, chrom, pos), last_exon, cds_start, cds_end, kinase)


def functional_fusion(fusion):
    """Whether iAnnotateSV's `fusion` text calls the SV a fusion (`Protein Fusion` or `Transcript Fusion`)."""
    return fusion.startswith(("Protein Fusion", "Transcript Fusion"))


def fusion_partners(fusion):
    """(A, B) from the `{A:B}` of iAnnotateSV's fusion text, or None when it names no such pair."""
    match = re.search(r"\{([^{}:]+):([^{}:]+)\}", fusion)
    return match.groups() if match else None


def known_fusion(fusion, profile, live=None):
    """Whether the `{A:B}` fusion of iAnnotateSV's `fusion` text counts as known for the wording: OncoKB's `live`
    answer when there is one, else whether `A:B` is in the profile's fallback list (False when the text names no
    pair)."""
    if live is not None:
        return live
    partners = fusion_partners(fusion)
    return partners is not None and "%s:%s" % partners in profile.fallback_fusions


def report(event, profile):
    """(Note, Annotation, Position, oncokb_sv_type) for `event` under `profile`, sv_annotator's four columns; four
    empty strings, with one warning naming the SV, where sv_annotator raises."""
    try:
        return _Sv(event, profile).report()
    except _Gate as reason:
        logger.warning("MskReport: %s: the MSK profile columns are empty: %s", _name(event), reason)
        return EMPTY


class _Gate(Exception):
    """sv_annotator raises here, so the profile columns stay empty."""


def _name(event):
    return hp.SvName(event.bkp1.chrom, event.bkp1.pos, event.bkp2.chrom, event.bkp2.pos)


def place_kinase_domains(ref, profile, set_table=None):
    """The profile's kinase domains on the build in use (S5): {(gene, chrom without `chr`): (low, high)} genomic bases,
    each from the c. numbers on the kinase table's own transcript, found without its version in `ref` (a reference
    table passed through `helper.ToOneBased`), the first row per chromosome. When `ref` lacks one of those transcripts
    (an Ensembl table), the domains are also placed on the set's table (R9): `set_table`, the reference set's table for
    the build relative to the data folder, read through `helper.DataPath` only then; `ref` wins where both place a
    gene. A genomic range depends only on the build, so either table places it. A gene placed on neither, or whose
    transcript is shorter than the range, is left out: its domain is unknown, and `report` leaves the profile columns
    empty for an SV that needs it. A set's table that is missing or a Git LFS pointer (a clone without LFS) is skipped
    with one warning, never an error (`_shipped_table`). Called once per run."""
    kinase = profile.kinase_cds.assign(name=profile.kinase_cds["transcript"].map(hp.StripVersion))
    placed = _place_kinase_domains(ref, kinase)
    missing = set(kinase["name"]) - set(ref["#name"].map(hp.StripVersion))
    shipped = _shipped_table(set_table) if set_table and missing else None
    if shipped is not None:
        placed = {**_place_kinase_domains(shipped, kinase), **placed}
    return placed


def _shipped_table(rel):
    """The set's table at `rel` (relative to the data folder, through `helper.DataPath`) passed through
    `helper.ToOneBased`, or None with one warning naming the file when it is missing or a Git LFS pointer: the run goes
    on, and an SV that needs a domain only that table would place gets empty profile columns (`report`)."""
    try:
        path = hp.DataPath(rel)
    except RuntimeError as error:  # a Git LFS pointer; the message names the file and the git lfs pull that fetches it
        logger.warning("MskReport: kinase domains not placed from the build's RefSeq table: %s", error)
        return None
    if not os.path.isfile(path):
        logger.warning("MskReport: kinase domains not placed from the build's RefSeq table: %s does not exist; "
                       "reinstall iAnnotateSV or pass -rf a table that has the kinase transcripts", path)
        return None
    return hp.ToOneBased(hp.ReadFile(path))


def _place_kinase_domains(ref, kinase):
    """`place_kinase_domains` on `ref` alone; `kinase` is the profile's table with the unversioned `name`."""
    names = ref["#name"].map(hp.StripVersion)
    placed = {}
    for _, tx in ref[names.isin(set(kinase["name"]))].iterrows():
        row = kinase[kinase["name"] == hp.StripVersion(tx["#name"])].iloc[0]
        key = (row["gene"], hp.StripChr(tx["chrom"]))
        if key in placed:
            continue
        try:
            placed[key] = tuple(sorted(int(sf.genomic_from_cds(tx, n)) for n in (row["cds_from"], row["cds_to"])))
        except ValueError:  # the build's transcript is shorter than the range
            pass
    return placed


class _Bkp:
    """sv_annotator's `bkp` after `expand`: one Breakpoint, its profile flags, and what the notes fill in: `exon`,
    `intron`, `site` as text (`''` unknown), `sites` (the genomic span of the gene the SV keeps or removes) and
    `entire_kinase` (1 the whole kinase domain is in `sites`, -1 part of it, 0 none, None unknown)."""

    def __init__(self, bp, profile):
        self.bp, self.gene, self.transcript, self.strand = bp, bp.gene, bp.transcript, bp.strand
        self.is_coding = bp.cdna.startswith("c.")
        self.is_panel = bp.gene in profile.panel
        self.is_tumour_suppressor = bp.gene in profile.tumour_suppressors and self.is_panel and self.is_coding
        self.is_hotspot = bp.gene in profile.hotspots and self.is_coding
        self.is_kinase = bp.gene in set(profile.kinase_cds["gene"]) and self.is_coding
        self.exon = self.intron = self.site = self.lastexon = ""
        self.sites = self.entire_kinase = None

    def panel_coding(self):
        return self.is_panel and self.is_coding


class _Sv:
    """sv_annotator's `sv`: `expand` (`main/models.py`), then `report` runs `main/annotation.py` and `main/notes.py`."""

    def __init__(self, event, profile):
        self.name, self.svtype, self.fusion_text = _name(event), event.svtype, event.fusion
        b1, b2 = self.b1, self.b2 = _Bkp(event.bkp1, profile), _Bkp(event.bkp2, profile)
        if not (b1.is_panel or b2.is_panel):
            raise _Gate("neither gene is on the panel")
        if not (b1.panel_coding() or b2.panel_coding()):
            raise _Gate("no breakpoint is both on the panel and coding")
        self.intragenic = b1.gene == b2.gene and b1.is_coding and b2.is_coding
        if self.intragenic and b1.transcript != b2.transcript:
            # Not in sv_annotator, whose list gives a gene one transcript: iAnnotateSV picks each breakpoint's own
            # (D16), and a Note on two isoforms of one gene contradicts itself.
            raise _Gate("both breakpoints are coding in %s but on two of its transcripts (%s, %s); pass -c with one "
                        "transcript of the gene that covers both" % (b1.gene, b1.transcript, b2.transcript))
        self.fusion = functional_fusion(event.fusion) and b1.is_coding and b2.is_coding
        self.known = self.fusion and event.known_fusion
        if self.fusion:
            partners = fusion_partners(event.fusion)
            if partners not in ((b1.gene, b2.gene), (b2.gene, b1.gene)):
                raise _Gate("the fusion text does not name the two breakpoint genes")
            self.fp1, self.fp2 = (b1, b2) if partners == (b1.gene, b2.gene) else (b2, b1)
        # Partner order: the lower-numbered chromosome first and X or Y second; an intragenic SV on a minus-strand
        # gene swaps its breakpoints, so input in genomic order is read 5' first.
        chrom1, chrom2 = b1.bp.chrom, b2.bp.chrom
        later = (chrom1.isdigit() and chrom2.isdigit() and int(chrom1) > int(chrom2)) or chrom1 in ("X", "Y")
        if (self.svtype == "TRANSLOCATION" and later) or (self.intragenic and b1.strand == "-"):
            self.p1, self.p2 = b2, b1
        elif self.fusion:
            self.p1, self.p2 = self.fp1, self.fp2
        else:
            self.p1, self.p2 = b1, b2
        self.both = all(p.panel_coding() for p in (self.p1, self.p2))

    def named(self):
        """The breakpoints the Annotation names, in sv_annotator's order of tests."""
        if self.fusion:
            return [self.fp1, self.fp2]
        if self.both:
            return [self.p1] if self.intragenic else [self.p1, self.p2]
        return [self.p1] if self.p1.panel_coding() else [self.p2]

    def same_intron(self):
        return bool(self.p1.intron) and self.p1.intron == self.p2.intron

    def report(self):
        """`get_variant_annotation`, then `get_notes`."""
        self.annotation = self.annotate()
        self.exons_involved()
        for b in (self.b1, self.b2):  # S4: a plain loop, never a lazy map
            self.kinase_status(b)
        self.override_fusion()
        opening = self.prefix()
        note = opening + self.exons + self.bkpsites + self.misc() + self.significance()
        position = self.position(note, opening)
        special = self.special()
        egfr = special in ("vIII", "KDD", "CTD")
        if egfr:
            note = SPECIAL_NOTES[special]
        elif special == "ERG":
            note += " " + SPECIAL_NOTES["ERG"]
        elif special == "CDKN2A":
            note += self.cdkn2a()
        return "Note: " + note, self.annotation, position, "FUSION" if self.known else special if egfr else ""

    def annotate(self):
        """`main/annotation.py`: `get_translocation` and `get_other_svs`."""
        kind = "fusion" if self.known else "rearrangement"
        named = self.named()
        head = " - ".join("%s (%s)" % (b.gene, b.transcript) for b in named) + " %s: " % kind
        p1, p2 = self.p1, self.p2
        if self.svtype == "TRANSLOCATION":
            if not (p1.bp.cytoband and p2.bp.cytoband):
                raise _Gate("no single cytoband holds a breakpoint")
            return head + "t(%s;%s)(%s;%s)(chr%s:g.%s::chr%s:g.%s)" % (p1.bp.chrom, p2.bp.chrom, p1.bp.cytoband,
                                                                       p2.bp.cytoband, p1.bp.chrom, p1.bp.pos,
                                                                       p2.bp.chrom, p2.bp.pos)
        short = SHORT_TYPE[self.svtype]
        if len(named) == 2:
            return head + "%s:%s_%s:%s%s" % (named[0].bp.cdna, named[0].gene, named[1].bp.cdna, named[1].gene, short)
        if self.intragenic:
            return head + "%s_%s%s" % (p1.bp.cdna, p2.bp.cdna, short)
        other = p2 if named[0] is p1 else p1
        return head + "%s:%s_%s%s" % (named[0].bp.cdna, named[0].gene, sf.genomic(other.bp.chrom, other.bp.pos),
                                      short)

    def bkp_info(self, b, orientation, fusion=0):
        """`get_bkp_info` on fields: the exon the SV keeps and the gene's span it keeps or removes. Type 1 keeps the
        breakpoint to the coding end, type 2 the coding start to the breakpoint; an intron k keeps exon k + 1 (type 1)
        or exon k (type 2); `firstexon` is always 1, as in sv_annotator (IMPACT practice)."""
        if b.bp.last_exon is None:
            raise _Gate("a coding breakpoint has no transcript model")
        if (b.bp.zone == 1 and b.bp.exon is None) or (b.bp.zone == 2 and b.bp.intron is None):
            raise _Gate("the transcript gives no %s number at %s:%s" % ("exon" if b.bp.zone == 1 else "intron",
                                                                       b.bp.chrom, b.bp.pos))
        b.lastexon = str(b.bp.last_exon)
        start, stop = (b.bp.cds_start, b.bp.cds_end) if b.strand == "+" else (b.bp.cds_end, b.bp.cds_start)
        kind = (1 if orientation == 2 else 2) if fusion else (1 if (b.strand == "+") == (orientation == 1) else 2)
        b.exon = b.intron = b.site = ""
        if b.bp.zone == 1:
            b.exon = str(b.bp.exon)
            b.site = "exon " + b.exon
        elif b.bp.zone == 2:
            b.intron = str(b.bp.intron)
            b.exon = str(b.bp.intron + 1 if kind == 1 else b.bp.intron)
            b.site = "intron " + b.intron
        elif b.transcript == ERG_NON_CANONICAL and fusion == 1:
            # Unreachable as ported: a coding site always has zone 1 or 2. Kept from sv_annotator; the owner decides.
            b.exon, b.site, kind = "4", "intron 3", 1
            logger.warning("MskReport: %s: breakpoint attributes are estimated for %s:%s. Manual review required",
                           self.name, b.bp.chrom, b.bp.pos)
        else:
            return
        b.sites = (b.bp.pos, stop) if kind == 1 else (start, b.bp.pos)

    def exons_involved(self):
        """`get_exons_involved`: `exons` (the exons sentence), `bkpsites` and `exon_span` (the `exons A - B` of a
        one-gene sentence, which S6 reads instead of the Note)."""
        p1, p2 = self.p1, self.p2
        self.bkpsites, self.exon_span = "", None
        if self.fusion:
            self.bkp_info(self.fp1, 1, 1)
            self.bkp_info(self.fp2, 2, 1)
            self.bkpsites = self.bkpsite_note(self.fp1, self.fp2)
            self.exons = "%s %s %s %s %s." % (self.fp1.gene, _exon_text(_exon_span(self.fp1, 3)),
                                              "and" if self.known else "to", self.fp2.gene,
                                              _exon_text(_exon_span(self.fp2, 4)))
        elif self.both:
            orders = (2, 1) if self.intragenic and p1.strand != "+" else (1, 2)
            self.bkp_info(p1, orders[0])
            self.bkp_info(p2, orders[1])
            if self.svtype == "TRANSLOCATION":
                words = (p1.site, p2.site)
            elif self.intragenic:
                self.bkpsites = self.bkpsite_note(p1, p2)
                if self.same_intron():
                    self.exons = "intron %s." % p1.intron
                else:
                    self.exon_span = (p1.exon, p2.exon)
                    self.exons = _exon_text(self.exon_span) + "."
                p1.sites = p2.sites = (p1.bp.pos, p2.bp.pos)
                return
            else:
                self.bkpsites = self.bkpsite_note(p1, p2)
                words = (_exon_text(_exon_span(p1, 1)), _exon_text(_exon_span(p2, 2)))
            self.exons = "%s %s and %s %s." % (p1.gene, words[0], p2.gene, words[1])
        else:
            b, order = (p1, 1) if p1.panel_coding() else (p2, 2)
            self.bkp_info(b, order)
            if self.svtype == "TRANSLOCATION":
                self.exons = "%s." % b.site
            else:
                self.bkpsites = self.bkpsite_note(b, None)
                self.exon_span = _exon_span(b, order)
                self.exons = _exon_text(self.exon_span) + "."

    def bkpsite_note(self, b1, b2):
        """`get_bkpsite_note`: which breakpoints fall in an exon."""
        exonic = [b for b in (b1, b2) if b is not None and b.site.startswith("exon")]
        if len(exonic) == 2:
            if b1.gene != b2.gene:
                return " The breakpoints are within %s %s and %s %s." % (b1.gene, b1.site, b2.gene, b2.site)
            if b1.site == b2.site:
                return " The breakpoints are within %s." % b1.site
            return " The breakpoints are within %s and %s." % (b1.site, b2.site)
        if not exonic:
            return ""
        b = exonic[0]
        return " One of the breakpoints is within " + ("%s %s." % (b.gene, b.site) if self.fusion else "%s." % b.site)

    def kinase_status(self, b):
        """`get_kinase_status`: how much of the kinase domain lies in the breakpoint's `sites`."""
        if not b.is_kinase:
            return
        if b.bp.kinase is None:
            # Unknown is not absent: the Note would say the SV does not include the kinase domain.
            raise _Gate("the kinase domain of %s is unknown: neither the reference nor the build's shipped RefSeq table "
                        "has its kinase_domains_cds.tsv transcript; pass -rf a table that has it" % b.gene)
        if b.sites is None:
            logger.warning("MskReport: %s: cannot find the breakpoint site positions for %s", self.name, b.gene)
            return
        (low, high), (k_low, k_high) = sorted(b.sites), b.bp.kinase
        # sv_annotator's overlap is high - low of the shared span, so a span sharing one base counts as none.
        if min(high, k_high) - max(low, k_low) <= 0:
            b.entire_kinase = 0
        else:
            b.entire_kinase = 1 if low <= k_low and high >= k_high else -1

    def override_fusion(self):
        """`override_fusion`: a hotspot kinase partner decides known fusion from its kinase domain."""
        if not self.fusion:
            return
        hot = [b for b in (self.fp1, self.fp2) if b.is_kinase and b.is_hotspot]
        if any(b.entire_kinase == 1 for b in hot):
            self.known = True
            self.annotation = self.annotation.replace("rearrangement", "fusion")
            self.exons = self.exons.replace("to", "and")
        elif hot:
            self.known = False
            self.annotation = self.annotation.replace("fusion", "rearrangement")
            self.exons = self.exons.replace("and", "to")

    def prefix(self):
        """`get_prefix`: the Note's opening words, without the `(NM_…)` or `(ENST…)` transcripts (unversioned, as
        `make_breakpoint` names them)."""
        conj = " is an " if self.svtype == "INVERSION" or self.intragenic else " is a "
        head, svtype = "The " + self.annotation.split(":")[0], self.svtype.lower()
        if self.known:
            prefix = head + " involves "
        elif self.fusion:
            prefix = head + conj + svtype + " that results in a fusion of "
        elif self.intragenic:
            prefix = head + conj + "intragenic " + svtype + (" with breakpoints in " if self.same_intron() else " of ")
        elif self.svtype == "TRANSLOCATION":
            prefix = head + conj + svtype + (" with breakpoints in " if self.both else " with a breakpoint in ")
        else:
            prefix = head + conj + svtype + " of "
        return re.sub(r" \((?:NM_|ENST)[0-9]+\)", "", prefix, count=2)

    def misc(self):
        """`get_misc_notes`: frame and kinase sentence."""
        if self.svtype == "TRANSLOCATION" and not self.fusion:
            return ""
        frame = "is predicted to be in frame" if self.fusion and "in frame" in self.fusion_text else None
        kinase1, kinase2 = _kinase_note(self.p1), None if self.intragenic else _kinase_note(self.p2)
        if kinase1 and kinase2 and self.p1.entire_kinase == self.p2.entire_kinase:
            # sv_annotator strips the phrase from the second note with a regex, which leaves its gene.
            kinase1, kinase2 = kinase1.replace("domain", "domains").replace("a part", "parts"), self.p2.gene
        misc = " and ".join(text for text in (frame, kinase1, kinase2) if text)
        return " %s %s." % ("The fusion" if self.fusion else "The rearrangement", misc) if misc else ""

    def significance(self):
        """`functional_significance`."""
        if self.known:
            return ""
        hot = [p.gene for p in (self.p1, self.p2) if p.is_kinase and p.is_hotspot]
        if hot:
            # sv_annotator joins a Python 2 set; partner order is used here so the text is stable.
            return CLINICAL_WARNING % " and ".join(dict.fromkeys(hot))
        if self.svtype == "DELETION" and (self.b1.is_tumour_suppressor or self.b2.is_tumour_suppressor):
            return ""
        return " Functional significance is undetermined."

    def special(self):
        """The `special_cases` key: EGFR vIII, CTD or KDD from `exon_span` (S6), ERG, CDKN2A, or None."""
        if self.annotation.startswith("EGFR (NM_005228) rearrangement:"):
            first, last = self.exon_span or ("", "")
            if first == "2" and last == "7" and self.svtype != "DUPLICATION":
                return "vIII"
            # sv_annotator tests `exon1 in ("25")`, a substring test, so exons 2 and 5 match as well.
            if first in ("2", "5", "25") and last in ("26", "27", "28") and self.svtype != "DUPLICATION":
                return "CTD"
            if first == "18" and last in ("25", "26") and self.svtype == "DUPLICATION":
                return "KDD"
            return None
        if any(p.transcript == ERG_NON_CANONICAL and p.is_coding for p in (self.p1, self.p2)):
            return "ERG"
        return "CDKN2A" if "CDKN2A" in (self.p1.gene, self.p2.gene) else None

    def cdkn2a(self):
        """The CDKN2A isoform sentence, from the partners' transcripts; unresolved isoforms gate (one warning)."""
        transcripts = {p.transcript for p in (self.p1, self.p2) if isinstance(p.transcript, str)}
        if not transcripts:
            raise _Gate("the CDKN2A isoforms cannot be resolved")
        logger.warning("MskReport: %s: manual review required for variants involving CDKN2A", self.name)
        if len(transcripts) == 2:
            return " This variant affects both CDKN2Ap14ARF (NM_058195) and CDKN2Ap16INK4A (NM_000077) isoforms."
        if transcripts.pop() == "NM_058195":
            return (" This variant affects CDKN2Ap14ARF (NM_058195) isoform and may also affect CDKN2Ap16INK4A "
                    "(NM_000077) isoform.")
        return (" This variant affects CDKN2Ap16INK4A (NM_000077) isoform and may also affect CDKN2Ap14ARF "
                "(NM_058195) isoform.")

    def position(self, note, opening):
        """`get_position`: from the fusion partners, else the Note's first sentence without its opening words."""
        if self.fusion:
            return "%s exon %s to %s exon %s" % (self.fp1.gene, self.fp1.exon, self.fp2.gene, self.fp2.exon)
        # sv_annotator removes the opening words as a regex; they are removed as text here, which is the same for
        # every opening without regex characters.
        position = note.split(".")[0].replace(opening, "", 1)
        return re.sub(r"\bof \b|\binvolves \b|\bwith breakpoints in \b|\bwith a breakpoint in \b", "", position,
                      count=1)


def _exon_span(b, order):
    """`get_exon_order`'s exons, as text: from the breakpoint's exon to the last, or from exon 1 to it."""
    if (b.strand == "+" and order == 1) or (b.strand == "-" and order == 2) or order == 4:
        return b.exon, b.lastexon
    return "1", b.exon


def _exon_text(span):
    return "exon %s" % span[0] if span[0] == span[1] else "exons %s - %s" % span


def _kinase_note(b):
    """`get_kinase_note`."""
    if not b.is_kinase:
        return None
    if b.entire_kinase == 1:
        return "includes the kinase domain of %s" % b.gene
    if b.entire_kinase == -1:
        return "includes a part of the kinase domain of %s" % b.gene
    return "does not include the kinase domain of % s" % b.gene
