"""Classify, for each document, whether the E3 ligase is the *target* of the
chemistry (a new ligand/binder/inhibitor of the ligase itself) or merely a
*handle* — a known recruiter used to degrade some other protein (a VHL- or
CRBN-based PROTAC of BRD4, say). The latter dominate searches for VHL and CRBN
and are usually not what you want when hunting for ligase binders.

This is a transparent heuristic over the title and abstract/snippet only, so it
is a triage aid, not ground truth. Roles:

  target    the ligase is bound / inhibited / co-crystallised — keep
  handle    the ligase is used to degrade another named target — usually drop
  unclear   not enough signal either way (kept by default)

Structured sources (ChEMBL, BindingDB, PDB) are forced to `target`: they only
list a document when something was measured or solved *against the ligase*.
"""

from __future__ import annotations

import re

from .ligases import LIGASES, Ligase
from .models import (BIOACTIVITY, STRUCTURE, Record)

TARGET, HANDLE, LIST, UNCLEAR = "target", "handle", "list", "unclear"

# Every E3-ligase name in the catalogue, for spotting "selected from VHL, CRBN,
# MDM2, TRIM21, ..." boilerplate enumerations where the ligase is not exemplified.
_ALL_E3_TERMS = sorted(
    {t for l in LIGASES.values() for t in (l.gene, *l.terms, *l.extra_genes) if len(t) >= 4}
    | {"cereblon", "cIAP", "cIAP1", "cIAP2", "IAP", "RING", "HECT", "cullin"},
    key=len, reverse=True)
_E3_ANY_RE = re.compile(r"(?<![A-Za-z0-9])(?:" + "|".join(re.escape(t) for t in _ALL_E3_TERMS)
                        + r")(?![A-Za-z0-9])", re.I)
# Prophetic / generic enumeration cues that precede a boilerplate list.
ENUM_CUE_RE = re.compile(
    r"selected from|consisting of|such as|\bincluding\b|for example|\be\.?g\.?\b|"
    r"and the like|or the like|non-?limiting|may (?:be|comprise|include)|"
    r"can (?:be|comprise|include)|one or more|any (?:of|one)", re.I)

# E3 ligases routinely used as degradation handles: for these, a bare mention in
# a degrader paper is more likely "handle" than "target", so we need explicit
# target-discovery language to call them target.
ESTABLISHED_HANDLES = {"VHL", "CRBN", "cIAP1", "XIAP", "MDM2", "DCAF15", "DCAF16"}

# Known recruiter chemotypes / ligand names — naming one means a handle is in use.
HANDLE_LIGAND_RE = re.compile(
    r"\b(pomalidomide|lenalidomide|thalidomide|avadomide|iberdomide|"
    r"vh0?32|vh-?032|vh0?98|vh-?298|vhl-?1|vhl-?2|"
    r"\(s,r,s\)-ahpc|ahpc|lcl161|bestatin|nutlin|mv1|"
    r"imid|immunomodulatory imide|e3 (?:ubiquitin )?ligase ligand)\b", re.I)

# Phrases that frame the ligase as a recruiting handle.
HANDLE_PHRASE_RE = re.compile(
    r"e3[- ](?:ubiquitin[- ])?ligase[- ]binding moiety|"
    r"e3 binding moiety|ligase[- ]binding moiety|"
    r"recruiting ligand|degron tag|degradation tag|"
    r"\b(?:vhl|crbn|cereblon)[- ]based\b|"
    r"\b(?:vhl|crbn|cereblon)[- ]recruit", re.I)

# Target-discovery language (filled per-ligase with the ligase's own names).
TARGET_WORDS = (r"ligand|ligands|binder|binders|inhibitor|inhibitors|antagonist|"
                r"agonist|activator|modulator|binding (?:site|pocket|compound|mode)|"
                r"small[- ]molecule|chemical probe|fragment|molecular glue|glue")

# "degrader/degradation of <X>" where X is captured to test it is not the ligase.
DEGRADES_OTHER_RE = re.compile(
    r"\bdegrad(?:er|ers|ation|ing)\s+(?:of|the)\s+([A-Za-z0-9][A-Za-z0-9/-]{1,15})", re.I)
# Common proteins-of-interest that, if present as the thing degraded, confirm a handle.
KNOWN_POI_RE = re.compile(
    r"\b(BRD4|BRD9|BET|BTK|EGFR|ALK|AR |androgen receptor|ER |estrogen receptor|"
    r"BCL[- ]?2|BCL[- ]?xL|STAT3|STAT5|IRAK4|SMARCA[24]|KRAS|K-?Ras|FAK|"
    r"tau|alpha-?synuclein|BCR-?ABL|CDK[0-9]|MEK|RIPK2|TRK|PARP[0-9]?)\b")


# Another protein named, in the title, as the thing being degraded/targeted — the
# clearest sign the ligase is just the handle. We require a specific gene-like
# name (has an uppercase letter or digit), so generic objects ("nuclear proteins",
# "multimeric proteins", "the target") do not trigger it — which keeps genuine
# glue/ligand-discovery titles (e.g. "TRIM21-based molecular glue degrader of
# multimeric proteins") classified as target.
_OTHER_TARGET_RE = re.compile(
    r"(?:degrad(?:er|ers|ation|ing)\s+(?:of|the)\s+|\bPROTAC\w*\s+(?:of|targeting|against)\s+|"
    r"targeting\s+(?:the\s+)?|degraders?\s+(?:of|targeting)\s+)"
    r"([A-Za-z][A-Za-z0-9/.-]{1,18})"
    r"|([A-Za-z0-9][A-Za-z0-9/.-]{1,18})[- ](?:degrader|protac|degradation)", re.I)
_PROTEINISH = re.compile(r"[A-Z0-9]")
_NOT_PROTEIN = {"protein", "proteins", "target", "targets", "disease", "cancer", "tumor",
                "tumour", "multimeric", "nuclear", "oncogenic", "mutant", "aggregates",
                "misfolded", "pathogenic", "the", "various", "intracellular", "undruggable",
                "neurodegenerative", "aberrant", "pathological", "toxic", "a", "an", "selective",
                # degrader vocabulary — never the degraded protein itself
                "protac", "protacs", "degrader", "degraders", "glue", "glues", "bifunctional",
                "chimera", "chimeras", "chimeric", "compound", "compounds", "molecule",
                "molecules", "conjugate", "conjugates", "moiety", "warhead", "ligand",
                "ligands", "binder", "binders", "inhibitor", "inhibitors", "agent", "agents"}


def _degraded_other(title, lig_re):
    for m in _OTHER_TARGET_RE.finditer(title):
        x = (m.group(1) or m.group(2) or "").strip(".-/")
        if not x or x.lower() in _NOT_PROTEIN or lig_re.search(x) or _E3_ANY_RE.fullmatch(x):
            continue
        if _PROTEINISH.search(x) and not x.islower():   # gene-like, e.g. JNK1, MYC, SMARCA2
            return x
    return ""


def _lig_name_re(lig: Ligase):
    terms = [t for t in (lig.gene, lig.key, *lig.terms, *lig.extra_genes) if len(t) >= 3]
    alt = "|".join(re.escape(t) for t in sorted(set(terms), key=len, reverse=True))
    return re.compile(r"(?<![A-Za-z0-9])(?:" + alt + r")(?![A-Za-z0-9])", re.I)


def classify(rec: Record, lig: Ligase) -> tuple[str, str]:
    """Return (role, reason)."""
    if rec.kind in (STRUCTURE, BIOACTIVITY):
        return TARGET, "measured/solved against the ligase"

    # Structure-level evidence beats the text heuristic: a patent surfaced by
    # SureChEMBL substructure discovery demonstrably discloses this E3's recruiter
    # warhead, even when the ligase is named in no searchable field. Flag it as a
    # handle for manual verification (the full-text scan may refine the reason).
    disc_e3 = rec.extra.get("warhead_substructure_e3")
    if disc_e3 and disc_e3.upper() == lig.key.upper():
        if rec.extra.get("warhead_core_tier") == "provisional":
            prov = rec.extra.get("warhead_core_provenance") or "auto-derived"
            return HANDLE, (f"carries {disc_e3.upper()} recruiter warhead "
                            f"(SureChEMBL provisional {prov} core — review)")
        return HANDLE, (f"carries {disc_e3.upper()} recruiter warhead "
                        "(SureChEMBL substructure match — review)")

    title = rec.title or ""
    body = f"{rec.snippet} {rec.extra.get('keywords', '')}"
    lig_re = _lig_name_re(lig)
    lig_alt = lig_re.pattern[len(r"(?<![A-Za-z0-9])"):-len(r"(?![A-Za-z0-9])")]

    # STRONG target: the ligase is unambiguously the thing being drugged, or a
    # ligand *for it* is being discovered/optimised. Counts for every ligase.
    strong = re.compile(
        rf"(?<![A-Za-z0-9])(?:{lig_alt})(?![A-Za-z0-9])[ -]?(?:inhibitor|binder|antagonist|"
        rf"agonist|activator|modulator)s?|"
        rf"(?:bind(?:s|ing)?\s+(?:to\s+)?|inhibition of|targeting|target\w*\s+the\s+|"
        rf"antagoni\w+|activat\w+ of)\s*(?:the\s+)?(?:{lig_alt})(?![A-Za-z0-9])|"
        rf"(?<![A-Za-z0-9])(?:{lig_alt})(?![A-Za-z0-9])[ -]?(?:binding (?:site|pocket|mode|compound)|"
        rf"[- ]targeted)|"
        # discovery/optimisation of a ligand *for* the ligase
        rf"(?:design|synthesi\w+|discover\w+|optimi\w+|structure-based|sar|series|scaffold|"
        rf"fragment|co-?crystal|crystal structure|new|novel|improv\w+|potent|selective|"
        rf"first[- ]in[- ]class)\W+(?:[^.;:]{{0,30}})(?:{lig_alt})(?![A-Za-z0-9])\W+"
        rf"(?:ligand|binder|recruiter|chemotype)|"
        rf"(?:{lig_alt})(?![A-Za-z0-9])\W+(?:ligand|binder|recruiter)\W+(?:design|synthesi\w+|"
        rf"discover\w+|optimi\w+|sar|series|scaffold|development)|"
        # "ligands / inhibitors that bind (to Cys77 of) VHL"
        rf"(?:ligand|binder|inhibitor|compound|hit|fragment|glue)s?\s+(?:that\s+)?"
        rf"(?:[^.;:]{{0,25}})?(?:bind\w*|target\w*|inhibit\w*|engag\w*)\s+(?:to\s+)?"
        rf"(?:[^.;:]{{0,25}})?(?<![A-Za-z0-9])(?:{lig_alt})(?![A-Za-z0-9])|"
        rf"bind\w*\s+to\s+(?:[^.;:]{{0,30}})?(?<![A-Za-z0-9])(?:{lig_alt})(?![A-Za-z0-9])", re.I)
    ts = 2 * len(strong.findall(title)) + len(strong.findall(body))

    # WEAK target: a binder word merely adjacent to the ligase name. For
    # established handles this is NOT trusted ("VHL ligand" is the handle's name);
    # for emerging E3s it is meaningful (a new ligand for them is the point).
    near = re.compile(
        rf"(?<![A-Za-z0-9])(?:{lig_alt})(?![A-Za-z0-9])(?:[^.;:]{{0,30}})(?:{TARGET_WORDS})|"
        rf"(?:{TARGET_WORDS})(?:[^.;:]{{0,30}})(?<![A-Za-z0-9])(?:{lig_alt})(?![A-Za-z0-9])", re.I)
    tw = 2 * len(near.findall(title)) + len(near.findall(body))
    established = lig.key in ESTABLISHED_HANDLES
    t = ts if established else max(ts, tw)

    # degrader / PROTAC framing anywhere (a handle context for established E3s)
    degrader_ctx = re.search(
        r"\b(protac|degrader|degrading|degradation|molecular glue|bifunctional|chimera|"
        r"\btpd\b|targeted protein degrad)", title + " " + body, re.I)

    # handle signal
    h = 0
    reasons = []
    if HANDLE_LIGAND_RE.search(title):
        h += 2; reasons.append("names a known recruiter ligand")
    elif HANDLE_LIGAND_RE.search(body):
        h += 1; reasons.append("mentions a known recruiter ligand")
    if HANDLE_PHRASE_RE.search(title) or HANDLE_PHRASE_RE.search(body):
        h += 2; reasons.append("E3-ligase-binding-moiety framing")
    for txt, w in ((title, 2), (body, 1)):
        for other in DEGRADES_OTHER_RE.findall(txt):
            if not lig_re.search(other):
                h += w
                reasons.append(f"describes degrading '{other}'")
                break
    if KNOWN_POI_RE.search(title) or KNOWN_POI_RE.search(body):
        h += 1; reasons.append("names another target protein")

    # If the title names another protein as the thing being degraded, the ligase
    # is the handle — regardless of "<lig> ligand" phrasing in the text.
    other = _degraded_other(title, lig_re)
    if other and degrader_ctx:
        return HANDLE, f"title describes degrading/targeting '{other}', ligase is the handle"

    # Unambiguous target language wins.
    if ts > 0 and ts >= h:
        return TARGET, "the ligase itself is inhibited/bound, or a ligand for it is being designed"

    # An established handle (VHL, CRBN ...) named in a degrader/PROTAC context with
    # no target-discovery language is being used as a recruiter, not drugged.
    if established and degrader_ctx and ts == 0:
        if h:
            return HANDLE, "; ".join(dict.fromkeys(reasons))[:120]
        return HANDLE, "established E3 handle used in a degrader, no ligand-discovery language"

    # For an emerging (non-handle) E3, binder/ligand/glue language in the TITLE is
    # decisive: a new ligand or glue for it is the whole point, and body mentions
    # of what it degrades should not override that.
    if not established and (strong.search(title) or near.search(title)):
        return TARGET, "a ligand/binder/glue for this E3 ligase (named in the title)"

    # Boilerplate enumeration: the ligase is named only in the body, among several
    # other E3 ligases, in a "selected from / such as / may be" construction, with
    # no binder language of its own — a prophetic list, not an example.
    in_title = bool(lig_re.search(title))
    others = {m.group(0).lower() for m in _E3_ANY_RE.finditer(body)
              if not lig_re.search(m.group(0))}
    if not in_title and t == 0:
        if len(others) >= 2 and ENUM_CUE_RE.search(body):
            return LIST, f"named in a generic list of {len(others) + 1}+ E3 ligases, not exemplified"
        if len(others) >= 4:
            return LIST, f"named among {len(others) + 1}+ E3 ligases, not exemplified"

    if h >= 2 and h > t:
        return HANDLE, "; ".join(dict.fromkeys(reasons))[:120]
    if t > 0 and t >= h:   # weak target for an emerging E3 (a new ligand for it)
        return TARGET, "a ligand/binder for this (non-handle) E3 ligase"
    if h > t:
        return HANDLE, "; ".join(dict.fromkeys(reasons))[:120]
    if established:
        return UNCLEAR, "established handle; no target-discovery language found"
    return UNCLEAR, "no clear target/handle language"


def annotate(records: list[Record], lig_by_key: dict) -> None:
    for r in records:
        lig = lig_by_key.get(r.ligase)
        if lig is None:
            continue
        role, reason = classify(r, lig)
        r.role = role
        r.role_reason = reason
        # Rank targets first, then recruiters (handle: the E3 is used as a
        # recruiter warhead here — valuable for warhead discovery), then sink
        # boilerplate enumerations hardest.
        if role == HANDLE:
            r.score = round(max(0.0, r.score - 2.0), 1)
        elif role == LIST:
            r.score = round(max(0.0, r.score - 4.0), 1)
