"""Layer-0 warhead scanner: flag a patent (or a single example) that *names* a
known E3-recruiter warhead, directly from its text — before any structure is
reconstructed.

Why this exists
---------------
Some degrader patents publish their example compounds as OCR-degraded,
deliberately obfuscated IUPAC names (injected spaces, ``v``->``y``, ``ii``->
``n``/``u``, ``I``->``l``, ``//``->H, garbled stereodescriptors, ...) and put
the activity table in as an image. Fully reconstructing those structures is
expensive and only partly succeeds. But a *warhead* is a conserved pharmacophore
that leaves a short, conserved NAME FRAGMENT ("hydroxypyrrolidin",
"2,6-dioxopiperidin", ...), and short fragments survive character-level garbling
far better than a whole 100-token name. So we canonicalise the text through the
same obfuscation-absorbing transform and substring-match a curated fragment
dictionary. This is cheap enough to run on every patent and is meant as a
FLAG FOR MANUAL VERIFICATION, not a structural claim — confirmation comes later
from reconstruction + mass check + the tiered SMARTS in ``chem.py``.

It intentionally tolerates some false positives (the point is not to miss an
important VHL/CRBN patent); every hit is a lead to verify, never a verdict.

Two normalisations, two signature tables
-----------------------------------------
``canon()`` strips digits (so ``piperidine-2,6-dione`` and a garbled
``piperidiiie 2 ,6 dione`` collapse to one token stream) — perfect for the
conserved IUPAC *warhead fragments* of VHL/CRBN/MDM2/IAP, where the digit is
noise. But it is useless for *named ligases/ligands* whose digit is the whole
identity: ``DCAF1`` and ``DCAF16`` both canonicalise to ``dcaf``, and
``KLHDC2`` to ``klhdc`` (indistinguishable from KLHDC3/KLHDC10). The emerging
E3s (KLHDC2, DCAF1, DCAF15, DCAF16, RNF114) mostly have *no* single conserved
warhead fragment — their recruiters are structurally diverse — so the reliable
textual signal is the named ligase or a named recruiter ligand. Those are
matched against ``canon_alnum()`` (digit-preserving) via ``_NAME_SIGNATURES``,
which keeps ``dcaf1`` vs ``dcaf16`` vs ``klhdc2`` distinct. Diverse-but-named
recruiters whose code is a letters+digits token (e.g. ``OICR-8268``,
``AMPTX-1``, ``E7820``) survive ``canon_alnum`` but NOT ``canon``.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Iterable

_LIGATURES = [("tli", "th"), ("pli", "ph"), ("cli", "ch")]


def canon(text: str) -> str:
    """Canonicalise text so a warhead name fragment still matches after the
    systematic obfuscations seen in degrader patents. Lower-cases, repairs the
    common OCR ligatures, applies the systematic ``v``->``y`` and ``ii``->``n``
    substitutions, then strips everything that is not a letter (digits, spaces,
    punctuation and stray OCR noise), collapsing e.g. ``piperidine-2,6-dione``
    and ``piperidiiie 2 ,6 dione`` to the same token stream."""
    s = text.lower()
    for a, b in _LIGATURES:
        s = s.replace(a, b)
    s = s.replace("v", "y")          # systematic v -> y
    s = s.replace("ii", "n")         # ii -> n / u (n is the common case)
    s = re.sub(r"[^a-z]", "", s)     # drop digits, spaces, punctuation, OCR noise
    return s


def canon_alnum(text: str) -> str:
    """Like :func:`canon` but KEEPS digits, so numbered entity names stay
    distinguishable (``DCAF1`` vs ``DCAF16``, ``KLHDC2``, ``OICR-8268``). Used
    ONLY for exact ligase/ligand *name* matching in ``_NAME_SIGNATURES``, where
    the digit carries the identity; the conserved IUPAC warhead fragments stay
    on :func:`canon`, where the digit is noise."""
    s = text.lower()
    for a, b in _LIGATURES:
        s = s.replace(a, b)
    s = s.replace("v", "y")          # systematic v -> y
    s = s.replace("ii", "n")         # ii -> n / u (n is the common case)
    s = re.sub(r"[^a-z0-9]", "", s)  # keep digits; drop spaces/punct/OCR noise
    return s


# E3 key -> list of (sub-signature label, is_primary, [regex patterns]).
# Patterns are matched (re.search) against the CANONICALISED text, i.e.
# lower-case letters only, so they must themselves be letters-only. The warhead
# cores allow a bounded run of letters between the two diagnostic pieces, so a
# later-generation analogue that inserts a substituent (e.g. the new VHL ligand's
# C2 heteroaryl, written "4-hydroxy-2-(aryl)pyrrolidin") still matches.
# `is_primary` marks a signature that is strong evidence on its own (the E3-contact
# core or a named ligand); non-primary signatures only corroborate (e.g. the VHL
# methyl-thiazole cap also occurs in unrelated chemistry).
_SIGNATURES: dict[str, list[tuple[str, bool, list[str]]]] = {
    "VHL": [
        ("hydroxyproline / 4-hydroxypyrrolidine core", True,
         [r"hydroxyprolin", r"hydroxy[a-z]{0,40}pyrrolidin"]),
        ("4-methylthiazole cap", False, [r"methylthiazol"]),
    ],
    "CRBN": [
        ("glutarimide / 2,6-dioxopiperidine", True,
         [r"dioxopiperidin", r"glutarimid", r"piperidinedione",
          r"piperidin[a-z]{0,6}dione"]),
        ("isoindolinone (lenalidomide-type)", True, [r"isoindolin"]),
        ("named IMiD", True, [r"thalidomid", r"lenalidomid", r"pomalidomid"]),
    ],
    "MDM2": [
        ("named MDM2 recruiter", True,
         [r"nutlin", r"idasanutlin", r"milademetan", r"navtemadlin"]),
    ],
    # Named IAP SMAC-mimetics only via distinctive letter-only names — ligand
    # codes that rely on digits (e.g. LCL161) cannot survive canon()'s
    # digit-stripping, so IAP is better confirmed structurally downstream.
    "IAP": [
        ("named IAP SMAC-mimetic", True, [r"birinapant", r"smacmimetic"]),
    ],
    # KLHDC2 recruiters are a diglycine C-end-degron *mimetic* chemotype. The
    # motif is real and conserved, but "diglycine"/"C-degron" also occur in
    # ordinary biochemistry prose, so it only CORROBORATES; a KLHDC2 flag needs
    # the named-ligase hit from _NAME_SIGNATURES below. (lit: Rusnac 2018 di-Gly
    # C-degron; Schulman SJ-series degron mimetics; Arvinas KLHDC2 degraders.)
    "KLHDC2": [
        ("diglycine C-degron mimetic (corroborating)", False,
         [r"diglycine", r"diglycyl",
          r"cend[a-z]{0,12}degron", r"cterminal[a-z]{0,12}degron", r"cdegron"]),
    ],
}

# Entity NAMES whose digit is the identity — matched against canon_alnum() so
# DCAF1/DCAF15/DCAF16 and KLHDC2 stay distinct. For these emerging E3s there is
# usually no single conserved warhead fragment, so we key on the named ligase
# and on named recruiter ligands (letters+digits codes survive canon_alnum but
# not canon). Every pattern here is letters+digits only (no other punctuation),
# i.e. already in the canon_alnum alphabet. is_primary: a named ligase or a
# named, published recruiter ligand is strong evidence on its own.
_NAME_SIGNATURES: dict[str, list[tuple[str, bool, list[str]]]] = {
    "KLHDC2": [
        ("KLHDC2 ligase named", True,
         [r"klhdc2", r"kelchdomaincontainingprotein2"]),
    ],
    # DCAF1 == VprBP (HIV-1 Vpr-binding protein); v->y makes "vprbp"->"yprbp".
    # dcaf1(?![0-9]) excludes DCAF11/DCAF15/DCAF16. (lit: OICR-8268/OICR-41103
    # WDR ligands, J Med Chem 2023; CYCA-117-70 covalent, PDB 7SSE.)
    "DCAF1": [
        ("DCAF1 / VprBP ligase named", True,
         [r"dcaf1(?![0-9])", r"yprbp", r"ypr[a-z]{0,6}bindingprotein"]),
        ("named DCAF1 ligand", True,
         [r"oicr8268", r"oicr41103", r"cyca11770"]),
    ],
    # DCAF16 covalent/targeted glues: no conserved warhead fragment (the reactive
    # electrophile is generic), so resolution is via the named ligase or a named
    # recruiter. (lit: AMPTX-1 BRD9 targeted glue, Nat Commun 2025; Cys58.)
    "DCAF16": [
        ("DCAF16 ligase named", True, [r"dcaf16"]),
        ("named DCAF16 recruiter", True, [r"amptx1"]),
    ],
    # DCAF15 aryl-sulfonamide molecular glues (RBM39 degraders).
    "DCAF15": [
        ("DCAF15 ligase named", True, [r"dcaf15"]),
        ("named DCAF15 aryl-sulfonamide molecular glue", True,
         [r"indisulam", r"tasisulam", r"e7820"]),
    ],
    # RNF114 covalent recruiter: the natural product nimbolide (letters-only, so
    # it also survives canon, but kept here with the ligase name).
    "RNF114": [
        ("RNF114 ligase named", True, [r"rnf114"]),
        ("named RNF114 covalent ligand", True, [r"nimbolide"]),
    ],
}

# Compile each pattern once. Patterns are already authored in the canonical
# (lower-case letters only, plus regex metacharacters) alphabet, so they are
# compiled directly — NOT passed through canon(), which would strip the regex
# metacharacters themselves.
def _compile(table: dict[str, list[tuple[str, bool, list[str]]]]
             ) -> dict[str, list[tuple[str, bool, list[re.Pattern]]]]:
    return {e3: [(lab, primary, [re.compile(p) for p in pats])
                 for lab, primary, pats in sigs]
            for e3, sigs in table.items()}


# Fragment signatures match the letters-only canon() stream; name signatures
# match the digit-preserving canon_alnum() stream.
_PREP = _compile(_SIGNATURES)
_PREP_ALNUM = _compile(_NAME_SIGNATURES)


_EXAMPLE_HEADING = re.compile(r"(?im)^\s*example\s+\d")


def split_examples(text: str) -> list[str]:
    """Split a patent's text into per-EXAMPLE blocks (each heading to the next).
    Text before the first EXAMPLE heading is dropped. If there are no headings,
    returns a single block with the whole text, so callers always get something
    to scan."""
    starts = [m.start() for m in _EXAMPLE_HEADING.finditer(text)]
    if not starts:
        return [text] if text.strip() else []
    starts.append(len(text))
    return [text[starts[i]:starts[i + 1]] for i in range(len(starts) - 1)]


@dataclass
class WarheadHit:
    e3: str          # E3 ligase key, e.g. "VHL"
    label: str       # which sub-signature matched
    primary: bool    # strong evidence on its own, vs corroborating only


def scan_text(text: str) -> list[WarheadHit]:
    """Every warhead / named-ligase sub-signature whose pattern appears in
    `text`. Warhead fragments are matched on the letters-only canon() stream;
    numbered ligase/ligand names on the digit-preserving canon_alnum() stream."""
    out: list[WarheadHit] = []
    for prep, stream in ((_PREP, canon(text)), (_PREP_ALNUM, canon_alnum(text))):
        for e3, sigs in prep.items():
            for lab, primary, pats in sigs:
                if any(p.search(stream) for p in pats):
                    out.append(WarheadHit(e3, lab, primary))
    return out


def scan_patent(text: str, example_blocks: Iterable[str] | None = None) -> dict:
    """Flag a patent from its text (and, if given, per-example blocks).

    Returns a dict:
      flagged            any primary warhead signature present anywhere
      e3                 sorted list of E3 keys with a primary hit
      signatures         sorted (e3, label, primary) tuples seen
      example_counts     {e3: n_blocks with a primary hit}  (only if blocks given)
      review_examples    {e3: [block indices]}              (only if blocks given)
    A `flagged` patent with few reconstructable structures is exactly the
    case a human should look at by hand.
    """
    sigs = scan_text(text)
    result: dict = {
        "flagged": any(h.primary for h in sigs),
        "e3": sorted({h.e3 for h in sigs if h.primary}),
        "signatures": sorted({(h.e3, h.label, h.primary) for h in sigs}),
    }
    if example_blocks is not None:
        counts: dict[str, int] = {}
        review: dict[str, list[int]] = {}
        for i, block in enumerate(example_blocks):
            for e3 in {h.e3 for h in scan_text(block) if h.primary}:
                counts[e3] = counts.get(e3, 0) + 1
                review.setdefault(e3, []).append(i)
        result["example_counts"] = counts
        result["review_examples"] = review
        if counts:
            result["flagged"] = True
    return result


def scan_document(text: str) -> dict:
    """Convenience: split `text` into EXAMPLE blocks and scan the whole document."""
    return scan_patent(text, split_examples(text))
