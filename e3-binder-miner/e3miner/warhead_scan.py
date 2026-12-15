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
}

# Compile each pattern once. Patterns are already authored in the canonical
# (lower-case letters only, plus regex metacharacters) alphabet, so they are
# compiled directly — NOT passed through canon(), which would strip the regex
# metacharacters themselves.
_PREP: dict[str, list[tuple[str, bool, list[re.Pattern]]]] = {
    e3: [(lab, primary, [re.compile(p) for p in pats])
         for lab, primary, pats in sigs]
    for e3, sigs in _SIGNATURES.items()
}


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
    """Every warhead sub-signature whose pattern appears in `text`."""
    c = canon(text)
    out: list[WarheadHit] = []
    for e3, sigs in _PREP.items():
        for lab, primary, pats in sigs:
            if any(p.search(c) for p in pats):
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
