from __future__ import annotations

import re

AA = set("ACDEFGHIKLMNPQRSTVWY")
EXTRA = set("XUOBZJ")


def clean_sequence(text: str) -> str:
    """Accept raw sequence or FASTA (first record), strip whitespace/digits."""
    text = (text or "").strip()
    if text.startswith(">"):
        lines = text.splitlines()
        body = []
        for line in lines[1:]:
            if line.startswith(">"):
                break
            body.append(line)
        text = "".join(body)
    seq = re.sub(r"[\s\d*\-]", "", text).upper()
    return seq


def validate_sequence(seq: str, label: str) -> list[str]:
    errors = []
    if not seq:
        errors.append(f"{label}: sequence is empty")
        return errors
    bad = sorted(set(seq) - AA - EXTRA)
    if bad:
        errors.append(f"{label}: invalid characters {''.join(bad)}")
    if len(seq) < 5:
        errors.append(f"{label}: sequence is too short ({len(seq)} aa)")
    return errors


def sequence_warnings(seq: str, label: str) -> list[str]:
    w = []
    odd = sorted(set(seq) & EXTRA)
    if odd:
        w.append(f"{label}: contains non-standard letters {''.join(odd)}; some engines map these to X/UNK")
    if len(seq) > 1500:
        w.append(f"{label}: {len(seq)} aa is long; expect high GPU memory use")
    return w
