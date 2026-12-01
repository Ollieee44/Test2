"""Pseudo-engine for analysing an existing prediction or experimental structure."""
from __future__ import annotations

import io
import json
from pathlib import Path

import numpy as np

from .base import Engine


def load_pae(path: Path) -> tuple[np.ndarray | None, dict]:
    """Read PAE (and any scalar scores) from AF2/AF3/ColabFold JSON or Boltz/NumPy files."""
    scores: dict = {}
    name = path.name.lower()
    if name.endswith(".npz"):
        z = np.load(path)
        for key in ("pae", "predicted_aligned_error"):
            if key in z:
                return np.asarray(z[key], dtype=float), scores
        return None, scores
    if name.endswith(".npy"):
        return np.load(path).astype(float), scores
    d = json.loads(path.read_text())
    if isinstance(d, list) and d:
        d = d[0]
    for k in ("iptm", "ptm", "ranking_score", "confidence_score"):
        if isinstance(d.get(k), (int, float)):
            scores[k] = float(d[k])
    for key in ("pae", "predicted_aligned_error"):
        if key in d:
            return np.asarray(d[key], dtype=float), scores
    return None, scores


class ImportEngine(Engine):
    key = "import"
    label = "Analyse existing structure"
    description = "Upload a predicted or experimental complex for interface analysis."

    def status(self) -> dict:
        s = super().status()
        s["available"] = True
        return s
