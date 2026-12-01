from __future__ import annotations

import re
from pathlib import Path

import numpy as np

from .base import Engine, find_one


class ChaiEngine(Engine):
    key = "chai"
    label = "Chai-1"
    description = ("Chai Discovery's AF3-class co-folding model (Apache 2.0). "
                   "Needs a CUDA GPU (A100/H100 class recommended). The CLI does not write PAE, "
                   "so PAE-based scores (ipSAE, LIS, pDockQ2) are unavailable.")
    binary = "chai-lab"
    env_var = "PPIFOLD_CHAI_CMD"
    install_hint = "pip install chai_lab   (see https://github.com/chaidiscovery/chai-lab)"
    options = []

    def build(self, job: dict, workdir: Path) -> list[str]:
        o = job["options"]
        seqs = job["sequences"]
        fasta = "".join(f">protein|name={c}\n{seqs[c]}\n" for c in ("A", "B"))
        (workdir / "input.fasta").write_text(fasta)
        cmd = self.command_prefix() + [
            "fold", "input.fasta", "out",
            "--num-diffn-samples", str(o.get("samples", 5)),
            "--num-trunk-recycles", str(o.get("recycles", 3)),
            "--seed", str(o.get("seed", 42)),
        ]
        if o.get("msa") == "server":
            cmd.append("--use-msa-server")
        return cmd

    def collect(self, job: dict, workdir: Path) -> list[dict]:
        models = []
        for s in find_one(workdir / "out", "pred.model_idx_*.cif"):
            k = int(re.search(r"model_idx_(\d+)", s.name).group(1))
            sc_f = s.parent / f"scores.model_idx_{k}.npz"
            scores = {}
            if sc_f.exists():
                z = np.load(sc_f)
                for key in ("aggregate_score", "ptm", "iptm"):
                    if key in z:
                        scores[key] = float(np.asarray(z[key]).ravel()[0])
                if "has_inter_chain_clashes" in z:
                    scores["has_inter_chain_clashes"] = bool(np.asarray(z["has_inter_chain_clashes"]).ravel()[0])
                if "per_chain_pair_iptm" in z:
                    m = np.asarray(z["per_chain_pair_iptm"]).squeeze()
                    if m.ndim == 2 and m.shape[0] >= 2:
                        scores["chain_pair_iptm"] = float(m[0, 1])
            models.append({"structure": s, "scores": scores, "pae": None})
        # Chai numbers samples arbitrarily; rank by aggregate score
        models.sort(key=lambda m: -m["scores"].get("aggregate_score", 0))
        for i, m in enumerate(models):
            m["rank"] = i + 1
        return models
