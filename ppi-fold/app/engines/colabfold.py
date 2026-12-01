from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np

from .base import Engine, find_one


class ColabFoldEngine(Engine):
    key = "colabfold"
    label = "ColabFold (AlphaFold2-Multimer)"
    description = ("LocalColabFold running AlphaFold2-Multimer v3. Uses the ColabFold MMseqs2 "
                   "server for MSAs (required for useful multimer predictions).")
    binary = "colabfold_batch"
    env_var = "PPIFOLD_COLABFOLD_CMD"
    install_hint = "Install LocalColabFold: https://github.com/YoshitakaMo/localcolabfold"
    options = [
        {"name": "model_type", "label": "Model", "type": "select",
         "choices": ["alphafold2_multimer_v3", "alphafold2_multimer_v2", "alphafold2_multimer_v1"],
         "default": "alphafold2_multimer_v3"},
        {"name": "amber", "label": "Amber relax top model", "type": "bool", "default": False},
        {"name": "templates", "label": "Use PDB templates", "type": "bool", "default": False},
    ]

    def build(self, job: dict, workdir: Path) -> list[str]:
        o = job["options"]
        seqs = job["sequences"]
        (workdir / "input.csv").write_text(f"id,sequence\ncomplex,{seqs['A']}:{seqs['B']}\n")
        n_models = max(1, min(5, int(o.get("samples", 5))))
        cmd = self.command_prefix() + [
            "input.csv", "out",
            "--model-type", o.get("model_type", "alphafold2_multimer_v3"),
            "--num-models", str(n_models),
            "--num-recycle", str(o.get("recycles", 3)),
            "--random-seed", str(o.get("seed", 42)),
        ]
        if o.get("msa") != "server":
            cmd += ["--msa-mode", "single_sequence"]
        if o.get("amber"):
            cmd += ["--amber", "--num-relax", "1"]
        if o.get("templates"):
            cmd.append("--templates")
        return cmd

    def collect(self, job: dict, workdir: Path) -> list[dict]:
        models = {}
        for s in find_one(workdir / "out", "complex_*rank_*.pdb"):
            m = re.search(r"rank_(\d+)", s.name)
            rank = int(m.group(1))
            relaxed = "_relaxed_" in s.name
            if rank in models and not relaxed:
                continue  # prefer relaxed structure where present
            tag = s.name.split("_rank_")[1].rsplit(".", 1)[0]
            tag = tag.replace("relaxed_", "").replace("unrelaxed_", "")
            sc = list(s.parent.glob(f"complex_scores_rank_{tag}.json")) or \
                 list(s.parent.glob(f"complex_scores_rank_{rank:03d}_*.json"))
            scores, pae = {}, None
            if sc:
                d = json.loads(sc[0].read_text())
                scores = {k: d[k] for k in ("ptm", "iptm") if k in d}
                if "pae" in d:
                    pae = np.asarray(d["pae"], dtype=float)
            models[rank] = {"rank": rank, "structure": s, "scores": scores, "pae": pae}
        return [models[k] for k in sorted(models)]
