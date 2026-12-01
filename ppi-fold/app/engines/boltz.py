from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np

from .base import Engine, find_one


class BoltzEngine(Engine):
    key = "boltz"
    label = "Boltz-2"
    description = ("Open-source AlphaFold3-class co-folding model (MIT licence). "
                   "Runs on GPU; CPU works for small complexes but is slow.")
    binary = "boltz"
    env_var = "PPIFOLD_BOLTZ_CMD"
    install_hint = "pip install boltz   (see https://github.com/jwohlwend/boltz)"
    options = [
        {"name": "accelerator", "label": "Device", "type": "select",
         "choices": ["gpu", "cpu"], "default": "gpu"},
        {"name": "use_potentials", "label": "Inference-time steering potentials",
         "type": "bool", "default": False},
    ]

    def build(self, job: dict, workdir: Path) -> list[str]:
        o = job["options"]
        seqs = job["sequences"]
        lines = ["version: 1", "sequences:"]
        for chain in ("A", "B"):
            lines += ["  - protein:", f"      id: {chain}", f"      sequence: {seqs[chain]}"]
            if o.get("msa") != "server":
                lines.append("      msa: empty")
        (workdir / "input.yaml").write_text("\n".join(lines) + "\n")
        cmd = self.command_prefix() + [
            "predict", "input.yaml", "--out_dir", "out",
            "--diffusion_samples", str(o.get("samples", 5)),
            "--recycling_steps", str(o.get("recycles", 3)),
            "--seed", str(o.get("seed", 42)),
            "--output_format", "pdb", "--write_full_pae",
            "--accelerator", o.get("accelerator", "gpu"),
        ]
        if o.get("msa") == "server":
            cmd.append("--use_msa_server")
        if o.get("use_potentials"):
            cmd.append("--use_potentials")
        if o.get("cache_dir"):
            cmd += ["--cache", o["cache_dir"]]
        return cmd

    def collect(self, job: dict, workdir: Path) -> list[dict]:
        models = []
        structs = find_one(workdir / "out", "*_model_*.pdb") + find_one(workdir / "out", "*_model_*.cif")
        for s in structs:
            m = re.search(r"_model_(\d+)\.(pdb|cif)$", s.name)
            if not m:
                continue
            k = int(m.group(1))
            stem = s.name[: m.start()]
            conf = s.parent / f"confidence_{stem}_model_{k}.json"
            pae_f = s.parent / f"pae_{stem}_model_{k}.npz"
            scores = json.loads(conf.read_text()) if conf.exists() else {}
            pae = np.load(pae_f)["pae"] if pae_f.exists() else None
            pair = scores.get("pair_chains_iptm") or {}
            try:
                scores["chain_pair_iptm"] = float(pair["0"]["1"])
            except (KeyError, TypeError):
                pass
            models.append({"rank": k + 1, "structure": s, "scores": scores, "pae": pae})
        models.sort(key=lambda m: m["rank"])
        return models
