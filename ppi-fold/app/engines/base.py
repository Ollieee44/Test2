"""Common interface for structure-prediction back-ends.

Each engine turns two protein sequences into a command line, runs it (the job
runner owns the subprocess), then collects the predicted models into a common
format: a list of dicts ``{"rank", "structure", "scores", "pae"}`` where
``structure`` is a path inside the job directory and ``pae`` is an N x N numpy
array over residues of chain A followed by chain B (or ``None``).
"""
from __future__ import annotations

import os
import shlex
import shutil
from pathlib import Path


class Engine:
    key = ""
    label = ""
    description = ""
    binary = ""            # executable looked up on PATH
    env_var = ""           # override, e.g. PPIFOLD_BOLTZ_CMD="conda run -n boltz boltz"
    install_hint = ""
    options: list[dict] = []   # engine-specific form fields (rendered by the UI)

    def command_prefix(self) -> list[str] | None:
        override = os.environ.get(self.env_var, "").strip() if self.env_var else ""
        if override:
            return shlex.split(override)
        path = shutil.which(self.binary)
        return [path] if path else None

    def status(self) -> dict:
        prefix = self.command_prefix()
        return {
            "key": self.key, "label": self.label, "description": self.description,
            "available": prefix is not None,
            "command": " ".join(prefix) if prefix else None,
            "env_var": self.env_var, "install_hint": self.install_hint,
            "options": self.options,
        }

    # --- to implement -------------------------------------------------------
    def build(self, job: dict, workdir: Path) -> list[str]:
        raise NotImplementedError

    def collect(self, job: dict, workdir: Path) -> list[dict]:
        raise NotImplementedError

    def environment(self, job: dict) -> dict:
        return {}


def find_one(root: Path, pattern: str) -> list[Path]:
    return sorted(root.rglob(pattern))
