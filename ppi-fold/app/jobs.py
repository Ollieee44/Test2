"""On-disk job store plus a background worker that runs one prediction at a time."""
from __future__ import annotations

import json
import os
import queue
import shutil
import signal
import subprocess
import threading
import time
import traceback
import uuid
from pathlib import Path

import numpy as np

from . import analysis
from .engines import ENGINES, load_pae

DATA_DIR = Path(os.environ.get("PPIFOLD_DATA", Path(__file__).resolve().parent.parent / "data"))
JOBS_DIR = DATA_DIR / "jobs"
ACTIVE = {"queued", "running", "analysing"}


def _now() -> float:
    return round(time.time(), 3)


class JobStore:
    def __init__(self, root: Path = JOBS_DIR):
        self.root = root
        self.root.mkdir(parents=True, exist_ok=True)
        self.lock = threading.RLock()

    def dir(self, job_id: str) -> Path:
        if not job_id.isalnum():
            raise KeyError(job_id)
        return self.root / job_id

    def get(self, job_id: str) -> dict:
        p = self.dir(job_id) / "job.json"
        if not p.exists():
            raise KeyError(job_id)
        with self.lock:
            return json.loads(p.read_text())

    def save(self, job: dict) -> None:
        d = self.dir(job["id"])
        d.mkdir(parents=True, exist_ok=True)
        tmp = d / "job.json.tmp"
        with self.lock:
            tmp.write_text(json.dumps(job, indent=1))
            tmp.replace(d / "job.json")

    def update(self, job_id: str, **fields) -> dict:
        with self.lock:
            job = self.get(job_id)
            job.update(fields)
            self.save(job)
            return job

    def create(self, **fields) -> dict:
        job_id = uuid.uuid4().hex[:12]
        job = {"id": job_id, "created": _now(), "status": "queued", "models": [],
               "error": None, "started": None, "finished": None, **fields}
        self.save(job)
        return job

    def list(self) -> list[dict]:
        out = []
        for p in self.root.glob("*/job.json"):
            try:
                out.append(json.loads(p.read_text()))
            except (OSError, json.JSONDecodeError):
                continue
        out.sort(key=lambda j: -j["created"])
        return out

    def delete(self, job_id: str) -> None:
        shutil.rmtree(self.dir(job_id), ignore_errors=True)


class Runner:
    def __init__(self, store: JobStore):
        self.store = store
        self.q: "queue.Queue[str]" = queue.Queue()
        self.procs: dict[str, subprocess.Popen] = {}
        self.cancelled: set[str] = set()
        self.thread = threading.Thread(target=self._loop, daemon=True)

    def start(self) -> None:
        # Recover from a restart: re-queue queued jobs, fail interrupted ones.
        for job in sorted(self.store.list(), key=lambda j: j["created"]):
            if job["status"] == "queued":
                self.q.put(job["id"])
            elif job["status"] in ("running", "analysing"):
                self.store.update(job["id"], status="failed", finished=_now(),
                                  error="Server stopped while the job was running.")
        self.thread.start()

    def submit(self, job_id: str) -> None:
        self.q.put(job_id)

    def cancel(self, job_id: str) -> None:
        self.cancelled.add(job_id)
        proc = self.procs.get(job_id)
        if proc and proc.poll() is None:
            try:
                os.killpg(proc.pid, signal.SIGTERM)
            except ProcessLookupError:
                pass
        job = self.store.get(job_id)
        if job["status"] in ACTIVE:
            self.store.update(job_id, status="cancelled", finished=_now())

    # ------------------------------------------------------------------ worker
    def _loop(self) -> None:
        while True:
            job_id = self.q.get()
            try:
                job = self.store.get(job_id)
            except KeyError:
                continue
            if job["status"] != "queued" or job_id in self.cancelled:
                continue
            try:
                self._run(job)
            except Exception as exc:  # noqa: BLE001 - report any failure to the UI
                tb = traceback.format_exc()
                with open(self.store.dir(job_id) / "log.txt", "a") as fh:
                    fh.write("\n" + tb)
                if job_id not in self.cancelled:
                    self.store.update(job_id, status="failed", finished=_now(), error=str(exc))

    def _run(self, job: dict) -> None:
        job_id = job["id"]
        workdir = self.store.dir(job_id)
        self.store.update(job_id, status="running", started=_now())
        if job["engine"] == "import":
            raw = [{"rank": 1, "structure": workdir / job["import"]["structure"],
                    "scores": {}, "pae": None}]
            if job["import"].get("pae"):
                pae, scores = load_pae(workdir / job["import"]["pae"])
                raw[0]["pae"], raw[0]["scores"] = pae, scores
            chains = (job["import"].get("chain_a"), job["import"].get("chain_b"))
            plddt = job["import"].get("bfactor_is_plddt", True)
        else:
            engine = ENGINES[job["engine"]]
            if engine.command_prefix() is None:
                raise RuntimeError(f"{engine.label} is not installed ({engine.install_hint})")
            cmd = engine.build(job, workdir)
            env = {**os.environ, **engine.environment(job)}
            with open(workdir / "log.txt", "a") as log:
                log.write("$ " + " ".join(cmd) + "\n\n")
                log.flush()
                proc = subprocess.Popen(cmd, cwd=workdir, stdout=log, stderr=subprocess.STDOUT,
                                        env=env, start_new_session=True)
                self.procs[job_id] = proc
                rc = proc.wait()
                self.procs.pop(job_id, None)
            if job_id in self.cancelled:
                return
            if rc != 0:
                raise RuntimeError(f"{engine.label} exited with code {rc}; see the log.")
            raw = engine.collect(job, workdir)
            if not raw:
                raise RuntimeError("The engine finished but no models were found in its output.")
            chains, plddt = ("A", "B"), True

        self.store.update(job_id, status="analysing")
        models_dir = workdir / "models"
        models_dir.mkdir(exist_ok=True)
        models = []
        for m in raw:
            rank = m["rank"]
            src = Path(m["structure"])
            dst = models_dir / f"model_{rank}{src.suffix.lower()}"
            if src.resolve() != dst.resolve():
                shutil.copyfile(src, dst)
            result, pae_ab = analysis.analyse(str(dst), chains[0], chains[1], pae=m["pae"],
                                              scores=m["scores"], bfactor_is_plddt=plddt)
            result["rank"] = rank
            result["scores"] = _jsonable(m["scores"])
            (models_dir / f"analysis_{rank}.json").write_text(json.dumps(result))
            entry = {"rank": rank, "structure": f"models/{dst.name}",
                     "metrics": {k: v for k, v in result["metrics"].items() if k != "verdict"},
                     "verdict": result["metrics"]["verdict"]["level"]}
            if pae_ab is not None:
                np.save(models_dir / f"pae_{rank}.npy", pae_ab.astype(np.float32))
                entry["pae"] = f"models/pae_{rank}.npy"
            models.append(entry)
        self.store.update(job_id, status="done", finished=_now(), models=models)


def _jsonable(d: dict) -> dict:
    out = {}
    for k, v in (d or {}).items():
        if isinstance(v, (np.floating, np.integer)):
            v = v.item()
        elif isinstance(v, np.ndarray):
            v = v.tolist()
        try:
            json.dumps(v)
        except TypeError:
            continue
        out[k] = v
    return out
