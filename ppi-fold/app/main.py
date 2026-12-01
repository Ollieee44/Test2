"""PPI Fold - local web app for co-folding two proteins and analysing the interface."""
from __future__ import annotations

import csv
import io
import json
import re
import urllib.error
import urllib.request
import zipfile
from pathlib import Path

import numpy as np
from fastapi import FastAPI, File, Form, HTTPException, UploadFile
from fastapi.responses import FileResponse, PlainTextResponse, Response
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel, Field

from . import analysis
from .engines import ENGINES
from .jobs import ACTIVE, JobStore, Runner
from .sequences import clean_sequence, sequence_warnings, validate_sequence

STATIC = Path(__file__).resolve().parent.parent / "static"
STRUCT_EXT = (".pdb", ".cif", ".mmcif", ".ent")
PAE_EXT = (".json", ".npz", ".npy")
MAX_UPLOAD = 200 * 1024 * 1024

store = JobStore()
runner = Runner(store)
app = FastAPI(title="PPI Fold")


@app.on_event("startup")
def _startup() -> None:
    runner.start()


# ------------------------------------------------------------------ models
class Options(BaseModel):
    samples: int = Field(5, ge=1, le=25)
    recycles: int = Field(3, ge=0, le=20)
    seed: int = Field(42, ge=0)
    msa: str = Field("server", pattern="^(server|none)$")
    accelerator: str = Field("gpu", pattern="^(gpu|cpu)$")
    use_potentials: bool = False
    model_type: str = "alphafold2_multimer_v3"
    amber: bool = False
    templates: bool = False


class JobRequest(BaseModel):
    name: str = ""
    engine: str
    sequence_a: str
    sequence_b: str
    name_a: str = "Protein A"
    name_b: str = "Protein B"
    options: Options = Options()


def _summary(job: dict) -> dict:
    best = job["models"][0] if job.get("models") else None
    return {k: job.get(k) for k in ("id", "name", "engine", "status", "created", "started",
                                    "finished", "error", "names", "lengths")} | {
        "best": {"metrics": best["metrics"], "verdict": best["verdict"]} if best else None}


# ------------------------------------------------------------------ engines / jobs
@app.get("/api/engines")
def engines():
    return [e.status() for e in ENGINES.values()]


@app.get("/api/jobs")
def list_jobs():
    return [_summary(j) for j in store.list()]


@app.post("/api/jobs")
def create_job(req: JobRequest):
    if req.engine not in ENGINES:
        raise HTTPException(400, f"unknown engine {req.engine!r}")
    engine = ENGINES[req.engine]
    if engine.command_prefix() is None:
        raise HTTPException(400, f"{engine.label} is not installed on this machine. {engine.install_hint}")
    a, b = clean_sequence(req.sequence_a), clean_sequence(req.sequence_b)
    errors = validate_sequence(a, req.name_a or "Protein A") + validate_sequence(b, req.name_b or "Protein B")
    if errors:
        raise HTTPException(400, "; ".join(errors))
    warnings = sequence_warnings(a, req.name_a) + sequence_warnings(b, req.name_b)
    name = req.name.strip() or f"{req.name_a or 'A'} + {req.name_b or 'B'}"
    job = store.create(
        name=name[:120], engine=req.engine, options=req.options.model_dump(),
        sequences={"A": a, "B": b},
        names={"A": (req.name_a or "Protein A")[:60], "B": (req.name_b or "Protein B")[:60]},
        lengths={"A": len(a), "B": len(b)}, warnings=warnings,
    )
    runner.submit(job["id"])
    return job


@app.post("/api/inspect")
async def inspect(structure: UploadFile = File(...)):
    """List the protein chains in an uploaded file so the user can pick two."""
    suffix = _suffix(structure.filename, STRUCT_EXT)
    data = await structure.read()
    import tempfile
    with tempfile.NamedTemporaryFile(suffix=suffix) as tmp:
        tmp.write(data)
        tmp.flush()
        try:
            st = analysis.load_structure(tmp.name)
        except Exception as exc:  # noqa: BLE001
            raise HTTPException(400, f"could not read structure: {exc}")
        chains = []
        for name in analysis.polymer_chains(st):
            ch = analysis.extract_chain(st, name, 1.0)
            chains.append({"name": name, "length": len(ch.residues), "sequence": ch.sequence})
    bmax = max((a.b_iso for ch in st[0] for r in ch for a in r), default=0)
    return {"chains": chains, "looks_like_prediction": bool(bmax <= 100 and _bfactors_look_like_plddt(st))}


def _bfactors_look_like_plddt(st) -> bool:
    # predictions have a single value per residue; crystal structures vary per atom
    varied = 0
    total = 0
    for ch in st[0]:
        for r in ch:
            vals = {round(a.b_iso, 2) for a in r}
            total += 1
            varied += len(vals) > 1
    return total > 0 and varied / total < 0.2


@app.post("/api/import")
async def import_structure(structure: UploadFile = File(...), pae: UploadFile | None = File(None),
                           name: str = Form(""), chain_a: str = Form(...), chain_b: str = Form(...),
                           name_a: str = Form(""), name_b: str = Form(""),
                           bfactor_is_plddt: bool = Form(True)):
    if chain_a == chain_b:
        raise HTTPException(400, "choose two different chains")
    s_suffix = _suffix(structure.filename, STRUCT_EXT)
    p_suffix = _suffix(pae.filename, PAE_EXT) if pae and pae.filename else None
    job = store.create(name=(name.strip() or Path(structure.filename).stem)[:120], engine="import",
                       options={}, sequences=None,
                       names={"A": name_a or f"Chain {chain_a}", "B": name_b or f"Chain {chain_b}"},
                       lengths=None, warnings=[], status="uploading")
    d = store.dir(job["id"])
    (d / f"upload{s_suffix}").write_bytes(await _read_limited(structure))
    imp = {"structure": f"upload{s_suffix}", "chain_a": chain_a, "chain_b": chain_b,
           "bfactor_is_plddt": bfactor_is_plddt, "filename": structure.filename}
    if p_suffix:
        (d / f"pae{p_suffix}").write_bytes(await _read_limited(pae))
        imp["pae"] = f"pae{p_suffix}"
    job["import"] = imp
    job["status"] = "queued"
    store.save(job)
    runner.submit(job["id"])
    return job


@app.get("/api/jobs/{job_id}")
def get_job(job_id: str):
    return _job_or_404(job_id)


@app.get("/api/jobs/{job_id}/log", response_class=PlainTextResponse)
def get_log(job_id: str, tail: int = 200):
    _job_or_404(job_id)
    p = store.dir(job_id) / "log.txt"
    if not p.exists():
        return ""
    lines = p.read_text(errors="replace").replace("\r", "\n").splitlines()
    return "\n".join(lines[-tail:])


@app.post("/api/jobs/{job_id}/cancel")
def cancel_job(job_id: str):
    _job_or_404(job_id)
    runner.cancel(job_id)
    return store.get(job_id)


@app.delete("/api/jobs/{job_id}")
def delete_job(job_id: str):
    job = _job_or_404(job_id)
    if job["status"] in ACTIVE:
        runner.cancel(job_id)
    store.delete(job_id)
    return {"deleted": job_id}


@app.post("/api/jobs/{job_id}/rerun")
def rerun_job(job_id: str):
    job = _job_or_404(job_id)
    if job["engine"] == "import":
        raise HTTPException(400, "imported structures cannot be re-run")
    req = JobRequest(name=job["name"] + " (re-run)", engine=job["engine"],
                     sequence_a=job["sequences"]["A"], sequence_b=job["sequences"]["B"],
                     name_a=job["names"]["A"], name_b=job["names"]["B"], options=Options(**job["options"]))
    return create_job(req)


@app.get("/api/jobs/{job_id}/models/{rank}/analysis")
def model_analysis(job_id: str, rank: int):
    p = _model_file(job_id, f"analysis_{rank}.json")
    return Response(p.read_bytes(), media_type="application/json")


@app.get("/api/jobs/{job_id}/models/{rank}/pae")
def model_pae(job_id: str, rank: int):
    p = _model_file(job_id, f"pae_{rank}.npy")
    pae = np.load(p)
    return {"n": int(pae.shape[0]), "max": float(pae.max()),
            "values": np.round(pae, 1).ravel().tolist()}


@app.get("/api/jobs/{job_id}/models/{rank}/structure")
def model_structure(job_id: str, rank: int):
    job = _job_or_404(job_id)
    m = next((m for m in job["models"] if m["rank"] == rank), None)
    if not m:
        raise HTTPException(404, "model not found")
    p = store.dir(job_id) / m["structure"]
    return FileResponse(p, media_type="chemical/x-pdb" if p.suffix == ".pdb" else "chemical/x-mmcif",
                        filename=f"{_slug(job['name'])}_model_{rank}{p.suffix}")


@app.get("/api/jobs/{job_id}/models/{rank}/interface.csv")
def interface_csv(job_id: str, rank: int):
    job = _job_or_404(job_id)
    res = json.loads(_model_file(job_id, f"analysis_{rank}.json").read_text())
    buf = io.StringIO()
    w = csv.writer(buf)
    w.writerow(["protein", "chain", "residue", "number", "plddt", "buried_sasa_A2", "partners", "interactions"])
    for side in ("A", "B"):
        for r in res["interface"][side]:
            w.writerow([job["names"][side], res["chains"][side]["name"], r["resname"], r["seqid"],
                        r["plddt"], r["bsa"], " ".join(r["partners"]), "; ".join(r["interactions"])])
    return Response(buf.getvalue(), media_type="text/csv", headers={
        "Content-Disposition": f'attachment; filename="{_slug(job["name"])}_model_{rank}_interface.csv"'})


@app.get("/api/jobs/{job_id}/models/{rank}/pymol.pml")
def pymol_script(job_id: str, rank: int):
    job = _job_or_404(job_id)
    res = json.loads(_model_file(job_id, f"analysis_{rank}.json").read_text())
    m = next(m for m in job["models"] if m["rank"] == rank)
    ca, cb = res["chains"]["A"]["name"], res["chains"]["B"]["name"]
    ia = "+".join(r["seqid"] for r in res["interface"]["A"]) or "none"
    ib = "+".join(r["seqid"] for r in res["interface"]["B"]) or "none"
    lines = [
        f"load {Path(m['structure']).name}, complex",
        "hide everything", "show cartoon", "set cartoon_transparency, 0.2",
        f"color skyblue, chain {ca}", f"color lightorange, chain {cb}",
        f"select iface_A, chain {ca} and resi {ia}", f"select iface_B, chain {cb} and resi {ib}",
        "show sticks, (iface_A or iface_B) and not name N+C+O",
        f"color marine, iface_A and elem C", f"color orange, iface_B and elem C",
    ]
    for k, hb in enumerate(res["hbonds"]):
        lines.append(f"distance hb{k}, chain {ca} and resi {hb['res_a']['seqid']} and name {hb['atom_a']}, "
                     f"chain {cb} and resi {hb['res_b']['seqid']} and name {hb['atom_b']}")
    if res["hbonds"]:
        lines += ["group hbonds, hb*", "color yellow, hbonds", "hide labels, hbonds"]
    lines += ["orient iface_A or iface_B"]
    return PlainTextResponse("\n".join(lines) + "\n", headers={
        "Content-Disposition": f'attachment; filename="{_slug(job["name"])}_model_{rank}.pml"'})


@app.get("/api/jobs/{job_id}/archive.zip")
def archive(job_id: str):
    job = _job_or_404(job_id)
    d = store.dir(job_id)
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        for p in d.rglob("*"):
            if p.is_file() and "msa" not in p.parts[-2:-1]:
                z.write(p, p.relative_to(d))
    return Response(buf.getvalue(), media_type="application/zip", headers={
        "Content-Disposition": f'attachment; filename="{_slug(job["name"])}_{job_id}.zip"'})


# ------------------------------------------------------------------ utilities
@app.get("/api/uniprot/{accession}")
def uniprot(accession: str):
    if not re.fullmatch(r"[A-Za-z0-9_\-]{3,20}", accession):
        raise HTTPException(400, "invalid accession")
    url = f"https://rest.uniprot.org/uniprotkb/{accession}.fasta"
    try:
        with urllib.request.urlopen(url, timeout=20) as r:
            text = r.read().decode()
    except urllib.error.HTTPError as e:
        raise HTTPException(404 if e.code in (400, 404) else 502, f"UniProt returned {e.code}")
    except (urllib.error.URLError, TimeoutError) as e:
        raise HTTPException(502, f"could not reach UniProt: {e}")
    header = text.splitlines()[0] if text else ""
    m = re.search(r"GN=(\S+)", header)
    return {"accession": accession, "header": header, "gene": m.group(1) if m else accession,
            "sequence": clean_sequence(text)}


def _job_or_404(job_id: str) -> dict:
    try:
        return store.get(job_id)
    except KeyError:
        raise HTTPException(404, "job not found")


def _model_file(job_id: str, name: str) -> Path:
    _job_or_404(job_id)
    p = store.dir(job_id) / "models" / name
    if not p.exists():
        raise HTTPException(404, "not available for this model")
    return p


def _suffix(filename: str | None, allowed) -> str:
    name = (filename or "").lower()
    if name.endswith(".gz"):
        raise HTTPException(400, "please decompress .gz files before uploading")
    for ext in allowed:
        if name.endswith(ext):
            return ".cif" if ext == ".mmcif" else ".pdb" if ext == ".ent" else ext
    raise HTTPException(400, f"unsupported file type: {filename} (expected {', '.join(allowed)})")


async def _read_limited(f: UploadFile) -> bytes:
    data = await f.read()
    if len(data) > MAX_UPLOAD:
        raise HTTPException(413, "file too large")
    return data


def _slug(s: str) -> str:
    return re.sub(r"[^A-Za-z0-9]+", "_", s).strip("_")[:60] or "job"


app.mount("/", StaticFiles(directory=STATIC, html=True), name="static")
