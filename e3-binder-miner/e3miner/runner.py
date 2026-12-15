"""Run every (source, ligase) search concurrently, score, merge, and collect a
coverage log so it is obvious which searches succeeded."""

from __future__ import annotations

import logging
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from urllib.parse import quote, quote_plus

from .http import Http
from .ligases import Ligase
from .models import Record, merge, score
from .sources import ALL, Config, europepmc, google_patents, pubmed

log = logging.getLogger("e3miner")


def _one(http, mod, lig, cfg):
    t0 = time.time()
    recs, err = [], ""
    try:
        for r in mod.search(http, lig, cfg):
            if not r.url:
                continue
            r.found_by = [mod.NAME]
            r.score = score(r, lig)
            recs.append(r)
    except Exception as e:  # keep partial results, report the failure
        err = f"{type(e).__name__}: {e}"[:300]
        log.warning("%s / %s failed: %s", mod.NAME, lig.key, err)
    return mod.NAME, lig.key, recs, err, round(time.time() - t0, 1)


def browse_links(lig: Ligase, cfg: Config) -> dict[str, str]:
    """Hand-off links that reproduce the searches in a browser."""
    return {
        "Europe PMC": "https://europepmc.org/search?query=" + quote(europepmc.build_query(lig, cfg)),
        "PubMed": "https://pubmed.ncbi.nlm.nih.gov/?term=" + quote_plus(pubmed.build_query(lig, cfg)),
        "Google Patents": google_patents.web_link(lig, cfg),
        "Google Scholar": "https://scholar.google.com/scholar?q=" + quote_plus(
            "(" + " OR ".join(f'"{t}"' for t in lig.terms) + ") (ligand OR binder OR PROTAC OR degrader)"),
        "RCSB PDB": f"https://www.rcsb.org/search?request=" + quote(
            '{"query":{"type":"terminal","service":"full_text","parameters":{"value":"'
            + lig.gene + ' ligand"}},"return_type":"entry"}'),
        "ChEMBL": f"https://www.ebi.ac.uk/chembl/g/#search_results/targets/query={quote(lig.gene)}",
    }


def run(ligases: list[Ligase], source_names: list[str], cfg: Config,
        cache_dir=None, workers: int = 8, progress=None):
    http = Http(cache_dir=cache_dir)
    mods = [ALL[s] for s in source_names]
    jobs, records, coverage = [], [], []
    with ThreadPoolExecutor(max_workers=workers) as ex:
        for lig in ligases:
            for m in mods:
                jobs.append(ex.submit(_one, http, m, lig, cfg))
        for i, f in enumerate(as_completed(jobs), 1):
            src, lk, recs, err, secs = f.result()
            records.extend(recs)
            coverage.append({"source": src, "ligase": lk, "hits": len(recs),
                             "error": err, "seconds": secs})
            if progress:
                progress(i, len(jobs), src, lk, len(recs), err)
    merged = merge(records)
    links = {l.key: browse_links(l, cfg) for l in ligases}
    return merged, coverage, links, len(records)


__all__ = ["run", "Record", "Config"]
