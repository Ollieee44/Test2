"""ChEMBL: every publication or patent from which ChEMBL curated a measured
activity against the ligase (i.e. documented binders), with compound counts."""

from __future__ import annotations

import logging
from collections import Counter

from ..models import BIOACTIVITY, Record
from . import uniprot_accessions

NAME = "chembl"
DESCRIPTION = "ChEMBL: papers/patents with measured binders of the ligase"
DEFAULT = True
log = logging.getLogger("e3miner.chembl")
API = "https://www.ebi.ac.uk/chembl/api/data"
MAX_PAGES = 40  # x1000 activities per batch of targets


# Target types that represent binding to the ligase itself. Protein-protein
# interaction targets (VHL:BRD4 etc.) are ternary-complex PROTAC assays — i.e.
# the ligase used as a handle — and are both off-topic for binder discovery and
# enormous in number (VHL has 200+), so they are excluded by default.
BINDER_TARGET_TYPES = {"SINGLE PROTEIN", "PROTEIN COMPLEX", "PROTEIN FAMILY",
                       "CHIMERIC PROTEIN", "PROTEIN COMPLEX GROUP"}


def targets_for(http, gene, include_ppi=False):
    """ChEMBL targets for the protein, restricted to those where activity means
    binding the ligase itself (single protein / complex), unless include_ppi."""
    out = []
    for acc in uniprot_accessions(http, gene):
        data = http.json(f"{API}/target.json", params={
            "target_components__accession": acc, "limit": 1000})
        for t in data.get("targets", []):
            if include_ppi or t.get("target_type") in BINDER_TARGET_TYPES:
                out.append(t)
    return out


def search(http, lig, cfg):
    genes = [lig.gene, *lig.extra_genes]
    tids = {}
    for g in genes:
        for t in targets_for(http, g):
            tids[t["target_chembl_id"]] = f'{t["pref_name"]} ({t["target_type"]})'
    if not tids:
        return
    docs: Counter = Counter()
    mols: dict[str, set] = {}
    doc_target: dict[str, str] = {}
    # Query activities for many targets at once (VHL alone has ~200 ternary
    # complex / PPI targets); cap the number of pages per batch.
    tlist = list(tids)
    for b in range(0, len(tlist), 20):
        batch = tlist[b:b + 20]
        url, params, pages = f"{API}/activity.json", {
            "target_chembl_id__in": ",".join(batch), "limit": 1000,
            "only": "document_chembl_id,molecule_chembl_id,target_chembl_id"}, 0
        while url and pages < MAX_PAGES:
            try:
                d = http.json(url, params=params)
            except Exception as e:   # ChEMBL 500s on deep offset paging of heavy
                log.warning("chembl activity paging stopped: %s", e)  # queries; keep
                break                # what we have and move to the next batch
            pages += 1
            for a in d.get("activities", []):
                did = a["document_chembl_id"]
                docs[did] += 1
                mols.setdefault(did, set()).add(a["molecule_chembl_id"])
                doc_target.setdefault(did, tids.get(a.get("target_chembl_id"), ""))
            nxt = (d.get("page_meta") or {}).get("next")
            url, params = (("https://www.ebi.ac.uk" + nxt) if nxt else None), None
    ids = [i for i, _ in docs.most_common(cfg.max_results)]
    for i in range(0, len(ids), 50):
        chunk = ids[i:i + 50]
        d = http.json(f"{API}/document.json", params={
            "document_chembl_id__in": ",".join(chunk), "limit": 50})
        for doc in d.get("documents", []):
            if cfg.since and doc.get("year") and doc["year"] < cfg.since:
                continue
            did = doc["document_chembl_id"]
            title = doc.get("title") or doc.get("description") or did
            pat = doc.get("patent_id") or ""
            if pat:
                url = f"https://patents.google.com/patent/{pat}/en"
            elif doc.get("doi"):
                url = f"https://doi.org/{doc['doi']}"
            else:
                url = f"https://www.ebi.ac.uk/chembl/document_report_card/{did}/"
            yield Record(
                title=title, url=url, source=NAME, kind=BIOACTIVITY, ligase=lig.key,
                date=str(doc.get("year") or ""), doi=doc.get("doi") or "",
                pmid=str(doc.get("pubmed_id") or ""), patent_number=pat,
                venue=doc.get("journal") or ("patent" if pat else doc.get("doc_type", "")),
                authors=(doc.get("authors") or "")[:300],
                snippet=(f"{len(mols[did])} compounds / {docs[did]} activities measured "
                         f"against {doc_target[did]} in ChEMBL. " + (doc.get("abstract") or ""))[:1500],
                extra_links=[f"https://www.ebi.ac.uk/chembl/document_report_card/{did}/"],
                extra={"n_compounds": len(mols[did]), "n_activities": docs[did],
                       "chembl_document": did},
            )
