"""ChEMBL: every publication or patent from which ChEMBL curated a measured
activity against the ligase (i.e. documented binders), with compound counts."""

from __future__ import annotations

from collections import Counter

from ..models import BIOACTIVITY, Record
from . import uniprot_accessions

NAME = "chembl"
DESCRIPTION = "ChEMBL: papers/patents with measured binders of the ligase"
DEFAULT = True
API = "https://www.ebi.ac.uk/chembl/api/data"
MAX_PAGES = 40  # x1000 activities per batch of targets


def targets_for(http, gene):
    """All ChEMBL targets containing the protein: the single protein plus
    complexes / protein-protein interaction targets (e.g. VHL:BRD4 ternary
    complex assays used for PROTACs)."""
    out = []
    for acc in uniprot_accessions(http, gene):
        data = http.json(f"{API}/target.json", params={
            "target_components__accession": acc, "limit": 1000})
        out += data.get("targets", [])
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
    for b in range(0, len(tlist), 60):
        batch = tlist[b:b + 60]
        url, params, pages = f"{API}/activity.json", {
            "target_chembl_id__in": ",".join(batch), "limit": 1000,
            "only": "document_chembl_id,molecule_chembl_id,target_chembl_id"}, 0
        while url and pages < MAX_PAGES:
            d = http.json(url, params=params)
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
