"""RCSB PDB: experimental structures of the ligase bound to a small-molecule
ligand (buffer components, ions and common additives are ignored)."""

from __future__ import annotations

from ..models import STRUCTURE, Record

NAME = "pdb"
DESCRIPTION = "RCSB PDB: ligase structures with bound small molecules"
DEFAULT = True
SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
GRAPHQL = "https://data.rcsb.org/graphql"

# Crystallisation additives / ions / common cofactors that do not count as a "binder"
IGNORE = set("""HOH SO4 PO4 GOL EDO PEG PG4 PGE 1PE P6G ACT ACE DMS CL NA K MG ZN CA MN
NI CO CU FE CD IOD BR NO3 MPD TRS EPE MES HEPES IMD FMT TLA CIT MLI BME DTT SCN UNX UNL
NH4 IPA EOH MOH BTB PEG 15P 2PE 7PE P33 NAG MAN BMA FUC GAL SIN AZI CO3 BCT OXL LI CS
""".split())

GQL = """query($ids:[String!]!){entries(entry_ids:$ids){rcsb_id
 struct{title} rcsb_accession_info{initial_release_date}
 rcsb_primary_citation{title pdbx_database_id_DOI pdbx_database_id_PubMed journal_abbrev year rcsb_authors}
 nonpolymer_entities{pdbx_entity_nonpoly{comp_id name}}}}"""


def search(http, lig, cfg):
    genes = [lig.gene, *lig.extra_genes]
    gene_nodes = [{"type": "terminal", "service": "text", "parameters": {
        "attribute": "rcsb_entity_source_organism.rcsb_gene_name.value",
        "operator": "exact_match", "value": g}} for g in genes]
    query = {
        "query": {"type": "group", "logical_operator": "and", "nodes": [
            {"type": "group", "logical_operator": "or", "nodes": gene_nodes},
            {"type": "terminal", "service": "text", "parameters": {
                "attribute": "rcsb_entry_info.nonpolymer_entity_count",
                "operator": "greater", "value": 0}},
        ]},
        "return_type": "entry",
        "request_options": {"paginate": {"start": 0, "rows": min(cfg.max_results, 10000)},
                            "sort": [{"sort_by": "rcsb_accession_info.initial_release_date",
                                      "direction": "desc"}]},
    }
    try:
        res = http.json(SEARCH, method="POST", json_body=query)
    except Exception as e:  # 204 / no hits returns empty body
        if "Expecting value" in str(e):
            return
        raise
    ids = [r["identifier"] for r in res.get("result_set", [])]
    for i in range(0, len(ids), 100):
        data = http.json(GRAPHQL, method="POST",
                         json_body={"query": GQL, "variables": {"ids": ids[i:i + 100]}})
        for e in (data.get("data") or {}).get("entries") or []:
            ligs = [(n["pdbx_entity_nonpoly"]["comp_id"], n["pdbx_entity_nonpoly"]["name"])
                    for n in e.get("nonpolymer_entities") or []]
            ligs = [l for l in ligs if l[0] not in IGNORE]
            if not ligs:
                continue
            date = ((e.get("rcsb_accession_info") or {}).get("initial_release_date") or "")[:10]
            if cfg.since and date and int(date[:4]) < cfg.since:
                continue
            cit = e.get("rcsb_primary_citation") or {}
            pid = e["rcsb_id"]
            yield Record(
                title=f"{pid}: {(e.get('struct') or {}).get('title', '')}", source=NAME,
                kind=STRUCTURE, ligase=lig.key, url=f"https://www.rcsb.org/structure/{pid}",
                date=date,
                snippet="Ligands: " + "; ".join(f"{c} ({n})" for c, n in ligs)
                        + (f". Citation: {cit.get('title')}" if cit.get("title") else ""),
                doi="",  # keep the PDB entry distinct from the paper it cites
                venue=cit.get("journal_abbrev") or "",
                authors=", ".join((cit.get("rcsb_authors") or [])[:6]),
                extra_links=[x for x in [
                    f"https://doi.org/{cit['pdbx_database_id_DOI']}" if cit.get("pdbx_database_id_DOI") else "",
                    f"https://pubmed.ncbi.nlm.nih.gov/{cit['pdbx_database_id_PubMed']}/" if cit.get("pdbx_database_id_PubMed") else "",
                ] if x],
                extra={"ligands": [c for c, _ in ligs], "citation_doi": cit.get("pdbx_database_id_DOI")},
            )
