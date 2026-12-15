"""Source registry. Each source module exposes

    NAME: str
    DESCRIPTION: str
    DEFAULT: bool                  # included when --sources is not given
    def search(http, ligase, cfg) -> Iterable[Record]
"""

from __future__ import annotations

from dataclasses import dataclass

from ..ligases import BINDER_TERMS_CORE, Ligase


@dataclass
class Config:
    since: int | None = None          # earliest year
    max_results: int = 500            # per source per ligase
    broad: bool = False               # search full text rather than title/abstract
    context_terms: tuple[str, ...] = tuple(BINDER_TERMS_CORE)
    scan_patents: int = 0             # full-text warhead-scan the top-N patent hits (0 = off)
    discover_warheads: int = 0        # SureChEMBL substructure discovery: surface N warhead-bearing patents per E3 (0 = off)
    seed_warheads: bool = True        # also derive provisional warhead cores from this run's confirmed binders (for novel E3s)
    bridge_compounds: bool = True     # with --discover-warheads, resolve discovered patents' extracted structures to SMILES into the compound tab


def q(term: str) -> str:
    return '"' + term.replace('"', "") + '"'


def or_group(terms, quote=True) -> str:
    return "(" + " OR ".join(q(t) if quote else t for t in terms) + ")"


def lig_terms(lig: Ligase) -> list[str]:
    seen, out = set(), []
    for t in lig.terms:
        if t.lower() not in seen:
            seen.add(t.lower())
            out.append(t)
    return out


def uniprot_accessions(http, gene):
    """Reviewed human UniProt accession(s) for a gene symbol."""
    txt = http.text("https://rest.uniprot.org/uniprotkb/search", params={
        "query": f"gene_exact:{gene} AND organism_id:9606 AND reviewed:true",
        "fields": "accession", "format": "tsv"})
    return [l.strip() for l in txt.splitlines()[1:] if l.strip()]


from . import (  # noqa: E402
    bindingdb, chembl, clinicaltrials, europepmc, figshare, google_patents,
    news, openalex, pdb, pubmed, semanticscholar, zenodo,
)

ALL = {m.NAME: m for m in [
    europepmc, pubmed, openalex, semanticscholar, google_patents,
    chembl, bindingdb, pdb, zenodo, figshare, clinicaltrials, news,
]}
