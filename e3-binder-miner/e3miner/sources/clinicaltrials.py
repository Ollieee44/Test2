"""ClinicalTrials.gov: trials of degraders / glues mentioning the ligase."""

from __future__ import annotations

from ..models import TRIAL, Record
from . import lig_terms

NAME = "clinicaltrials"
DESCRIPTION = "ClinicalTrials.gov: degrader / glue trials naming the ligase"
DEFAULT = True
API = "https://clinicaltrials.gov/api/v2/studies"


def search(http, lig, cfg):
    lt = " OR ".join(f'"{t}"' for t in lig_terms(lig))
    term = f"({lt}) AND (degrader OR PROTAC OR \"molecular glue\" OR ligand OR binder)"
    params = {"query.term": term, "pageSize": 100, "format": "json"}
    got = 0
    while got < cfg.max_results:
        data = http.json(API, params=params)
        for s in data.get("studies", []):
            got += 1
            ps = s.get("protocolSection", {})
            idm = ps.get("identificationModule", {})
            st = ps.get("statusModule", {})
            nct = idm.get("nctId")
            date = (st.get("startDateStruct") or {}).get("date", "")
            if cfg.since and date and int(date[:4]) < cfg.since:
                continue
            spons = (ps.get("sponsorCollaboratorsModule") or {}).get("leadSponsor", {}).get("name", "")
            yield Record(
                title=idm.get("briefTitle", ""), url=f"https://clinicaltrials.gov/study/{nct}",
                source=NAME, kind=TRIAL, ligase=lig.key, date=date, venue=spons,
                snippet=((ps.get("descriptionModule") or {}).get("briefSummary") or "")[:1500],
                extra={"status": st.get("overallStatus"), "nct": nct},
            )
        tok = data.get("nextPageToken")
        if not tok:
            break
        params["pageToken"] = tok
