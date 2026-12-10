#!/usr/bin/env python3
"""Snapshot Gemma state (CTAs, preferred CTA, CLCs, cell type factor, DEAs) for the eight
PsychENCODE cohorts. Read-only. Credentials: GEMMA_USERNAME/GEMMA_PASSWORD from the environment
(pre-set) or the keyring; never printed. Usage: gemma_state.py <out.json>"""
import json, os, sys, time, hashlib, datetime, requests
HOST = "https://gemma.msl.ubc.ca/rest/v2"
COHORTS = ["Velmeshev-2019.1", "Velmeshev-2019.2", "CMC", "DevBrain", "MultiomeBrain",
           "PTSDBrainomics", "SZBDMulti-Seq", "UCLA-ASD"]

def creds():
    u, p = os.environ.get("GEMMA_USERNAME"), os.environ.get("GEMMA_PASSWORD")
    if not (u and p):
        try:
            import keyring
            u = u or keyring.get_password("gemma", "GEMMA_USERNAME")
            p = p or keyring.get_password("gemma", "GEMMA_PASSWORD")
        except Exception:
            pass
    if not (u and p):
        sys.exit("GEMMA_USERNAME/GEMMA_PASSWORD not set and not in keyring")
    return (u, p)

S = requests.Session(); S.auth = creds(); S.headers["Cache-Control"] = "no-cache"
def get(path):
    time.sleep(0.5)  # gentle rate
    r = S.get(f"{HOST}/{path}", timeout=300); r.raise_for_status(); return r.json()

def cohort(name):
    ds = get(f"datasets/{name}")["data"]; ds = ds[0] if isinstance(ds, list) else ds
    eid = ds["id"]
    scd = get(f"datasets/{eid}/singleCellDimension?exclude=cellIds")["data"]
    design = get(f"datasets/{eid}/design")["data"]
    deas = get(f"datasets/{eid}/analyses/differential")["data"]
    facs = [{"id": f["id"], "name": f["name"], "category": (f.get("category") or {}).get("category"),
             "type": f.get("type"), "description": f.get("description"), "n_values": len(f.get("values") or []),
             "values": sorted({(v.get("value") or v.get("summary") or "") for v in f.get("values") or []})}
            for f in design.get("experimentalFactors") or []]
    ct = [f for f in facs if f["category"] == "cell type"]
    return {
        "short_name": name, "id": eid,
        "n_cells": scd.get("numberOfCells"),
        "ctas": sorted([{"id": c["id"], "name": c["name"], "preferred": c.get("preferred"),
                         "protocol": (c.get("protocol") or {}).get("name"),
                         "n_assigned": c.get("numberOfAssignedCells")} for c in scd["cellTypeAssignments"]],
                       key=lambda c: c["name"]),
        "preferred_cta": [c["name"] for c in scd["cellTypeAssignments"] if c.get("preferred")],
        "clcs": sorted([{"id": c["id"], "name": c["name"]} for c in scd["cellLevelCharacteristics"]],
                       key=lambda c: c["name"]),
        "factors": facs,
        "cell_type_factor_id": [f["id"] for f in ct],
        "n_deas": len(deas),
        "deas": sorted([{"id": a["id"], "subset_factor_id": a.get("subsetFactorId"),
                         "subset_value": ((a.get("subsetFactorValue") or {}).get("value") or (a.get("subsetFactorValue") or {}).get("summary")),
                         "subset_fv_id": (a.get("subsetFactorValue") or {}).get("id"),
                         "result_set_factors": sorted({f.get("category") or f.get("name")
                             for rs in a.get("resultSets") or [] for f in rs.get("experimentalFactors") or []})}
                        for a in deas], key=lambda a: a["id"]),
    }

if __name__ == "__main__":
    out = sys.argv[1]
    info = requests.get(f"{HOST}/", timeout=60).json()["data"]["buildInfo"]
    state = {"host": HOST, "build": info, "taken_at": datetime.datetime.now().astimezone().isoformat(),
             "cohorts": [cohort(c) for c in COHORTS]}
    body = json.dumps(state, indent=1, sort_keys=True)
    open(out, "w").write(body)
    print(out, hashlib.sha256(body.encode()).hexdigest())
