"""Collect PubChem structure candidates for exact CAS names; manual identity approval required."""
import argparse,csv,json,time
from pathlib import Path
from urllib.parse import quote
import requests
from collect import ROOT, valid_cas, write_csv, now
BASE="https://pubchem.ncbi.nlm.nih.gov/rest/pug"
def get(session,url):
    for i in range(3):
        time.sleep(0.25)
        try:
            r=session.get(url,timeout=(10,40),allow_redirects=False)
            if r.status_code==404: return None
            if r.status_code==200: return r.json()
            if r.status_code not in (429,500,502,503,504):
                raise RuntimeError("Unexpected PubChem HTTP status "+str(r.status_code))
        except (requests.RequestException,ValueError): pass
        time.sleep(2**i)
    raise RuntimeError("PubChem temporary failure; rerun to resume")
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--run",default="pilot_v01")
    p.add_argument("--max-new",type=int,default=None,help="Maximum new CAS attempts; cache reads are unlimited")
    a=p.parse_args()
    if a.max_new is not None and a.max_new<1: p.error("--max-new must be positive")
    import re
    if not re.fullmatch(r"[A-Za-z0-9_-]+",a.run): p.error("Invalid run name")
    out=ROOT/"outputs"/"kosha_msds"/a.run
    with (out/"inventory.csv").open(encoding="utf-8-sig",newline="") as f:
        cases=sorted({r["CAS"] for r in csv.DictReader(f) if valid_cas(r["CAS"])})
    raw=out/"raw"/"pubchem";raw.mkdir(parents=True,exist_ok=True)
    results=[]; attempted=0; failures=0; consecutive=0; started=time.monotonic()
    cached=sum((raw/(cas+".json")).exists() for cas in cases)
    print(f"PubChem total {len(cases)} | existing cache {cached} | remaining {len(cases)-cached}",flush=True)
    with requests.Session() as s:
        for i,cas in enumerate(cases,1):
            if i%25==0 or i==len(cases):
                elapsed=time.monotonic()-started
                print(f"PubChem {i}/{len(cases)} | new attempts {attempted} | failures {failures} | elapsed {elapsed/60:.1f} min",flush=True)
            cache=raw/(cas+".json")
            try:
                if cache.exists():
                    record=json.loads(cache.read_text(encoding="utf-8"))
                    if record.get("CAS")!=cas: raise ValueError("PubChem cache CAS mismatch")
                elif consecutive>=5 or (a.max_new is not None and attempted>=a.max_new):
                    results.append({"CAS":cas,"review_status":"pending_budget_or_stop"})
                    continue
                else:
                    attempted+=1
                    lookup=get(s,BASE+"/compound/name/"+quote(cas,safe="")+"/cids/JSON")
                    cids=[] if not lookup else lookup.get("IdentifierList",{}).get("CID",[])
                    record={"CAS":cas,"cids":cids,"candidates":[],"retrieved_utc":now()}
                    for cid in cids[:10]:
                        prop=get(s,f"{BASE}/compound/cid/{cid}/property/SMILES,ConnectivitySMILES,InChIKey/JSON")
                        syn=get(s,f"{BASE}/compound/cid/{cid}/synonyms/JSON")
                        props=(prop or {}).get("PropertyTable",{}).get("Properties",[])
                        names=(syn or {}).get("InformationList",{}).get("Information",[])
                        if props:
                            record["candidates"].append({"properties":props[0],"exact_cas_synonym":any(cas in x.get("Synonym",[]) for x in names)})
                    tmp=cache.with_suffix(".tmp")
                    tmp.write_text(json.dumps(record,ensure_ascii=False,indent=2),encoding="utf-8")
                    tmp.replace(cache)
                    consecutive=0
                for cand in record["candidates"]:
                    p=cand["properties"]
                    smiles=p.get("SMILES") or p.get("IsomericSMILES") or p.get("ConnectivitySMILES") or p.get("CanonicalSMILES","")
                    results.append({"CAS":cas,"CID":p.get("CID"),"SMILES":smiles,"InChIKey":p.get("InChIKey",""),
                                    "exact_cas_synonym":cand["exact_cas_synonym"],"n_name_hits":len(record["cids"]),
                                    "review_status":"pending_identity_review","source_url":f"https://pubchem.ncbi.nlm.nih.gov/compound/{p.get('CID')}"})
                if not record["candidates"]: results.append({"CAS":cas,"review_status":"no_structure_candidate"})
            except RuntimeError:
                failures+=1;consecutive+=1
                results.append({"CAS":cas,"review_status":"temporary_failure"})
    write_csv(out/"structure_candidates.csv",["CAS","CID","SMILES","InChIKey","exact_cas_synonym","n_name_hits","review_status","source_url"],results)
    print("Candidates only; independently review CAS identity, salts, mixtures and stereochemistry.")
if __name__=="__main__": main()
