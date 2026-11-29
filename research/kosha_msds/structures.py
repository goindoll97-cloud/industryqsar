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
            if r.status_code not in (429,500,502,503,504): return None
        except (requests.RequestException,ValueError): pass
        time.sleep(2**i)
    raise RuntimeError("PubChem temporary failure; rerun to resume")
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--run",default="pilot_v01")
    a=p.parse_args()
    import re
    if not re.fullmatch(r"[A-Za-z0-9_-]+",a.run): p.error("Invalid run name")
    out=ROOT/"outputs"/"kosha_msds"/a.run
    with (out/"inventory.csv").open(encoding="utf-8-sig",newline="") as f:
        cases=sorted({r["CAS"] for r in csv.DictReader(f) if valid_cas(r["CAS"])})
    raw=out/"raw"/"pubchem";raw.mkdir(parents=True,exist_ok=True)
    results=[]
    with requests.Session() as s:
        for cas in cases:
            cache=raw/(cas+".json")
            try:
                if cache.exists(): record=json.loads(cache.read_text(encoding="utf-8"))
                else:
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
                    cache.write_text(json.dumps(record,ensure_ascii=False,indent=2),encoding="utf-8")
                for cand in record["candidates"]:
                    p=cand["properties"]
                    smiles=p.get("SMILES") or p.get("IsomericSMILES") or p.get("ConnectivitySMILES") or p.get("CanonicalSMILES","")
                    results.append({"CAS":cas,"CID":p.get("CID"),"SMILES":smiles,"InChIKey":p.get("InChIKey",""),
                                    "exact_cas_synonym":cand["exact_cas_synonym"],"n_name_hits":len(record["cids"]),
                                    "review_status":"pending_identity_review","source_url":f"https://pubchem.ncbi.nlm.nih.gov/compound/{p.get('CID')}"})
                if not record["candidates"]: results.append({"CAS":cas,"review_status":"no_structure_candidate"})
            except RuntimeError:
                results.append({"CAS":cas,"review_status":"temporary_failure"})
    write_csv(out/"structure_candidates.csv",["CAS","CID","SMILES","InChIKey","exact_cas_synonym","n_name_hits","review_status","source_url"],results)
    print("Candidates only; independently review CAS identity, salts, mixtures and stereochemistry.")
if __name__=="__main__": main()
