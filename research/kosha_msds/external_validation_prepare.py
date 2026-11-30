"""v1.4 pre-external validation: lock Morgan-SVM candidate and audit blinded structures.
No external labels, model fitting, threshold selection or inference in this stage.
"""
import argparse, hashlib, json
from collections import defaultdict
from pathlib import Path
from rdkit import Chem, DataStructs, rdBase
from rdkit.Chem.MolStandardize import rdMolStandardize
from collect import ROOT, valid_cas, write_csv, now
from expand500 import read_csv, sha
from ghs_gap import atomic_json
from qsar_dataset import TAUT, EPS
from screening_model import fp_for, scaffold, Union, load_inputs

PRIMARY=("C_combined_PNU25","morgan_svm")
CONTROL=("C_combined_PN","morgan_svm")
SEEDS=(42,43,44)
FIELDS=["CAS","SMILES","identity_source","source_url","identity_review"]
OUT_FIELDS=FIELDS+["canonical_SMILES","connectivity","group","fp_sha256","scaffold","external_group","status","reason"]

def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))

def lock_data(base):
    run=base/"all_data_benchmark_v13"
    m=read_json(run/"training_manifest.json")
    dm=read_json(run/"development_manifest.json")
    for f,h in m["hashes"].items():
        if sha(run/f)!=h:raise ValueError("v1.3 result hash mismatch: "+f)
    if dm["training_manifest_sha256"]!=sha(run/"training_manifest.json"):
        raise ValueError("v1.3 manifest mismatch")
    selection=read_json(run/"selection.json")
    if (selection["validation"]["source"],selection["validation"]["algorithm"])!=PRIMARY:
        raise ValueError("Unexpected v1.3 selection; do not silently change protocol")
    if dm["selection"]!=selection:raise ValueError("Development selection mismatch")
    if m["versions"]["rdkit"]!=rdBase.rdkitVersion:raise ValueError("RDKit version differs")
    keep=[r for r in m["models"] if (r["source"],r["algorithm"]) in (PRIMARY,CONTROL)]
    expected={(s,a,k,e) for s,a in (PRIMARY,CONTROL) for k in SEEDS for e in EPS}
    actual={(r["source"],r["algorithm"],r["seed"],r["endpoint"]) for r in keep}
    if len(keep)!=len(expected) or actual!=expected:raise ValueError("Incomplete fixed models")
    for r in keep:
        p=run/r["file"]
        if not p.resolve().is_relative_to(run.resolve()) or sha(p)!=r["sha256"]:
            raise ValueError("Local model integrity mismatch: "+r["file"])
    src=base/"qsar_dataset_v07"
    rows,test,review,manifest=load_inputs(src)
    old_manifest=base/"optimization_benchmark_v12"/"training_manifest.json"
    if sha(old_manifest)!=m["inputs"]["v12_manifest"]:raise ValueError("v1.2 manifest mismatch")
    old_inputs=read_json(old_manifest)["inputs"]["v08"]
    if sha(src/"dataset_manifest.json")!=old_inputs["dataset_manifest"] or sha(src/"review_queue.csv")!=old_inputs["review"]:
        raise ValueError("Original source changed")
    return {
        "v13_manifest":sha(run/"training_manifest.json"),
        "v13_selection":sha(run/"selection.json"),
        "v07_manifest":sha(src/"dataset_manifest.json"),
        "v07_source":sha(src/"source_candidates.csv"),
        "v07_evaluation":sha(src/"evaluation_candidates.csv"),
        "primary":list(PRIMARY),"control":list(CONTROL),"seeds":list(SEEDS),
        "endpoint_order":list(EPS),"models":keep,"rdkit":rdBase.rdkitVersion,
        "primary_metric":"equal endpoint and seed macro ROC_AUC",
        "secondary_metrics":["macro AP","precision at top 10 percent","P-only recall and precision","AD coverage"],
        "decision_policy":"Existing per-seed P threshold and Morgan AD >=0.4; every non-P result abstains U; never output N.",
        "strict_external":"Exclude known CAS, connectivity, canonical parent tautomer, identical Morgan FP or nonempty Murcko scaffold; external group bootstrap",
        "warning":"Provisional plan; external evidence collection and reference-label eligibility must be completed before scoring."
    },rows+test

def structure(s):
    m=Chem.MolFromSmiles(s)
    if m is None:raise ValueError("invalid SMILES")
    canonical=Chem.MolToSmiles(m,isomericSmiles=True)
    f=fp_for(canonical)
    parent=rdMolStandardize.Uncharger().uncharge(Chem.Mol(m))
    ts=TAUT.Enumerate(parent)
    if str(ts.status)!="Completed":raise ValueError("tautomer enumeration incomplete")
    return {"canonical_SMILES":canonical,"connectivity":Chem.MolToSmiles(m,isomericSmiles=False),
        "group":Chem.MolToSmiles(TAUT.PickCanonical(ts),isomericSmiles=False),
        "fp_sha256":hashlib.sha256(DataStructs.BitVectToBinaryText(f)).hexdigest(),"scaffold":scaffold(canonical)}

KEYS=("CAS","canonical_SMILES","connectivity","group","fp_sha256","scaffold")
def known_index(rows):
    idx={k:set() for k in KEYS}
    cache={}
    for r in rows:
        s=r["SMILES"]
        if s not in cache:cache[s]=structure(s)
        vals={**cache[s],"CAS":r["CAS"]}
        # Existing recorded group/connectivity retained as additional aliases.
        for k in KEYS:
            if vals.get(k):idx[k].add(vals[k])
            if k in ("group","connectivity") and r.get(k):idx[k].add(r[k])
    return idx

def audit(rows,known):
    u=Union();out=[]
    ids=[r["CAS"] for r in rows]
    if len(ids)!=len(set(ids)):raise ValueError("External structure CSV must have one row per CAS; resolve duplicate identity first")
    for r in rows:
        x={**r,"status":"hold","reason":""}
        try:
            if not valid_cas(r["CAS"]):raise ValueError("invalid CAS")
            if r["identity_review"]!="approved" or not r["identity_source"].strip() or not r["source_url"].startswith(("https://","http://")):
                raise ValueError("identity not approved or missing source")
            x.update(structure(r["SMILES"]))
            node="row:"+r["CAS"];u.find(node)
            for k in KEYS:
                if x.get(k):u.join(node,k+":"+x[k])
            overlap=[k for k in KEYS if x.get(k) and x[k] in known[k]]
            x["status"]="overlap_hold" if overlap else "eligible_structure"
            x["reason"]=";".join(overlap)
        except Exception as e:x["reason"]=str(e)
        out.append(x)
    # Strict transitive hold: external rows connected to a known-overlap row
    # via any of the specified keys cannot enter the strict panel.
    bad={u.find("row:"+r["CAS"]) for r in out if r["status"]=="overlap_hold"}
    for r in out:
        if r["status"] in ("eligible_structure","overlap_hold"):
            r["external_group"]=u.find("row:"+r["CAS"])
            if r["external_group"] in bad and r["status"]=="eligible_structure":
                r["status"]="overlap_hold";r["reason"]="transitive_external_overlap"
    return out

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("command",choices=["lock","template","audit"])
    p.add_argument("--structures",type=Path)
    a=p.parse_args()
    base=ROOT/"outputs/kosha_msds";out=base/"external_validation_v14";out.mkdir(parents=True,exist_ok=True)
    if a.command=="template":
        f=out/"external_structures_template.csv"
        if f.exists():raise ValueError("Template already exists; do not overwrite")
        write_csv(f,FIELDS,[]);print(f);return
    current,rows=lock_data(base)
    f=out/"model_lock.json"
    if a.command=="lock":
        if f.exists():
            if read_json(f)["lock"]!=current:raise ValueError("Existing lock differs")
        else:atomic_json(f,{"lock":current,"created_utc":now()})
        print("Fixed 24 local model bundles; lock verified. No external scores generated.")
        return
    if not f.exists() or read_json(f)["lock"]!=current:raise ValueError("Run lock first; do not alter it")
    if a.structures is None:p.error("--structures required")
    raw=read_csv(a.structures)
    if not raw or set(raw[0])!=set(FIELDS):raise ValueError("Use template fields only; no labels or predictions")
    result=audit(raw,known_index(rows))
    for name in ("external_structure_audit.csv","external_structure_manifest.json"):
        if (out/name).exists():raise ValueError("Audit already exists; archive before a separately documented run")
    write_csv(out/"external_structure_audit.csv",OUT_FIELDS,result)
    counts={k:sum(r["status"]==k for r in result) for k in ("eligible_structure","overlap_hold","hold")}
    atomic_json(out/"external_structure_manifest.json",{"lock_sha256":sha(f),"input_sha256":sha(a.structures),
        "audit_sha256":sha(out/"external_structure_audit.csv"),"counts":counts,"created_utc":now(),
        "warning":"Structure eligibility only. No reference label or evidence verified."})
    print(json.dumps(counts,indent=2))

if __name__=="__main__":main()
