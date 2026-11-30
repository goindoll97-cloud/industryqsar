"""v0.7: source-separated exploratory QSAR data and fixed candidate evaluation.
No confirmed toxicity labels are inferred from GHS classification or keyword flags.
"""
import argparse
import json
import re
import shutil
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from rdkit import Chem, DataStructs, rdBase
from rdkit.Chem import Descriptors, rdFingerprintGenerator
from rdkit.Chem.MolStandardize import rdMolStandardize
from collect import ROOT, valid_cas, write_csv, now, parse_xml
from expand500 import read_csv, sha, make_record
from ghs_gap import atomic_json, verify_inventory, INV_FIELDS, choose_inventory, build_labels

EPS=("carcinogenicity","mutagenicity","reproductive","stot_re")
MISSING={"endpoint_not_listed","classification_data_missing"}
KEYWORDS={
    "test_guideline":r"\b(?:OECD\s*(?:TG|test guideline)?|TG\s*[0-9]{3})\b",
    "negative_result":r"\b(?:negative results?|tested negative|no (?:significant |treatment.related )?(?:adverse effects?|increase|tumou?rs?|mutagenicity)|not mutagenic)\b",
    "animal_study":r"\b(?:rat[s]?|mice|mouse|rabbit[s]?|animal stud(?:y|ies))\b",
    "human":r"\b(?:human[s]?|workers?|patients?|epidemiolog\w*)\b",
    "read_across":r"\b(?:read[- ]across|structural analog\w*|similar substance)\b",
    "insufficient":r"\b(?:insufficient (?:data|information|evidence)|lack of (?:data|information)|no (?:available |adequate )?data)\b",
}
ALERTS={"aromatic_amine":"[c][NX3;H2,H1;!$(N-C=O)]","nitro":"[N+](=O)[O-]",
        "epoxide":"[OX2;r3]1[CX4;r3][CX4;r3]1","alkyl_halide":"[CX4][Cl,Br,I]",
        "ether":"[OD2]([#6])[#6]","amide":"[NX3][CX3](=[OX1])",
        "aldehyde":"[CX3H1](=[OX1])[#6]","nitrile":"[CX2]#N",
        "aromatic_ring":"[a]","phenol":"[c][OX2H]"}
GEN=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048)
TAUT=rdMolStandardize.TautomerEnumerator()
TAUT.SetMaxTautomers(1000);TAUT.SetMaxTransforms(1000)

def index_unique(rows,keys):
    out={}
    for r in rows:
        k=tuple(r[x] for x in keys)
        if k in out:raise ValueError("Duplicate key: "+str(k))
        out[k]=r
    return out

def structures(path):
    groups=defaultdict(list)
    for r in read_csv(path):groups[r["CAS"]].append(r)
    accepted={};audit=[]
    for cas,rows in sorted(groups.items()):
        candidates=[r for r in rows if r.get("SMILES")]
        reason="accepted_provisional";record={}
        if not valid_cas(cas):reason="invalid_cas"
        elif len(candidates)!=1:reason="missing_or_multiple_structure"
        else:
            r=candidates[0]
            if r.get("exact_cas_synonym","").lower()!="true" or r.get("n_name_hits")!="1":
                reason="identity_candidate_hold"
            else:
                mol=Chem.MolFromSmiles(r["SMILES"])
                if mol is None:reason="invalid_smiles"
                elif len(Chem.GetMolFrags(mol))!=1:reason="multi_fragment_hold"
                elif not any(a.GetAtomicNum()==6 for a in mol.GetAtoms()):reason="no_carbon"
                else:
                    # Preserve the actual input molecular species for features.
                    s=Chem.MolToSmiles(mol,isomericSmiles=True)
                    conn=Chem.MolToSmiles(mol,isomericSmiles=False)
                    try:
                        parent=rdMolStandardize.Uncharger().uncharge(Chem.Mol(mol))
                        taut=TAUT.Enumerate(parent)
                        if str(taut.status)!="Completed":raise ValueError("Tautomer enumeration incomplete")
                        parent=TAUT.PickCanonical(taut)
                        group=Chem.MolToSmiles(parent,isomericSmiles=False)
                        record={"CAS":cas,"SMILES":s,"connectivity":conn,"group":group,"CID":r.get("CID",""),"InChIKey":r.get("InChIKey","")}
                    except Exception:
                        reason="standardization_hold"
        audit.append({"CAS":cas,"status":reason,**record})
        if reason=="accepted_provisional":accepted[cas]=record
    return accepted,audit

def evidence_flags(txt):
    return {k:int(bool(re.search(p,txt,re.I))) for k,p in KEYWORDS.items()}

def choose_eval(kr,jp,ks,js):
    test=[]
    for (cas,ep),r in sorted(jp.items()):
        d=kr.get((cas,ep),{})
        if (d.get("status") not in MISSING or r["rationale_match"]!="matched" or
            r["label_candidate"] not in ("P_candidate","N_candidate") or cas not in ks or cas not in js or
            ks[cas]["connectivity"]!=js[cas]["connectivity"] or ks[cas]["group"]!=js[cas]["group"]):continue
        test.append({**js[cas],"endpoint":ep,"label_candidate":r["label_candidate"],
                     "domestic_status":d["status"],"review_status":"pending",
                     "category":r["category_set"],"source":"NITE"})
    # Exclude conflict groups per endpoint from candidate evaluation; keep them isolated from training.
    states=defaultdict(set)
    for r in test:states[r["endpoint"],r["group"]].add(r["label_candidate"])
    for r in test:r["evaluation_status"]="conflict_hold" if len(states[r["endpoint"],r["group"]])>1 else "candidate"
    return test

def source_rows(kr,jp,ks,js):
    rows=[]
    for source,labels,sm in (("KOSHA",kr,ks),("NITE",jp,js)):
        for (cas,ep),r in sorted(labels.items()):
            if cas not in sm:continue
            if source=="KOSHA":
                # API pending, unclear categories, and missing ALL classification are not PU examples by default.
                label="P_candidate" if r["label"]=="P" else "U" if r["status"]=="endpoint_not_listed" else "hold"
                status=r["status"]; rationale=""
            else:
                label=r["label_candidate"] if r["rationale_match"]=="matched" else "hold"
                status=r["rationale_match"];rationale=r["rationale_text"]
            rows.append({**sm[cas],"source":source,"endpoint":ep,"label_candidate":label,
                         "source_status":status,"review_status":"pending",
                         **{k:v if source=="NITE" else "" for k,v in evidence_flags(rationale).items()}})
    return rows

def partition(rows,test):
    hold_cas={r["CAS"] for r in test};hold_group={r["group"] for r in test}
    # Same CAS with inconsistent candidate structures must not bridge partitions.
    casgroups=defaultdict(set)
    for r in rows:casgroups[r["CAS"]].add(r["group"])
    conflicting_cas={c for c,g in casgroups.items() if len(g)>1}
    # Transitive closure over CAS and group. All endpoint labels and both sources isolated.
    changed=True
    while changed:
        old=(len(hold_cas),len(hold_group))
        for r in rows:
            if r["CAS"] in hold_cas or r["group"] in hold_group:
                hold_cas.add(r["CAS"]);hold_group.add(r["group"])
        changed=old!=(len(hold_cas),len(hold_group))
    states=defaultdict(set)
    for r in rows:
        if r["label_candidate"] in ("P_candidate","N_candidate"):
            states[r["endpoint"],r["group"]].add(r["label_candidate"])
    for r in rows:
        if r["CAS"] in hold_cas or r["group"] in hold_group:r["partition"]="evaluation_isolated"
        elif r["CAS"] in conflicting_cas:r["partition"]="identity_conflict_hold"
        elif len(states[r["endpoint"],r["group"]])>1:r["partition"]="cross_source_label_conflict_hold"
        elif r["label_candidate"]=="hold":r["partition"]="evidence_hold"
        else:r["partition"]="train_candidate"
    return rows

def features(rows,test,out):
    mols=sorted({r["SMILES"] for r in rows+test})
    fp=[];desc=[];alerts=[]
    patterns={k:Chem.MolFromSmarts(v) for k,v in ALERTS.items()}
    for s in mols:
        m=Chem.MolFromSmiles(s)
        v=np.zeros(2048,dtype=np.uint8)
        DataStructs.ConvertToNumpyArray(GEN.GetFingerprint(m),v);fp.append(v)
        desc.append([Descriptors.MolWt(m),Descriptors.MolLogP(m),Descriptors.TPSA(m),
                     Descriptors.NumHDonors(m),Descriptors.NumHAcceptors(m),
                     Descriptors.NumRotatableBonds(m),Descriptors.RingCount(m)])
        alerts.append({"SMILES":s,**{k:int(m.HasSubstructMatch(p)) for k,p in patterns.items()}})
    np.savez_compressed(out/"features.npz",SMILES=np.array(mols),morgan=np.array(fp),
        descriptors=np.array(desc,dtype=float),descriptor_names=np.array(["MolWt","MolLogP","TPSA","HBD","HBA","RotBonds","RingCount"]))
    write_csv(out/"substructure_flags.csv",["SMILES",*ALERTS],alerts)

def build(a,out,krdir,jpdir):
    files={"kr_inventory":krdir/"inventory.csv","kr_labels":krdir/"ghs_labels.csv","kr_structures":krdir/"structure_candidates.csv",
           "jp_labels":jpdir/"nite_evidence_labels.csv","jp_structures":jpdir/"structure_candidates.csv"}
    hashes={k:sha(v) for k,v in files.items()}
    config={"sources":hashes,"rdkit":rdBase.rdkitVersion,"rules":"v0.7.0",
            "domestic_run":a.domestic_run,"nite_run":a.nite_run}
    manifest=out/"dataset_manifest.json"
    if manifest.exists():
        old=json.loads(manifest.read_text(encoding="utf-8"))
        if old["config"]!=config:raise ValueError("Source snapshot changed. Use a new --run; keep the prior candidate evaluation locked.")
    inv=verify_inventory(krdir)
    kr=index_unique(read_csv(files["kr_labels"]),("CAS","endpoint"))
    jp=index_unique(read_csv(files["jp_labels"]),("CAS","endpoint"))
    if set(kr)!={(r["CAS"],ep) for r in inv for ep in EPS}:raise ValueError("Incomplete domestic endpoint grid")
    ks,ka=structures(files["kr_structures"]);js,ja=structures(files["jp_structures"])
    test=choose_eval(kr,jp,ks,js);rows=partition(source_rows(kr,jp,ks,js),test)
    fields=["CAS","SMILES","connectivity","group","CID","InChIKey"]
    write_csv(out/"structure_audit.csv",["source","status",*fields],[dict(r,source="KOSHA") for r in ka]+[dict(r,source="NITE") for r in ja])
    write_csv(out/"source_candidates.csv",fields+["source","endpoint","label_candidate","source_status","review_status",*KEYWORDS,"partition"],rows)
    write_csv(out/"evaluation_candidates.csv",fields+["endpoint","label_candidate","domestic_status","review_status","category","source","evaluation_status"],test)
    review=out/"review_queue.csv"
    if not review.exists():
        write_csv(review,["source","CAS","endpoint","candidate_label","reviewed_label","review_status","notes"],
          [{"source":r["source"],"CAS":r["CAS"],"endpoint":r["endpoint"],"candidate_label":r["label_candidate"],
            "review_status":"pending"} for r in rows if r["label_candidate"] in ("P_candidate","N_candidate")])
    features(rows,test,out)
    counts=Counter((r["source"],r["endpoint"],r["label_candidate"],r["partition"]) for r in rows)
    write_csv(out/"dataset_counts.csv",["source","endpoint","label_candidate","partition","CAS_rows"],
      [{"source":s,"endpoint":e,"label_candidate":l,"partition":p,"CAS_rows":n} for (s,e,l,p),n in sorted(counts.items())])
    summary={"KOSHA_structures":len(ks),"NITE_structures":len(js),"evaluation_CAS":len({r["CAS"] for r in test}),
             "evaluation_groups":len({r["group"] for r in test}),"evaluation_rows":len(test),
             "evaluation_conflict_rows":sum(r["evaluation_status"]=="conflict_hold" for r in test),
             "train_groups":len({r["group"] for r in rows if r["partition"]=="train_candidate"}),
             "confirmed_negative":0,"warning":"Candidate labels; no validated negative, no final external test. Shared source evidence and near-neighbor/scaffold leakage require further review."}
    atomic_json(out/"dataset_summary.json",summary)
    atomic_json(manifest,{"config":config,"evaluation_sha256":sha(out/"evaluation_candidates.csv"),"train_ledger_sha256":sha(out/"source_candidates.csv"),"created_utc":now()})
    print(json.dumps(summary,ensure_ascii=False,indent=2))

def baseline(out):
    """Fixed, exploratory max-Tanimoto ranking; no hyperparameter fitting or test tuning."""
    from sklearn.metrics import average_precision_score, roc_auc_score
    manifest=json.loads((out/"dataset_manifest.json").read_text(encoding="utf-8"))
    if sha(out/"evaluation_candidates.csv")!=manifest["evaluation_sha256"] or sha(out/"source_candidates.csv")!=manifest["train_ledger_sha256"]:raise ValueError("Frozen dataset changed")
    rows=read_csv(out/"source_candidates.csv");test=read_csv(out/"evaluation_candidates.csv")
    train=[r for r in rows if r["partition"]=="train_candidate"]
    isolated_cas={r["CAS"] for r in test};isolated_group={r["group"] for r in test}
    if any(r["CAS"] in isolated_cas or r["group"] in isolated_group for r in train):raise ValueError("Leakage")
    fp={s:GEN.GetFingerprint(Chem.MolFromSmiles(s)) for s in {r["SMILES"] for r in rows+test}}
    predictions=[];metrics=[]
    for model,sources in (("A_KOSHA",{"KOSHA"}),("B_NITE",{"NITE"}),("C_combined",{"KOSHA","NITE"})):
        for ep in EPS:
            pos=sorted({r["SMILES"] for r in train if r["source"] in sources and r["endpoint"]==ep and r["label_candidate"]=="P_candidate"})
            # One deterministic representative per evaluation group, with conflicting labels held.
            evaluation={}
            for r in sorted(test,key=lambda r:(r["group"],r["CAS"])):
                if r["endpoint"]==ep and r["evaluation_status"]=="candidate":evaluation.setdefault(r["group"],r)
            if not pos or not evaluation:continue
            fps=[fp[s] for s in pos];y=[];scores=[]
            for r in evaluation.values():
                sims=DataStructs.BulkTanimotoSimilarity(fp[r["SMILES"]],fps);idx=int(np.argmax(sims));score=float(sims[idx])
                y.append(int(r["label_candidate"]=="P_candidate"));scores.append(score)
                predictions.append({"model":model,"endpoint":ep,"CAS":r["CAS"],"group":r["group"],
                    "candidate_label":r["label_candidate"],"score":score,"nearest_positive_SMILES":pos[idx]})
            metrics.append({"model":model,"endpoint":ep,"train_positive_structures":len(pos),
                "evaluation_positive":sum(y),"evaluation_nonclassification":len(y)-sum(y),
                "candidate_PR_AUC":average_precision_score(y,scores) if len(set(y))==2 else "",
                "candidate_ROC_AUC":roc_auc_score(y,scores) if len(set(y))==2 else ""})
    write_csv(out/"baseline_predictions.csv",["model","endpoint","CAS","group","candidate_label","score","nearest_positive_SMILES"],predictions)
    write_csv(out/"baseline_metrics.csv",["model","endpoint","train_positive_structures","evaluation_positive","evaluation_nonclassification","candidate_PR_AUC","candidate_ROC_AUC"],metrics)
    print("Exploratory GHS candidate-label ranking only; no confirmed toxicity performance or calibrated probabilities.")

def prepare_expansion(a,out,krdir,jpdir):
    """Separate, hazard-ascertained cohort; never silently expand the original inventory."""
    if (out/"selection.json").exists():
        verify_inventory(out);build_labels(out);print("Frozen expansion already exists");return
    old=verify_inventory(krdir);oldcas={r["CAS"] for r in old}
    ledger=read_csv(jpdir/"exact_cas_lookup.csv")
    records=[]
    for r in ledger:
        cas=r["CAS"]
        if r["status"]!="exact_cas_found" or cas in oldcas:continue
        if not valid_cas(cas):raise ValueError("Invalid lookup CAS")
        meta=json.loads((jpdir/"raw/exact_cas"/(cas+".json")).read_text(encoding="utf-8"))
        if meta["CAS"]!=cas or meta["status"]!="exact_cas_found":raise ValueError("Lookup identity mismatch")
        seen=set()
        for page in meta["pages"]:
            path=jpdir/page["file"]
            if not path.resolve().is_relative_to(jpdir.resolve()) or sha(path)!=page["sha256"]:raise ValueError("Lookup checksum mismatch")
            pm=json.loads(path.with_suffix(".json").read_text(encoding="utf-8"))
            if pm["sha256"]!=sha(path) or pm["endpoint"]!="getChemList001" or pm["parameters"].get("searchWrd")!=cas or str(pm["parameters"].get("searchCnd"))!="1":
                raise ValueError("Lookup provenance mismatch")
            raw,_=parse_xml(path.read_bytes())
            for x in raw:
                row=make_record(x,cas,"NITE_targeted_expansion")
                if row["CAS"]==cas:
                    records.append(row);seen.add(row["chem_id"])
        if seen!=set(r["chem_ids"].split("|")):raise ValueError("Lookup ID list mismatch")
    # Compare against original IDs too; reject any conflicting IDs.
    combined,audit=choose_inventory(records,old)
    selected=[r for r in combined if r["CAS"] not in oldcas]
    if not selected:raise ValueError("No additional exact CAS candidates")
    write_csv(out/"inventory.csv",INV_FIELDS,selected)
    write_csv(out/"identity_audit.csv",["CAS","chem_id","status"],audit)
    dest=out/"raw/pubchem";dest.mkdir(parents=True,exist_ok=True)
    for r in selected:
        p=jpdir/"raw/pubchem"/(r["CAS"]+".json")
        if p.exists() and json.loads(p.read_text(encoding="utf-8")).get("CAS")==r["CAS"]:shutil.copy2(p,dest/p.name)
    atomic_json(out/"selection.json",{"version":"0.7-expansion","selected":len(selected),
        "inventory_sha256":sha(out/"inventory.csv"),"lookup_sha256":sha(jpdir/"exact_cas_lookup.csv"),
        "created_utc":now(),"scope":"NITE-ascertained exact-CAS additional cohort; not original KOSHA sample; never auto-train"})
    build_labels(out)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("command",choices=["build","baseline","prepare-expansion"])
    p.add_argument("--run",default="qsar_dataset_v07")
    p.add_argument("--domestic-run",default="ghs_gap_v04")
    p.add_argument("--nite-run",default="nite_evidence_v06")
    p.add_argument("--expansion-run",default="ghs_targeted_v07")
    a=p.parse_args()
    names=(a.run,a.domestic_run,a.nite_run,a.expansion_run)
    if len(set(names))!=4 or not all(re.fullmatch(r"[A-Za-z0-9_-]+",n) for n in names):p.error("Distinct safe run names required")
    base=ROOT/"outputs/kosha_msds";out,kr,jp,exp=(base/n for n in names)
    if a.command=="prepare-expansion":
        exp.mkdir(parents=True,exist_ok=True);prepare_expansion(a,exp,kr,jp)
    else:
        out.mkdir(parents=True,exist_ok=True)
        if a.command=="build":build(a,out,kr,jp)
        else:baseline(out)
if __name__=="__main__":
    try:main()
    except (ValueError,RuntimeError,OSError,KeyError) as e:raise SystemExit(str(e)) from None
