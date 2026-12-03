"""v2.4 four-source, fixed pre-score reference cohort.
Use v2.1 audited NIST exclusion groups; no change to old locked files.
Test A formal classification; B1 NTP observed effect vs study no-effect;
B2 AI-SHIPS recorded LOEL positives only. All results exploratory.
"""
import argparse, csv, math
from collections import Counter
from pathlib import Path
import numpy as np
from rdkit import Chem
from sklearn.svm import SVC
from sklearn.metrics import roc_auc_score, average_precision_score
import joblib
import semiconductor_nist_v21 as v21
import semiconductor_blood as blood
import semiconductor_multitask as mt
import semiconductor_echa as eu
import semiconductor_holdout as sh
from screening_model import P, N, fp_for, thresholds, decision
from graph_benchmark import ad
from expand500 import read_csv, sha
from ghs_gap import atomic_json
from collect import ROOT, now

BASE=eu.BASE
REF_SHA="e099ac785f87e87607e10c2468d0c7d3be44128e0911fa22067f10540eccd576"
A={"108-95-2":"P","111-76-2":"P","121-45-9":"P","67-63-0":"P","872-50-4":"P","102-71-6":"N","74-82-8":"N"}
B1={"111-76-2":"P_obs","156-60-5":"P_obs","75-65-0":"P_obs","126-33-0":"P_obs","121-44-8":"N_study"}
B2={c:"P_obs_LOEL" for c in ("56-23-5","111-76-2","121-45-9","76-03-9","872-50-4","64-17-5")}
RULES={"target":"blood_stot_re","scope":"NIST 185; fixed reference-only 14 CAS",
       "A":"official NITE classification (5P/2N); N is global STOT-RE nonclassification candidate",
       "B1":"NTP observed blood-cell effects vs no toxicologically relevant hematological effect in specified study (4/1); not GHS",
       "B2":"AI-SHIPS recorded blood-cell LOEL >0 (6); no verified negative; retrieval only",
       "B2_pool":"fixed 14 reference-only panel; others are not assumed negative",
       "model":"fixed SVM C=1 RBF balanced Morgan2048; exploratory, not new model selection",
       "AD":.4,"precision":.8,"min_decisions":10,"positive_only":True,
       "warning":"Historical panel, tiny samples, overlapping rationale trials; no independent/prospective validation claim. No all-185 screening in this run."}
KEYS=("CAS","SMILES","component")
FIELDS=["CAS","SMILES","component","test_A_NITE","test_B1_NTP","test_B2_AI_SHIPS","status","reason","InChIKey_snapshot"]
def write(out,n,fields,rows):blood.write(out,n,fields,rows)
def refs(path):
    if sha(path)!=REF_SHA:raise ValueError("Reference CSV changed; use original v2.4 file")
    rs=read_csv(path)
    if len(rs)!=185 or len({r["CAS"] for r in rs})!=185:raise ValueError("Expected 185 distinct CAS")
    for k,d in (("test_A_NITE",A),("test_B1_NTP",B1),("test_B2_AI_SHIPS",B2)):
        if {r["CAS"]:r[k] for r in rs if r[k]}!=d:raise ValueError("Fixed labels changed: "+k)
    assert len(set(A)|set(B1)|set(B2))==14
    return rs

def gate(ref,records,main):
    rr={r["CAS"]:r for r in records}
    if len(rr)!=185 or set(rr)!={r["CAS"] for r in ref}:raise ValueError("NIST population mismatch")
    v21.assert_disjoint(main,records)
    selected=[]
    for r in ref:
        c=r["CAS"]
        if c not in A and c not in B1 and c not in B2:continue
        q=rr[c];x={**{k:q[k] for k in KEYS},**{k:r[k] for k in ("test_A_NITE","test_B1_NTP","test_B2_AI_SHIPS","InChIKey_snapshot")},
            "status":"hold","reason":""}
        try:
            if q["eligibility"]!="review_required":raise ValueError("v21 hold: "+q["reason"])
            if not q["SMILES"]:raise ValueError("missing structure")
            mol=Chem.MolFromSmiles(q["SMILES"])
            if mol is None or len(Chem.GetMolFrags(mol))!=1 or not any(a.GetAtomicNum()==6 for a in mol.GetAtoms()):
                raise ValueError("outside molecular scope")
            if Chem.MolToInchiKey(mol)!=r["InChIKey_snapshot"] or q["InChIKey"]!=r["InChIKey_snapshot"]:
                raise ValueError("snapshot and local structure disagree")
            snap=Chem.MolFromSmiles(r["SMILES_snapshot"])
            if snap is None or Chem.MolToSmiles(snap)!=Chem.MolToSmiles(mol):
                raise ValueError("snapshot canonical SMILES mismatch")
            # Reference names were reviewed against NIST and source snapshots
            # in v2.4. This gate verifies local identity agreement, not registry certification.
            if q["reference_basis"]=="component_reference_conflict_hold":
                raise ValueError("connected prior reference conflict")
            x["status"]="admitted_provisional"
        except Exception as e:x["reason"]=str(e)
        selected.append(x)
    groups=Counter(r["component"] for r in selected if r["status"]=="admitted_provisional")
    for r in selected:
        if groups[r["component"]]>1:r.update(status="hold",reason="multiple reference CAS same component; no automatic representative")
    return selected

def cohort_class_counts(main):
    # Frozen v2.0/v2.1 primary labels use P_candidate / N_candidate.
    # Only reference tables A/B use the short stage-specific labels.
    for r in main:
        if r["split"] not in sh.SPLITS or r["label"] not in (P,N):
            raise ValueError("Unexpected frozen primary split/label: "+str((r["split"],r["label"])))
    return Counter((r["split"],r["label"]) for r in main)

def cohort_support(counts):
    return [stage+" insufficient class support" for stage,minn in (("fit",5),("validation",2))
            if min(counts[stage,P],counts[stage,N])<minn]

def binary_labels(rs,field,positive,negative):
    if any(r[field] not in (positive,negative) for r in rs):
        raise ValueError("Unexpected binary evaluation label: "+field)
    return np.array([int(r[field]==positive) for r in rs],dtype=int)

def precheck(src,refpath,out):
    if out.exists() and any(out.iterdir()):raise ValueError("Use new v2.4 output directory")
    m=v21.check(src);ref=refs(refpath)
    main=read_csv(src/"retained_primary.csv");records=read_csv(src/"nist_source_audit.csv")
    panel=gate(ref,records,main)
    out.mkdir(parents=True,exist_ok=True)
    write(out,"reference_gate.csv",FIELDS,panel)
    write(out,"retained_primary.csv",v21.MAIN,main)
    counts=cohort_class_counts(main)
    failures=[r["CAS"]+": "+r["reason"] for r in panel if r["status"]!="admitted_provisional"]
    failures.extend(cohort_support(counts))
    atomic_json(out/"freeze_manifest.json",{"rules":RULES,"reference_sha":sha(refpath),
        "v21_run":src.name,"v21_audit_sha":sha(src/"audit_manifest.json"),
        "versions":mt.versions(),"code_sha":sha(Path(__file__)),
        "hashes":{n:sha(out/n) for n in ("reference_gate.csv","retained_primary.csv")},
        "admitted":sum(r["status"]=="admitted_provisional" for r in panel),
        "blockers":failures,"cohort_counts":[{"stage":s,"P":counts[s,P],"N":counts[s,N]} for s in sh.SPLITS],
        "created_utc":now()})
    print("GATE",len(panel),"admitted",sum(r["status"]=="admitted_provisional" for r in panel),"BLOCKERS",failures,flush=True)

def rank_recall(scores,positive,k):
    # Fractional tie handling at boundary; non-positive unknowns not negatives.
    scores=np.asarray(scores);positive=np.asarray(positive,dtype=bool)
    if not positive.any():return ""
    cut=np.sort(scores)[-k];above=scores>cut;ties=scores==cut
    return float((positive[above].sum()+(k-above.sum())*positive[ties].mean())/positive.sum())

def execute(out):
    f=eu.jread(out/"freeze_manifest.json")
    if f["rules"]!=RULES or f["reference_sha"]!=REF_SHA or f["versions"]!=mt.versions() or f["code_sha"]!=sha(Path(__file__)):
        raise ValueError("Frozen code/environment/reference changed")
    eu.verify(out,f["hashes"])
    src=BASE/f["v21_run"];v21.check(src)
    if sha(src/"audit_manifest.json")!=f["v21_audit_sha"]:raise ValueError("v21 changed")
    if f["blockers"]:raise ValueError("Blocked reference gate: "+str(f["blockers"]))
    if (out/"run_manifest.json").exists():raise ValueError("Run already frozen")
    main=read_csv(out/"retained_primary.csv");panel=read_csv(out/"reference_gate.csv")
    counts=cohort_class_counts(main)
    if cohort_support(counts):raise ValueError("TRAIN BLOCKED: "+str(cohort_support(counts)))
    if f["cohort_counts"]!=[{"stage":s,"P":counts[s,P],"N":counts[s,N]} for s in sh.SPLITS]:
        raise ValueError("Frozen cohort counts mismatch")
    if len(panel)!=14 or any(r["status"]!="admitted_provisional" for r in panel):raise ValueError("Fixed 14 required")
    v21.assert_disjoint(main,read_csv(src/"nist_source_audit.csv"))
    fp={s:fp_for(s) for s in {r["SMILES"] for r in main+panel}}
    fit=[r for r in main if r["split"]=="fit"];val=[r for r in main if r["split"]=="validation"]
    model=SVC(C=1.,kernel="rbf",gamma="scale",class_weight="balanced").fit(mt.matrix(fit,fp),blood.y_of(fit))
    def predict(rs):
        return model.decision_function(mt.matrix(rs,fp)),ad(rs,fit,fp)
    vs,va=predict(val)
    t=thresholds(blood.y_of(val),vs,va,.4,.8,10,False)
    scores,sim=predict(panel)
    preds=[]
    for i,r in enumerate(panel):
        d,why=decision(float(scores[i]),float(sim[i]),t,.4)
        preds.append({**r,"score":float(scores[i]),"nearest_train_similarity":float(sim[i]),"decision":d,"decision_reason":why})
    write(out,"reference_predictions.csv",FIELDS+["score","nearest_train_similarity","decision","decision_reason"],sorted(preds,key=lambda r:(-r["score"],r["CAS"])))
    results=[]
    def eval_binary(stage,rs,lab,s,similarity,positive,negative):
        if not rs:return
        y=binary_labels(rs,lab,positive,negative); both=len(set(y))==2
        results.append({"stage":stage,"n":len(rs),"P":int(y.sum()),"N":len(y)-int(y.sum()),
            "ROC_AUC":float(roc_auc_score(y,s)) if both else "",
            "AP":float(average_precision_score(y,s)) if both else "",
            "AD_fraction":float(np.mean(similarity>=.4)),
            "note":"Descriptive only; study-level outcome for B1, not GHS; no independent validation claim"})
    for st in ("validation","general_evaluation"):
        q=[r for r in main if r["split"]==st]
        if q:
            s,d=predict(q);eval_binary(st,q,"label",s,d,P,N)
    for name,field,positive,negative in (("A_NITE","test_A_NITE","P","N"),("B1_NTP","test_B1_NTP","P_obs","N_study")):
        ix=[i for i,r in enumerate(panel) if r[field]]
        eval_binary(name,[panel[i] for i in ix],field,scores[ix],sim[ix],positive,negative)
    write(out,"evaluation_metrics.csv",["stage","n","P","N","ROC_AUC","AP","AD_fraction","note"],results)
    rank=[]
    for name,positive in (("B2_AI_SHIPS_LOEL",[bool(r["test_B2_AI_SHIPS"]) for r in panel]),
                          ("B_observed_not_formal_P",[r["test_A_NITE"]!="P" and (r["test_B1_NTP"]=="P_obs" or bool(r["test_B2_AI_SHIPS"])) for r in panel])):
        for frac in (.1,.2,.5):
            k=max(1,math.ceil(frac*len(panel)))
            rank.append({"stage":name,"pool_n":len(panel),"observed_P":sum(positive),"k":k,
                         "actual_fraction":k/len(panel),"recall_at_k":rank_recall(scores,positive,k),
                         "random_expected_recall":k/len(panel),"note":"reference-only enrichment; unknowns not negative"})
    write(out,"retrieval_metrics.csv",["stage","pool_n","observed_P","k","actual_fraction","recall_at_k","random_expected_recall","note"],rank)
    joblib.dump(model,out/"model.joblib",compress=3)
    atomic_json(out/"run_manifest.json",{"freeze_sha":sha(out/"freeze_manifest.json"),"thresholds":t,
        "created_utc":now(),"hashes":{n:sha(out/n) for n in ("reference_predictions.csv","evaluation_metrics.csv","retrieval_metrics.csv","model.joblib")},
        "warning":RULES["warning"]})
    print("COMPLETE",results,rank,flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("command",choices=("smoke","gate","run"))
    p.add_argument("--v21-run",default="semiconductor_nist_v21")
    p.add_argument("--run",default="semiconductor_reference_v24")
    p.add_argument("--reference",type=Path,default=ROOT/"nist185_reference_v24.csv")
    a=p.parse_args()
    if Path(a.run).name!=a.run or not a.run.startswith("semiconductor_reference_v24"):p.error("Invalid run")
    if Path(a.v21_run).name!=a.v21_run or not a.v21_run.startswith("semiconductor_nist_v21"):p.error("Invalid v21 run")
    out=BASE/a.run
    if a.command=="smoke":
        refs(a.reference);assert rank_recall([1,1,0],[True,False,False],1)==.5
        # Regression: real frozen label strings, not reference-table P/N.
        assert P=="P_candidate" and N=="N_candidate"
        rr=[{"split":s,"label":lab} for s,n in (("fit",5),("validation",2)) for lab in (P,N) for _ in range(n)]
        cc=cohort_class_counts(rr)
        assert cc["fit",P]==5 and cc["fit",N]==5 and cc["validation",P]==2 and cc["validation",N]==2
        assert not cohort_support(cc)
        assert cohort_support(cohort_class_counts(rr[:-1]))==["validation insufficient class support"]
        assert binary_labels([{"label":P},{"label":N}],"label",P,N).tolist()==[1,0]
        assert binary_labels([{"ref":"P"},{"ref":"N"}],"ref","P","N").tolist()==[1,0]
        assert binary_labels([{"ref":"P_obs"},{"ref":"N_study"}],"ref","P_obs","N_study").tolist()==[1,0]
        try:cohort_class_counts([{"split":"fit","label":"U"}])
        except ValueError:pass
        else:raise AssertionError("Unknown frozen label must not pass")
        print("v2.4 SMOKE OK (reference checksum, tie and frozen-label regression tests)")
    elif a.command=="gate":precheck(BASE/a.v21_run,a.reference,out)
    else:execute(out)
if __name__=="__main__":main()
