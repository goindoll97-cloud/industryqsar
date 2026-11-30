"""KM-RET v0.8: endpoint-level GHS candidate screening, not a legal classification.
Candidate mode is exploratory; reviewed mode never invents negative labels.
"""
import argparse
import hashlib
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

import joblib
import numpy as np
import sklearn
from rdkit import Chem, DataStructs, rdBase
from rdkit.Chem.Scaffolds import MurckoScaffold
from sklearn.ensemble import RandomForestClassifier
from sklearn.svm import SVC, OneClassSVM
from sklearn.metrics import average_precision_score, roc_auc_score, matthews_corrcoef
from collect import ROOT, write_csv, now
from expand500 import read_csv, sha
from ghs_gap import atomic_json
from qsar_dataset import EPS, GEN, index_unique

SOURCES={"A_KOSHA":{"KOSHA"},"B_NITE":{"NITE"},"C_combined":{"KOSHA","NITE"}}
MODELS=("tanimoto","rf","svm","xgb","oneclass","pu")
GAP={"endpoint_not_listed","classification_data_missing","not_classified"}
P="P_candidate"; N="N_candidate"
SEED=42

class Union:
    def __init__(self):self.parent={}
    def find(self,k):
        if k not in self.parent:self.parent[k]=k
        while self.parent[k]!=k:
            self.parent[k]=self.parent[self.parent[k]];k=self.parent[k]
        return k
    def join(self,a,b):
        x,y=self.find(a),self.find(b)
        if x!=y:self.parent[max(x,y)]=min(x,y)

def fp_for(smiles):
    mol=Chem.MolFromSmiles(smiles)
    if mol is None or len(Chem.GetMolFrags(mol))!=1 or not any(a.GetAtomicNum()==6 for a in mol.GetAtoms()):
        raise ValueError("Invalid, multi-fragment or non-carbon structure")
    return GEN.GetFingerprint(mol)

def scaffold(s):
    m=Chem.MolFromSmiles(s)
    v=MurckoScaffold.MurckoScaffoldSmiles(mol=m,includeChirality=False)
    return v or ""

def assign_groups(rows,test,fps):
    """Transitive CAS, normalized group, connectivity and identical fingerprint union."""
    u=Union(); fpkeys={s:hashlib.sha256(DataStructs.BitVectToBinaryText(f)).hexdigest() for s,f in fps.items()}
    for r in rows+test:
        k="g:"+r["group"]
        for other in ("c:"+r["CAS"],"s:"+r["connectivity"],"f:"+fpkeys[r["SMILES"]]):u.join(k,other)
    scaffolds={s:scaffold(s) for s in fps}
    for r in rows+test:
        r["component"]=u.find("g:"+r["group"])
        r["scaffold"]=scaffolds[r["SMILES"]]
    # Evaluation components isolated across all endpoints; keep evaluation rows frozen.
    blocked={r["component"] for r in test}
    for r in rows:
        r["v08_partition"]="evaluation_component_hold" if r["component"] in blocked else r["partition"]
    # P/N disagreement inside identical-feature group is not resolvable with this representation.
    states=defaultdict(set)
    for r in rows:
        if r["label_candidate"] in (P,N):states[r["endpoint"],r["component"]].add(r["label_candidate"])
    for r in rows:
        if r["v08_partition"]=="train_candidate" and len(states[r["endpoint"],r["component"]])>1:
            r["v08_partition"]="feature_label_conflict_hold"
    ev=defaultdict(set)
    for r in test:ev[r["endpoint"],r["component"]].add(r["label_candidate"])
    for r in test:
        r["v08_evaluation"]="candidate" if r["evaluation_status"]=="candidate" and len(ev[r["endpoint"],r["component"]])==1 else "conflict_hold"
    return rows,test

def reviewed_labels(rows,review,mode):
    idx=index_unique(review,("source","CAS","endpoint"))
    for r in rows:
        raw=r["label_candidate"];v=idx.get((r["source"],r["CAS"],r["endpoint"]),{})
        if mode=="candidate":
            # Honor explicit manual rejection, without inferring approval from keyword mentions.
            label=raw if v.get("review_status") not in ("rejected","excluded") else "hold"
        else:
            if raw=="U":label="U"
            else:
                label=raw if (v.get("review_status")=="approved" and v.get("reviewed_label")=={P:"P",N:"N"}.get(raw)
                              and v.get("candidate_label")==raw and v.get("notes","").strip()) else "hold"
        r["learning_label"]=label

def select_representatives(rows):
    """One row per component per endpoint. P/N override U; contradictions excluded."""
    by=defaultdict(list)
    for r in rows:by[r["component"]].append(r)
    result=[]
    for k,rs in sorted(by.items()):
        labels={r["learning_label"] for r in rs}&{P,N}
        if len(labels)>1:continue
        target=next(iter(labels)) if labels else "U"
        eligible=[r for r in rs if r["learning_label"]==target]
        if eligible:result.append(sorted(eligible,key=lambda r:(r["SMILES"],r["CAS"],r["source"]))[0])
    return result

def split_pool(rows,seed):
    """One globally fixed scaffold-aware development split, no evaluation labels used."""
    u=Union()
    for r in rows:
        k=r["component"];u.find(k)
        if r["scaffold"]:u.join(k,"scaffold:"+r["scaffold"])
    fit=[];val=[]
    for r in rows:
        r["split_group"]=u.find(r["component"])
        # Stable, label-independent assignment; no search for a favorable split.
        value=int(hashlib.sha256((str(seed)+":"+r["split_group"]).encode()).hexdigest()[:12],16)/16**12
        (val if value<0.25 else fit).append(r)
    return fit,val

def array(f):
    v=np.zeros(2048,dtype=np.uint8);DataStructs.ConvertToNumpyArray(f,v);return v

def matrix(rows,fps):
    return np.asarray([array(fps[r["SMILES"]]) for r in rows],dtype=np.float32).reshape(-1,2048)

def fit_model(method,rows,fps,seed,jobs,bags):
    pos=[r for r in rows if r["learning_label"]==P]
    neg=[r for r in rows if r["learning_label"]==N]
    unl=[r for r in rows if r["learning_label"]=="U"]
    if len(pos)<10:raise ValueError("fewer than 10 positive components")
    if method=="tanimoto":used=pos;model=None
    elif method=="oneclass":
        used=pos;model=OneClassSVM(nu=.1,kernel="rbf",gamma="scale").fit(matrix(pos,fps))
    elif method=="pu":
        # Bagged P vs randomly sampled U. N is not used in this method.
        if len(unl)<10:raise ValueError("fewer than 10 unlabeled components")
        rng=np.random.default_rng(seed);model=[];selected=set()
        for i in range(bags):
            idx=rng.choice(len(unl),size=min(len(unl),len(pos)),replace=False)
            selected.update(int(k) for k in idx)
            batch=pos+[unl[k] for k in idx]
            y=np.r_[np.ones(len(pos),dtype=int),np.zeros(len(idx),dtype=int)]
            model.append(RandomForestClassifier(n_estimators=100,min_samples_leaf=2,n_jobs=jobs,random_state=seed+i).fit(matrix(batch,fps),y))
        used=pos+[unl[k] for k in sorted(selected)]
    else:
        if len(neg)<10:raise ValueError("fewer than 10 nonclassification components")
        used=pos+neg;y=np.r_[np.ones(len(pos),dtype=int),np.zeros(len(neg),dtype=int)]
        if method=="rf":model=RandomForestClassifier(n_estimators=300,class_weight="balanced",min_samples_leaf=2,n_jobs=jobs,random_state=seed)
        elif method=="svm":model=SVC(C=1,kernel="rbf",gamma="scale",class_weight="balanced")
        elif method=="xgb":
            from xgboost import XGBClassifier
            model=XGBClassifier(n_estimators=200,max_depth=4,learning_rate=.05,subsample=.8,colsample_bytree=.8,
                               scale_pos_weight=len(neg)/len(pos),random_state=seed,n_jobs=jobs,eval_metric="logloss")
        else:raise ValueError("Unknown method")
        model.fit(matrix(used,fps),y)
    return {"method":method,"model":model,"train_smiles":[r["SMILES"] for r in used],
            "train_components":[r["component"] for r in used],
            "n_positive":len(pos),"n_nonclassification":len(neg) if method in ("rf","svm","xgb") else 0,
            "n_unlabeled":len(used)-len(pos) if method=="pu" else 0}

def scores(bundle,smiles,fps):
    fs=[fps[s] for s in smiles];train=[fps[s] for s in bundle["train_smiles"]]
    ad=np.array([max(DataStructs.BulkTanimotoSimilarity(f,train)) for f in fs])
    method=bundle["method"];m=bundle["model"]
    if method=="tanimoto":return ad,ad
    x=np.asarray([array(f) for f in fs],dtype=np.float32)
    if method in ("svm","oneclass"):s=m.decision_function(x)
    elif method=="pu":s=np.mean([t.predict_proba(x)[:,1] for t in m],axis=0)
    else:s=m.predict_proba(x)[:,1]
    return np.asarray(s).reshape(-1),ad

def thresholds(y,s,ad,min_ad,target,min_count,allow_n):
    """Empirical development-set precision constraints; no probability calibration."""
    ok=ad>=min_ad
    if len(set(y[ok]))!=2:return {"p":None,"n":None,"p_support":0,"n_support":0}
    high=[];low=[]
    for t in np.unique(s[ok]):
        p=ok&(s>=t);n=ok&(s<=t)
        if p.sum()>=min_count and y[p].mean()>=target:high.append((int(p.sum()),float(t)))
        if allow_n and n.sum()>=min_count and (1-y[n]).mean()>=target:low.append((int(n.sum()),float(t)))
    p=max(high,default=(0,None));n=max(low,default=(0,None))
    if p[1] is not None and n[1] is not None and n[1]>=p[1]:n=(0,None)
    return {"p":p[1],"n":n[1],"p_support":p[0],"n_support":n[0]}

def decision(score,ad,t,min_ad):
    if ad<min_ad:return "U","outside_similarity_domain"
    if t["p"] is not None and score>=t["p"]:return "P","positive_screening_candidate"
    if t["n"] is not None and score<=t["n"]:return "N_candidate","nonclassification_screening_candidate"
    return "U","insufficient_decision_support"

def evaluation_reps(test,ep):
    by=defaultdict(list)
    for r in test:
        if r["endpoint"]==ep and r["v08_evaluation"]=="candidate":by[r["component"]].append(r)
    return [sorted(v,key=lambda r:(r["CAS"],r["SMILES"]))[0] for k,v in sorted(by.items())]

def metric(y,s,dec):
    p=np.array([d=="P" for d in dec]);n=np.array([d=="N_candidate" for d in dec]);keep=p|n
    k=max(1,int(np.ceil(.1*len(y))))
    # Average precision at the top-k boundary under ties, rather than CAS-order artifacts.
    cut=np.sort(s)[-k];above=s>cut;ties=s==cut
    precision=(y[above].sum()+(k-above.sum())*y[ties].mean())/k
    return {"AP":float(average_precision_score(y,s)) if len(set(y))==2 else "",
            "ROC_AUC":float(roc_auc_score(y,s)) if len(set(y))==2 else "",
            "positive_fraction":float(y.mean()),"precision_top_10pct":float(precision),
            "P_recall_all":float(p[y==1].mean()) if (y==1).any() else "",
            "P_precision":float(y[p].mean()) if p.any() else "",
            "N_precision":float((1-y[n]).mean()) if n.any() else "",
            "coverage":float(keep.mean()),"MCC_decided":float(matthews_corrcoef(y[keep],p[keep].astype(int))) if keep.any() and len(set(y[keep]))==2 else "",
            "n_P":int(p.sum()),"n_N_candidate":int(n.sum()),"n_U":int((~keep).sum())}

def load_inputs(src):
    m=json.loads((src/"dataset_manifest.json").read_text(encoding="utf-8"))
    for name,key in (("source_candidates.csv","train_ledger_sha256"),("evaluation_candidates.csv","evaluation_sha256")):
        if sha(src/name)!=m[key]:raise ValueError("v0.7 frozen ledger mismatch: "+name)
    rows=read_csv(src/"source_candidates.csv");test=read_csv(src/"evaluation_candidates.csv")
    review=read_csv(src/"review_queue.csv")
    return rows,test,review,m

def train(a,src,out):
    if (out/"training_manifest.json").exists():raise ValueError("Run already completed; choose a new --run")
    rows,test,review,m=load_inputs(src)
    fps={s:fp_for(s) for s in sorted({r["SMILES"] for r in rows+test})}
    rows,test=assign_groups(rows,test,fps);reviewed_labels(rows,review,a.label_mode)
    pool=[r for r in rows if r["v08_partition"]=="train_candidate" and r["learning_label"] in (P,N,"U")]
    if a.purge_eval_scaffolds:
        held={r["scaffold"] for r in test if r["scaffold"]}
        held_components={r["component"] for r in pool if r["scaffold"] in held}
        for r in pool:
            if r["component"] in held_components:r["v08_partition"]="evaluation_scaffold_hold"
        pool=[r for r in pool if r["v08_partition"]=="train_candidate"]
    fit,val=split_pool(pool,SEED)
    assert not ({r["component"] for r in fit}&{r["component"] for r in val})
    assert not ({r["scaffold"] for r in fit if r["scaffold"]}&{r["scaffold"] for r in val if r["scaffold"]})
    assert not ({r["component"] for r in fit+val}&{r["component"] for r in test})
    split={r["component"]:"fit" for r in fit}|{r["component"]:"validation" for r in val}
    for r in rows:r["split"]=split.get(r["component"],"hold") if r["v08_partition"]=="train_candidate" and r["learning_label"] in (P,N,"U") else "hold"
    write_csv(out/"split_audit.csv",["source","CAS","endpoint","group","component","scaffold","label_candidate","learning_label","v08_partition","split"],rows)
    write_csv(out/"evaluation_audit.csv",["CAS","endpoint","group","component","scaffold","label_candidate","v08_evaluation"],test)
    preds=[];metrics=[];skips=[];files=[];methods=a.algorithms.split(",")
    model_dir=out/"models";model_dir.mkdir(exist_ok=True)
    for ep in EPS:
        ev=evaluation_reps(test,ep)
        # Common NITE validation; no evaluation labels used in fitting or thresholds.
        vv=select_representatives([r for r in val if r["endpoint"]==ep and r["source"]=="NITE" and r["learning_label"] in (P,N)])
        if not ev:continue
        for source,sources in SOURCES.items():
            tr=select_representatives([r for r in fit if r["endpoint"]==ep and r["source"] in sources])
            for method in methods:
                ident=source+"__"+ep+"__"+method
                if source=="A_KOSHA" and method in ("rf","svm","xgb"):continue
                print("Training",ident,flush=True)
                try:
                    bundle=fit_model(method,tr,fps,SEED,a.jobs,a.bags)
                except (ValueError,ImportError) as e:
                    skips.append({"model":ident,"reason":str(e)});continue
                t={"p":None,"n":None,"p_support":0,"n_support":0}
                if vv:
                    vs,va=scores(bundle,[r["SMILES"] for r in vv],fps)
                    vy=np.array([int(r["learning_label"]==P) for r in vv])
                    t=thresholds(vy,vs,va,a.min_ad,a.target_precision,a.min_decisions,method in ("rf","svm","xgb"))
                bundle.update(model_id=ident,endpoint=ep,source=source,thresholds=t,min_ad=a.min_ad,label_mode=a.label_mode)
                path=model_dir/(ident+".joblib");joblib.dump(bundle,path,compress=3);files.append({"file":path.relative_to(out).as_posix(),"sha256":sha(path)})
                es,ea=scores(bundle,[r["SMILES"] for r in ev],fps)
                y=np.array([int(r["label_candidate"]==P) for r in ev])
                decisions=[decision(s,ad,t,a.min_ad) for s,ad in zip(es,ea)]
                for r,s,ad,(d,reason) in zip(ev,es,ea,decisions):
                    preds.append({"model":ident,"endpoint":ep,"CAS":r["CAS"],"component":r["component"],
                        "reference_label":r["label_candidate"],"score":float(s),"nearest_train_similarity":float(ad),
                        "decision":d,"reason":reason})
                metrics.append({"model":ident,"source":source,"endpoint":ep,"algorithm":method,
                    "train_P":bundle["n_positive"],"train_N_candidate":bundle["n_nonclassification"],"train_U":bundle["n_unlabeled"],
                    "validation_P":sum(r["learning_label"]==P for r in vv),"validation_N":sum(r["learning_label"]==N for r in vv),
                    "evaluation_P":int(y.sum()),"evaluation_N_candidate":int(len(y)-y.sum()),
                    "P_threshold":t["p"],"N_threshold":t["n"],"validation_P_support":t["p_support"],"validation_N_support":t["n_support"],
                    **metric(y,es,[d for d,_ in decisions])})
    pred_fields=["model","endpoint","CAS","component","reference_label","score","nearest_train_similarity","decision","reason"]
    metric_fields=["model","source","endpoint","algorithm","train_P","train_N_candidate","train_U","validation_P","validation_N",
        "evaluation_P","evaluation_N_candidate","P_threshold","N_threshold","validation_P_support","validation_N_support",
        "AP","ROC_AUC","positive_fraction","precision_top_10pct","P_recall_all","P_precision","N_precision","coverage","MCC_decided","n_P","n_N_candidate","n_U"]
    write_csv(out/"benchmark_predictions.csv",pred_fields,preds);write_csv(out/"benchmark_metrics.csv",metric_fields,metrics)
    write_csv(out/"skipped_models.csv",["model","reason"],skips)
    summary={"trained_models":len(files),"skipped_models":len(skips),"fit_components":len({r["component"] for r in fit}),
        "validation_components":len({r["component"] for r in val}),"evaluation_components":len({r["component"] for r in test}),
        "v08_partition":dict(Counter(r["v08_partition"] for r in rows)),
        "learning_labels":dict(Counter(r["learning_label"] for r in pool)),
        "label_mode":a.label_mode,"warning":"Previously inspected candidate development evaluation, not independent test. Scores are not toxicity probabilities."}
    atomic_json(out/"benchmark_summary.json",summary)
    atomic_json(out/"training_manifest.json",{"source_manifest":m,"review_sha256":sha(src/"review_queue.csv"),
        "settings":{"seed":SEED,"algorithms":methods,"min_ad":a.min_ad,"target_precision":a.target_precision,
        "min_decisions":a.min_decisions,"bags":a.bags,"purge_eval_scaffolds":a.purge_eval_scaffolds,"label_mode":a.label_mode},
        "versions":{"rdkit":rdBase.rdkitVersion,"sklearn":sklearn.__version__,"numpy":np.__version__},
        "models":files,"created_utc":now()})
    print(json.dumps(summary,ensure_ascii=False,indent=2))

def predict(a,out):
    """Only load locally trained, trusted joblib bundles; never untrusted model files."""
    manifest=json.loads((out/"training_manifest.json").read_text(encoding="utf-8"))
    rows=read_csv(Path(a.input));result=[]
    bundles=[]
    for rec in manifest["models"]:
        path=out/rec["file"]
        if not path.resolve().is_relative_to(out.resolve()) or sha(path)!=rec["sha256"]:raise ValueError("Model hash mismatch")
        if a.model and path.stem!=a.model:continue
        bundles.append(joblib.load(path))
    if not bundles:raise ValueError("No matching model")
    train_fps={s:fp_for(s) for s in sorted({s for b in bundles for s in b["train_smiles"]})}
    for i,r in enumerate(rows,1):
        s=r["SMILES"];ident=r.get("id") or str(i)
        try:f=fp_for(s)
        except ValueError:
            for b in bundles:result.append({"id":ident,"SMILES":s,"model":b["model_id"],"endpoint":b["endpoint"],"decision":"U","reason":"unsupported_structure","review_priority":"needs_structure_review"})
            continue
        for b in bundles:
            train_fps[s]=f
            ss,aa=scores(b,[s],train_fps);d,reason=decision(ss[0],aa[0],b["thresholds"],b["min_ad"])
            status=r.get(b["endpoint"]+"_msds_status","unknown")
            priority=("high_review_candidate" if status in GAP else "check_existing_classification") if d=="P" else "additional_evidence_needed" if d=="U" else "lower_screening_signal_not_safe"
            result.append({"id":ident,"SMILES":s,"model":b["model_id"],"endpoint":b["endpoint"],"score":float(ss[0]),
                "nearest_train_similarity":float(aa[0]),"decision":d,"reason":reason,"msds_status":status,"review_priority":priority})
    write_csv(Path(a.output),["id","SMILES","model","endpoint","score","nearest_train_similarity","decision","reason","msds_status","review_priority"],result)
    print("Screening candidates only; do not use for legal classification or safety clearance.")

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("command",choices=["train","predict"])
    p.add_argument("--source-run",default="qsar_dataset_v07")
    p.add_argument("--run",default="screening_v08")
    p.add_argument("--label-mode",choices=["candidate","reviewed"],default="reviewed")
    p.add_argument("--algorithms",default="tanimoto,rf,svm,xgb,oneclass,pu")
    p.add_argument("--jobs",type=int,default=2);p.add_argument("--bags",type=int,default=10)
    p.add_argument("--min-ad",type=float,default=.4);p.add_argument("--target-precision",type=float,default=.8)
    p.add_argument("--min-decisions",type=int,default=10);p.add_argument("--purge-eval-scaffolds",action="store_true")
    p.add_argument("--input");p.add_argument("--output",default="screening_predictions.csv");p.add_argument("--model")
    a=p.parse_args()
    if a.run==a.source_run or not all(re.fullmatch(r"[A-Za-z0-9_-]+",n) for n in (a.run,a.source_run)):p.error("Distinct safe run names required")
    if len(set(a.algorithms.split(",")))!=len(a.algorithms.split(",")) or not set(a.algorithms.split(","))<=set(MODELS) or a.jobs<1 or a.bags<1 or a.min_decisions<1 or not 0<=a.min_ad<=1 or not .5<a.target_precision<=1:p.error("Invalid configuration")
    base=ROOT/"outputs/kosha_msds";out=base/a.run;src=base/a.source_run
    if a.command=="train":
        out.mkdir(parents=True,exist_ok=True);train(a,src,out)
    else:
        if not a.input:p.error("--input required")
        predict(a,out)
if __name__=="__main__":
    main()
