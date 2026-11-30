"""v1.2: common representation-safe cohorts, scaffold CV and overall optimization.
Candidate labels only; previously inspected validation/evaluation are exploratory.
"""
import argparse
import hashlib
import json
import math
import re
from collections import defaultdict
from pathlib import Path

import joblib
import numpy as np
import torch
from torch import nn
from sklearn.ensemble import RandomForestClassifier
from sklearn.svm import SVC
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score,average_precision_score
from sklearn.model_selection import StratifiedGroupKFold
from collect import ROOT,write_csv,now
from expand500 import sha,read_csv
from ghs_gap import atomic_json
from qsar_dataset import EPS
from screening_model import P,N,Union,matrix
from graph_benchmark import graph_cache,seed_all,ad
from overall_benchmark import (SOURCES,FIELDS,PRED,RANK_FIELDS,record,ranking,
    task_matrix,masked_loss,loader,forward,predict_nn,snapshots)
from foundation_benchmark import context,load_cache,version_info,baseline_hashes

METHODS=("morgan_rf","morgan_svm","chemberta_rf","chemberta_svm","hybrid_rf","hybrid_svm","mt_gcn")
SEEDS=(42,43,44)
SPLITS=("fit","validation","evaluation")
AUDIT=["source","endpoint","split","CAS","SMILES","component","scaffold","representation_group","cv_group","fold","label","kept","reason"]
CV_FIELDS=["source","algorithm","trial","fold","endpoint","train_P","train_N","test_P","test_N","ROC_AUC","AP"]
TRIAL_FIELDS=["source","algorithm","trial","macro_ROC_AUC","macro_AP","params"]
BEST_FIELDS=["source","algorithm","trial","cv_macro_ROC_AUC","cv_macro_AP","params"]

def model_versions():
    from importlib.metadata import version,PackageNotFoundError
    v=version_info()
    for pkg in ("torch-geometric","optuna"):
        try:v[pkg]=version(pkg)
        except PackageNotFoundError:v[pkg]="not installed"
    return v

def label(r,split):
    return r["label_candidate"] if split=="evaluation" else r["learning_label"]

def representation_groups(sets,x,tokens):
    u=Union()
    for tr,vv,ev in sets.values():
        for r in tr+vv+ev:
            s=r["SMILES"];k="s:"+s
            u.join(k,"c:"+r["component"])
            u.join(k,"t:"+tokens[s]["token_sha256"])
            u.join(k,"e:"+hashlib.sha256(np.ascontiguousarray(x[s]).tobytes()).hexdigest())
    return u

def strict_sets(sets,x,tokens):
    """Keep evaluation unchanged; drop lower-priority representation components globally.
    No label used for filtering; all methods use identical filtered rows.
    """
    u=representation_groups(sets,x,tokens);priority=defaultdict(int)
    for tr,vv,ev in sets.values():
        for i,rs in enumerate((tr,vv,ev)):
            for r in rs:
                g=u.find("s:"+r["SMILES"]);priority[g]=max(priority[g],i)
    out={};audit=[]
    for (source,ep),parts in sets.items():
        kept=[]
        for i,rs in enumerate(parts):
            group=[]
            for r in rs:
                g=u.find("s:"+r["SMILES"]);ok=priority[g]==i
                row={**r,"representation_group":g}
                if ok:group.append(row)
                audit.append({**row,"source":source,"endpoint":ep,"split":SPLITS[i],"label":label(r,SPLITS[i]),
                    "kept":int(ok),"reason":"" if ok else "representation_overlap_with_"+SPLITS[priority[g]]})
            kept.append(group)
        out[source,ep]=tuple(kept)
    partitions=[{r["representation_group"] for parts in out.values() for r in parts[i]} for i in range(3)]
    if any(partitions[i]&partitions[j] for i,j in ((0,1),(0,2),(1,2))):raise ValueError("Representation leakage")
    for (source,ep),(tr,vv,ev) in out.items():
        for rs,split in ((tr,"fit"),(vv,"validation"),(ev,"evaluation")):
            if {label(r,split) for r in rs}!={P,N}:raise ValueError("Missing class after filtering: "+source+" "+ep+" "+split)
    return out,audit

def plan_folds(sets,k=3,attempts=64):
    """Common transitive component/token/embedding/scaffold grouping across all tasks.
    Choose balanced group allocation by fit labels only, never by model performance.
    Acyclic structures do not share a fake empty scaffold.
    """
    u=Union();rows=[];strata=[]
    for (source,ep),(tr,_,_) in sets.items():
        for r in tr:
            g=r["representation_group"];u.find(g)
            if r["scaffold"]:u.join(g,"scaffold:"+r["scaffold"])
            rows.append(r);strata.append(source+"|"+ep+"|"+r["learning_label"])
    groups=np.array([u.find(r["representation_group"]) for r in rows])
    y=np.array(strata);classes=sorted(set(strata));best=None
    for seed in range(42,42+attempts):
        folds=list(StratifiedGroupKFold(n_splits=k,shuffle=True,random_state=seed).split(np.zeros(len(y)),y,groups))
        counts=np.array([[np.sum(y[te]==c) for c in classes] for _,te in folds])
        total=counts.sum(0)
        if counts.min()<2 or (total-counts).min()<10:continue
        loss=float(np.mean((counts/total-1/k)**2))
        if best is None or (loss,seed)<best[:2]:best=(loss,seed,folds)
    if best is None:raise ValueError("No feasible common scaffold split (each fold requires >=2 validation and >=10 training per class); do not silently use random splits")
    assignment={}
    for f,(_,te) in enumerate(best[2]):
        for i in te:
            g=groups[i]
            if g in assignment and assignment[g]!=f:raise ValueError("Group leakage")
            assignment[g]=f
    mapping={r["representation_group"]:(str(g),assignment[g]) for r,g in zip(rows,groups)}
    return mapping,{"folds":k,"allocation_seed":best[1],"balance_loss":best[0],"attempts":attempts}

def subcohort(sets,source,fold,mapping):
    fit={};held={}
    for ep in EPS:
        tr=sets[source,ep][0]
        fit[ep]=[r for r in tr if mapping[r["representation_group"]][1]!=fold]
        held[ep]=[r for r in tr if mapping[r["representation_group"]][1]==fold]
    return fit,held

def block_matrix(rs,fp,x,representation):
    m=matrix(rs,fp) if representation!="chemberta" else None
    c=np.stack([x[r["SMILES"]] for r in rs]).astype(np.float32) if representation!="morgan" else None
    return m,c

def transform(rs,fp,x,representation,head,prep=None,alpha=.5):
    m,c=block_matrix(rs,fp,x,representation)
    if head=="rf":
        return (m if c is None else c if m is None else np.concatenate((m,c),axis=1)),{}
    if representation=="morgan":return m,{}
    if prep is None:
        prep={"scaler":StandardScaler().fit(c)}
        if representation=="hybrid":
            # Equalize typical centered block norms, not merely number of features.
            prep["morgan_scale"]=float(max(np.sqrt(np.var(m,axis=0).sum()),1e-8))
            prep["alpha"]=alpha
    c=prep["scaler"].transform(c).astype(np.float32)
    if representation=="chemberta":return c,prep
    alpha=prep["alpha"]
    c=c/math.sqrt(c.shape[1])*math.sqrt(alpha)
    m=m/prep["morgan_scale"]*math.sqrt(1-alpha)
    return np.concatenate((m,c),axis=1),prep

def fit_classical(method,rs,fp,x,params,seed,threads):
    rep,head=method.rsplit("_",1)
    xx,prep=transform(rs,fp,x,rep,head,alpha=params.get("alpha",.5))
    y=np.array([int(r["learning_label"]==P) for r in rs])
    if head=="rf":
        model=RandomForestClassifier(n_estimators=params["n_estimators"],max_depth=params["max_depth"],
            min_samples_leaf=params["min_samples_leaf"],max_features=params["max_features"],
            class_weight=params["class_weight"],n_jobs=threads,random_state=seed)
    else:
        model=SVC(C=params["C"],gamma=params.get("gamma","scale"),kernel=params["kernel"],class_weight=params["class_weight"])
    model.fit(xx,y)
    return {"model":model,"prep":prep,"method":method}

def predict_classical(bundle,rs,fp,x):
    rep,head=bundle["method"].rsplit("_",1)
    xx,_=transform(rs,fp,x,rep,head,bundle["prep"])
    model=bundle["model"]
    return model.predict_proba(xx)[:,1] if head=="rf" else model.decision_function(xx)

class TunedGCN(nn.Module):
    def __init__(self,n,params):
        super().__init__()
        from torch_geometric.nn import GCNConv
        h=params["hidden"]
        self.layers=nn.ModuleList([GCNConv(n if i==0 else h,h) for i in range(params["layers"])])
        self.head=nn.Sequential(nn.Linear(h,h),nn.ReLU(),nn.Dropout(params["dropout"]),nn.Linear(h,len(EPS)))
    def forward(self,g):
        from torch_geometric.nn import global_mean_pool
        x=g.x
        for layer in self.layers:x=torch.relu(layer(x,g.edge_index))
        return self.head(global_mean_pool(x,g.batch))

def train_gcn(tr,fp,graphs,params,a,seed):
    seed_all(seed);ss,y,mask,w=task_matrix(tr,list(EPS))
    model=TunedGCN(graphs[ss[0]].x.shape[1],params).to(a.device)
    dl=loader("gcn",ss,y,mask,w,fp,graphs,a.batch_size,True,seed)
    opt=torch.optim.AdamW(model.parameters(),lr=params["lr"],weight_decay=params["weight_decay"])
    losses=[]
    for _ in range(params["epochs"]):
        model.train();total=0.
        for b in dl:
            opt.zero_grad();z,yy,mm,ww=forward(model,"gcn",b,a.device)
            loss=masked_loss(z,yy,mm,ww)
            if not torch.isfinite(loss):raise ValueError("Nonfinite training loss")
            loss.backward();opt.step();total+=float(loss.detach())*len(yy)
        losses.append(total/len(ss))
    return model,losses

def baseline_params(method):
    if method=="mt_gcn":return {"hidden":128,"layers":3,"dropout":.2,"lr":.001,"weight_decay":.0001,"epochs":40}
    rep,head=method.rsplit("_",1)
    if head=="rf":return {"n_estimators":300,"max_depth":None,"min_samples_leaf":2,"max_features":"sqrt","class_weight":"balanced"}
    p={"C":1.,"gamma":"scale","kernel":"rbf","class_weight":"balanced"}
    if rep=="hybrid":p["alpha"]=.5
    return p

def suggest(trial,method):
    if method=="mt_gcn":
        return {"hidden":trial.suggest_categorical("hidden",[64,128,256]),"layers":trial.suggest_int("layers",2,4),
                "dropout":trial.suggest_categorical("dropout",[.1,.2,.35,.5]),
                "lr":trial.suggest_categorical("lr",[.0003,.001,.003]),
                "weight_decay":trial.suggest_categorical("weight_decay",[1e-5,1e-4,1e-3]),
                "epochs":trial.suggest_categorical("epochs",[20,40,60])}
    rep,head=method.rsplit("_",1)
    if head=="rf":
        return {"n_estimators":trial.suggest_categorical("n_estimators",[200,300,500]),
                "max_depth":trial.suggest_categorical("max_depth",[None,8,16,32]),
                "min_samples_leaf":trial.suggest_categorical("min_samples_leaf",[1,2,4,8]),
                "max_features":trial.suggest_categorical("max_features",["sqrt","log2",.25,.5]),
                "class_weight":trial.suggest_categorical("class_weight",["balanced","balanced_subsample",None])}
    kernel=trial.suggest_categorical("kernel",["rbf","linear"])
    p={"C":trial.suggest_categorical("C",[.1,.3,1.,3.,10.,30.]),"kernel":kernel,
       "class_weight":trial.suggest_categorical("class_weight",["balanced",None])}
    if kernel=="rbf":p["gamma"]=trial.suggest_categorical("gamma",["scale",.001,.01,.1,1.])
    if rep=="hybrid":p["alpha"]=trial.suggest_categorical("alpha",[.2,.5,.8])
    return p

def objective_scores(method,tr,held,fp,x,graphs,params,a,seed):
    if method=="mt_gcn":
        model,_=train_gcn(tr,fp,graphs,params,a,seed)
    for j,ep in enumerate(EPS):
        if method=="mt_gcn":s=predict_nn(model,"gcn",list(EPS),held[ep],fp,graphs,a)[:,j]
        else:s=predict_classical(fit_classical(method,tr[ep],fp,x,params,seed,a.threads),held[ep],fp,x)
        y=np.array([int(r["learning_label"]==P) for r in held[ep]])
        if not np.isfinite(s).all():raise ValueError("Nonfinite CV scores")
        yield ep,{"train_P":sum(r["learning_label"]==P for r in tr[ep]),
                  "train_N":sum(r["learning_label"]==N for r in tr[ep]),"test_P":int(y.sum()),
                  "test_N":int(len(y)-y.sum()),"ROC_AUC":float(roc_auc_score(y,s)),
                  "AP":float(average_precision_score(y,s))}

def get_context(a,base):
    src=base/a.source_run;prev=base/a.ml_run;baseline=base/a.baseline_run
    foundation=base/a.foundation_run;cache=base/a.cache_run
    sets,fp,settings,bm=context(src,prev,baseline)
    fm=json.loads((foundation/"training_manifest.json").read_text(encoding="utf-8"))
    if fm["inputs"]!=snapshots(src,prev) or fm["baseline_hashes"]!=baseline_hashes(baseline):
        raise ValueError("v1.1 inputs changed")
    if fm["selection_sha256"]!=sha(foundation/"selection.json") or fm["ranking_sha256"]!=sha(foundation/"overall_validation_ranking.csv"):
        raise ValueError("v1.1 selection changed")
    if fm["cache_hashes"].get("chemberta")!=sha(cache/"chemberta"/"embedding_manifest.json"):
        raise ValueError("Use original v1.1 ChemBERTa embedding cache")
    x,tokens,meta=load_cache("chemberta",sets,cache)
    sets,audit=strict_sets(sets,x,tokens)
    mapping,fold_info=plan_folds(sets)
    for r in audit:
        if r["kept"] and r["split"]=="fit":
            r["cv_group"],r["fold"]=mapping[r["representation_group"]]
    inputs={"v08":snapshots(src,prev),"v10":baseline_hashes(baseline),
        "v11_manifest":sha(foundation/"training_manifest.json"),
        "chemberta_manifest":sha(cache/"chemberta"/"embedding_manifest.json")}
    return sets,fp,x,settings,audit,mapping,fold_info,inputs

def optimize(a,base,out):
    import optuna
    if any(out.iterdir()):raise ValueError("Run directory not empty; use a new --run")
    sets,fp,x,settings,audit,mapping,fold_info,inputs=get_context(a,base)
    methods=a.algorithms.split(",");graphs=graph_cache(sorted({r["SMILES"] for tr,vv,_ in sets.values() for r in tr+vv})) if "mt_gcn" in methods else {}
    write_csv(out/"cohort_audit.csv",AUDIT,audit)
    counts=[]
    for (source,ep),parts in sets.items():
        for split,rs in zip(SPLITS,parts):
            counts.append({"source":source,"endpoint":ep,"split":split,"P":sum(label(r,split)==P for r in rs),"N_candidate":sum(label(r,split)==N for r in rs)})
    write_csv(out/"cohort_counts.csv",["source","endpoint","split","P","N_candidate"],counts)
    cv=[];trials=[];best=[];metrics=[];preds=[];records=[];losses=[]
    modeldir=out/"models";modeldir.mkdir()
    optuna.logging.set_verbosity(optuna.logging.WARNING)
    for source in SOURCES:
        for method in methods:
            study=optuna.create_study(direction="maximize",sampler=optuna.samplers.TPESampler(seed=42,n_startup_trials=4))
            study.enqueue_trial(baseline_params(method))
            def objective(trial):
                params=suggest(trial,method);local=[]
                for f in range(3):
                    tr,held=subcohort(sets,source,f,mapping)
                    for ep,rec in objective_scores(method,tr,held,fp,x,graphs,params,a,42):
                        local.append({"source":source,"algorithm":method,"trial":trial.number,"fold":f,"endpoint":ep,**rec})
                auc=float(np.mean([r["ROC_AUC"] for r in local]));ap=float(np.mean([r["AP"] for r in local]))
                cv.extend(local);trials.append({"source":source,"algorithm":method,"trial":trial.number,
                     "macro_ROC_AUC":auc,"macro_AP":ap,"params":json.dumps(params,sort_keys=True)})
                trial.set_user_attr("macro_AP",ap)
                write_csv(out/"cv_metrics.csv",CV_FIELDS,cv);write_csv(out/"optuna_trials.csv",TRIAL_FIELDS,trials)
                print(source,method,"trial",trial.number,"CV AUC",round(auc,5),flush=True)
                return auc
            study.optimize(objective,n_trials=a.trials,n_jobs=1)
            winner=max(study.trials,key=lambda t:(t.value,t.user_attrs["macro_AP"],-t.number))
            params=winner.params
            best.append({"source":source,"algorithm":method,"trial":winner.number,"cv_macro_ROC_AUC":winner.value,
                         "cv_macro_AP":winner.user_attrs["macro_AP"],"params":json.dumps(params,sort_keys=True)})
            write_csv(out/"best_hyperparameters.csv",BEST_FIELDS,best)
            # One parameter configuration per algorithm/source for all four endpoints.
            task_rows={ep:sets[source,ep][0] for ep in EPS}
            for seed in SEEDS:
                for tasks in ([list(EPS)] if method=="mt_gcn" else [[ep] for ep in EPS]):
                    ident=f"{source}__{method}__s{seed}__"+("all" if len(tasks)>1 else tasks[0])
                    path=modeldir/(ident+(".pt" if method=="mt_gcn" else ".joblib"))
                    if method=="mt_gcn":
                        model,loss=train_gcn(task_rows,fp,graphs,params,a,seed)
                        torch.save({"state_dict":{k:v.detach().cpu() for k,v in model.state_dict().items()},"params":params},path)
                        losses.extend({"model":ident,"epoch":i+1,"loss":v} for i,v in enumerate(loss))
                    else:
                        bundle=fit_classical(method,task_rows[tasks[0]],fp,x,params,seed,a.threads);joblib.dump(bundle,path,compress=3)
                    th={}
                    for j,ep in enumerate(tasks):
                        tr,vv,_=sets[source,ep]
                        s=predict_nn(model,"gcn",list(EPS),vv,fp,graphs,a)[:,j] if method=="mt_gcn" else predict_classical(bundle,vv,fp,x)
                        m,pp,t=record("validation",source,method,seed,ep,tr,vv,s,ad(vv,tr,fp),settings)
                        metrics.append(m);preds.extend(pp);th[ep]=t
                    records.append({"source":source,"algorithm":method,"seed":seed,"tasks":tasks,"params":params,
                        "file":path.relative_to(out).as_posix(),"sha256":sha(path),"thresholds":th})
                    write_csv(out/"validation_metrics.csv",FIELDS,metrics);write_csv(out/"validation_predictions.csv",PRED,preds)
                    write_csv(out/"training_loss.csv",["model","epoch","loss"],losses)
    ranked,excluded=ranking(metrics,list(SEEDS))
    if len(ranked)!=len(SOURCES)*len(methods) or excluded:raise ValueError("Incomplete final comparison")
    write_csv(out/"overall_validation_ranking.csv",RANK_FIELDS,ranked)
    chosen=ranked[0]
    atomic_json(out/"selection.json",{"source":chosen["source"],"algorithm":chosen["algorithm"],"validation":chosen,
        "primary":"mean_seed_macro_ROC_AUC","tie_break":"mean_seed_macro_AP then lexical",
        "status":"provisional_after_exploratory_optimization"})
    atomic_json(out/"training_manifest.json",{"inputs":inputs,"settings":vars(a),"fold_info":fold_info,"decision_settings":settings,
        "cohort_sha256":sha(out/"cohort_audit.csv"),"selection_sha256":sha(out/"selection.json"),
        "ranking_sha256":sha(out/"overall_validation_ranking.csv"),"models":records,
        "versions":model_versions(),"created_utc":now(),
        "warning":"Previously inspected validation and development evaluation; no independent performance claim. CV is optimization, not nested generalization estimation."})
    print("Optimization complete. Selected",chosen["source"],chosen["algorithm"],flush=True)

def evaluate(a,base,out):
    m=json.loads((out/"training_manifest.json").read_text(encoding="utf-8"))
    sets,fp,x,settings,audit,mapping,fold_info,inputs=get_context(a,base)
    if m["inputs"]!=inputs or m["decision_settings"]!=settings or m["fold_info"]!=fold_info:
        raise ValueError("Input or fold definition changed")
    if any(sha(out/f)!=m[k] for f,k in (("cohort_audit.csv","cohort_sha256"),("selection.json","selection_sha256"),("overall_validation_ranking.csv","ranking_sha256"))):
        raise ValueError("Locked cohort/selection changed")
    recorded=read_csv(out/"cohort_audit.csv")
    rebuilt=[{k:str(r.get(k,"")) for k in AUDIT} for r in audit]
    if recorded!=rebuilt:raise ValueError("Rebuilt cohort or fold rows changed")
    current=model_versions()
    for pkg in ("torch","numpy","scikit-learn","joblib","rdkit","torch-geometric"):
        if current[pkg]!=m["versions"][pkg]:raise ValueError("Environment changed: "+pkg)
    a.batch_size=m["settings"]["batch_size"]
    graph_rows={r["SMILES"] for _,_,ev in sets.values() for r in ev}
    graphs=graph_cache(sorted(graph_rows)) if any(r["algorithm"]=="mt_gcn" for r in m["models"]) else {}
    metrics=[];preds=[]
    for r in m["models"]:
        source=r["source"];method=r["algorithm"];tasks=r["tasks"]
        path=out/r["file"]
        if not path.resolve().is_relative_to(out.resolve()) or sha(path)!=r["sha256"]:raise ValueError("Model integrity mismatch")
        if method=="mt_gcn":
            ck=torch.load(path,map_location="cpu",weights_only=True)
            if ck["params"]!=r["params"]:raise ValueError("Checkpoint metadata mismatch")
            model=TunedGCN(next(iter(graphs.values())).x.shape[1],r["params"]).to(a.device);model.load_state_dict(ck["state_dict"])
        else:bundle=joblib.load(path) # only trusted own local files
        for j,ep in enumerate(tasks):
            tr,_,ev=sets[source,ep]
            s=predict_nn(model,"gcn",list(EPS),ev,fp,graphs,a)[:,j] if method=="mt_gcn" else predict_classical(bundle,ev,fp,x)
            mm,pp,_=record("development_evaluation",source,method,r["seed"],ep,tr,ev,s,ad(ev,tr,fp),settings,r["thresholds"][ep])
            metrics.append(mm);preds.extend(pp)
    write_csv(out/"development_metrics.csv",FIELDS,metrics);write_csv(out/"development_predictions.csv",PRED,preds)
    ranked,_=ranking(metrics,list(SEEDS))
    order={(r["source"],r["algorithm"]):int(r["rank"]) for r in read_csv(out/"overall_validation_ranking.csv")}
    if {(r["source"],r["algorithm"]) for r in ranked}!=set(order):raise ValueError("Incomplete evaluation")
    for r in ranked:r["rank"]=order[r["source"],r["algorithm"]]
    write_csv(out/"development_overall.csv",RANK_FIELDS,sorted(ranked,key=lambda r:r["rank"]))
    atomic_json(out/"development_manifest.json",{"training_manifest_sha256":sha(out/"training_manifest.json"),
        "selection":json.loads((out/"selection.json").read_text(encoding="utf-8")),"created_utc":now(),
        "warning":"Previously inspected development evaluation; no reselection."})
    print("Development evaluation complete",len(metrics),"endpoint records",flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("command",choices=["audit","train","evaluate"])
    p.add_argument("--source-run",default="qsar_dataset_v07");p.add_argument("--ml-run",default="screening_v08")
    p.add_argument("--baseline-run",default="overall_benchmark_v10");p.add_argument("--foundation-run",default="foundation_benchmark_v11")
    p.add_argument("--cache-run",default="foundation_embeddings_v11");p.add_argument("--run",default="optimization_benchmark_v12")
    p.add_argument("--algorithms",default=",".join(METHODS));p.add_argument("--trials",type=int,default=12)
    p.add_argument("--batch-size",type=int,default=32);p.add_argument("--threads",type=int,default=2)
    p.add_argument("--device",choices=["cpu","cuda"],default="cpu")
    a=p.parse_args();names=(a.source_run,a.ml_run,a.baseline_run,a.foundation_run,a.cache_run,a.run)
    if len(set(names))!=len(names) or not all(re.fullmatch(r"[A-Za-z0-9_-]+",n) for n in names):p.error("Distinct safe run names required")
    methods=a.algorithms.split(",")
    if not set(methods)<=set(METHODS) or len(set(methods))!=len(methods) or min(a.trials,a.threads,a.batch_size)<1:p.error("Invalid configuration")
    if a.device=="cuda" and not torch.cuda.is_available():p.error("CUDA unavailable")
    torch.set_num_threads(a.threads);base=ROOT/"outputs/kosha_msds";out=base/a.run
    if a.command=="audit":
        sets,_,_,_,audit,mapping,info,_=get_context(a,base)
        print(json.dumps(info,indent=2))
        print("Dropped cohort rows:",sum(not r["kept"] for r in audit))
        for (s,e),(tr,vv,ev) in sets.items():
            print(s,e,[(len(rs),sum(label(r,split)==N for r in rs)) for split,rs in zip(SPLITS,(tr,vv,ev))])
        return
    out.mkdir(parents=True,exist_ok=True)
    (optimize if a.command=="train" else evaluate)(a,base,out)

if __name__=="__main__":main()
