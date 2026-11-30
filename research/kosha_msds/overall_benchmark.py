"""v1.0: one overall algorithm/source selected on four-task validation only.
All P/N labels are GHS candidates. Evaluation was inspected in earlier versions.
"""
import argparse
import json
import re
from collections import defaultdict
from pathlib import Path

import joblib
import numpy as np
import torch
from torch import nn
from torch.utils.data import DataLoader, TensorDataset
from collect import ROOT, write_csv, now
from expand500 import read_csv, sha
from ghs_gap import atomic_json
from qsar_dataset import EPS
from screening_model import P,N,fit_model,scores,matrix,metric,thresholds,decision
from graph_benchmark import freeze,cohort,graph_cache,seed_all,ad,weights

ML=("rf","svm","xgb")
DL=("mlp","gcn","gine","attentivefp")
METHODS=ML+DL+tuple("mt_"+m for m in DL)
SOURCES=("B_NITE","C_combined")
METRICS=("AP","ROC_AUC","positive_fraction","precision_top_10pct","P_recall_all",
         "P_precision","N_precision","coverage","MCC_decided","n_P","n_N_candidate","n_U")
FIELDS=["source","algorithm","seed","endpoint","stage","train_P","train_N_candidate",
        "reference_P","reference_N_candidate","P_threshold","N_threshold",*METRICS]
PRED=["source","algorithm","seed","endpoint","stage","CAS","SMILES","component",
      "reference_label","score","nearest_train_similarity","decision","reason"]
RANK_METRICS=("ROC_AUC","AP","precision_top_10pct","P_recall_all","coverage")
RANK_FIELDS=["rank","source","algorithm","seeds","endpoints",*[f"macro_{k}_{s}" for k in RANK_METRICS for s in ("mean","sd")]]

class GraphNet(nn.Module):
    def __init__(self,method,n,e,h,tasks):
        super().__init__()
        self.method=method
        if method=="attentivefp":
            from torch_geometric.nn.models import AttentiveFP
            self.encoder=AttentiveFP(in_channels=n,hidden_channels=h,out_channels=h,
                    edge_dim=e,num_layers=3,num_timesteps=2,dropout=.2)
        else:
            from torch_geometric.nn import GCNConv,GINEConv
            if method=="gcn":
                self.layers=nn.ModuleList([GCNConv(n,h),GCNConv(h,h),GCNConv(h,h)])
            elif method=="gine":
                self.input=nn.Linear(n,h)
                self.layers=nn.ModuleList([GINEConv(nn.Sequential(nn.Linear(h,h),nn.ReLU(),
                                      nn.Linear(h,h)),edge_dim=e,train_eps=True) for _ in range(3)])
            else:raise ValueError(method)
        self.head=nn.Sequential(nn.Linear(h,h),nn.ReLU(),nn.Dropout(.2),nn.Linear(h,tasks))
    def forward(self,g):
        from torch_geometric.nn import global_mean_pool
        if self.method=="attentivefp":
            x=self.encoder(g.x,g.edge_index,g.edge_attr,g.batch)
        else:
            x=torch.relu(self.input(g.x)) if self.method=="gine" else g.x
            for layer in self.layers:
                x=torch.relu(layer(x,g.edge_index,g.edge_attr) if self.method=="gine" else layer(x,g.edge_index))
            x=global_mean_pool(x,g.batch)
        return self.head(x)

def make_model(method,tasks,hidden,graphs):
    if method=="mlp":
        return nn.Sequential(nn.Linear(2048,hidden),nn.ReLU(),nn.Dropout(.2),
              nn.Linear(hidden,hidden),nn.ReLU(),nn.Dropout(.2),nn.Linear(hidden,tasks))
    g=next(iter(graphs.values()))
    return GraphNet(method,g.x.shape[1],g.edge_attr.shape[1],hidden,tasks)

def task_matrix(task_rows,tasks):
    """Union by exact SMILES only, never transfer a label to a different isomer.
    Each task retains the identical P/N representative set as its single-task peer.
    Missing labels get mask=0, weight=0, and a harmless numeric placeholder.
    """
    smiles=sorted({r["SMILES"] for ep in tasks for r in task_rows[ep]})
    index={s:i for i,s in enumerate(smiles)}
    y=np.zeros((len(smiles),len(tasks)),dtype=np.float32)
    mask=np.zeros_like(y);w=np.zeros_like(y)
    for j,ep in enumerate(tasks):
        rs=task_rows[ep]
        if any(r["learning_label"] not in (P,N) for r in rs):raise ValueError("Unexpected label")
        if len({r["SMILES"] for r in rs})!=len(rs):raise ValueError("Duplicate task SMILES")
        labels=np.asarray([int(r["learning_label"]==P) for r in rs])
        ww=weights(labels)
        for r,v,weight in zip(rs,labels,ww):
            i=index[r["SMILES"]];y[i,j]=v;mask[i,j]=1
            # Each task contributes equal total weight despite different sample counts.
            w[i,j]=weight*len(smiles)/len(rs)
    return smiles,y,mask,w

def masked_loss(logits,y,mask,w):
    # Unlabeled targets are placeholders, never negative training labels.
    loss=nn.functional.binary_cross_entropy_with_logits(logits,y,reduction="none")
    return (loss*mask*w).mean()

def loader(method,smiles,y,mask,w,fps,graphs,batch_size,shuffle=False,seed=42):
    gen=torch.Generator().manual_seed(seed) if shuffle else None
    if method=="mlp":
        x=torch.from_numpy(matrix([{"SMILES":s} for s in smiles],fps))
        ds=TensorDataset(x,torch.from_numpy(y),torch.from_numpy(mask),torch.from_numpy(w))
        return DataLoader(ds,batch_size=batch_size,shuffle=shuffle,generator=gen)
    from torch_geometric.loader import DataLoader as GraphLoader
    ds=[]
    for i,s in enumerate(smiles):
        g=graphs[s].clone()
        g.y=torch.from_numpy(y[i:i+1]);g.label_mask=torch.from_numpy(mask[i:i+1])
        g.weight=torch.from_numpy(w[i:i+1]);ds.append(g)
    return GraphLoader(ds,batch_size=batch_size,shuffle=shuffle,generator=gen)

def forward(model,method,b,device):
    if method=="mlp":
        x,y,mask,w=[v.to(device) for v in b]
        return model(x),y,mask,w
    g=b.to(device)
    return model(g),g.y,g.label_mask,g.weight

def train_nn(method,task_rows,tasks,fps,graphs,a,seed,path):
    seed_all(seed);smiles,y,mask,w=task_matrix(task_rows,tasks)
    model=make_model(method,len(tasks),a.hidden,graphs).to(a.device)
    optim=torch.optim.AdamW(model.parameters(),lr=.001,weight_decay=1e-4)
    dl=loader(method,smiles,y,mask,w,fps,graphs,a.batch_size,True,seed)
    losses=[]
    for epoch in range(a.epochs):
        model.train();total=0
        for b in dl:
            optim.zero_grad();z,yy,mm,ww=forward(model,method,b,a.device)
            loss=masked_loss(z,yy,mm,ww)
            if not torch.isfinite(loss):raise ValueError("Nonfinite training loss")
            loss.backward();optim.step();total+=float(loss.detach())*len(yy)
        losses.append(total/len(smiles))
        if (epoch+1)%10==0 or epoch+1==a.epochs:
            print(f"  epoch {epoch+1}/{a.epochs} loss {losses[-1]:.5f}",flush=True)
    # Tensor-only state plus primitive metadata; no pickled model class.
    torch.save({"state_dict":{k:v.detach().cpu() for k,v in model.state_dict().items()},
                "method":method,"tasks":list(tasks),"hidden":a.hidden,"losses":losses},path)
    return model

def predict_nn(model,method,tasks,rows,fps,graphs,a):
    if not rows:return np.empty((0,len(tasks)))
    z=np.zeros((len(rows),len(tasks)),dtype=np.float32)
    dl=loader(method,[r["SMILES"] for r in rows],z,z,z,fps,graphs,a.batch_size)
    model.eval()
    with torch.no_grad():
        return np.concatenate([torch.sigmoid(forward(model,method,b,a.device)[0]).cpu().numpy() for b in dl])

def record(stage,source,method,seed,ep,tr,rs,s,sim,settings,t=None):
    y=np.array([int(r["learning_label" if stage=="validation" else "label_candidate"]==P) for r in rs])
    if len(s)!=len(rs) or not np.isfinite(s).all() or not np.isfinite(sim).all():raise ValueError("Invalid predictions")
    if t is None:t=thresholds(y,s,sim,settings["min_ad"],settings["target_precision"],settings["min_decisions"],True)
    dec=[decision(x,d,t,settings["min_ad"]) for x,d in zip(s,sim)]
    m={"source":source,"algorithm":method,"seed":seed,"endpoint":ep,"stage":stage,
       "train_P":sum(r["learning_label"]==P for r in tr),"train_N_candidate":sum(r["learning_label"]==N for r in tr),
       "reference_P":int(y.sum()),"reference_N_candidate":len(y)-int(y.sum()),
       "P_threshold":t["p"],"N_threshold":t["n"],**metric(y,s,[p for p,_ in dec])}
    pp=[{"source":source,"algorithm":method,"seed":seed,"endpoint":ep,"stage":stage,
         "CAS":r["CAS"],"SMILES":r["SMILES"],"component":r["component"],
         "reference_label":P if yy else N,"score":float(x),"nearest_train_similarity":float(d),
         "decision":p,"reason":reason} for r,yy,x,d,(p,reason) in zip(rs,y,s,sim,dec)]
    return m,pp,t

def ranking(metrics,seeds):
    """Rank complete algorithm/source configurations; equal endpoint and seed weights."""
    grouped=defaultdict(list)
    for r in metrics:grouped[r["source"],r["algorithm"]].append(r)
    out=[];excluded=[]
    for (source,method),rs in sorted(grouped.items()):
        index={(int(r["seed"]),r["endpoint"]):r for r in rs}
        expected={(seed,ep) for seed in seeds for ep in EPS}
        if len(index)!=len(rs) or set(index)!=expected or any(r["ROC_AUC"]=="" or r["AP"]=="" for r in rs):
            excluded.append({"source":source,"algorithm":method,"reason":"incomplete seed/endpoint metrics or single-class reference"});continue
        row={"source":source,"algorithm":method,"seeds":len(seeds),"endpoints":len(EPS)}
        for k in RANK_METRICS:
            vs=[]
            for seed in seeds:
                raw=[index[seed,ep][k] for ep in EPS]
                if any(v=="" or v is None for v in raw):break
                vs.append(np.mean([float(v) for v in raw]))
            row["macro_"+k+"_mean"]=float(np.mean(vs)) if len(vs)==len(seeds) else ""
            row["macro_"+k+"_sd"]=float(np.std(vs,ddof=1)) if len(vs)==len(seeds) and len(vs)>1 else ""
        out.append(row)
    out.sort(key=lambda r:(-r["macro_ROC_AUC_mean"],-r["macro_AP_mean"],r["source"],r["algorithm"]))
    for i,r in enumerate(out,1):r["rank"]=i
    return out,excluded

def snapshots(src,prev):
    return {"dataset_manifest":sha(src/"dataset_manifest.json"),"review":sha(src/"review_queue.csv"),
            **{f:sha(prev/f) for f in ("training_manifest.json","split_audit.csv","evaluation_audit.csv")}}

def cohorts(fit,val,test):
    return {(source,ep):cohort(fit,val,test,source,ep) for source in SOURCES for ep in EPS}

def train(a,src,prev,out):
    if any(out.iterdir()):raise ValueError("Run directory not empty; use a new --run")
    fit,val,test,fps,old=freeze(src,prev)
    sets=cohorts(fit,val,test);settings=old["settings"]
    methods=a.algorithms.split(",");seeds=[int(x) for x in a.seeds.split(",")]
    for (source,ep),(tr,vv,ev) in sets.items():
        for label in (P,N):
            if sum(r["learning_label"]==label for r in tr)<10:raise ValueError("Insufficient fit labels: "+source+" "+ep)
            if not any(r["learning_label"]==label for r in vv):raise ValueError("Validation class missing: "+ep)
    # No evaluation structures or labels enter network fitting or selection.
    graphs=graph_cache(sorted({r["SMILES"] for tr,vv,_ in sets.values() for r in tr+vv})) if any(m.replace("mt_","") in ("gcn","gine","attentivefp") for m in methods) else {}
    modeldir=out/"models";modeldir.mkdir()
    metrics=[];pred=[];records=[];losslog=[]
    for source in SOURCES:
        task_rows={ep:sets[source,ep][0] for ep in EPS}
        for method in methods:
            for seed in seeds:
                task_sets=[list(EPS)] if method.startswith("mt_") else [[ep] for ep in EPS]
                for tasks in task_sets:
                    ident=f"{source}__{method}__s{seed}__"+("all" if len(tasks)>1 else tasks[0])
                    print("Training",ident,flush=True)
                    base=method.replace("mt_","")
                    path=modeldir/(ident+(".joblib" if base in ML else ".pt"))
                    if base in ML:
                        bundle=fit_model(base,task_rows[tasks[0]],fps,seed,a.threads,10)
                        joblib.dump(bundle,path,compress=3);model=None
                    else:
                        model=train_nn(base,task_rows,tasks,fps,graphs,a,seed,path)
                        checkpoint=torch.load(path,map_location="cpu",weights_only=True)
                        losslog.extend({"model":ident,"epoch":i+1,"loss":v} for i,v in enumerate(checkpoint["losses"]))
                    th={}
                    for j,ep in enumerate(tasks):
                        tr,vv,_=sets[source,ep];sim=ad(vv,tr,fps)
                        s=scores(bundle,[r["SMILES"] for r in vv],fps)[0] if base in ML else predict_nn(model,base,tasks,vv,fps,graphs,a)[:,j]
                        m,pp,t=record("validation",source,method,seed,ep,tr,vv,s,sim,settings)
                        metrics.append(m);pred.extend(pp);th[ep]=t
                    records.append({"source":source,"algorithm":method,"seed":seed,"tasks":tasks,
                         "file":path.relative_to(out).as_posix(),"sha256":sha(path),"thresholds":th})
                    write_csv(out/"validation_metrics.csv",FIELDS,metrics)
                    write_csv(out/"validation_predictions.csv",PRED,pred)
                    write_csv(out/"training_loss.csv",["model","epoch","loss"],losslog)
    ranked,excluded=ranking(metrics,seeds)
    if not ranked:raise ValueError("No complete eligible configuration")
    write_csv(out/"overall_validation_ranking.csv",RANK_FIELDS,ranked)
    write_csv(out/"selection_exclusions.csv",["source","algorithm","reason"],excluded)
    write_csv(out/"cohort_audit.csv",["cohort","endpoint","split","CAS","SMILES","component","learning_label","label_candidate"],
        [{**r,"cohort":s,"endpoint":e,"split":split} for (s,e),(tr,vv,ev) in sets.items()
         for split,rr in (("fit",tr),("validation",vv),("evaluation",ev)) for r in rr])
    from importlib.metadata import version,PackageNotFoundError
    versions={}
    for pkg in ("torch","torch-geometric","rdkit","numpy","scikit-learn","xgboost","joblib"):
        try:versions[pkg]=version(pkg)
        except PackageNotFoundError:versions[pkg]="not installed"
    winner=ranked[0]
    selection={"source":winner["source"],"algorithm":winner["algorithm"],"primary":"mean_seed_macro_ROC_AUC",
               "tie_break":"mean_seed_macro_AP, then lexical source/algorithm","validation":winner,
               "status":"provisional_validation_selection_not_final_external_validation"}
    atomic_json(out/"selection.json",selection)
    atomic_json(out/"training_manifest.json",{"inputs":snapshots(src,prev),"settings":vars(a),"decision_settings":settings,
        "versions":versions,"models":records,"selection_sha256":sha(out/"selection.json"),
        "ranking_sha256":sha(out/"overall_validation_ranking.csv"),"created_utc":now(),
        "warning":"Candidate labels. Validation-selected configuration. Earlier evaluation already inspected; not final external test."})
    print("Training complete. Provisional overall selection:",winner["source"],winner["algorithm"],flush=True)

def evaluate(a,src,prev,out):
    manifest=json.loads((out/"training_manifest.json").read_text(encoding="utf-8"))
    if manifest["inputs"]!=snapshots(src,prev) or manifest["selection_sha256"]!=sha(out/"selection.json") or manifest["ranking_sha256"]!=sha(out/"overall_validation_ranking.csv"):
        raise ValueError("Frozen inputs/selection changed")
    selection=json.loads((out/"selection.json").read_text(encoding="utf-8"))
    fit,val,test,fps,old=freeze(src,prev);sets=cohorts(fit,val,test)
    settings=manifest["decision_settings"]
    a.hidden=manifest["settings"]["hidden"];a.batch_size=manifest["settings"]["batch_size"]
    records=manifest["models"]
    if a.winner_only:records=[r for r in records if (r["source"],r["algorithm"])==(selection["source"],selection["algorithm"])]
    graphs=graph_cache(sorted({r["SMILES"] for _,_,ev in sets.values() for r in ev})) if any(r["algorithm"].replace("mt_","") in ("gcn","gine","attentivefp") for r in records) else {}
    metrics=[];pred=[]
    for rec in records:
        source=rec["source"];method=rec["algorithm"];base=method.replace("mt_","");tasks=rec["tasks"]
        path=out/rec["file"]
        if not path.resolve().is_relative_to(out.resolve()) or sha(path)!=rec["sha256"]:raise ValueError("Model integrity mismatch")
        if base in ML:bundle=joblib.load(path)  # only own trusted local model artifacts
        else:
            ck=torch.load(path,map_location="cpu",weights_only=True)
            if ck["tasks"]!=tasks or ck["method"]!=base:raise ValueError("Checkpoint metadata mismatch")
            model=make_model(base,len(tasks),ck["hidden"],graphs).to(a.device);model.load_state_dict(ck["state_dict"])
        for j,ep in enumerate(tasks):
            tr,_,ev=sets[source,ep];sim=ad(ev,tr,fps)
            s=scores(bundle,[r["SMILES"] for r in ev],fps)[0] if base in ML else predict_nn(model,base,tasks,ev,fps,graphs,a)[:,j]
            m,pp,_=record("development_evaluation",source,method,rec["seed"],ep,tr,ev,s,sim,settings,rec["thresholds"][ep])
            metrics.append(m);pred.extend(pp)
    prefix="winner" if a.winner_only else "development"
    write_csv(out/(prefix+"_metrics.csv"),FIELDS,metrics)
    write_csv(out/(prefix+"_predictions.csv"),PRED,pred)
    # Report macro performance in validation rank order; never select again here.
    macro,_=ranking(metrics,[int(x) for x in manifest["settings"]["seeds"].split(",")])
    order={(r["source"],r["algorithm"]):int(r["rank"]) for r in read_csv(out/"overall_validation_ranking.csv")}
    for r in macro:r["rank"]=order[(r["source"],r["algorithm"])]
    write_csv(out/(prefix+"_overall.csv"),RANK_FIELDS,sorted(macro,key=lambda r:r["rank"]))
    atomic_json(out/(prefix+"_manifest.json"),{"selection":selection,"training_manifest_sha256":sha(out/"training_manifest.json"),
                "model_records":len(records),"created_utc":now(),"warning":"Inspected development evaluation only. No reselection."})
    print("Development evaluation complete:",len(metrics),"endpoint runs",flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("command",choices=["train","evaluate"])
    p.add_argument("--source-run",default="qsar_dataset_v07");p.add_argument("--ml-run",default="screening_v08")
    p.add_argument("--run",default="overall_benchmark_v10")
    p.add_argument("--algorithms",default=",".join(METHODS));p.add_argument("--seeds",default="42,43,44")
    p.add_argument("--epochs",type=int,default=40);p.add_argument("--hidden",type=int,default=128)
    p.add_argument("--batch-size",type=int,default=32);p.add_argument("--device",choices=["cpu","cuda"],default="cpu")
    p.add_argument("--threads",type=int,default=2);p.add_argument("--winner-only",action="store_true")
    a=p.parse_args();names=(a.source_run,a.ml_run,a.run)
    if len(set(names))!=3 or not all(re.fullmatch(r"[A-Za-z0-9_-]+",n) for n in names):p.error("Distinct safe run names required")
    methods=a.algorithms.split(",");seeds=[int(x) for x in a.seeds.split(",")]
    if not set(methods)<=set(METHODS) or len(set(methods))!=len(methods) or len(set(seeds))!=len(seeds) or any(x<0 for x in seeds):p.error("Invalid algorithms/seeds")
    if min(a.epochs,a.hidden,a.batch_size,a.threads)<1:p.error("Invalid training settings")
    if a.device=="cuda" and not torch.cuda.is_available():p.error("CUDA unavailable")
    torch.set_num_threads(a.threads);base=ROOT/"outputs/kosha_msds";out=base/a.run
    out.mkdir(parents=True,exist_ok=True)
    (train if a.command=="train" else evaluate)(a,base/a.source_run,base/a.ml_run,out)
if __name__=="__main__":main()
