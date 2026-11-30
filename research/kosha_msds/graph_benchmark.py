"""v0.9 paired ML vs DL single-task benchmark on frozen v0.8 splits.
Reference labels are GHS candidates, not confirmed toxicity. No evaluation-driven tuning.
"""
import argparse
import hashlib
import json
import random
import re
from collections import defaultdict
from pathlib import Path

import numpy as np
import torch
from torch import nn
from torch.utils.data import DataLoader, TensorDataset
from rdkit import DataStructs, rdBase
from collect import ROOT, write_csv, now
from expand500 import read_csv, sha
from ghs_gap import atomic_json
from qsar_dataset import EPS, index_unique
from screening_model import (P,N,SOURCES,SEED,load_inputs,fp_for,assign_groups,
    reviewed_labels,split_pool,select_representatives,evaluation_reps,matrix,
    metric,thresholds,decision)

DEEP=("mlp","gcn","attentivefp","chemprop")
CLASSICAL=("rf","svm","xgb")
METRICS=["AP","ROC_AUC","positive_fraction","precision_top_10pct","P_recall_all",
         "P_precision","N_precision","coverage","MCC_decided","n_P","n_N_candidate","n_U"]
FIELDS=["model","family","source","endpoint","algorithm","seed","train_P","train_N_candidate",
        "validation_P","validation_N","evaluation_P","evaluation_N_candidate",
        "P_threshold","N_threshold","validation_P_support","validation_N_support",*METRICS]
PRED=["model","family","source","algorithm","seed","endpoint","CAS","component",
      "reference_label","score","nearest_train_similarity","decision","reason"]

def freeze(src,prev):
    rows,test,review,m=load_inputs(src)
    old=json.loads((prev/"training_manifest.json").read_text(encoding="utf-8"))
    if old["source_manifest"]!=m or old["review_sha256"]!=sha(src/"review_queue.csv"):
        raise ValueError("v0.8 input snapshot/review differs; do not compare different cohorts")
    st=old["settings"]
    if st["label_mode"]!="candidate" or st["seed"]!=SEED:
        raise ValueError("This comparison requires v0.8 candidate run with seed 42")
    if old["versions"]["rdkit"]!=rdBase.rdkitVersion:
        raise ValueError("Use the same RDKit version as v0.8 to reproduce groups")
    fps={s:fp_for(s) for s in sorted({r["SMILES"] for r in rows+test})}
    rows,test=assign_groups(rows,test,fps);reviewed_labels(rows,review,st["label_mode"])
    pool=[r for r in rows if r["v08_partition"]=="train_candidate" and r["learning_label"] in (P,N,"U")]
    if st["purge_eval_scaffolds"]:
        held={r["scaffold"] for r in test if r["scaffold"]}
        blocked={r["component"] for r in pool if r["scaffold"] in held}
        for r in pool:
            if r["component"] in blocked:r["v08_partition"]="evaluation_scaffold_hold"
        pool=[r for r in pool if r["v08_partition"]=="train_candidate"]
    fit,val=split_pool(pool,SEED)
    split={r["component"]:"fit" for r in fit}|{r["component"]:"validation" for r in val}
    for r in rows:
        r["split"]=split.get(r["component"],"hold") if r["v08_partition"]=="train_candidate" and r["learning_label"] in (P,N,"U") else "hold"
    # Compare all recorded keys and all recorded attributes, not just counts.
    for rebuilt,file,keys in ((rows,"split_audit.csv",("source","CAS","endpoint")),
                              (test,"evaluation_audit.csv",("CAS","endpoint"))):
        recorded=index_unique(read_csv(prev/file),keys);actual=index_unique(rebuilt,keys)
        if recorded.keys()!=actual.keys():raise ValueError("Audit identity mismatch: "+file)
        for k,r in recorded.items():
            if any(str(actual[k].get(field,""))!=v for field,v in r.items()):
                raise ValueError("Audit contents mismatch: "+file+" "+str(k))
    if {r["component"] for r in fit}&{r["component"] for r in val}:raise ValueError("Fit/validation overlap")
    if {r["component"] for r in fit+val}&{r["component"] for r in test}:raise ValueError("Evaluation overlap")
    return fit,val,test,fps,old

def target(rows,key="learning_label"):
    return np.asarray([int(r[key]==P) for r in rows],dtype=np.float32)

def cohort(fit,val,test,source,ep):
    tr=select_representatives([r for r in fit if r["endpoint"]==ep and r["source"] in SOURCES[source]])
    tr=[r for r in tr if r["learning_label"] in (P,N)]
    vv=select_representatives([r for r in val if r["endpoint"]==ep and r["source"]=="NITE" and r["learning_label"] in (P,N)])
    ev=evaluation_reps(test,ep)
    return tr,vv,ev

def ad(rows,tr,fps):
    train=[fps[r["SMILES"]] for r in tr]
    return np.asarray([max(DataStructs.BulkTanimotoSimilarity(fps[r["SMILES"]],train)) for r in rows])

def seed_all(seed):
    random.seed(seed);np.random.seed(seed);torch.manual_seed(seed)
    if torch.cuda.is_available():torch.cuda.manual_seed_all(seed)

def weights(y):
    counts=np.bincount(y.astype(int),minlength=2)
    if min(counts)<10:raise ValueError("fewer than 10 fit examples per class")
    return (len(y)/(2*counts[y.astype(int)])).astype(np.float32)

def graph_cache(smiles):
    from rdkit import Chem
    from torch_geometric.data import Data
    # Explicit categorical features with unknown buckets, including rare elements/charges.
    def oh(value,choices):
        return [float(value==v) for v in choices]+[float(value not in choices)]
    atom_choices=[list(range(1,119)),list(range(0,11)),list(range(-4,5)),
                  ["SP","SP2","SP3","SP3D","SP3D2","S","UNSPECIFIED"],
                  ["CHI_UNSPECIFIED","CHI_TETRAHEDRAL_CW","CHI_TETRAHEDRAL_CCW"],
                  list(range(0,9))]
    bond_choices=[["SINGLE","DOUBLE","TRIPLE","AROMATIC"],
                  ["STEREONONE","STEREOANY","STEREOZ","STEREOE","STEREOCIS","STEREOTRANS"]]
    edim=sum(len(v)+1 for v in bond_choices)+2
    result={}
    for s in smiles:
        mol=Chem.MolFromSmiles(s)
        if mol is None:raise ValueError("Invalid graph SMILES")
        xs=[];es=[];edges=[]
        for atom in mol.GetAtoms():
            vals=[atom.GetAtomicNum(),atom.GetTotalDegree(),atom.GetFormalCharge(),
                  str(atom.GetHybridization()),str(atom.GetChiralTag()),atom.GetTotalNumHs()]
            xs.append([v for x,c in zip(vals,atom_choices) for v in oh(x,c)]+
                      [float(atom.GetIsAromatic()),float(atom.IsInRing())])
        for bond in mol.GetBonds():
            feat=oh(str(bond.GetBondType()),bond_choices[0])+oh(str(bond.GetStereo()),bond_choices[1])+[
                  float(bond.GetIsConjugated()),float(bond.IsInRing())]
            i,j=bond.GetBeginAtomIdx(),bond.GetEndAtomIdx()
            edges.extend([(i,j),(j,i)]);es.extend([feat,feat])
        result[s]=Data(x=torch.tensor(xs,dtype=torch.float32),
            edge_index=torch.tensor(edges,dtype=torch.long).reshape(-1,2).t().contiguous(),
            edge_attr=torch.tensor(es,dtype=torch.float32).reshape(-1,edim))
    return result

class GCN(nn.Module):
    def __init__(self,n,hidden):
        super().__init__()
        from torch_geometric.nn import GCNConv
        self.layers=nn.ModuleList([GCNConv(n,hidden),GCNConv(hidden,hidden),GCNConv(hidden,hidden)])
        self.head=nn.Sequential(nn.Linear(hidden,hidden),nn.ReLU(),nn.Dropout(.2),nn.Linear(hidden,1))
    def forward(self,g):
        from torch_geometric.nn import global_mean_pool
        x=g.x
        for layer in self.layers:x=torch.relu(layer(x,g.edge_index))
        return self.head(global_mean_pool(x,g.batch)).reshape(-1)

class AFP(nn.Module):
    def __init__(self,n,e,hidden):
        super().__init__()
        from torch_geometric.nn.models import AttentiveFP
        self.net=AttentiveFP(in_channels=n,hidden_channels=hidden,out_channels=1,edge_dim=e,
                             num_layers=3,num_timesteps=2,dropout=.2)
    def forward(self,g):
        return self.net(g.x,g.edge_index,g.edge_attr,g.batch).reshape(-1)

def torch_model(method,tr,vv,ev,fps,graphs,a,seed,path):
    seed_all(seed);dev=torch.device(a.device)
    y=target(tr);w=weights(y);gen=torch.Generator().manual_seed(seed)
    if method=="mlp":
        model=nn.Sequential(nn.Linear(2048,a.hidden),nn.ReLU(),nn.Dropout(.2),
                            nn.Linear(a.hidden,a.hidden),nn.ReLU(),nn.Dropout(.2),nn.Linear(a.hidden,1))
        def loader(rs,training=False):
            x=torch.from_numpy(matrix(rs,fps))
            yy=torch.from_numpy(y if training else np.zeros(len(rs),dtype=np.float32))
            ww=torch.from_numpy(w if training else np.ones(len(rs),dtype=np.float32))
            return DataLoader(TensorDataset(x,yy,ww),batch_size=a.batch_size,shuffle=training,generator=gen if training else None)
        def forward(batch):
            x,yy,ww=[v.to(dev) for v in batch];return model(x).reshape(-1),yy,ww
    else:
        from torch_geometric.loader import DataLoader as GraphLoader
        g=graphs[tr[0]["SMILES"]]
        model=GCN(g.x.shape[1],a.hidden) if method=="gcn" else AFP(g.x.shape[1],g.edge_attr.shape[1],a.hidden)
        def loader(rs,training=False):
            items=[]
            for i,r in enumerate(rs):
                g=graphs[r["SMILES"]].clone()
                g.y=torch.tensor([y[i] if training else 0.],dtype=torch.float32)
                g.weight=torch.tensor([w[i] if training else 1.],dtype=torch.float32)
                items.append(g)
            return GraphLoader(items,batch_size=a.batch_size,shuffle=training,generator=gen if training else None)
        def forward(batch):
            g=batch.to(dev);return model(g),g.y.reshape(-1),g.weight.reshape(-1)
    model.to(dev);optim=torch.optim.AdamW(model.parameters(),lr=.001,weight_decay=1e-4)
    train=loader(tr,True);losses=[]
    # Fixed epoch budget; no checkpoint selected on evaluation or validation.
    for epoch in range(a.epochs):
        model.train();total=0
        for b in train:
            optim.zero_grad();z,yy,ww=forward(b)
            loss=(nn.functional.binary_cross_entropy_with_logits(z,yy,reduction="none")*ww).mean()
            loss.backward();optim.step();total+=float(loss.detach())*len(yy)
        losses.append(total/len(tr))
        if (epoch+1)%10==0 or epoch+1==a.epochs:print(f"  epoch {epoch+1}/{a.epochs} loss {losses[-1]:.4f}",flush=True)
    model.eval()
    def predict(rs):
        if not rs:return np.array([])
        with torch.no_grad():return np.concatenate([torch.sigmoid(forward(b)[0]).cpu().numpy() for b in loader(rs)])
    vs,es=predict(vv),predict(ev)
    torch.save({"state_dict":model.state_dict(),"method":method,"hidden":a.hidden,"seed":seed,
                "epochs":a.epochs,"train_SMILES":[r["SMILES"] for r in tr],"losses":losses},path)
    return vs,es

def chemprop_model(tr,vv,ev,a,seed,path):
    # Official Chemprop v2 API, not a hand-written approximation.
    from chemprop import data,featurizers,models,nn as cpnn
    from lightning import pytorch as pl
    pl.seed_everything(seed,workers=True)
    y=target(tr);w=weights(y)
    feat=featurizers.SimpleMoleculeMolGraphFeaturizer()
    def loader(rs,training=False):
        ds=data.MoleculeDataset([
            data.MoleculeDatapoint.from_smi(r["SMILES"],np.array([y[i] if training else np.nan],dtype=np.float32),
                                            weight=float(w[i]) if training else 1.)
            for i,r in enumerate(rs)],feat)
        return data.build_dataloader(ds,batch_size=a.batch_size,num_workers=0,shuffle=training,seed=seed,drop_last=False)
    model=models.MPNN(cpnn.BondMessagePassing(d_h=a.hidden,depth=3,dropout=.2),
                      cpnn.MeanAggregation(),
                      cpnn.BinaryClassificationFFN(input_dim=a.hidden,hidden_dim=a.hidden,dropout=.2,n_tasks=1),
                      batch_norm=False)
    trainer=pl.Trainer(logger=False,enable_checkpointing=False,enable_model_summary=False,
                       enable_progress_bar=False,accelerator="gpu" if a.device=="cuda" else "cpu",
                       devices=1,max_epochs=a.epochs,limit_val_batches=0,log_every_n_steps=10)
    trainer.fit(model,train_dataloaders=loader(tr,True))
    def predict(rs):
        if not rs:return np.array([])
        batches=trainer.predict(model,dataloaders=loader(rs),return_predictions=True)
        return torch.cat(batches).detach().cpu().numpy().reshape(-1)
    vs,es=predict(vv),predict(ev)
    trainer.save_checkpoint(str(path))
    return vs,es

def check_classical(prev,source,ep,tr,vv,ev):
    old={r["model"]:r for r in read_csv(prev/"benchmark_metrics.csv")}
    preds=defaultdict(list)
    for r in read_csv(prev/"benchmark_predictions.csv"):preds[r["model"]].append(r)
    evkeys={(r["CAS"],r["component"]):r["label_candidate"] for r in ev}
    metrics=[];predrows=[]
    for method in CLASSICAL:
        ident=source+"__"+ep+"__"+method
        if ident not in old:continue
        m=old[ident];pp=preds[ident]
        expected=(int(target(tr).sum()),len(tr)-int(target(tr).sum()),int(target(vv).sum()),len(vv)-int(target(vv).sum()))
        actual=tuple(int(m[k]) for k in ("train_P","train_N_candidate","validation_P","validation_N"))
        if actual!=expected:raise ValueError("ML cohort size mismatch: "+ident)
        keys={(r["CAS"],r["component"]):r["reference_label"] for r in pp}
        if keys!=evkeys or len(pp)!=len(ev):raise ValueError("ML evaluation mismatch: "+ident)
        y=np.array([int(r["reference_label"]==P) for r in pp]);s=np.array([float(r["score"]) for r in pp])
        recalculated=metric(y,s,[r["decision"] for r in pp])
        for k in ("AP","ROC_AUC","coverage"):
            if recalculated[k]!="" and not np.isclose(float(m[k]),recalculated[k],rtol=1e-8,atol=1e-10):
                raise ValueError("ML metric mismatch: "+ident)
        metrics.append({**m,**recalculated,"family":"ML","seed":SEED})
        predrows.extend(dict(r,family="ML",source=source,algorithm=method,seed=SEED) for r in pp)
    return metrics,predrows

def run(a,src,prev,out):
    manifest=out/"comparison_manifest.json"
    if manifest.exists():raise ValueError("Completed run exists; choose another --run")
    if (out/"comparison_metrics.csv").exists():raise ValueError("Partial run exists; preserve it and use another --run")
    fit,val,test,fps,old=freeze(src,prev);settings=old["settings"]
    methods=a.algorithms.split(",");seeds=[int(s) for s in a.seeds.split(",")]
    if a.device=="cuda" and not torch.cuda.is_available():raise ValueError("CUDA unavailable; use --device cpu")
    torch.set_num_threads(a.threads)
    graph_smiles={r["SMILES"] for r in fit+val+test if r["label_candidate"] in (P,N)}
    graphs=graph_cache(sorted(graph_smiles)) if set(methods)&{"gcn","attentivefp"} else {}
    metrics=[];preds=[];audit=[];skips=[];saved=[];modeldir=out/"models";modeldir.mkdir(exist_ok=True)
    for source in ("B_NITE","C_combined"):
        for ep in EPS:
            if ep not in a.endpoints.split(","):continue
            tr,vv,ev=cohort(fit,val,test,source,ep)
            if not ev:continue
            for split,rs in (("fit",tr),("validation",vv),("evaluation",ev)):
                audit.extend({**r,"cohort":source,"endpoint":ep,"split":split} for r in rs)
            mm,pp=check_classical(prev,source,ep,tr,vv,ev);metrics.extend(mm);preds.extend(pp)
            yy=target(tr);vy=target(vv);ey=target(ev,"label_candidate")
            if min(np.bincount(yy.astype(int),minlength=2))<10:
                skips.append({"source":source,"endpoint":ep,"reason":"insufficient P/N training data"});continue
            va=ad(vv,tr,fps);ea=ad(ev,tr,fps)
            for method in methods:
                for seed in seeds:
                    ident=f"{source}__{ep}__{method}__s{seed}"
                    print("Training",ident,flush=True)
                    path=modeldir/(ident+(".ckpt" if method=="chemprop" else ".pt"))
                    if method=="chemprop":vs,es=chemprop_model(tr,vv,ev,a,seed,path)
                    else:vs,es=torch_model(method,tr,vv,ev,fps,graphs,a,seed,path)
                    if len(vs)!=len(vv) or len(es)!=len(ev) or not np.isfinite(vs).all() or not np.isfinite(es).all():
                        raise ValueError("Prediction count/nonfinite error: "+ident)
                    t=thresholds(vy,vs,va,settings["min_ad"],settings["target_precision"],settings["min_decisions"],True)
                    dec=[decision(s,d,t,settings["min_ad"]) for s,d in zip(es,ea)]
                    for r,s,d,(p,reason) in zip(ev,es,ea,dec):
                        preds.append({"model":ident,"family":"DL","source":source,"algorithm":method,"seed":seed,
                            "endpoint":ep,"CAS":r["CAS"],"component":r["component"],"reference_label":r["label_candidate"],
                            "score":float(s),"nearest_train_similarity":float(d),"decision":p,"reason":reason})
                    metrics.append({"model":ident,"family":"DL","source":source,"endpoint":ep,"algorithm":method,"seed":seed,
                        "train_P":int(yy.sum()),"train_N_candidate":len(yy)-int(yy.sum()),"validation_P":int(vy.sum()),
                        "validation_N":len(vy)-int(vy.sum()),"evaluation_P":int(ey.sum()),"evaluation_N_candidate":len(ey)-int(ey.sum()),
                        "P_threshold":t["p"],"N_threshold":t["n"],"validation_P_support":t["p_support"],"validation_N_support":t["n_support"],
                        **metric(ey,es,[p for p,_ in dec])})
                    saved.append({"file":path.relative_to(out).as_posix(),"sha256":sha(path)})
                    # Incremental results retained on failure; manifest only on complete run.
                    write_csv(out/"comparison_metrics.csv",FIELDS,metrics)
                    write_csv(out/"comparison_predictions.csv",PRED,preds)
    write_csv(out/"comparison_metrics.csv",FIELDS,metrics);write_csv(out/"comparison_predictions.csv",PRED,preds)
    write_csv(out/"paired_cohort.csv",["cohort","endpoint","split","CAS","SMILES","component","source","learning_label","label_candidate"],audit)
    write_csv(out/"skipped_models.csv",["source","endpoint","reason"],skips)
    groups=defaultdict(list)
    for r in metrics:groups[r["source"],r["endpoint"],r["family"],r["algorithm"]].append(r)
    aggregates=[]
    for (source,ep,family,method),rs in sorted(groups.items()):
        row={"source":source,"endpoint":ep,"family":family,"algorithm":method,"runs":len(rs)}
        for k in ("AP","ROC_AUC","precision_top_10pct","P_recall_all","coverage"):
            v=[float(r[k]) for r in rs if r[k]!="" and r[k] is not None]
            row[k+"_mean"]=float(np.mean(v)) if v else ""
            row[k+"_sd"]=float(np.std(v,ddof=1)) if len(v)>1 else ""
        aggregates.append(row)
    write_csv(out/"comparison_summary.csv",["source","endpoint","family","algorithm","runs",
        *[k+s for k in ("AP","ROC_AUC","precision_top_10pct","P_recall_all","coverage") for s in ("_mean","_sd")]],aggregates)
    from importlib.metadata import version,PackageNotFoundError
    versions={}
    for name in ("torch","torch-geometric","chemprop","lightning","rdkit","numpy","scikit-learn"):
        try:versions[name]=version(name)
        except PackageNotFoundError:versions[name]="not installed"
    atomic_json(manifest,{"v08_manifest_sha256":sha(prev/"training_manifest.json"),
       "v08_inputs":{f:sha(prev/f) for f in ("split_audit.csv","evaluation_audit.csv","benchmark_metrics.csv","benchmark_predictions.csv")},
       "settings":vars(a),"versions":versions,"models":saved,"ml_rows":sum(r["family"]=="ML" for r in metrics),
       "dl_rows":sum(r["family"]=="DL" for r in metrics),"created_utc":now(),
       "warning":"Single-task supervised P/N candidate comparison on inspected development evaluation. Not independent toxicity validation. No final winner selected."})
    print("Comparison complete:",len(metrics),"model runs",flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source-run",default="qsar_dataset_v07");p.add_argument("--ml-run",default="screening_v08")
    p.add_argument("--run",default="graph_benchmark_v09")
    p.add_argument("--algorithms",default="mlp,gcn,attentivefp,chemprop")
    p.add_argument("--endpoints",default=",".join(EPS))
    p.add_argument("--seeds",default="42");p.add_argument("--epochs",type=int,default=40)
    p.add_argument("--hidden",type=int,default=128);p.add_argument("--batch-size",type=int,default=32)
    p.add_argument("--device",choices=["cpu","cuda"],default="cpu");p.add_argument("--threads",type=int,default=2)
    a=p.parse_args()
    names=(a.source_run,a.ml_run,a.run)
    if len(set(names))!=3 or not all(re.fullmatch(r"[A-Za-z0-9_-]+",n) for n in names):p.error("Distinct safe run names required")
    methods=a.algorithms.split(",");eps=a.endpoints.split(",");seeds=[int(s) for s in a.seeds.split(",")]
    if not set(methods)<=set(DEEP) or len(set(methods))!=len(methods) or not set(eps)<=set(EPS) or len(set(eps))!=len(eps) or len(set(seeds))!=len(seeds) or any(s<0 for s in seeds):p.error("Invalid methods/endpoints/seeds")
    if min(a.epochs,a.hidden,a.batch_size,a.threads)<1 or ("chemprop" in methods and a.epochs<3):p.error("Invalid training settings")
    base=ROOT/"outputs/kosha_msds";out=base/a.run;out.mkdir(parents=True,exist_ok=True)
    run(a,base/a.source_run,base/a.ml_run,out)
if __name__=="__main__":main()
