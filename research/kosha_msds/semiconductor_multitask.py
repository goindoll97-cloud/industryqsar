"""KM-RET v1.9: masked multi-task learning and fit-only molecular self-supervision.
No unknown hazard is converted to a negative, no target/validation structure is pretrained.
Fixed source v1.7, identical evaluation cohorts, global validation selection.
"""
import argparse
import math
import os
import random
import re
from collections import Counter, defaultdict
from pathlib import Path

os.environ.setdefault("CUBLAS_WORKSPACE_CONFIG",":4096:8")
import joblib
import numpy as np
import torch
from torch import nn
import torch.nn.functional as F
from rdkit import DataStructs
from sklearn.metrics import roc_auc_score, average_precision_score

from collect import write_csv, now
from expand500 import sha
from ghs_gap import atomic_json
from screening_model import P,N,thresholds
from all_data_benchmark import fit_bundle, score_bundle
from graph_benchmark import ad
import semiconductor_holdout as sh
import semiconductor_domain as dom
import semiconductor_echa as eu

BASE=eu.BASE
EPS=sh.EPS
SEEDS=sh.SEEDS
A="A_global"
B="B_single_mlp"
C="C_masked_multitask"
D="D_ssl_labeled"
E="E_ssl_all"
METHODS=(A,B,C,D,E)
CHECKPOINTS=(20,40,60,80)
PRE_EPOCHS=60
BATCH=128
MASK_RATE=.2
HIDDEN=256
LATENT=128
RULES={"methods":list(METHODS),"seeds":list(SEEDS),"checkpoints":list(CHECKPOINTS),"pretrain_epochs":PRE_EPOCHS,
       "batch":BATCH,"mask_rate":MASK_RATE,"encoder":[2048,HIDDEN,LATENT],"dropout":.2,
       "optimizer":"AdamW lr .001 weight_decay .0001","supervised":"masked task-balanced and class-balanced BCE",
       "pretraining":"masked Morgan bit reconstruction, balanced positive/zero hidden bits; D labeled structures, E all fit structures; matched optimizer steps",
       "primary_contrast":[E,D],"secondary_contrasts":[[E,C],[C,B],[E,A]],
       "selection":"one checkpoint epoch per method across all tasks and seeds; best macro validation ROC_AUC then AP; overall one method by same criterion",
       "unknown":"no inferred negatives; explicit U versus absent row distinguished; no target, validation, general evaluation or held structure in training",
       "threshold":"frozen validation PN, fixed AD .4 precision .8 min10, positive or abstain"}
SOURCES=tuple(dict.fromkeys(("semiconductor_multitask.py",)+dom.SOURCES))
PATTERN_FIELDS=["SMILES","component","CAS_examples","n_known","n_U","n_absent","pattern","use_supervised","use_ssl_labeled","use_ssl_all"]+list(EPS)
METRICS=["method"]+sh.METRICS
PRED=["method"]+sh.PRED
SUMMARY=["method"]+sh.SUMMARY
CURVE=["method","seed","unit","phase","epoch","loss","updates","structures_seen"]
CANDIDATE=["method","seed","endpoint","epoch","ROC_AUC","AP"]
GAP=["method","seed","endpoint","n","P","N","AUC","AP","P_detected","P_recall","P_precision","coverage","AD_fraction"]
BUDGET=dom.BUDGET

def jread(p):return eu.jread(p)
def write(out,name,fields,rows):write_csv(out/name,fields,rows)
def versions():return {**sh.software_versions(),"torch":str(torch.__version__)}
def code_hashes():return {n:sha(Path(__file__).with_name(n)) for n in SOURCES}

def make_pool(kept,added,refs,fp):
    # Join exact canonical model-input SMILES, NOT broader components:
    # component grouping is for isolation; related structures are not assigned each other's labels.
    fit=[r for r in kept+added if r["split"]=="fit"]
    hold=[r for r in kept if r["split"]!="fit"]+[r for r in refs if r["eligibility"]!="hold"]
    for key in ("SMILES","CAS","component"):
        if {r[key] for r in fit}&{r[key] for r in hold}:raise ValueError("Leakage: "+key)
    def fkey(r):return DataStructs.BitVectToBinaryText(fp[r["SMILES"]])
    if {fkey(r) for r in fit}&{fkey(r) for r in hold}:raise ValueError("Fingerprint overlap")
    by=defaultdict(list)
    for r in fit:by[r["SMILES"]].append(r)
    smi=sorted(by);y=np.full((len(smi),len(EPS)),-1,dtype=np.int8);records=[];seen=Counter()
    for i,s in enumerate(smi):
        rr=by[s];comp={r["component"] for r in rr}
        if len(comp)!=1:raise ValueError("SMILES in multiple components")
        labels={}
        for r in rr:
            ep=r["endpoint"];lab=r["label"]
            if ep not in EPS or lab not in (P,N,"U"):raise ValueError("Unexpected fit record")
            if ep in labels:raise ValueError("Duplicate exact structure/endpoint")
            labels[ep]=lab;seen[ep,lab]+=1
            if lab in (P,N):y[i,EPS.index(ep)]=int(lab==P)
        z={ep:("P" if labels.get(ep)==P else "N" if labels.get(ep)==N else "U" if labels.get(ep)=="U" else "-") for ep in EPS}
        known=int((y[i]>=0).sum());u=sum(v=="U" for v in z.values())
        records.append({"SMILES":s,"component":next(iter(comp)),"CAS_examples":";".join(sorted({r["CAS"] for r in rr})),
                        "n_known":known,"n_U":u,"n_absent":len(EPS)-known-u,
                        "pattern":"".join(z.values()),"use_supervised":int(known>0),
                        "use_ssl_labeled":int(known>0),"use_ssl_all":1,**z})
    for j,ep in enumerate(EPS):
        if min(int((y[:,j]==k).sum()) for k in (0,1))<2:raise ValueError("Missing fit class: "+ep)
        if int((y[:,j]==1).sum())!=seen[ep,P] or int((y[:,j]==0).sum())!=seen[ep,N]:
            raise ValueError("Lost PN labels")
    if not any(r["n_known"]==0 for r in records):raise ValueError("No unlabeled-only structures")
    x=matrix([{"SMILES":s} for s in smi],fp)
    if x.shape!=(len(smi),2048):raise ValueError("Unexpected fingerprint shape")
    return fit,x,y,records

def matrix(rows,fp):
    x=np.zeros((len(rows),2048),dtype=np.float32)
    for i,r in enumerate(rows):DataStructs.ConvertToNumpyArray(fp[r["SMILES"]],x[i])
    return x

def pool_counts(records,fit):
    c=Counter((r["n_known"],r["n_U"],r["n_absent"],r["pattern"]) for r in records)
    detail=[{"n_known":k,"n_U":u,"n_absent":a,"pattern":p,"structures":v} for (k,u,a,p),v in sorted(c.items())]
    summary={"unique_fit_smiles":len(records),"fit_components":len({r["component"] for r in records}),
             "labeled_structures":sum(r["n_known"]>0 for r in records),
             "partially_labeled_with_explicit_U":sum(r["n_known"]>0 and r["n_U"]>0 for r in records),
             "unlabeled_only_structures":sum(r["n_known"]==0 for r in records),
             "all_four_U":sum(r["n_U"]==4 for r in records),
             "explicit_U_records":sum(r["n_U"] for r in records),"absent_endpoint_slots":sum(r["n_absent"] for r in records),
             "P_records":sum(r["label"]==P for r in fit),"N_records":sum(r["label"]==N for r in fit)}
    return summary,detail

def audit(source,out):
    if out.exists() and any(out.iterdir()):raise ValueError("Choose a fresh run")
    a,kept,refs,fp,added,locks=dom.inputs(source)
    fit,x,y,records=make_pool(kept,added,refs,fp)
    counts,detail=pool_counts(records,fit)
    out.mkdir(parents=True,exist_ok=True)
    write(out,"fit_label_matrix.csv",PATTERN_FIELDS,records)
    write(out,"label_pattern_counts.csv",["n_known","n_U","n_absent","pattern","structures"],detail)
    ec=Counter((r["endpoint"],r["label"]) for r in fit)
    write(out,"endpoint_counts.csv",["endpoint","label","n"],[{"endpoint":e,"label":l,"n":n} for (e,l),n in sorted(ec.items())])
    atomic_json(out/"audit_manifest.json",{"source_run":source.name,"source_hashes":locks,"rules":RULES,"code":code_hashes(),
       "versions":versions(),"counts":counts,"hashes":{f:sha(out/f) for f in ("fit_label_matrix.csv","label_pattern_counts.csv","endpoint_counts.csv")},
       "created_utc":now(),"warning":"Fit-only exact structure joins. All-four U or other U-only structures used in SSL, not as negative labels."})
    print("AUDIT COMPLETE",counts,flush=True)

def load(out):
    m=jread(out/"audit_manifest.json")
    if m["rules"]!=RULES or m["code"]!=code_hashes() or m["versions"]!=versions():raise ValueError("Audit code/settings/environment changed")
    eu.verify(out,m["hashes"])
    source=BASE/m["source_run"]
    a,kept,refs,fp,added,locks=dom.inputs(source)
    if locks!=m["source_hashes"]:raise ValueError("Frozen source changed")
    fit,x,y,records=make_pool(kept,added,refs,fp)
    counts,_=pool_counts(records,fit)
    if counts!=m["counts"]:raise ValueError("Pool changed")
    return a,kept,refs,fp,added,fit,x,y,records,source

class Net(nn.Module):
    def __init__(self,tasks):
        super().__init__()
        self.encoder=nn.Sequential(nn.Linear(2048,HIDDEN),nn.LayerNorm(HIDDEN),nn.GELU(),nn.Dropout(.2),
                                   nn.Linear(HIDDEN,LATENT),nn.LayerNorm(LATENT),nn.GELU(),nn.Dropout(.2))
        self.head=nn.Linear(LATENT,tasks)
        self.decoder=nn.Linear(LATENT,2048)
    def forward(self,x):return self.head(self.encoder(x))
    def reconstruct(self,x):return self.decoder(self.encoder(x))

def seed_all(seed):
    random.seed(seed);np.random.seed(seed);torch.manual_seed(seed)
    if torch.cuda.is_available():torch.cuda.manual_seed_all(seed)
    torch.backends.cudnn.benchmark=False

def batch_indices(n,batch,rng,total=None):
    # Repeat shuffled cycles if the labeled-only SSL control has fewer structures.
    total=n if total is None else total
    ii=np.concatenate([rng.permutation(n) for _ in range(math.ceil(total/n))])[:total]
    for start in range(0,total,batch):yield ii[start:start+batch]

def reconstruction_loss(net,x):
    hidden=torch.rand_like(x)<MASK_RATE
    # -1 is a mask token distinct from observed zero bits.
    z=net.reconstruct(x.masked_fill(hidden,-1.))
    loss=F.binary_cross_entropy_with_logits(z,x,reduction="none")
    one=hidden&(x==1);zero=hidden&(x==0)
    # Balance scarce active bits against the many zero bits.
    terms=[]
    if one.any():terms.append(loss[one].mean())
    if zero.any():terms.append(loss[zero].mean())
    if not terms:raise ValueError("No masked bits")
    return sum(terms)/len(terms)

def class_weights(y):
    counts=np.array([[(y[:,j]==k).sum() for k in (0,1)] for j in range(y.shape[1])],dtype=np.float32)
    if (counts==0).any():raise ValueError("Missing supervised class")
    # Inverse frequency, normalized so each task and each class have equal total weight.
    return len(y)/(2*counts)

def masked_loss(logits,y,w):
    known=y>=0
    target=y.clamp_min(0).float()
    weights=torch.where(target==1,w[:,1],w[:,0])
    return (F.binary_cross_entropy_with_logits(logits,target,reduction="none")*weights*known).mean()

def optimizer(net):
    return torch.optim.AdamW(net.parameters(),lr=.001,weight_decay=1e-4)

def pretrain(net,x,use,method,seed,dev,curve):
    seed_all(seed+10000);rng=np.random.default_rng(seed+10000)
    opt=optimizer(net)
    # D and E match optimizer updates and total sampled structures each epoch.
    # E sees every fit structure once per epoch; D repeats labeled structures.
    xx=torch.from_numpy(x[use]).to(dev)
    for epoch in range(1,PRE_EPOCHS+1):
        net.train();total=0.;n=0;updates=0
        for ii in batch_indices(len(use),BATCH,rng,total=len(x)):
            xb=xx[ii];opt.zero_grad(set_to_none=True)
            loss=reconstruction_loss(net,xb)
            if not torch.isfinite(loss):raise ValueError("Nonfinite SSL loss")
            loss.backward();opt.step();total+=float(loss.detach())*len(ii);n+=len(ii);updates+=1
        curve.append({"method":method,"seed":seed,"unit":"shared","phase":"ssl","epoch":epoch,"loss":total/n,"updates":updates,"structures_seen":n})
        if epoch%10==0:print(method,seed,"SSL",epoch,"loss",round(total/n,5),flush=True)
    # Discard the reconstruction head from the optimization objective.
    # Identical classifier initialization for C/D/E after SSL.
    seed_all(seed+20000);net.head.reset_parameters()

def predict(net,rows,fp,dev):
    if not rows:return np.empty((0,net.head.out_features))
    net.eval();parts=[]
    with torch.no_grad():
        x=torch.from_numpy(matrix(rows,fp))
        for i in range(0,len(x),BATCH):
            parts.append(torch.sigmoid(net(x[i:i+BATCH].to(dev))).cpu().numpy())
    ans=np.concatenate(parts).astype(float)
    if not np.isfinite(ans).all():raise ValueError("Nonfinite neural scores")
    return ans

def save_net(path,net,tasks,method,seed,epoch):
    torch.save({"state_dict":{k:v.detach().cpu() for k,v in net.state_dict().items()},
                "tasks":tasks,"method":method,"seed":seed,"epoch":epoch},path)

def load_net(path,dev):
    b=torch.load(path,map_location="cpu",weights_only=True)
    net=Net(len(b["tasks"]));net.load_state_dict(b["state_dict"]);net.to(dev)
    return net,b["tasks"]

def pn(kept,added,ep):
    return [r for r in eu.fit_rows("echa_added",kept,added,ep) if r["label"] in (P,N)]

def fit_neural(method,seed,tasks,x,y,kept,fp,out,dev,curve,candidates,files):
    seed_all(seed)
    net=Net(len(tasks)).to(dev)
    cols=[EPS.index(ep) for ep in tasks]
    target=y[:,cols]
    use=np.flatnonzero((target>=0).any(axis=1))
    if method in (D,E):
        pretrain(net,x,use if method==D else np.arange(len(x)),method,seed,dev,curve)
    else:
        seed_all(seed+20000);net.head.reset_parameters()
    # Same supervised labeled-only data, epochs, order and loss for C/D/E.
    seed_all(seed+30000);rng=np.random.default_rng(seed+30000)
    xx=torch.from_numpy(x[use]).to(dev);yy=torch.from_numpy(target[use].astype(np.float32)).to(dev)
    w=torch.from_numpy(class_weights(target[use])).to(dev)
    opt=optimizer(net);unit=tasks[0] if len(tasks)==1 else "shared"
    for epoch in range(1,max(CHECKPOINTS)+1):
        net.train();total=0.;n=0;updates=0
        for ii in batch_indices(len(use),BATCH,rng):
            opt.zero_grad(set_to_none=True);loss=masked_loss(net(xx[ii]),yy[ii],w)
            if not torch.isfinite(loss):raise ValueError("Nonfinite supervised loss")
            loss.backward();opt.step();total+=float(loss.detach())*len(ii);n+=len(ii);updates+=1
        curve.append({"method":method,"seed":seed,"unit":unit,"phase":"supervised","epoch":epoch,
                      "loss":total/n,"updates":updates,"structures_seen":n})
        if epoch%10==0:print(method,seed,unit,"SUP",epoch,"loss",round(total/n,5),flush=True)
        if epoch in CHECKPOINTS:
            path=out/"models"/f"{method}__{seed}__{unit}__e{epoch}.pt"
            save_net(path,net,tasks,method,seed,epoch)
            files.append({"method":method,"seed":seed,"tasks":tasks,"epoch":epoch,
                          "file":path.relative_to(out).as_posix(),"sha256":sha(path)})
            for j,ep in enumerate(tasks):
                vv=sh.split_rows(kept,ep,"validation")
                labels=np.array([int(r["label"]==P) for r in vv])
                if len(set(labels))!=2:raise ValueError("Validation class missing")
                s=predict(net,vv,fp,dev)[:,j]
                candidates.append({"method":method,"seed":seed,"endpoint":ep,"epoch":epoch,
                                   "ROC_AUC":float(roc_auc_score(labels,s)),"AP":float(average_precision_score(labels,s))})

def rank_checkpoints(candidates):
    ranking=[]
    for method in METHODS:
        rows=[]
        for epc in ((0,) if method==A else CHECKPOINTS):
            rr=[r for r in candidates if r["method"]==method and r["epoch"]==epc]
            if len(rr)!=len(EPS)*len(SEEDS) or {(r["seed"],r["endpoint"]) for r in rr}!={(s,e) for s in SEEDS for e in EPS}:
                raise ValueError("Incomplete validation checkpoint")
            rows.append({"method":method,"epoch":epc,"macro_ROC_AUC":float(np.mean([r["ROC_AUC"] for r in rr])),
                         "macro_AP":float(np.mean([r["AP"] for r in rr]))})
        rows.sort(key=lambda r:(-r["macro_ROC_AUC"],-r["macro_AP"],r["epoch"]))
        for rank,r in enumerate(rows,1):ranking.append({**r,"within_method_rank":rank})
    best=sorted([r for r in ranking if r["within_method_rank"]==1],key=lambda r:(-r["macro_ROC_AUC"],-r["macro_AP"],r["method"]))
    return ranking,best

def checked_model(out,q,dev):
    path=out/q["file"]
    if not path.resolve().is_relative_to(out.resolve()) or sha(path)!=q["sha256"]:raise ValueError("Model hash/path mismatch")
    if q["method"]==A:return joblib.load(path),q["tasks"]
    net,tasks=load_net(path,dev)
    if tasks!=q["tasks"]:raise ValueError("Checkpoint task mismatch")
    return net,tasks

def score(method,model,tasks,ep,rows,fp,dev):
    if not rows:return np.array([])
    return score_bundle(model,rows,fp,{}) if method==A else predict(model,rows,fp,dev)[:,tasks.index(ep)]

def train_u(method,ep,fit,records):
    if method in (A,B):return 0
    use={r["SMILES"] for r in records if method==E or r["n_known"]>0}
    return sum(r["label"]=="U" and r["endpoint"]==ep and r["SMILES"] in use for r in fit)

def measure(method,seed,ep,stage,tr,rows,s,sim,t,settings,fit,records):
    mm,pp=sh.measure("PN",seed,ep,stage,tr,rows,s,sim,t,settings,1)
    mm["train_U"]=train_u(method,ep,fit,records)
    return {"method":method,**mm},[{"method":method,**r} for r in pp]

def summarize(metrics):
    return [{"method":m,**r} for m in METHODS for r in sh.summarize([r for r in metrics if r["method"]==m])]

def train(out,dev,threads):
    a,kept,refs,fp,added,fit,x,y,records,source=load(out)
    if (out/"training_manifest.json").exists() or (out/"models").exists():raise ValueError("Use a fresh audited run; preserve partial results")
    (out/"models").mkdir()
    curve=[];candidates=[];files=[]
    for seed in SEEDS:
        for ep in EPS:
            tr=pn(kept,added,ep);vv=sh.split_rows(kept,ep,"validation")
            model=fit_bundle(sh.METHOD,"PN",0.,tr,fp,{},a["params"],seed,threads)
            s=score_bundle(model,vv,fp,{});labels=np.array([int(r["label"]==P) for r in vv])
            path=out/"models"/f"{A}__{seed}__{ep}.joblib";joblib.dump(model,path,compress=3)
            files.append({"method":A,"seed":seed,"tasks":[ep],"epoch":0,"file":path.relative_to(out).as_posix(),"sha256":sha(path)})
            candidates.append({"method":A,"seed":seed,"endpoint":ep,"epoch":0,"ROC_AUC":float(roc_auc_score(labels,s)),
                               "AP":float(average_precision_score(labels,s))})
        for ep in EPS:fit_neural(B,seed,[ep],x,y,kept,fp,out,dev,curve,candidates,files)
        for method in (C,D,E):fit_neural(method,seed,list(EPS),x,y,kept,fp,out,dev,curve,candidates,files)
    ranking,best=rank_checkpoints(candidates);epoch_by={r["method"]:r["epoch"] for r in best}
    models=[q for q in files if q["epoch"]==epoch_by[q["method"]]]
    metrics=[];preds=[]
    for q in models:
        model,tasks=checked_model(out,q,dev);method=q["method"];seed=q["seed"];q["thresholds"]={}
        for ep in tasks:
            tr=pn(kept,added,ep);vv=sh.split_rows(kept,ep,"validation")
            s=score(method,model,tasks,ep,vv,fp,dev);sim=ad(vv,tr,fp)
            t=thresholds(np.array([int(r["label"]==P) for r in vv]),s,sim,
                         a["settings"]["min_ad"],a["settings"]["target_precision"],a["settings"]["min_decisions"],False)
            q["thresholds"][ep]=t
            mm,pp=measure(method,seed,ep,"validation",tr,vv,s,sim,t,a["settings"],fit,records)
            metrics.append(mm);preds.extend(pp)
    write(out,"learning_curves.csv",CURVE,curve)
    write(out,"checkpoint_validation.csv",CANDIDATE,candidates)
    write(out,"checkpoint_ranking.csv",["method","epoch","macro_ROC_AUC","macro_AP","within_method_rank"],ranking)
    write(out,"validation_metrics.csv",METRICS,metrics);write(out,"validation_predictions.csv",PRED,preds)
    write(out,"validation_overall.csv",SUMMARY,summarize(metrics))
    atomic_json(out/"selection.json",{"validation_selected":best[0],"per_method":best,"primary":RULES["primary_contrast"],
                                     "warning":"Validation only. Panel may not change checkpoint or model selection."})
    names=("learning_curves.csv","checkpoint_validation.csv","checkpoint_ranking.csv","validation_metrics.csv",
           "validation_predictions.csv","validation_overall.csv","selection.json")
    atomic_json(out/"training_manifest.json",{"audit_sha256":sha(out/"audit_manifest.json"),"models":models,
       "device":str(dev),"threads":threads,"hashes":{f:sha(out/f) for f in names},"created_utc":now(),
       "ssl_unique_structures":{"D":sum(r["n_known"]>0 for r in records),"E":len(records)},
       "warning":"Only fit structures used. D/E match SSL updates and supervised data. Candidate checkpoints retained locally."})
    print("TRAIN COMPLETE",best,flush=True)

def gap_and_budget(preds,gap,min_ad):
    gaps=[];budgets=[]
    for method in METHODS:
        for seed in SEEDS:
            for ep in EPS:
                for stage in ("semiconductor","domestic_gap"):
                    rr=dom.reference_rows(preds,method,seed,ep,stage,gap)
                    y,s=dom.arrays(rr);n=len(y);p=int(y.sum());neg=n-p
                    if stage=="domestic_gap":
                        d=np.array([r["decision"]=="P" for r in rr],dtype=bool);tp=int(y[d].sum())
                        gaps.append({"method":method,"seed":seed,"endpoint":ep,"n":n,"P":p,"N":neg,
                            "AUC":float(roc_auc_score(y,s)) if p and neg else "",
                            "AP":float(average_precision_score(y,s)) if p and neg else "",
                            "P_detected":tp,"P_recall":tp/p if p else "","P_precision":tp/int(d.sum()) if d.any() else "",
                            "coverage":float(d.mean()) if n else "",
                            "AD_fraction":float(np.mean([r["nearest_train_similarity"]>=min_ad for r in rr])) if n else ""})
                    if not n:continue
                    for frac in (.1,.2,.3,.5,1.):
                        k=math.ceil(frac*n);cut=np.sort(s)[-k];above=s>cut;ties=s==cut
                        found=float(y[above].sum()+(k-above.sum())*y[ties].mean())
                        budgets.append({"method":method,"seed":seed,"endpoint":ep,"stage":stage,"fraction":frac,"n":n,"P":p,"N":neg,
                                        "k":k,"expected_P":found,"precision":found/k,"recall":found/p if p else "",
                                        "enrichment":found*n/(k*p) if p else "","random_expected_P":k*p/n})
    return gaps,budgets

def compare(preds,gap,proposed,control,stage):
    # Reuse v1.8 paired component bootstrap, remapping method names locally.
    rr=[{**r,"method":dom.PRIMARY if r["method"]==proposed else dom.CONTROL}
        for r in preds if r["method"] in (proposed,control)]
    return {"proposed":proposed,"control":control,**dom.paired_bootstrap(rr,gap,stage)}

def evaluate(out,dev):
    a,kept,refs,fp,added,fit,x,y,records,source=load(out)
    tm=jread(out/"training_manifest.json")
    if tm["audit_sha256"]!=sha(out/"audit_manifest.json"):raise ValueError("Audit changed")
    eu.verify(out,tm["hashes"])
    if (out/"evaluation_manifest.json").exists():raise ValueError("Evaluation already locked")
    keys=[(q["method"],q["seed"],ep) for q in tm["models"] for ep in q["tasks"]]
    if len(keys)!=len(set(keys)) or set(keys)!={(m,s,e) for m in METHODS for s in SEEDS for e in EPS}:
        raise ValueError("Missing or duplicate model tasks")
    metrics=[];preds=[]
    for q in tm["models"]:
        model,tasks=checked_model(out,q,dev);method=q["method"];seed=q["seed"]
        for ep in tasks:
            t=q["thresholds"][ep]
            if t["n"] is not None:raise ValueError("No negative decision permitted")
            tr=pn(kept,added,ep)
            for stage,rows in (("general_evaluation",sh.split_rows(kept,ep,"general_evaluation")),
                               ("semiconductor",[r for r in refs if r["endpoint"]==ep and r["eligibility"]!="hold"])):
                s=score(method,model,tasks,ep,rows,fp,dev);sim=ad(rows,tr,fp)
                mm,pp=measure(method,seed,ep,stage,tr,rows,s,sim,t,a["settings"],fit,records)
                metrics.append(mm);preds.extend(pp)
    parity=dom.baseline_parity(preds,source)
    gap=dom.gap_keys(refs);gaps,budgets=gap_and_budget(preds,gap,a["settings"]["min_ad"])
    boot=[compare(preds,gap,p,c,stage) for p,c in [RULES["primary_contrast"]]+RULES["secondary_contrasts"]
          for stage in ("semiconductor","domestic_gap")]
    write(out,"evaluation_metrics.csv",METRICS,metrics);write(out,"evaluation_predictions.csv",PRED,preds)
    write(out,"evaluation_overall.csv",SUMMARY,summarize(metrics))
    write(out,"domestic_gap_metrics.csv",GAP,gaps);write(out,"budget_metrics.csv",BUDGET,budgets)
    atomic_json(out/"paired_bootstrap.json",{"primary":RULES["primary_contrast"],"results":boot,
        "warning":"Bootstrap of mean seed scores, fixed fitted models; not same estimator as mean seed AUC. Historical exploratory panel."})
    names=("evaluation_metrics.csv","evaluation_predictions.csv","evaluation_overall.csv","domestic_gap_metrics.csv","budget_metrics.csv","paired_bootstrap.json")
    atomic_json(out/"evaluation_manifest.json",{"training_sha256":sha(out/"training_manifest.json"),"baseline_parity":parity,
        "gap_group_endpoint_records":len(gap),"hashes":{f:sha(out/f) for f in names},"created_utc":now(),
        "warning":"Not independent external validation. P/N reference candidates, no negative safety decision."})
    print("EVALUATION COMPLETE",parity,flush=True)

def smoke():
    # Missing labels must have exactly zero supervised gradient.
    z=torch.tensor([[1.,2.,3.,4.],[1.,2.,3.,4.]],requires_grad=True)
    y=torch.tensor([[1.,-1.,0.,-1.],[-1.,-1.,-1.,-1.]])
    loss=masked_loss(z,y,torch.ones((4,2)));loss.backward()
    assert torch.all(z.grad[y<0]==0) and torch.all(z.grad[y>=0]!=0)
    # An all-U molecule contributes reconstruction gradient, not a fabricated hazard.
    seed_all(42);net=Net(4);x=torch.zeros((8,2048));x[:,:40]=1.
    loss=reconstruction_loss(net,x);loss.backward()
    assert torch.isfinite(loss) and net.encoder[0].weight.grad.abs().sum()>0
    assert net.head.weight.grad is None
    rng=np.random.default_rng(42);b=list(batch_indices(7,4,rng,total=19))
    assert sum(map(len,b))==19 and set(np.concatenate(b))==set(range(7))
    from screening_model import fp_for
    fit=[];fp={}
    for i,s in enumerate(["CC","CCC","CCO","CCN","CCCC"]):
        fp[s]=fp_for(s)
        for j,ep in enumerate(EPS):
            fit.append({"CAS":str(i),"SMILES":s,"component":str(i),"endpoint":ep,
                        "split":"fit","label":P if i<2 else N if i<4 else "U"})
    rr,x,y,records=make_pool(fit,[],[],fp);counts,_=pool_counts(records,rr)
    assert counts["all_four_U"]==1 and counts["explicit_U_records"]==4
    # Check real optimization and save/load path on a tiny batch.
    from tempfile import TemporaryDirectory
    opt=optimizer(net);opt.zero_grad();z=net(torch.from_numpy(x));t=torch.from_numpy(y.astype(np.float32))
    w=torch.from_numpy(class_weights(y));loss=masked_loss(z,t,w);loss.backward();opt.step()
    with TemporaryDirectory() as tmp:
        path=Path(tmp)/"net.pt";save_net(path,net,list(EPS),C,42,1)
        other,tasks=load_net(path,torch.device("cpu"))
        rows=[{"SMILES":r["SMILES"]} for r in records]
        assert tasks==list(EPS) and np.allclose(predict(net,rows,fp,torch.device("cpu")),predict(other,rows,fp,torch.device("cpu")))
    print("SMOKE OK: zero unknown-label gradient; unlabeled SSL encoder gradient; exact structure join; optimization and checkpoint roundtrip",flush=True)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("command",choices=("smoke","audit","train","evaluate"))
    ap.add_argument("--run",default="semiconductor_multitask_v19")
    ap.add_argument("--source-run",default="semiconductor_echa_v17_fix")
    ap.add_argument("--device",choices=("cpu","cuda"),default="cpu")
    ap.add_argument("--threads",type=int,default=4)
    a=ap.parse_args()
    if not re.fullmatch(r"semiconductor_multitask_v19(?:_[A-Za-z0-9_-]+)?",a.run):ap.error("Use v1.9 run name")
    if not re.fullmatch(r"semiconductor_echa_v17(?:_[A-Za-z0-9_-]+)?",a.source_run):ap.error("Use v1.7 source")
    if a.threads<1:ap.error("Positive threads required")
    torch.set_num_threads(a.threads)
    if a.device=="cuda" and not torch.cuda.is_available():ap.error("CUDA unavailable; use cpu")
    dev=torch.device(a.device);out=BASE/a.run
    if a.command=="smoke":smoke()
    elif a.command=="audit":audit(BASE/a.source_run,out)
    elif a.command=="train":train(out,dev,a.threads)
    else:evaluate(out,dev)

if __name__=="__main__":main()
