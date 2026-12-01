"""v1.6 Harada-inspired comparison on v1.5 semiconductor-domain holdout.
Fine-tuning, randomized SMILES, TTA; one common configuration for four GHS tasks.
Historical industry panel: exploratory, not independent confirmation.
"""
import argparse
import hashlib
import json
import math
import re
from collections import defaultdict, Counter
from pathlib import Path

import joblib
import numpy as np
import torch
from torch import nn
from sklearn.metrics import roc_auc_score, average_precision_score
from rdkit import Chem
from packaging.version import Version
from transformers import AutoConfig, AutoTokenizer, AutoModelForMaskedLM
import transformers

from collect import ROOT, write_csv, now
from expand500 import read_csv, sha
from ghs_gap import atomic_json
from qsar_dataset import EPS
from screening_model import P, N, thresholds
from graph_benchmark import seed_all, ad
from foundation_benchmark import ENCODERS, masked_mean, version_info
from all_data_benchmark import fit_bundle, score_bundle
import semiconductor_holdout as sh

SEEDS=sh.SEEDS
REGIMES=("PN","PNU25")
TRAIN_METHODS=("morgan_svm","chemberta_svm","ft_canonical","ft_random")
METHODS=("morgan_svm","chemberta_svm","ft_canonical","ft_random","ft_canonical_tta","ft_random_tta")
CONFIG={"max_views":10,"max_tokens":256,"epochs":30,"patience":5,"lr":5e-6,"batch":16,
        "accum":8,"dropout":.1,"weight_decay":.5,"gradient_clip":1.,"warmup_fraction":.1}
VIEWS=["SMILES","component","split","view","is_canonical","token_sha256","tokens","unknown_tokens","usable","reason"]
METRICS=["method"]+sh.METRICS
PRED=["method","views_used","view_score_sd"]+sh.PRED
SUMMARY=["method"]+sh.SUMMARY
HISTORY=["method","regime","seed","endpoint","epoch","weighted_loss","validation_AUC","validation_AP","best"]

def digest(v):
    return hashlib.sha256(json.dumps(v,separators=(",",":")).encode()).hexdigest()

def jread(p):return json.loads(p.read_text(encoding="utf-8"))

def versions():
    return {**version_info(),**sh.software_versions()}

def encoder_info():
    repo,revision,pooling=ENCODERS["chemberta"]
    if not Version("4.48")<=Version(transformers.__version__)<Version("5"):
        raise ValueError("Use existing transformers >=4.48,<5 environment")
    if not re.fullmatch(r"[0-9a-f]{40}",revision):raise ValueError("Immutable encoder revision required")
    cfg=AutoConfig.from_pretrained(repo,revision=revision,trust_remote_code=False)
    tok=AutoTokenizer.from_pretrained(repo,revision=revision,trust_remote_code=False)
    limit=min(CONFIG["max_tokens"],int(cfg.max_position_embeddings)-int(cfg.pad_token_id or 0)-1)
    if limit<4:raise ValueError("Invalid encoder token limit")
    return tok,{"repo":repo,"revision":revision,"pooling":pooling,"limit":limit,
                "hidden_size":int(cfg.hidden_size),"layers":int(cfg.num_hidden_layers),
                "heads":int(cfg.num_attention_heads)}

def backbone(meta):
    model=AutoModelForMaskedLM.from_pretrained(meta["repo"],revision=meta["revision"],
        trust_remote_code=False,use_safetensors=True).roberta
    return model

class Net(nn.Module):
    def __init__(self,meta):
        super().__init__()
        self.encoder=backbone(meta)
        self.encoder.requires_grad_(True)
        self.head=nn.Sequential(nn.Dropout(CONFIG["dropout"]),nn.Linear(meta["hidden_size"],1))
    def forward(self,input_ids,attention_mask,special_tokens_mask):
        h=self.encoder(input_ids=input_ids,attention_mask=attention_mask).last_hidden_state
        return self.head(masked_mean(h,attention_mask,special_tokens_mask)).squeeze(-1)

def encode(tok,s,limit):
    x=tok(s,add_special_tokens=True,truncation=False,return_attention_mask=False,
          return_token_type_ids=False,return_special_tokens_mask=True)
    ids=x["input_ids"];special=x["special_tokens_mask"]
    if len(ids)>limit:raise ValueError("token_limit")
    if not any(not t for t in special):raise ValueError("no_molecular_tokens")
    return ids,special

def variants(s,n):
    m=Chem.MolFromSmiles(s)
    if m is None:raise ValueError("invalid SMILES")
    canonical=Chem.MolToSmiles(m,isomericSmiles=True)
    if canonical!=s:raise ValueError("Expected canonical v1.5 SMILES: "+s)
    rng=np.random.default_rng(int(hashlib.sha256(s.encode()).hexdigest()[:16],16))
    values=[s];seen={s}
    for _ in range(80):
        if len(values)>=n:break
        order=rng.permutation(m.GetNumAtoms()).tolist()
        z=Chem.MolToSmiles(Chem.RenumberAtoms(m,order),canonical=False,isomericSmiles=True)
        other=Chem.MolFromSmiles(z)
        if other is None or Chem.MolToSmiles(other,isomericSmiles=True)!=s:
            continue
        if z not in seen:seen.add(z);values.append(z)
    return values

def token_audit(items,tok,limit):
    audit=[];canonical=defaultdict(set);all_tokens=defaultdict(set);bad=set()
    for s,(g,split) in sorted(items.items()):
        for i,z in enumerate(variants(s,CONFIG["max_views"])):
            r={"SMILES":s,"component":g,"split":split,"view":z,"is_canonical":int(i==0),
               "usable":1,"reason":"","token_sha256":"","tokens":"","unknown_tokens":""}
            try:
                ids,_=encode(tok,z,limit);h=digest(ids)
                r.update(token_sha256=h,tokens=len(ids),unknown_tokens=ids.count(tok.unk_token_id))
                all_tokens[h].add(g)
                if i==0:canonical[h].add(g)
            except ValueError as e:
                r.update(usable=0,reason=str(e))
                if i==0:bad.add(g)
            audit.append(r)
    # Canonical collisions drop BOTH components from every model, no label use.
    for groups in canonical.values():
        if len(groups)>1:bad.update(groups)
    seen_by_smiles=defaultdict(set)
    for r in audit:
        if r["component"] in bad:r.update(usable=0,reason="canonical_component_hold")
        elif r["usable"] and not r["is_canonical"] and len(all_tokens[r["token_sha256"]])>1:
            r.update(usable=0,reason="random_view_token_collision")
        if r["usable"]:
            if r["token_sha256"] in seen_by_smiles[r["SMILES"]]:
                r.update(usable=0,reason="duplicate_token_view")
            else:seen_by_smiles[r["SMILES"]].add(r["token_sha256"])
    return audit,bad

def batches(tok,texts,device,limit):
    for i in range(0,len(texts),CONFIG["batch"]):
        v=texts[i:i+CONFIG["batch"]]
        enc=tok(v,padding=True,truncation=False,return_tensors="pt",
                return_token_type_ids=False,return_special_tokens_mask=True)
        if int(enc["attention_mask"].sum(1).max())>limit:raise ValueError("No truncation allowed")
        yield i,{k:t.to(device) for k,t in enc.items()}

def frozen_embeddings(tok,meta,ss,device):
    model=backbone(meta).eval().requires_grad_(False).to(device)
    values=[]
    with torch.inference_mode():
        for _,enc in batches(tok,ss,device,meta["limit"]):
            special=enc.pop("special_tokens_mask")
            h=model(**enc).last_hidden_state
            values.append(masked_mean(h,enc["attention_mask"],special).float().cpu().numpy())
    del model
    if device=="cuda":torch.cuda.empty_cache()
    z=np.concatenate(values)
    if not np.isfinite(z).all():raise ValueError("Nonfinite frozen embeddings")
    return z

def input_files(base,old):
    m,rows,refs,fp=sh.load_audit(base,old,False)
    tm=jread(old/"training_manifest.json")
    em=jread(old/"evaluation_manifest.json")
    if tm["audit_sha256"]!=sha(old/"audit_manifest.json") or em["training_sha256"]!=sha(old/"training_manifest.json"):
        raise ValueError("v1.5 manifest linkage mismatch")
    for manifest in (tm,em):
        for f,h in manifest["hashes"].items():
            if sha(old/f)!=h:raise ValueError("v1.5 output changed: "+f)
    paths=[old/"audit_manifest.json",old/"training_manifest.json",old/"evaluation_manifest.json",
           base/"all_data_benchmark_v13"/"training_manifest.json"]
    paths.extend(old/f for f in m["hashes"])
    paths.extend(old/f for f in tm["hashes"])
    paths.extend(old/f for f in em["hashes"])
    inputs={p.relative_to(ROOT).as_posix():sha(p) for p in paths}
    # Include all v1.5 locked dependencies, plus newly used encoder functions.
    for k,h in m["inputs"].items():
        p=Path(sh.__file__) if k=="script_sha256" else ROOT/k
        inputs[p.relative_to(ROOT).as_posix()]=h
    for f in (Path(__file__),Path(__file__).parent/"foundation_benchmark.py"):
        inputs[f.resolve().relative_to(ROOT).as_posix()]=sha(f)
    params=jread(paths[3])["params"]
    fixed={k:params[k] for k in ("morgan_svm","chemberta_svm")}
    return m,rows,refs,fp,inputs,fixed

def items_for(rows,refs):
    items={}
    for r,split in [(r,r["split"]) for r in rows]+[(r,"semiconductor") for r in refs if r["eligibility"]!="hold"]:
        key=r["SMILES"];v=(r["component"],split)
        if key in items and items[key]!=v:raise ValueError("v1.5 SMILES overlap")
        items[key]=v
    return items

def audit(base,old,out,device):
    if out.exists() and any(out.iterdir()):raise ValueError("Use new run; no overwrite")
    m,rows,refs,fp,inputs,params=input_files(base,old)
    tok,meta=encoder_info()
    items=items_for(rows,refs)
    print("Generating and auditing SMILES views",len(items),"structures",flush=True)
    va,bad=token_audit(items,tok,meta["limit"])
    ss=sorted(s for s,(g,_) in items.items() if g not in bad)
    if not ss:raise ValueError("No eligible canonical structures")
    print("Frozen encoder extraction",len(ss),"structures",flush=True)
    z=frozen_embeddings(tok,meta,ss,device)
    emb=defaultdict(set)
    for s,x in zip(ss,z):emb[hashlib.sha256(np.ascontiguousarray(x).tobytes()).hexdigest()].add(items[s][0])
    emb_bad=set().union(*(g for g in emb.values() if len(g)>1))
    bad.update(emb_bad)
    for r in va:
        if r["component"] in emb_bad:r.update(usable=0,reason="frozen_embedding_component_hold")
    kept=[r for r in rows if r["component"] not in bad]
    target=[r for r in refs if r["eligibility"]!="hold" and r["component"] not in bad]
    counts=[]
    for split in sh.SPLITS+("semiconductor",):
        for ep in EPS:
            rs=([r for r in target if r["endpoint"]==ep and r["metric_representative"]==1] if split=="semiconductor" else
                [r for r in kept if r["split"]==split and r["endpoint"]==ep])
            labs=[r.get("reference_label",r.get("label")) for r in rs]
            counts.append({"split":split,"endpoint":ep,"P":labs.count(P),"N":labs.count(N),"U":labs.count("U")})
    fails=[r for r in counts if (r["split"]=="fit" and min(r["P"],r["N"],r["U"])<10) or
           (r["split"]=="validation" and min(r["P"],r["N"])<1)]
    out.mkdir(parents=True,exist_ok=True)
    write_csv(out/"views.csv",VIEWS,va)
    write_csv(out/"common_cohort.csv",sh.COHORT,kept)
    write_csv(out/"common_panel.csv",sh.REF,target)
    write_csv(out/"cohort_counts.csv",["split","endpoint","P","N","U"],counts)
    write_csv(out/"excluded_components.csv",["component","reason"],
              [{"component":g,"reason":"frozen_embedding_collision" if g in emb_bad else "canonical_token_hold"} for g in sorted(bad)])
    keep_idx=[i for i,s in enumerate(ss) if items[s][0] not in bad]
    np.savez_compressed(out/"frozen.npz",SMILES=np.asarray([ss[i] for i in keep_idx],dtype=str),X=z[keep_idx])
    files=("views.csv","common_cohort.csv","common_panel.csv","cohort_counts.csv","excluded_components.csv","frozen.npz")
    atomic_json(out/"audit_manifest.json",{"inputs":inputs,"hashes":{f:sha(out/f) for f in files},
       "config":CONFIG,"encoder":meta,"versions":versions(),"params":params,"settings":m["settings"],
       "before_rows":len(rows),"after_rows":len(kept),"before_panel_rows":sum(r["eligibility"]!="hold" for r in refs),
       "after_panel_rows":len(target),"excluded_components":len(bad),"blocked":fails,"created_utc":now(),
       "device":device,"warning":"Common cohort may shrink; re-fit both SVM baselines; no label-driven filtering."})
    for r in counts:print(r)
    print("Audit complete; excluded components",len(bad),"usable views",sum(r["usable"] for r in va))
    if fails:print("TRAIN BLOCKED",fails)

def load(out):
    m=jread(out/"audit_manifest.json")
    if m["config"]!=CONFIG or m["versions"]!=versions():raise ValueError("Configuration/software changed")
    for path,h in m["inputs"].items():
        if sha(ROOT/path)!=h:raise ValueError("Locked source changed: "+path)
    for f,h in m["hashes"].items():
        if sha(out/f)!=h:raise ValueError("Audit output changed: "+f)
    if m["blocked"]:raise ValueError("TRAIN BLOCKED by audit")
    rows=read_csv(out/"common_cohort.csv");refs=read_csv(out/"common_panel.csv")
    for r in rows:r.update(learning_label=r["label"],label_candidate=r["label"])
    for r in refs:r["metric_representative"]=int(r["metric_representative"])
    items=items_for(rows,refs)
    views=defaultdict(list);tokens=defaultdict(set)
    tok,meta=encoder_info()
    if meta!=m["encoder"]:raise ValueError("Encoder changed")
    for r in read_csv(out/"views.csv"):
        if r["usable"]!="1":continue
        if r["SMILES"] not in items or items[r["SMILES"]]!=(r["component"],r["split"]):
            raise ValueError("View outside frozen cohort")
        ids,_=encode(tok,r["view"],meta["limit"])
        if digest(ids)!=r["token_sha256"]:raise ValueError("Token hash changed")
        tokens[r["token_sha256"]].add(r["component"])
        if r["is_canonical"]=="1":views[r["SMILES"]].insert(0,r["view"])
        else:views[r["SMILES"]].append(r["view"])
    if any(len(g)>1 for g in tokens.values()) or set(views)!=set(items) or any(v[0]!=s for s,v in views.items()):
        raise ValueError("Token collision or missing canonical view")
    from screening_model import fp_for
    fp={s:fp_for(s) for s in items}
    with np.load(out/"frozen.npz",allow_pickle=False) as data:
        x=dict(zip(data["SMILES"].tolist(),data["X"]))
    if set(x)!=set(items):raise ValueError("Frozen feature coverage mismatch")
    return m,rows,refs,fp,x,views,tok

def weights(rows,regime):
    cnt=Counter(r["label"] for r in rows)
    mass={P:.5,N:.5} if regime=="PN" else {P:.5,N:.375,"U":.125}
    if set(cnt)!=set(mass):raise ValueError("Missing training class")
    w=np.asarray([len(rows)*mass[r["label"]]/cnt[r["label"]] for r in rows],dtype=np.float32)
    if not np.isclose(w.sum(),len(rows)):raise ValueError("Invalid weight mass")
    return w

def neural_scores(model,rows,views,tok,meta,device,tta):
    if not rows:return np.array([]),np.array([]),np.array([],dtype=int)
    texts=[];counts=[]
    for r in rows:
        v=views[r["SMILES"]] if tta else [r["SMILES"]]
        texts.extend(v);counts.append(len(v))
    output=[]
    model.eval()
    with torch.inference_mode():
        for _,enc in batches(tok,texts,device,meta["limit"]):
            output.extend(torch.sigmoid(model(**enc)).float().cpu().tolist())
    blocks=np.split(np.asarray(output),np.cumsum(counts)[:-1])
    s=np.asarray([b.mean() for b in blocks]);sd=np.asarray([b.std() for b in blocks])
    if not np.isfinite(s).all():raise ValueError("Nonfinite neural scores")
    return s,sd,np.asarray(counts)

def fit_neural(method,regime,tr,vv,views,tok,meta,seed,device):
    seed_all(seed)
    model=Net(meta).to(device)
    use=[r for r in tr if regime=="PNU25" or r["label"] in (P,N)]
    w=weights(use,regime);y=np.asarray([int(r["label"]==P) for r in use],dtype=np.float32)
    vy=np.asarray([int(r["label"]==P) for r in vv])
    opt=torch.optim.AdamW(model.parameters(),lr=CONFIG["lr"],weight_decay=CONFIG["weight_decay"])
    batches_per=math.ceil(len(use)/CONFIG["batch"])
    steps=math.ceil(batches_per/CONFIG["accum"])*CONFIG["epochs"]
    warm=max(1,int(steps*CONFIG["warmup_fraction"]))
    scheduler=torch.optim.lr_scheduler.LambdaLR(opt,lambda t:min(1.,(t+1)/warm)*max(0.,(steps-t)/max(1,steps-warm)) if t>=warm else (t+1)/warm)
    rng=np.random.default_rng(seed)
    offsets=[int(rng.integers(len(views[r["SMILES"]]))) for r in use]
    best=None;state=None;best_epoch=0;history=[]
    for epoch in range(1,CONFIG["epochs"]+1):
        model.train();opt.zero_grad(set_to_none=True)
        order=rng.permutation(len(use));total=0.
        for pos in range(0,len(order),CONFIG["batch"]*CONFIG["accum"]):
            chunk=order[pos:pos+CONFIG["batch"]*CONFIG["accum"]]
            for j in range(0,len(chunk),CONFIG["batch"]):
                ix=chunk[j:j+CONFIG["batch"]]
                texts=[]
                for i in ix:
                    v=views[use[i]["SMILES"]]
                    texts.append(v[(offsets[i]+epoch-1)%len(v)] if method=="ft_random" else v[0])
                enc=next(batches(tok,texts,device,meta["limit"]))[1]
                logits=model(**enc)
                target=torch.as_tensor(y[ix],device=device);ww=torch.as_tensor(w[ix],device=device)
                loss=(nn.functional.binary_cross_entropy_with_logits(logits,target,reduction="none")*ww).sum()
                if not torch.isfinite(loss):raise ValueError("Nonfinite training loss")
                total+=float(loss.detach());(loss/len(chunk)).backward()
            nn.utils.clip_grad_norm_(model.parameters(),CONFIG["gradient_clip"],error_if_nonfinite=True)
            opt.step();scheduler.step();opt.zero_grad(set_to_none=True)
        s,_,_=neural_scores(model,vv,views,tok,meta,device,False)
        key=(float(roc_auc_score(vy,s)),float(average_precision_score(vy,s)))
        improved=best is None or key>best
        if improved:
            best=key;best_epoch=epoch
            state={k:v.detach().cpu().clone() for k,v in model.state_dict().items()}
        history.append({"epoch":epoch,"weighted_loss":total/len(use),"validation_AUC":key[0],"validation_AP":key[1],"best":int(improved)})
        print(method,regime,seed,epoch,"val AUC",round(key[0],4),"best epoch",best_epoch,flush=True)
        if epoch-best_epoch>=CONFIG["patience"]:break
    model.load_state_dict(state)
    return model,state,history,best_epoch

def score(method,model,rows,anchors,fp,x,views,tok,meta,device):
    sim=ad(rows,anchors,fp) if rows else np.array([])
    if method in ("morgan_svm","chemberta_svm"):
        s=score_bundle(model,rows,fp,x) if rows else np.array([])
        sd=np.zeros(len(rows));n=np.ones(len(rows),dtype=int)
    else:s,sd,n=neural_scores(model,rows,views,tok,meta,device,method.endswith("_tta"))
    if not np.isfinite(s).all() or not np.isfinite(sim).all():raise ValueError("Invalid prediction")
    return s,sim,sd,n

def evaluate_rows(method,regime,seed,ep,stage,tr,rows,model,fp,x,views,tok,m,device,bags,t=None):
    anchors=[r for r in tr if r["label"] in (P,N)]
    s,sim,sd,n=score(method,model,rows,anchors,fp,x,views,tok,m["encoder"],device)
    if t is None:
        y=np.array([int(r["label"]==P) for r in rows])
        t=thresholds(y,s,sim,m["settings"]["min_ad"],m["settings"]["target_precision"],m["settings"]["min_decisions"],False)
    if t["n"] is not None:raise ValueError("N decision prohibited")
    mm,pp=sh.measure(regime,seed,ep,stage,tr,rows,s,sim,t,m["settings"],bags)
    mm["method"]=method
    for r,d,k in zip(pp,sd,n):r.update(method=method,view_score_sd=float(d),views_used=int(k))
    return mm,pp,t

def summary(metrics):
    result=[]
    for method in METHODS:
        part=[r for r in metrics if r["method"]==method]
        if not part:raise ValueError("Missing method "+method)
        result.extend({"method":method,**r} for r in sh.summarize(part))
    return result

def choices(method):
    return (method,method+"_tta") if method.startswith("ft_") else (method,)

def job_key(method,regime,seed,ep):return f"{method}__{regime}__{seed}__{ep}"

def jobs():
    return [(method,regime,seed,ep) for method in TRAIN_METHODS for regime in REGIMES for seed in SEEDS for ep in EPS]

def save_model(path,state,neural):
    tmp=path.with_suffix(path.suffix+".tmp")
    if neural:torch.save(state,tmp)
    else:joblib.dump(state,tmp,compress=3)
    tmp.replace(path)

def read_job(out,key):
    folder=out/"jobs"/key
    r=jread(folder/"done.json")
    if r["audit_sha256"]!=sha(out/"audit_manifest.json"):raise ValueError("Job audit mismatch")
    for f,h in r["hashes"].items():
        if sha(folder/f)!=h:raise ValueError("Job file changed")
    return r,folder

def train(out,device,threads):
    m,rows,refs,fp,x,views,tok=load(out)
    if m["device"]!=device:raise ValueError("Use the audit device for training")
    if (out/"training_manifest.json").exists():raise ValueError("Training already complete")
    (out/"jobs").mkdir(exist_ok=True)
    records=[];metrics=[];preds=[];history=[]
    for method,regime,seed,ep in jobs():
        key=job_key(method,regime,seed,ep);folder=out/"jobs"/key
        folder.mkdir(exist_ok=True)
        tr=sh.split_rows(rows,ep,"fit");vv=sh.split_rows(rows,ep,"validation")
        if not (folder/"done.json").exists():
            print("TRAIN",key,flush=True)
            if method.startswith("ft_"):
                model,state,h,best_epoch=fit_neural(method,regime,tr,vv,views,tok,m["encoder"],seed,device)
                filename="model.pt";bags=1
            else:
                mode,weak=sh.REGIMES[regime]
                model=fit_bundle(method,mode,weak,tr,fp,x,m["params"][method],seed,threads)
                state=model;filename="model.joblib";bags=model["bags"];h=[];best_epoch=None
            save_model(folder/filename,state,method.startswith("ft_"))
            job_metrics=[];job_preds=[];ts={}
            for name in choices(method):
                mm,pp,t=evaluate_rows(name,regime,seed,ep,"validation",tr,vv,model,fp,x,views,tok,m,device,bags)
                job_metrics.append(mm);job_preds.extend(pp);ts[name]=t
            hh=[{"method":method,"regime":regime,"seed":seed,"endpoint":ep,**r} for r in h]
            atomic_json(folder/"results.json",{"metrics":job_metrics,"preds":job_preds,"history":hh})
            atomic_json(folder/"done.json",{"method":method,"regime":regime,"seed":seed,"endpoint":ep,
              "file":filename,"bags":bags,"best_epoch":best_epoch,"thresholds":ts,"device":device,
              "audit_sha256":sha(out/"audit_manifest.json"),
              "hashes":{f:sha(folder/f) for f in (filename,"results.json")}})
            del model,state
            if device=="cuda":torch.cuda.empty_cache()
        rec,folder=read_job(out,key)
        if (rec["method"],rec["regime"],rec["seed"],rec["endpoint"])!=(method,regime,seed,ep) or rec["device"]!=device:
            raise ValueError("Job identity/device mismatch")
        jr=jread(folder/"results.json")
        metrics.extend(jr["metrics"]);preds.extend(jr["preds"]);history.extend(jr["history"])
        records.append({"key":key,"done_sha256":sha(folder/"done.json")})
        print("Completed",len(records),"/",len(jobs()),key,flush=True)
    overall=summary(metrics)
    ranked=[r for r in overall if r["macro_ROC_AUC"]!="" and r["macro_AP"]!=""]
    if len(ranked)!=len(METHODS)*len(REGIMES):raise ValueError("Incomplete validation comparison")
    ranked.sort(key=lambda r:(-r["macro_ROC_AUC"],-r["macro_AP"],r["method"],r["regime"]))
    for i,r in enumerate(ranked,1):r["rank"]=i
    write_csv(out/"validation_metrics.csv",METRICS,metrics)
    write_csv(out/"validation_predictions.csv",PRED,preds)
    write_csv(out/"validation_ranking.csv",["rank"]+SUMMARY,ranked)
    write_csv(out/"training_history.csv",HISTORY,history)
    atomic_json(out/"selection.json",{"validation":ranked[0],"criterion":"equal endpoint/seed macro ROC-AUC, then AP",
       "warning":"Exploratory selection; no semiconductor tuning."})
    files=("validation_metrics.csv","validation_predictions.csv","validation_ranking.csv","training_history.csv","selection.json")
    atomic_json(out/"training_manifest.json",{"audit_sha256":sha(out/"audit_manifest.json"),"jobs":records,
         "hashes":{f:sha(out/f) for f in files},"device":device,"created_utc":now()})
    print("Training complete. Selected on general validation only:",ranked[0]["method"],ranked[0]["regime"])

def evaluate(out,device):
    m,rows,refs,fp,x,views,tok=load(out)
    tm=jread(out/"training_manifest.json")
    if tm["audit_sha256"]!=sha(out/"audit_manifest.json") or tm["device"]!=device:raise ValueError("Training linkage/device mismatch")
    for f,h in tm["hashes"].items():
        if sha(out/f)!=h:raise ValueError("Training output changed")
    if (out/"evaluation_manifest.json").exists():raise ValueError("Evaluation already complete")
    expected={job_key(*j) for j in jobs()}
    if len(tm["jobs"])!=len(expected) or {r["key"] for r in tm["jobs"]}!=expected:raise ValueError("Incomplete jobs")
    selected=jread(out/"selection.json")["validation"]
    metrics=[];preds=[]
    for rr in tm["jobs"]:
        rec,folder=read_job(out,rr["key"])
        if sha(folder/"done.json")!=rr["done_sha256"]:raise ValueError("Job manifest changed")
        method,regime,seed,ep=(rec[k] for k in ("method","regime","seed","endpoint"))
        path=folder/rec["file"]
        if method.startswith("ft_"):
            model=Net(m["encoder"])
            model.load_state_dict(torch.load(path,map_location="cpu",weights_only=True))
            model.to(device).eval()
        else:model=joblib.load(path) # trusted local generated artifacts only
        tr=sh.split_rows(rows,ep,"fit")
        for stage,rs in (("general_evaluation",sh.split_rows(rows,ep,"general_evaluation")),
                         ("semiconductor",[r for r in refs if r["endpoint"]==ep])):
            for name in choices(method):
                mm,pp,_=evaluate_rows(name,regime,seed,ep,stage,tr,rs,model,fp,x,views,tok,m,device,
                                     rec["bags"],rec["thresholds"][name])
                metrics.append(mm);preds.extend(pp)
        del model
        if device=="cuda":torch.cuda.empty_cache()
        print("EVALUATED",rr["key"],flush=True)
    overall=summary(metrics)
    order={(r["method"],r["regime"]):int(r["rank"]) for r in read_csv(out/"validation_ranking.csv")}
    for r in overall:r["rank"]=order[r["method"],r["regime"]]
    write_csv(out/"evaluation_metrics.csv",METRICS,metrics)
    write_csv(out/"evaluation_predictions.csv",PRED,preds)
    write_csv(out/"evaluation_overall.csv",["rank"]+SUMMARY,sorted(overall,key=lambda r:(r["stage"],r["rank"])))
    sel=[r for r in preds if r["method"]==selected["method"] and r["regime"]==selected["regime"]]
    tri=sh.triage(sel,refs,m["settings"])
    fields=["method","regime","CAS","endpoint","chemical","process","reference_status","structure_eligibility",
       "mean_score","score_sd","nearest_train_similarity","P_votes","action","within_endpoint_priority","domestic_status","domestic_label"]
    write_csv(out/"selected_semiconductor_triage.csv",fields,[{"method":selected["method"],**r} for r in tri])
    files=("evaluation_metrics.csv","evaluation_predictions.csv","evaluation_overall.csv","selected_semiconductor_triage.csv")
    atomic_json(out/"evaluation_manifest.json",{"training_sha256":sha(out/"training_manifest.json"),"selection":selected,
       "hashes":{f:sha(out/f) for f in files},"created_utc":now(),
       "warning":"Historical semiconductor holdout; no model reselection; candidate labels only."})
    print("Evaluation complete; no independent external claim.")

def smoke():
    for s in ("CCO","CC(=O)O","C[C@H](O)Cl","c1ccccc1"):
        v=variants(s,10)
        assert v[0]==s and len(set(v))==len(v)<=10
        assert all(Chem.MolToSmiles(Chem.MolFromSmiles(z),isomericSmiles=True)==s for z in v)
    for regime in REGIMES:
        rows=[{"label":P}]*4+[{"label":N}]*3+([{"label":"U"}]*11 if regime=="PNU25" else [])
        w=weights(rows,regime)
        assert np.isclose(w[:4].sum()/w.sum(),.5)
        if regime=="PNU25":assert np.isclose(w[-11:].sum()/w.sum(),.125)
    # A fake tokenizer creates an exact collision between distinct canonical molecules.
    class Fake:
        unk_token_id=99
        def __call__(self,s,**kw):return {"input_ids":[0,7,2],"special_tokens_mask":[1,0,1]}
    a,b=token_audit({"CCO":("g1","fit"),"CCN":("g2","semiconductor")},Fake(),256)
    assert b=={"g1","g2"} and not any(r["usable"] for r in a)
    assert len(jobs())==96 and sum(j[0].startswith("ft_") for j in jobs())==48
    print("Smoke OK: identity preservation, canonical collision block, molecule-level weights, 96 jobs (48 neural).")
    print("No pretrained checkpoint downloaded or GPU training performed by smoke.")

def probe(device):
    tok,meta=encoder_info();seed_all(42)
    net=Net(meta).to(device).train()
    _,enc=next(batches(tok,["CCO","CC(=O)O","CCN","c1ccccc1"],device,meta["limit"]))
    y=torch.tensor([1.,0.,1.,0.],device=device)
    opt=torch.optim.AdamW(net.parameters(),lr=CONFIG["lr"],weight_decay=CONFIG["weight_decay"])
    before=net.head[-1].weight.detach().clone()
    loss=nn.functional.binary_cross_entropy_with_logits(net(**enc),y)
    loss.backward()
    if not any(p.grad is not None and torch.isfinite(p.grad).all() and p.grad.abs().sum()>0 for p in net.encoder.parameters()):
        raise ValueError("No finite encoder gradient")
    nn.utils.clip_grad_norm_(net.parameters(),CONFIG["gradient_clip"],error_if_nonfinite=True)
    opt.step()
    if torch.equal(before,net.head[-1].weight):raise ValueError("Classifier not updated")
    print("Pretrained encoder forward/backward probe OK",device,meta,"loss",float(loss.detach()))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("command",choices=["smoke","probe","audit","train","evaluate"])
    p.add_argument("--run",default="semiconductor_harada_v16")
    p.add_argument("--previous-run",default="semiconductor_holdout_v15")
    p.add_argument("--device",choices=["cpu","cuda"],default="cuda")
    p.add_argument("--threads",type=int,default=2)
    a=p.parse_args()
    if a.command=="smoke":smoke();return
    if not re.fullmatch(r"semiconductor_harada_v16(?:_[A-Za-z0-9_-]+)?",a.run):p.error("Use v16-specific run name")
    if not re.fullmatch(r"semiconductor_holdout_v15(?:_[A-Za-z0-9_-]+)?",a.previous_run):p.error("Use v15 run")
    if a.threads<1:p.error("Positive threads required")
    if a.device=="cuda" and not torch.cuda.is_available():p.error("CUDA unavailable; use existing working GPU environment")
    torch.set_num_threads(a.threads)
    if a.command=="probe":probe(a.device);return
    base=ROOT/"outputs/kosha_msds";out=base/a.run
    if a.command=="audit":audit(base,base/a.previous_run,out,a.device)
    elif a.command=="train":train(out,a.device,a.threads)
    else:evaluate(out,a.device)

if __name__=="__main__":main()
