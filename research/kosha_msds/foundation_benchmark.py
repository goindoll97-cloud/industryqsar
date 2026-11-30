"""v1.1 frozen molecular encoders; validation-only overall selection.
Local inference only. No GHS label or SMILES is sent to an inference API.
"""
import argparse
import hashlib
import json
import re
from collections import defaultdict
from pathlib import Path

import joblib
import numpy as np
import torch
from torch import nn
from torch.utils.data import DataLoader, TensorDataset
from sklearn.ensemble import RandomForestClassifier
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.svm import SVC

from collect import ROOT, write_csv, now
from expand500 import read_csv, sha
from ghs_gap import atomic_json
from qsar_dataset import EPS
from screening_model import P,N,metric
from graph_benchmark import freeze,seed_all,ad
from overall_benchmark import (cohorts,snapshots,task_matrix,masked_loss,record,ranking,
    SOURCES,FIELDS,PRED,RANK_FIELDS)

ENCODERS={
    "molformer":("ibm-research/MoLFormer-XL-both-10pct","compat-v4","pooler_output"),
    "chemberta":("DeepChem/ChemBERTa-77M-MLM","d62f784b9a0a3aab09c788a7fb95a8e1ce89116f","masked_mean_no_special")
}
HEADS=("rf","svm","mlp","mt_mlp")
BASE_FILES=("training_manifest.json","selection.json","overall_validation_ranking.csv",
            "cohort_audit.csv","validation_metrics.csv","validation_predictions.csv",
            "development_metrics.csv","development_predictions.csv","development_manifest.json")

def version_info():
    from importlib.metadata import version,PackageNotFoundError
    result={}
    for pkg in ("torch","transformers","huggingface-hub","safetensors","tokenizers",
                "numpy","rdkit","scikit-learn","joblib"):
        try:result[pkg]=version(pkg)
        except PackageNotFoundError:result[pkg]="not installed"
    return result

def cohort_keys(sets):
    return {(s,e,split,r["CAS"],r["SMILES"],r["component"],
             r.get("learning_label",""),r["label_candidate"])
            for (s,e),(tr,vv,ev) in sets.items()
            for split,rr in (("fit",tr),("validation",vv),("evaluation",ev)) for r in rr}

def context(src,prev,baseline):
    fit,val,test,fps,old=freeze(src,prev)
    sets=cohorts(fit,val,test)
    bm=json.loads((baseline/"training_manifest.json").read_text(encoding="utf-8"))
    if bm["inputs"]!=snapshots(src,prev):raise ValueError("v1.0 input snapshot mismatch")
    if bm["decision_settings"]!=old["settings"]:raise ValueError("Decision settings mismatch")
    if bm["selection_sha256"]!=sha(baseline/"selection.json") or bm["ranking_sha256"]!=sha(baseline/"overall_validation_ranking.csv"):
        raise ValueError("v1.0 selection integrity mismatch")
    rows=read_csv(baseline/"cohort_audit.csv")
    got={(r["cohort"],r["endpoint"],r["split"],r["CAS"],r["SMILES"],r["component"],
          r["learning_label"],r["label_candidate"]) for r in rows}
    if got!=cohort_keys(sets) or len(got)!=len(rows):raise ValueError("v1.0 cohort mismatch")
    if bm["settings"]["seeds"]!="42,43,44":raise ValueError("Use full v1.0 three-seed baseline")
    dm=json.loads((baseline/"development_manifest.json").read_text(encoding="utf-8"))
    if dm["training_manifest_sha256"]!=sha(baseline/"training_manifest.json"):raise ValueError("v1.0 development manifest mismatch")
    return sets,fps,old["settings"],bm

def expected_smiles(sets):
    return sorted({r["SMILES"] for tr,vv,ev in sets.values() for r in tr+vv+ev})

def masked_mean(hidden,attention,special):
    mask=(attention.bool() & ~special.bool()).unsqueeze(-1)
    if not mask.any(dim=1).all():raise ValueError("No molecular tokens")
    return (hidden*mask).sum(1)/mask.sum(1)

def resolve_encoder(name,a):
    from huggingface_hub import HfApi
    from transformers import AutoModel,AutoModelForMaskedLM,AutoTokenizer
    from packaging.version import Version
    import transformers
    repo,ref,pooling=ENCODERS[name]
    if not Version("4.48")<=Version(transformers.__version__)<Version("5"):
        raise ValueError("Use transformers v4.48+ (<5) and official compat-v4 revision")
    if name=="molformer" and not a.allow_remote_code:
        raise ValueError("MoLFormer requires explicit --allow-remote-code after reviewing IBM model code")
    revision=HfApi().model_info(repo,revision=ref).sha
    if not revision or not re.fullmatch(r"[0-9a-f]{40}",revision):raise ValueError("Cannot resolve immutable HF revision")
    kwargs={"revision":revision,"trust_remote_code":name=="molformer"}
    tok=AutoTokenizer.from_pretrained(repo,**kwargs)
    if name=="molformer":
        model=AutoModel.from_pretrained(repo,deterministic_eval=True,use_safetensors=True,**kwargs)
    else:
        # Use the pretrained RoBERTa backbone, not a newly initialized pooler.
        model=AutoModelForMaskedLM.from_pretrained(repo,use_safetensors=True,**kwargs).roberta
    model.eval().requires_grad_(False).to(a.device)
    return tok,model,{"repo":repo,"requested_revision":ref,"resolved_revision":revision,"pooling":pooling}

def embed(name,smiles,a):
    tok,model,meta=resolve_encoder(name,a)
    vectors=[];audit=[]
    # Conservative shared cap. Never truncate or remove difficult molecules.
    limit=min(a.max_tokens,int(getattr(model.config,"max_position_embeddings",a.max_tokens) or a.max_tokens))
    for start in range(0,len(smiles),a.embed_batch):
        batch=smiles[start:start+a.embed_batch]
        encoded=tok(batch,padding=True,truncation=False,return_tensors="pt",return_token_type_ids=False,
                    return_special_tokens_mask=name=="chemberta")
        special=encoded.pop("special_tokens_mask",None)
        attention=encoded["attention_mask"];ids=encoded["input_ids"]
        if int(attention.sum(1).max())>limit:
            i=int(attention.sum(1).argmax());raise ValueError(f"Token limit {limit} exceeded for SMILES {batch[i]}; no truncation permitted")
        for s,t,m in zip(batch,ids,attention):
            actual=t[m.bool()].tolist()
            unknown=actual.count(tok.unk_token_id) if tok.unk_token_id is not None else 0
            audit.append({"SMILES":s,"tokens":len(actual),"unknown_tokens":unknown,
                "token_sha256":hashlib.sha256(json.dumps(actual,separators=(",",":")).encode()).hexdigest()})
        inputs={k:v.to(a.device) for k,v in encoded.items()}
        with torch.inference_mode():
            out=model(**inputs)
            z=out.pooler_output if name=="molformer" else masked_mean(out.last_hidden_state,inputs["attention_mask"],special.to(a.device))
        arr=z.detach().float().cpu().numpy()
        if arr.ndim!=2 or arr.shape[0]!=len(batch) or not np.isfinite(arr).all():raise ValueError("Invalid embedding output")
        vectors.append(arr)
        if start==0 or (start//a.embed_batch+1)%20==0:print(name,start+len(batch),"/",len(smiles),flush=True)
    return np.concatenate(vectors),audit,meta

def extract(a,sets,cache):
    cache.mkdir(parents=True,exist_ok=True)
    smiles=expected_smiles(sets)
    for name in a.encoders.split(","):
        folder=cache/name;folder.mkdir(exist_ok=True)
        if (folder/"embedding_manifest.json").exists():
            load_cache(name,sets,cache);print("Verified existing cache",name);continue
        if any(folder.iterdir()):raise ValueError("Incomplete cache; move it aside before retrying: "+str(folder))
        seed_all(42);z,audit,meta=embed(name,smiles,a)
        np.savez_compressed(folder/"embeddings.npz",SMILES=np.array(smiles),X=z)
        write_csv(folder/"token_audit.csv",["SMILES","tokens","unknown_tokens","token_sha256"],audit)
        atomic_json(folder/"embedding_manifest.json",{**meta,"n":len(smiles),"dimensions":int(z.shape[1]),
             "max_tokens":a.max_tokens,"device":a.device,"versions":version_info(),
             "unknown_smiles":sum(r["unknown_tokens"]>0 for r in audit),
             "npz_sha256":sha(folder/"embeddings.npz"),"audit_sha256":sha(folder/"token_audit.csv"),
             "created_utc":now(),"warning":"Fixed encoder; unknown tokens and token collisions are audited, not silently excluded."})
        print("Cache complete",name,z.shape,flush=True)
        if torch.cuda.is_available():torch.cuda.empty_cache()

def load_cache(name,sets,cache):
    folder=cache/name
    m=json.loads((folder/"embedding_manifest.json").read_text(encoding="utf-8"))
    if m["repo"]!=ENCODERS[name][0] or m["requested_revision"]!=ENCODERS[name][1] or m["pooling"]!=ENCODERS[name][2]:
        raise ValueError("Unexpected encoder specification")
    if sha(folder/"embeddings.npz")!=m["npz_sha256"] or sha(folder/"token_audit.csv")!=m["audit_sha256"]:
        raise ValueError("Embedding cache integrity mismatch")
    with np.load(folder/"embeddings.npz",allow_pickle=False) as data:
        smiles=data["SMILES"].tolist();z=data["X"]
    if smiles!=expected_smiles(sets) or z.shape!=(len(smiles),m["dimensions"]) or not np.isfinite(z).all():
        raise ValueError("Cache cohort/shape mismatch")
    audit={r["SMILES"]:r for r in read_csv(folder/"token_audit.csv")}
    if set(audit)!=set(smiles):raise ValueError("Token audit mismatch")
    return dict(zip(smiles,z)),audit,m

def collision_audit(name,sets,x,audit):
    # Equal token sequences / exact embedding bytes across frozen partitions.
    # Existing Morgan split does not guarantee that these new representations are distinct.
    parts=defaultdict(set)
    for tr,vv,ev in sets.values():
        for split,rs in (("fit",tr),("validation",vv),("evaluation",ev)):
            for r in rs:parts[r["SMILES"]].add(split)
    groups=defaultdict(list)
    for s in x:
        groups["token",audit[s]["token_sha256"]].append(s)
        groups["embedding",hashlib.sha256(np.ascontiguousarray(x[s]).tobytes()).hexdigest()].append(s)
    out=[]
    for (kind,key),ss in groups.items():
        splits=set().union(*(parts[s] for s in ss))
        if len(splits)>1:
            for s in ss:out.append({"encoder":name,"kind":kind,"hash":key,"SMILES":s,"split":"|".join(sorted(parts[s])),
                                      "unknown_tokens":audit[s]["unknown_tokens"]})
    return out

def arr(rows,x):
    return np.stack([x[r["SMILES"]] for r in rows]).astype(np.float32)

def train_head(head,tasks,task_rows,x,a,seed):
    seed_all(seed)
    if head in ("rf","svm"):
        rs=task_rows[tasks[0]];y=[int(r["learning_label"]==P) for r in rs]
        model=(RandomForestClassifier(n_estimators=300,min_samples_leaf=2,class_weight="balanced",n_jobs=a.threads,random_state=seed)
               if head=="rf" else make_pipeline(StandardScaler(),SVC(C=1,kernel="rbf",gamma="scale",class_weight="balanced")))
        model.fit(arr(rs,x),y);return model, None, []
    ss,y,mask,w=task_matrix(task_rows,tasks)
    values=np.stack([x[s] for s in ss]).astype(np.float32)
    scaler=StandardScaler().fit(values)  # fit molecules only, union for multi-task
    xx=scaler.transform(values).astype(np.float32)
    model=make_mlp(xx.shape[1],a.hidden,len(tasks)).to(a.device)
    gen=torch.Generator().manual_seed(seed)
    ds=TensorDataset(*[torch.from_numpy(v) for v in (xx,y,mask,w)])
    dl=DataLoader(ds,batch_size=a.batch_size,shuffle=True,generator=gen)
    opt=torch.optim.AdamW(model.parameters(),lr=.001,weight_decay=1e-4)
    losses=[]
    for epoch in range(a.epochs):
        model.train();total=0.
        for b in dl:
            xx,yy,mm,ww=[v.to(a.device) for v in b]
            opt.zero_grad();loss=masked_loss(model(xx),yy,mm,ww)
            if not torch.isfinite(loss):raise ValueError("Nonfinite loss")
            loss.backward();opt.step();total+=float(loss.detach())*len(xx)
        losses.append(total/len(ss))
    return model,scaler,losses

def make_mlp(dim,hidden,tasks):
    return nn.Sequential(nn.Linear(dim,hidden),nn.ReLU(),nn.Dropout(.2),
                         nn.Linear(hidden,hidden),nn.ReLU(),nn.Dropout(.2),nn.Linear(hidden,tasks))

def predict(head,model,scaler,rs,x,a):
    xx=arr(rs,x)
    if head=="rf":return model.predict_proba(xx)[:,1:2]
    if head=="svm":return model.decision_function(xx).reshape(-1,1)
    # scaler is either sklearn scaler or explicit fit-only mean/scale from checkpoint.
    xx=scaler.transform(xx).astype(np.float32) if hasattr(scaler,"transform") else ((xx-scaler[0])/scaler[1]).astype(np.float32)
    model.eval()
    with torch.inference_mode():
        return np.concatenate([torch.sigmoid(model(torch.from_numpy(xx[i:i+a.batch_size]).to(a.device))).cpu().numpy()
                               for i in range(0,len(xx),a.batch_size)])

def baseline_metrics(baseline,sets,stage,bm):
    prefix="validation" if stage=="validation" else "development"
    ms=read_csv(baseline/(prefix+"_metrics.csv"));pp=read_csv(baseline/(prefix+"_predictions.csv"))
    grouped=defaultdict(list)
    for r in pp:grouped[r["source"],r["algorithm"],int(r["seed"]),r["endpoint"]].append(r)
    expected={(s,m,seed,e) for s in SOURCES for m in bm["settings"]["algorithms"].split(",")
              for seed in (42,43,44) for e in EPS}
    if set(grouped)!=expected or len(ms)!=len(expected):raise ValueError("Incomplete v1.0 metrics/predictions")
    out=[];seen=set()
    for r in ms:
        s,m,seed,e=key=(r["source"],r["algorithm"],int(r["seed"]),r["endpoint"])
        if key in seen or key not in expected or r["stage"]!=stage:raise ValueError("v1.0 metric key/stage mismatch")
        seen.add(key)
        rs=sets[s,e][1 if stage=="validation" else 2];refkey="learning_label" if stage=="validation" else "label_candidate"
        reference={(v["CAS"],v["SMILES"],v["component"]):v[refkey] for v in rs}
        prs=grouped[key]
        if len(prs)!=len(rs) or {(v["CAS"],v["SMILES"],v["component"]):v["reference_label"] for v in prs}!=reference:
            raise ValueError("Baseline reference mismatch")
        y=np.array([int(v["reference_label"]==P) for v in prs]);z=np.array([float(v["score"]) for v in prs])
        if not np.isfinite(z).all():raise ValueError("Baseline nonfinite prediction")
        rec=metric(y,z,[v["decision"] for v in prs])
        for k in ("ROC_AUC","AP","precision_top_10pct","P_recall_all","coverage"):
            if rec[k]=="" or not np.isclose(float(r[k]),rec[k],rtol=1e-8,atol=1e-10):
                raise ValueError("Baseline metric mismatch "+str(key)+" "+k)
        out.append({**r,**rec,"seed":seed})
    return out

def baseline_hashes(baseline):
    return {f:sha(baseline/f) for f in BASE_FILES}

def train(a,sets,fps,settings,bm,baseline,cache,out,inputs):
    if any(out.iterdir()):raise ValueError("Run directory not empty; choose another --run")
    if (a.epochs,a.hidden,a.batch_size)!=(bm["settings"]["epochs"],bm["settings"]["hidden"],bm["settings"]["batch_size"]):
        raise ValueError("Match v1.0 epoch/hidden/batch settings for this comparison")
    old=baseline_metrics(baseline,sets,"validation",bm)
    metrics=[];preds=[];records=[];losses=[];collisions=[];quality=[];cache_hashes={};cache_meta={}
    modeldir=out/"models";modeldir.mkdir()
    for encoder in a.encoders.split(","):
        x,audit,meta=load_cache(encoder,sets,cache)
        cache_hashes[encoder]=sha(cache/encoder/"embedding_manifest.json");cache_meta[encoder]=meta
        cc=collision_audit(encoder,sets,x,audit);collisions.extend(cc)
        for j,split in enumerate(("fit","validation","evaluation")):
            ss={r["SMILES"] for parts in sets.values() for r in parts[j]}
            quality.append({"encoder":encoder,"split":split,"structures":len(ss),
                 "unknown_token_structures":sum(int(audit[s]["unknown_tokens"])>0 for s in ss),
                 "token_collision_structures":len({r["SMILES"] for r in cc if r["kind"]=="token" and r["SMILES"] in ss}),
                 "embedding_collision_structures":len({r["SMILES"] for r in cc if r["kind"]=="embedding" and r["SMILES"] in ss})})
        for source in SOURCES:
            task_rows={ep:sets[source,ep][0] for ep in EPS}
            for head in HEADS:
                method=encoder+"_"+head
                for seed in (42,43,44):
                    for tasks in ([list(EPS)] if head=="mt_mlp" else [[ep] for ep in EPS]):
                        ident=f"{source}__{method}__s{seed}__"+("all" if len(tasks)>1 else tasks[0])
                        print("Training",ident,flush=True)
                        model,scaler,loss=train_head(head,tasks,task_rows,x,a,seed)
                        path=modeldir/(ident+(".joblib" if head in ("rf","svm") else ".pt"))
                        if head in ("rf","svm"):joblib.dump(model,path,compress=3)
                        else:
                            torch.save({"state_dict":{k:v.detach().cpu() for k,v in model.state_dict().items()},
                                  "mean":torch.tensor(scaler.mean_,dtype=torch.float64),"scale":torch.tensor(scaler.scale_,dtype=torch.float64),
                                  "tasks":tasks,"dim":len(next(iter(x.values()))),"hidden":a.hidden},path)
                            losses.extend({"model":ident,"epoch":i+1,"loss":v} for i,v in enumerate(loss))
                        th={}
                        for j,ep in enumerate(tasks):
                            tr,vv,_=sets[source,ep]
                            s=predict(head,model,scaler,vv,x,a)[:,j]
                            m,pp,t=record("validation",source,method,seed,ep,tr,vv,s,ad(vv,tr,fps),settings)
                            metrics.append(m);preds.extend(pp);th[ep]=t
                        records.append({"encoder":encoder,"head":head,"source":source,"algorithm":method,"seed":seed,
                            "tasks":tasks,"file":path.relative_to(out).as_posix(),"sha256":sha(path),"thresholds":th})
                        write_csv(out/"validation_metrics.csv",FIELDS,metrics)
                        write_csv(out/"validation_predictions.csv",PRED,preds)
                        write_csv(out/"training_loss.csv",["model","epoch","loss"],losses)
    ranked,excluded=ranking(old+metrics,[42,43,44])
    if not ranked:raise ValueError("No complete candidate")
    write_csv(out/"overall_validation_ranking.csv",RANK_FIELDS,ranked)
    write_csv(out/"selection_exclusions.csv",["source","algorithm","reason"],excluded)
    write_csv(out/"representation_collisions.csv",["encoder","kind","hash","SMILES","split","unknown_tokens"],collisions)
    write_csv(out/"embedding_quality.csv",["encoder","split","structures","unknown_token_structures","token_collision_structures","embedding_collision_structures"],quality)
    winner=ranked[0]
    atomic_json(out/"selection.json",{"source":winner["source"],"algorithm":winner["algorithm"],"validation":winner,
        "primary":"mean_seed_macro_ROC_AUC","tie_break":"mean_seed_macro_AP then lexical","status":"exploratory_not_external_validation"})
    atomic_json(out/"training_manifest.json",{"inputs":inputs,"baseline_hashes":baseline_hashes(baseline),
        "cache_hashes":cache_hashes,"cache_meta":cache_meta,"models":records,"settings":vars(a),"decision_settings":settings,
        "selection_sha256":sha(out/"selection.json"),"ranking_sha256":sha(out/"overall_validation_ranking.csv"),
        "versions":version_info(),"created_utc":now(),"warning":"Frozen encoder benchmark. Prior validation repeatedly used; inspected development evaluation is not independent. Representation collisions remain audited, not removed."})
    print("Training complete. Overall validation selection:",winner["source"],winner["algorithm"],flush=True)

def evaluate(a,sets,fps,settings,bm,baseline,cache,out,inputs):
    manifest=json.loads((out/"training_manifest.json").read_text(encoding="utf-8"))
    if manifest["inputs"]!=inputs or manifest["baseline_hashes"]!=baseline_hashes(baseline) or manifest["decision_settings"]!=settings:
        raise ValueError("Source/baseline changed")
    if sha(out/"selection.json")!=manifest["selection_sha256"] or sha(out/"overall_validation_ranking.csv")!=manifest["ranking_sha256"]:
        raise ValueError("Selection changed")
    current=version_info()
    for pkg in ("torch","numpy","scikit-learn","joblib"):
        if current[pkg]!=manifest["versions"][pkg]:raise ValueError("Evaluation environment differs: "+pkg)
    a.batch_size=manifest["settings"]["batch_size"]
    old=baseline_metrics(baseline,sets,"development_evaluation",bm)
    metrics=[];preds=[]
    for encoder,digest in manifest["cache_hashes"].items():
        if sha(cache/encoder/"embedding_manifest.json")!=digest:raise ValueError("Cache changed")
        x,_,_=load_cache(encoder,sets,cache)
        for r in manifest["models"]:
            if r["encoder"]!=encoder:continue
            source=r["source"];method=r["algorithm"];head=r["head"];tasks=r["tasks"]
            path=out/r["file"]
            if not path.resolve().is_relative_to(out.resolve()) or sha(path)!=r["sha256"]:raise ValueError("Model integrity mismatch")
            if head in ("rf","svm"):model=joblib.load(path);scaler=None # trusted own local artifacts only
            else:
                ck=torch.load(path,map_location="cpu",weights_only=True)
                if ck["tasks"]!=tasks:raise ValueError("Checkpoint task mismatch")
                model=make_mlp(ck["dim"],ck["hidden"],len(tasks)).to(a.device);model.load_state_dict(ck["state_dict"])
                scaler=StandardScaler();scaler.mean_=ck["mean"].numpy();scaler.scale_=ck["scale"].numpy();scaler.n_features_in_=ck["dim"]
            for j,ep in enumerate(tasks):
                tr,_,ev=sets[source,ep]
                s=predict(head,model,scaler,ev,x,a)[:,j]
                m,pp,_=record("development_evaluation",source,method,r["seed"],ep,tr,ev,s,ad(ev,tr,fps),settings,r["thresholds"][ep])
                metrics.append(m);preds.extend(pp)
    write_csv(out/"development_metrics.csv",FIELDS,metrics)
    write_csv(out/"development_predictions.csv",PRED,preds)
    ranked,_=ranking(old+metrics,[42,43,44])
    order={(r["source"],r["algorithm"]):int(r["rank"]) for r in read_csv(out/"overall_validation_ranking.csv")}
    for r in ranked:r["rank"]=order[r["source"],r["algorithm"]]
    write_csv(out/"development_overall.csv",RANK_FIELDS,sorted(ranked,key=lambda r:r["rank"]))
    atomic_json(out/"development_manifest.json",{"training_manifest_sha256":sha(out/"training_manifest.json"),
         "selection":json.loads((out/"selection.json").read_text(encoding="utf-8")),"created_utc":now(),"warning":"No reselection; development data already inspected"})
    print("Development evaluation complete:",len(metrics),"new endpoint runs",flush=True)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("command",choices=["extract","train","evaluate","smoke"])
    p.add_argument("--source-run",default="qsar_dataset_v07");p.add_argument("--ml-run",default="screening_v08")
    p.add_argument("--baseline-run",default="overall_benchmark_v10");p.add_argument("--cache-run",default="foundation_embeddings_v11")
    p.add_argument("--run",default="foundation_benchmark_v11")
    p.add_argument("--encoders",default="molformer,chemberta");p.add_argument("--allow-remote-code",action="store_true")
    p.add_argument("--device",choices=["cpu","cuda"],default="cpu");p.add_argument("--threads",type=int,default=2)
    p.add_argument("--embed-batch",type=int,default=16);p.add_argument("--max-tokens",type=int,default=512)
    p.add_argument("--epochs",type=int,default=40);p.add_argument("--hidden",type=int,default=128);p.add_argument("--batch-size",type=int,default=32)
    a=p.parse_args()
    names=(a.source_run,a.ml_run,a.baseline_run,a.cache_run,a.run)
    if len(set(names))!=len(names) or not all(re.fullmatch(r"[A-Za-z0-9_-]+",n) for n in names):p.error("Distinct safe run names required")
    enc=a.encoders.split(",")
    if len(set(enc))!=len(enc) or not set(enc)<=set(ENCODERS) or min(a.threads,a.embed_batch,a.max_tokens,a.epochs,a.hidden,a.batch_size)<1:p.error("Invalid configuration")
    if a.device=="cuda" and not torch.cuda.is_available():p.error("CUDA unavailable")
    torch.set_num_threads(a.threads)
    if a.command=="smoke":
        for name in enc:
            z,au,m=embed(name,["CCO","CC(=O)O","c1ccccc1"],a)
            print(name,z.shape,m["resolved_revision"],"unknown tokens",sum(r["unknown_tokens"] for r in au),flush=True)
        return
    base=ROOT/"outputs/kosha_msds";src,prev,baseline,cache,out=(base/n for n in names)
    sets,fps,settings,bm=context(src,prev,baseline)
    if a.command=="extract":extract(a,sets,cache);return
    out.mkdir(parents=True,exist_ok=True)
    (train if a.command=="train" else evaluate)(a,sets,fps,settings,bm,baseline,cache,out,snapshots(src,prev))
if __name__=="__main__":main()
