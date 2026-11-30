"""v1.3: matched PN / all-U bagged PU / weak-label PNU comparison.
Exploratory candidate labels; U is never a verified negative.
"""
import argparse
import hashlib
import json
from collections import defaultdict
from pathlib import Path
import numpy as np
import joblib
from sklearn.svm import SVC
from sklearn.ensemble import RandomForestClassifier
from collect import ROOT, write_csv, now
from expand500 import sha, read_csv
from ghs_gap import atomic_json
from qsar_dataset import EPS
from screening_model import P, N, Union, select_representatives, thresholds, fit_model, fp_for
from graph_benchmark import freeze, ad, seed_all
from overall_benchmark import record, ranking, FIELDS, PRED, RANK_FIELDS
import foundation_benchmark as fb
import optimization_benchmark as ob

METHODS = ("morgan_svm", "chemberta_svm", "hybrid_svm", "morgan_rf")
VARIANTS = {
    "A_KOSHA_PU": ("A_KOSHA", "PU", 1.0),
    "B_NITE_PN": ("B_NITE", "PN", 0.0),
    "C_combined_PN": ("C_combined", "PN", 0.0),
    "B_NITE_PU": ("B_NITE", "PU", 1.0),
    "C_combined_PU": ("C_combined", "PU", 1.0),
    "B_NITE_PNU25": ("B_NITE", "PNU", 0.25),
    "C_combined_PNU25": ("C_combined", "PNU", 0.25),
    "B_NITE_PNU50": ("B_NITE", "PNU", 0.50),
    "C_combined_PNU50": ("C_combined", "PNU", 0.50),
}
SOURCE = {"A_KOSHA":{"KOSHA"}, "B_NITE":{"NITE"}, "C_combined":{"KOSHA","NITE"}}
SEEDS = (42,43,44)
LEGACY = "legacy_pu_rf"
def methods_for(variant):
    return METHODS + ((LEGACY,) if VARIANTS[variant][1]=="PU" else ())

COUNT_FIELDS = ["source","endpoint","split","P","N_candidate","U"]
AUDIT_FIELDS = ["source","endpoint","split","CAS","SMILES","component","representation_group","scaffold","label","origin_source"]
USAGE_FIELDS = ["source","algorithm","seed","endpoint","P","N_candidate","U_available","U_used","bags","weak_negative_mass"]
METRIC_FIELDS = FIELDS + ["train_U","P_to_N","N_to_P"]

def context(a, base):
    old = base/a.previous_run
    m = json.loads((old/"training_manifest.json").read_text(encoding="utf-8"))
    dm = json.loads((old/"development_manifest.json").read_text(encoding="utf-8"))
    for f,k in (("cohort_audit.csv","cohort_sha256"),("selection.json","selection_sha256"),("overall_validation_ranking.csv","ranking_sha256")):
        if sha(old/f)!=m[k]: raise ValueError("v1.2 integrity mismatch: "+f)
    if dm["training_manifest_sha256"]!=sha(old/"training_manifest.json"):
        raise ValueError("v1.2 development manifest mismatch")
    if m["settings"]["trials"]!=12 or set(m["settings"]["algorithms"].split(","))!=set(ob.METHODS):
        raise ValueError("Full v1.2 required")
    sets,fp,x,settings,audit,mapping,fold_info,inputs=ob.get_context(a,base)
    rebuilt=[{k:str(r.get(k,"")) for k in ob.AUDIT} for r in audit]
    if rebuilt!=read_csv(old/"cohort_audit.csv") or inputs!=m["inputs"] or fold_info!=m["fold_info"] or settings!=m["decision_settings"]:
        raise ValueError("v1.2 cohort or inputs changed")
    fit,val,test,_,_=freeze(base/a.source_run,base/a.ml_run)
    original_sets,_,_,_=fb.context(base/a.source_run,base/a.ml_run,base/a.baseline_run)
    _,tokens,meta=fb.load_cache("chemberta",original_sets,base/a.cache_run)
    params={}
    # Fixed C_combined configuration across source and PU variants to isolate data effects.
    for r in read_csv(old/"best_hyperparameters.csv"):
        if r["source"]=="C_combined" and r["algorithm"] in METHODS:
            params[r["algorithm"]]=json.loads(r["params"])
    if set(params)!=set(METHODS):raise ValueError("Missing v1.2 parameters")
    snapshots={"v12_manifest":sha(old/"training_manifest.json"),"v12_best":sha(old/"best_hyperparameters.csv"),
               "original_cache":inputs["chemberta_manifest"],"v12_development":sha(old/"development_manifest.json")}
    return sets,fp,x,tokens,meta,settings,fit,val,test,params,snapshots

def extend_cache(a,folder,x,tokens,meta,fit,val,test):
    missing=sorted({r["SMILES"] for r in fit+val+test}-set(x))
    folder.mkdir(parents=True,exist_ok=True)
    key=hashlib.sha256(json.dumps(missing,separators=(",",":")).encode()).hexdigest()
    original_manifest=sha(ROOT/"outputs/kosha_msds"/a.cache_run/"chemberta"/"embedding_manifest.json")
    manifest=folder/"manifest.json"
    if manifest.exists():
        info=json.loads(manifest.read_text(encoding="utf-8"))
        if info["missing_sha256"]!=key or info["original_manifest"]!=original_manifest or info["revision"]!=meta["resolved_revision"]:
            raise ValueError("Extended cache context mismatch")
        if sha(folder/"extra.npz")!=info["npz"] or sha(folder/"tokens.csv")!=info["tokens"]:
            raise ValueError("Extended cache integrity mismatch")
        with np.load(folder/"extra.npz",allow_pickle=False) as data:
            ss=data["SMILES"].tolist(); zz=data["X"]
        audit=read_csv(folder/"tokens.csv")
    else:
        if any(folder.iterdir()):raise ValueError("Incomplete extended cache; use a fresh --extended-cache")
        if missing:
            old=fb.ENCODERS["chemberta"]
            fb.ENCODERS["chemberta"]=(old[0],meta["resolved_revision"],old[2])
            a.max_tokens=meta["max_tokens"]
            try:
                seed_all(42)
                zz,audit,new=fb.embed("chemberta",missing,a)
            finally:
                fb.ENCODERS["chemberta"]=old
            if new["resolved_revision"]!=meta["resolved_revision"]:raise ValueError("Encoder revision changed")
        else:
            zz=np.empty((0,meta["dimensions"]),dtype=np.float32);audit=[]
        ss=missing
        np.savez_compressed(folder/"extra.npz",SMILES=np.asarray(ss,dtype=str),X=zz)
        write_csv(folder/"tokens.csv",["SMILES","tokens","unknown_tokens","token_sha256"],audit)
        atomic_json(manifest,{"missing_sha256":key,"original_manifest":original_manifest,
          "revision":meta["resolved_revision"],"n":len(ss),"npz":sha(folder/"extra.npz"),"tokens":sha(folder/"tokens.csv"),
          "versions":ob.model_versions(),"device":a.device})
    if ss!=missing or zz.shape!=(len(ss),meta["dimensions"]) or not np.isfinite(zz).all():
        raise ValueError("Extended cache shape mismatch")
    ta={r["SMILES"]:r for r in audit}
    if len(audit)!=len(ss) or set(ta)!=set(ss):raise ValueError("Extended token audit mismatch")
    x.update(zip(ss,zz));tokens.update(ta)
    return sha(manifest)

def representation_partition(fit,val,test,x,tokens):
    union=Union()
    for r in fit+val+test:
        s=r["SMILES"]; k="s:"+s
        union.join(k,"c:"+r["component"])
        union.join(k,"t:"+tokens[s]["token_sha256"])
        union.join(k,"e:"+hashlib.sha256(np.ascontiguousarray(x[s]).tobytes()).hexdigest())
    group={r["SMILES"]:union.find("s:"+r["SMILES"]) for r in fit+val+test}
    priority={}
    for i,rs in enumerate((fit,val,test)):
        for r in rs:
            g=group[r["SMILES"]];priority[g]=max(i,priority.get(g,0))
    return group,priority

def dedup(rows,group):
    by=defaultdict(list)
    for r in rows:by[group[r["SMILES"]]].append(r)
    out=[]
    for g,rs in sorted(by.items()):
        labels={r["learning_label"] for r in rs}&{P,N}
        if len(labels)>1:continue
        target=next(iter(labels)) if labels else "U"
        selected=[r for r in rs if r["learning_label"]==target]
        if selected:out.append(sorted(selected,key=lambda r:(r["SMILES"],r["CAS"],r["source"]))[0])
    return out

def cohorts(sets,fit,val,test,x,tokens):
    group,priority=representation_partition(fit,val,test,x,tokens)
    parts={};audit=[];counts=[]
    for ep in EPS:
        _,vv0,ev=sets["C_combined",ep]
        vv=[r for r in vv0 if priority[group[r["SMILES"]]]==1]
        for rs,key in ((vv,"learning_label"),(ev,"label_candidate")):
            if {r[key] for r in rs}!={P,N}:raise ValueError("Held-out class missing")
        for source,sources in SOURCE.items():
            raw=select_representatives([r for r in fit if r["endpoint"]==ep and r["source"] in sources])
            pn=(sets[source,ep][0] if source!="A_KOSHA" else [r for r in raw if r["learning_label"] in (P,N)])
            # Do not re-introduce any previously purged v1.2 labeled rows.
            tr=dedup([r for r in pn+[r for r in raw if r["learning_label"]=="U"]
                       if priority[group[r["SMILES"]]]==0],group)
            parts[source,ep]=(tr,vv,ev)
            for split,rs,key in (("fit",tr,"learning_label"),("validation",vv,"learning_label"),("evaluation",ev,"label_candidate")):
                counts.append({"source":source,"endpoint":ep,"split":split,
                  "P":sum(r[key]==P for r in rs),"N_candidate":sum(r[key]==N for r in rs),"U":sum(r[key]=="U" for r in rs)})
                for r in rs:audit.append({**r,"source":source,"endpoint":ep,"split":split,
                    "representation_group":group[r["SMILES"]],"label":r[key],"origin_source":r.get("source","")})
    partitions=[{r["representation_group"] for r in audit if r["split"]==s} for s in ("fit","validation","evaluation")]
    if any(partitions[i]&partitions[j] for i,j in ((0,1),(0,2),(1,2))):raise ValueError("Representation leakage")
    for variant,(source,mode,_) in VARIANTS.items():
        for ep in EPS:
            tr=parts[source,ep][0]
            required=[P,N] if mode=="PN" else [P,"U"] if mode=="PU" else [P,N,"U"]
            if any(sum(r["learning_label"]==k for r in tr)<10 for k in required):
                raise ValueError("Insufficient fit class: "+variant+" "+ep)
    pool_audit=[]
    for i,rs in enumerate((fit,val,test)):
        for r in rs:
            g=group[r["SMILES"]]
            pool_audit.append({**r,"split":("fit","validation","evaluation")[i],
               "representation_group":g,"priority_split":("fit","validation","evaluation")[priority[g]],
               "label":r.get("learning_label",r["label_candidate"]) if i<2 else r["label_candidate"]})
    return parts,audit,counts,pool_audit

def bags_for(labels,mode,weak,seed):
    y=np.asarray(labels)
    p=np.flatnonzero(y==P);n=np.flatnonzero(y==N);u=np.flatnonzero(y=="U")
    if mode=="PU":n=np.empty(0,dtype=int)
    if mode=="PN":yield np.r_[p,n], np.r_[np.ones(len(p)),np.zeros(len(n))], None;return
    if min(len(p),len(u))<1 or (mode=="PNU" and len(n)<1):raise ValueError("Missing bag class")
    # Disjoint U chunks cover every eligible U exactly once per seed.
    rng=np.random.default_rng(seed)
    blocks=np.array_split(rng.permutation(u),int(np.ceil(len(u)/max(len(p),len(n),256))))
    for b in blocks:
        idx=np.r_[p,n,b];target=np.r_[np.ones(len(p)),np.zeros(len(n)+len(b))]
        # P gets half total mass. Known N and weak U divide the other half.
        weights=np.r_[np.full(len(p),0.5/len(p)),
                      np.full(len(n),0.5*(1-weak)/len(n)) if len(n) else np.empty(0),
                      np.full(len(b),0.5*weak/len(b))]*len(idx)
        yield idx,target,weights

def fit_bundle(method,mode,weak,rows,fp,x,params,seed,threads):
    use=[r for r in rows if r["learning_label"] in ({P,N} if mode=="PN" else {P,"U"} if mode=="PU" else {P,N,"U"})]
    if method==LEGACY:
        if mode!="PU":raise ValueError("Legacy PU only")
        legacy=fit_model("pu",use,fp,seed,threads,10)
        return {"method":"morgan_rf","prep":{},"models":legacy["model"],"bags":10,"u_used":legacy["n_unlabeled"]}
    rep,head=method.rsplit("_",1)
    if mode=="PN":
        return {"pn":ob.fit_classical(method,use,fp,x,params,seed,threads),"bags":1}
    mat,prep=ob.transform(use,fp,x,rep,head,alpha=params.get("alpha",.5))
    models=[]
    for i,(idx,y,w) in enumerate(bags_for([r["learning_label"] for r in use],mode,weak,seed)):
        if head=="svm":
            model=SVC(C=params["C"],kernel=params["kernel"],gamma=params.get("gamma","scale"),class_weight=None)
        else:
            model=RandomForestClassifier(n_estimators=params["n_estimators"],max_depth=params["max_depth"],
                min_samples_leaf=params["min_samples_leaf"],max_features=params["max_features"],
                class_weight=None,n_jobs=threads,random_state=seed+i)
        model.fit(mat[idx],y,sample_weight=w);models.append(model)
    return {"method":method,"prep":prep,"models":models,"bags":len(models)}

def score_bundle(bundle,rows,fp,x):
    if "pn" in bundle:return ob.predict_classical(bundle["pn"],rows,fp,x)
    rep,head=bundle["method"].rsplit("_",1)
    mat,_=ob.transform(rows,fp,x,rep,head,bundle["prep"])
    return np.mean([m.decision_function(mat) if head=="svm" else m.predict_proba(mat)[:,1] for m in bundle["models"]],axis=0)

def anchors(rows,mode):
    return [r for r in rows if r["learning_label"] in ({P} if mode=="PU" else {P,N})]

def measure(stage,variant,method,seed,ep,rows,held,mode,bundle,fp,x,settings,t=None):
    known=anchors(rows,mode)
    s=score_bundle(bundle,held,fp,x);sim=ad(held,known,fp)
    if t is None:
        y=np.array([int(r["learning_label"]==P) for r in held])
        t=thresholds(y,s,sim,settings["min_ad"],settings["target_precision"],settings["min_decisions"],mode!="PU")
    m,p,_=record(stage,variant,method,seed,ep,known,held,s,sim,settings,t)
    m.update(train_U=bundle.get("u_used",sum(r["learning_label"]=="U" for r in rows)) if mode!="PN" else 0,
       P_to_N=sum(r["reference_label"]==P and r["decision"]=="N_candidate" for r in p),
       N_to_P=sum(r["reference_label"]==N and r["decision"]=="P" for r in p))
    return m,p,t

POOL_FIELDS=["source","endpoint","split","CAS","SMILES","component","representation_group","scaffold","label","priority_split"]

def train(a,out,parts,fp,x,settings,params,inputs,audit,counts,pool_audit):
    if any(out.iterdir()):raise ValueError("Output not empty: choose a fresh --run")
    write_csv(out/"cohort_audit.csv",AUDIT_FIELDS,audit)
    write_csv(out/"cohort_counts.csv",COUNT_FIELDS,counts)
    write_csv(out/"pool_partition_audit.csv",POOL_FIELDS,pool_audit)
    metrics=[];preds=[];records=[];usage=[]
    modeldir=out/"models";modeldir.mkdir()
    for variant,(source,mode,weak) in VARIANTS.items():
        for method in methods_for(variant):
            for seed in SEEDS:
                for ep in EPS:
                    rows,vv,_=parts[source,ep]
                    bundle=fit_bundle(method,mode,weak,rows,fp,x,params.get(method,params["morgan_rf"]),seed,a.threads)
                    path=modeldir/(f"{variant}__{method}__s{seed}__{ep}.joblib")
                    joblib.dump(bundle,path,compress=3)
                    m,p,t=measure("validation",variant,method,seed,ep,rows,vv,mode,bundle,fp,x,settings)
                    metrics.append(m);preds.extend(p)
                    u=sum(r["learning_label"]=="U" for r in rows)
                    usage.append({"source":variant,"algorithm":method,"seed":seed,"endpoint":ep,
                        "P":m["train_P"],"N_candidate":m["train_N_candidate"],"U_available":u,
                        "U_used":m["train_U"],"bags":bundle["bags"],"weak_negative_mass":weak})
                    records.append({"source":variant,"algorithm":method,"seed":seed,"endpoint":ep,
                        "file":path.relative_to(out).as_posix(),"sha256":sha(path),"threshold":t})
                print(variant,method,seed,"complete",flush=True)
                write_csv(out/"validation_metrics.csv",METRIC_FIELDS,metrics)
                write_csv(out/"validation_predictions.csv",PRED,preds)
                write_csv(out/"training_usage.csv",USAGE_FIELDS,usage)
    ranked,excluded=ranking(metrics,list(SEEDS))
    if excluded or len(ranked)!=sum(len(methods_for(v)) for v in VARIANTS):raise ValueError("Incomplete ranking")
    write_csv(out/"overall_validation_ranking.csv",RANK_FIELDS,ranked)
    atomic_json(out/"selection.json",{"validation":ranked[0],"primary":"macro_ROC_AUC","tie_break":"macro_AP",
      "status":"exploratory_not_final"})
    atomic_json(out/"training_manifest.json",{"inputs":inputs,"params":params,"settings":settings,
      "versions":ob.model_versions(),"variants":VARIANTS,"methods":{v:methods_for(v) for v in VARIANTS},"seeds":SEEDS,"models":records,
      "hashes":{f:sha(out/f) for f in ("cohort_audit.csv","cohort_counts.csv","pool_partition_audit.csv","selection.json","overall_validation_ranking.csv","training_usage.csv","validation_metrics.csv","validation_predictions.csv")},
      "created_utc":now(),"warning":"U weak contrast, not ground truth; PNU weights are sensitivity settings, not estimated class priors."})

def evaluate(out,parts,fp,x,settings,params,inputs,audit,pool_audit):
    m=json.loads((out/"training_manifest.json").read_text(encoding="utf-8"))
    if m["inputs"]!=inputs or m["params"]!=params or m["settings"]!=settings:raise ValueError("Inputs changed")
    if m["versions"]!=ob.model_versions():raise ValueError("Environment changed")
    for f,h in m["hashes"].items():
        if sha(out/f)!=h:raise ValueError("Locked file changed: "+f)
    if read_csv(out/"cohort_audit.csv")!=[{k:str(r.get(k,"")) for k in AUDIT_FIELDS} for r in audit]:
        raise ValueError("Cohort changed")
    if read_csv(out/"pool_partition_audit.csv")!=[{k:str(r.get(k,"")) for k in POOL_FIELDS} for r in pool_audit]:raise ValueError("Raw pool changed")
    expected={(v,method,seed,ep) for v in VARIANTS for method in methods_for(v) for seed in SEEDS for ep in EPS}
    actual={(r["source"],r["algorithm"],r["seed"],r["endpoint"]) for r in m["models"]}
    if actual!=expected or len(m["models"])!=len(expected):raise ValueError("Incomplete manifest")
    metrics=[];preds=[]
    for r in m["models"]:
        variant,method,seed,ep=(r[k] for k in ("source","algorithm","seed","endpoint"))
        source,mode,_=VARIANTS[variant]
        rows,_,ev=parts[source,ep]
        path=out/r["file"]
        if not path.resolve().is_relative_to(out.resolve()) or sha(path)!=r["sha256"]:raise ValueError("Model hash mismatch")
        bundle=joblib.load(path) # only trusted local self-generated files
        mm,pp,_=measure("development_evaluation",variant,method,seed,ep,rows,ev,mode,bundle,fp,x,settings,r["threshold"])
        metrics.append(mm);preds.extend(pp)
    write_csv(out/"development_metrics.csv",METRIC_FIELDS,metrics)
    write_csv(out/"development_predictions.csv",PRED,preds)
    ranked,excluded=ranking(metrics,list(SEEDS))
    if excluded or len(ranked)!=sum(len(methods_for(v)) for v in VARIANTS):raise ValueError("Incomplete evaluation")
    order={(r["source"],r["algorithm"]):int(r["rank"]) for r in read_csv(out/"overall_validation_ranking.csv")}
    for r in ranked:r["rank"]=order[r["source"],r["algorithm"]]
    write_csv(out/"development_overall.csv",RANK_FIELDS,sorted(ranked,key=lambda r:r["rank"]))
    atomic_json(out/"development_manifest.json",{"training_manifest_sha256":sha(out/"training_manifest.json"),
      "selection":json.loads((out/"selection.json").read_text(encoding="utf-8")),"created_utc":now(),
      "warning":"Previously inspected development cohort; no reselection."})

def smoke():
    labels=[P]*20+[N]*12+["U"]*701
    for mode,weak in (("PU",1.),("PNU",.25),("PNU",.5)):
        seen=[]
        for idx,y,w in bags_for(labels,mode,weak,42):
            seen.extend(i for i in idx if labels[i]=="U")
            assert np.isclose(w[y==1].sum()/w.sum(),.5)
            assert np.isclose(sum(v for i,v in zip(idx,w) if labels[i]=="U")/w.sum(),.5*weak)
            if mode=="PU":assert not any(labels[i]==N for i in idx)
        assert sorted(seen)==list(range(32,len(labels)))
    smiles=["CC","CCC","CCCC","CCO","CCCO","CCN","CCCN","CCCl","CCBr","CCF","CO","CN"]
    rows=[{"SMILES":s,"component":str(i),"learning_label":([P]*4+[N]*4+["U"]*4)[i]} for i,s in enumerate(smiles)]
    fp={s:fp_for(s) for s in smiles};x={s:np.random.default_rng(i).normal(size=8).astype(np.float32) for i,s in enumerate(smiles)}
    for method in METHODS:
        params=ob.baseline_params(method)
        if method.endswith("_rf"):params["n_estimators"]=5
        for mode,weak in (("PN",0.),("PU",1.),("PNU",.25)):
            bundle=fit_bundle(method,mode,weak,rows,fp,x,params,42,1)
            scores=score_bundle(bundle,rows,fp,x)
            assert scores.shape==(len(rows),) and np.isfinite(scores).all()
    print("Smoke OK: complete U coverage, weights, PU excludes N, 12 synthetic model fits.")

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("command",choices=["smoke","audit","train","evaluate"])
    for k,v in (("source-run","qsar_dataset_v07"),("ml-run","screening_v08"),("baseline-run","overall_benchmark_v10"),
      ("foundation-run","foundation_benchmark_v11"),("cache-run","foundation_embeddings_v11"),
      ("previous-run","optimization_benchmark_v12"),("extended-cache","foundation_extra_v13"),("run","all_data_benchmark_v13")):
        p.add_argument("--"+k,default=v)
    p.add_argument("--device",choices=["cpu","cuda"],default="cpu")
    p.add_argument("--threads",type=int,default=2);p.add_argument("--embed-batch",type=int,default=16)
    a=p.parse_args()
    if a.command=="smoke":smoke();return
    import re,torch
    names=[a.source_run,a.ml_run,a.baseline_run,a.foundation_run,a.cache_run,a.previous_run,a.extended_cache,a.run]
    if len(set(names))!=len(names) or not all(re.fullmatch(r"[A-Za-z0-9_-]+",n) for n in names):p.error("Distinct safe run names required")
    if min(a.threads,a.embed_batch)<1:p.error("Positive threads/batch required")
    if a.device=="cuda" and not torch.cuda.is_available():p.error("CUDA unavailable")
    torch.set_num_threads(a.threads)
    base=ROOT/"outputs/kosha_msds";out=base/a.run
    sets,fp,x,tokens,meta,settings,fit,val,test,params,inputs=context(a,base)
    inputs["extended_cache"]=extend_cache(a,base/a.extended_cache,x,tokens,meta,fit,val,test)
    parts,audit,counts,pool_audit=cohorts(sets,fit,val,test,x,tokens)
    if a.command=="audit":
        for r in counts:print(r)
        print("Audit complete. No models fitted.")
        return
    out.mkdir(parents=True,exist_ok=True)
    if a.command=="train":train(a,out,parts,fp,x,settings,params,inputs,audit,counts,pool_audit)
    else:evaluate(out,parts,fp,x,settings,params,inputs,audit,pool_audit)

if __name__=="__main__":main()
