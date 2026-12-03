"""v2.8: locked blood STOT-RE integration, no new data or panel tuning."""
import argparse
import math
import re
from collections import Counter, defaultdict
from pathlib import Path

import joblib
import numpy as np
import torch
from sklearn.svm import SVC

import semiconductor_blood as blood
import semiconductor_multitask as mt
import semiconductor_nist_v21 as v21
import semiconductor_reference_v24 as v24
import semiconductor_echa as eu
import semiconductor_holdout as sh
from screening_model import P, N, fp_for, thresholds, decision
from graph_benchmark import ad
from expand500 import read_csv, sha
from ghs_gap import atomic_json
from collect import now

BASE=eu.BASE
TARGET=blood.BLOOD
SEEDS=tuple(blood.SEEDS)
EPOCHS=tuple(blood.EPOCHS)
BATCH=128
METHODS=("A_svm","B_single","C_regulatory","D_assays")
LOCK={"retained_primary.csv":"05b07d9f59be7bd3b7344c161ba2c2e92b6c6899f7495d438150deb9d8dd2578",
      "reference_gate.csv":"2adfd04020b04160d1a08af8ee02f220071a5e9770b4da4860066c05daca4d09",
      "freeze_manifest.json":"4620383f796f430ef5eb9bf0a8be182d2daec6d2741426a6f27c913f9a887a30"}
RULES={"methods":list(METHODS),"seeds":list(SEEDS),"epochs":list(EPOCHS),
       "batch":BATCH,"target":TARGET,"min_aux":blood.MIN_AUX,
       "training":"same number of optimizer steps for B/C/D; independent per-task shuffled cyclic batches; target weight 1 or .5, auxiliary mean .5; class-balanced BCE",
       "selection":"mean seed validation AUC then AP then earliest epoch; overall AUC/AP then method ID",
       "task_support":"v20 active tasks only; omit any below 5 per class in both relevant methods; require target, at least one organ, GHS and reviewed assay task",
       "primary":"D minus C on the same evaluation stage; exploratory",
       "AD":"primary fit Morgan Tanimoto >= .4; validation precision >= .8 and support >= 10; positive or abstain",
       "warning":"Previously inspected reference panel; no prospective validation. A and B1 distinct references. B2 positives only. Study-level source independence not established."}
def write(out,n,rows,fields=None):
    blood.write(out,n,fields if fields is not None else list(rows[0]),rows)
def code_lock():
    return {**v21.code_hashes(), "semiconductor_reference_v24.py":sha(Path(v24.__file__)), Path(__file__).name:sha(Path(__file__))}
def safe_run(name,prefix):
    if not re.fullmatch(re.escape(prefix)+r"(?:_[A-Za-z0-9_-]+)?",name):
        raise ValueError("Invalid run name: "+name)
    return BASE/name
def source(src):
    eu.verify(src,LOCK)
    f=eu.jread(src/"freeze_manifest.json")
    if f["blockers"] or f["admitted"]!=14 or f["reference_sha"]!=v24.REF_SHA:
        raise ValueError("v24 reference not admitted")
    upstream=safe_run(f["v21_run"],"semiconductor_nist_v21")
    m=v21.check(upstream)
    if sha(upstream/"audit_manifest.json")!=f["v21_audit_sha"]:
        raise ValueError("v21 audit changed")
    old=safe_run(m["v20_run"],"semiconductor_blood_v20")
    main=read_csv(src/"retained_primary.csv")
    panel=read_csv(src/"reference_gate.csv")
    nist=read_csv(upstream/"nist_source_audit.csv")
    if main!=read_csv(upstream/"retained_primary.csv"):
        raise ValueError("v21/v24 cohort mismatch")
    expected=Counter({("fit",P):169,("fit",N):12,("validation",P):39,("validation",N):6,("general_evaluation",P):43,("general_evaluation",N):9})
    if v24.cohort_class_counts(main)!=expected:
        raise ValueError("Unexpected primary counts")
    for key in ("CAS","SMILES","component"):
        if len({r[key] for r in main})!=len(main):
            raise ValueError("Primary duplicate: "+key)
    if len(nist)!=185 or len({r["CAS"] for r in nist})!=185:
        raise ValueError("NIST 185 required")
    if len(panel)!=14 or any(r["status"]!="admitted_provisional" for r in panel):
        raise ValueError("Fixed reference 14 required")
    for field,ref in (("test_A_NITE",v24.A),("test_B1_NTP",v24.B1),("test_B2_AI_SHIPS",v24.B2)):
        if {r["CAS"]:r[field] for r in panel if r[field]}!=ref:
            raise ValueError("Reference changed: "+field)
    v21.assert_disjoint(main,nist)
    return upstream,old,main,panel,nist
def reconstruct(upstream,old,nist,main):
    """Replay the v21 transitive graph including competing structures, no API calls."""
    oldmain,base,coverage,u,warnings,raw,test,historical,original,eua,added,locks=v21.context(old)
    if locks!=eu.jread(upstream/"audit_manifest.json")["v20_locks"]:
        raise ValueError("v20 lock mismatch")
    candidate=defaultdict(set)
    for r in raw+test+coverage+historical+original+eua+added:
        if r.get("SMILES"):
            try:candidate[r["CAS"]].add(v21.canonical(r["SMILES"]))
            except Exception:pass  # same v21 candidate rule
    resolved={r["CAS"]:r for r in read_csv(upstream/"registry_lookup.csv")}
    for r in nist:
        c=r["CAS"];u.find("CAS:"+c)
        ss=candidate[c]
        if not ss and c in resolved and resolved[c]["status"]=="resolved_candidate":
            q=resolved[c]
            s=v21.canonical(q["SMILES"])
            from rdkit import Chem
            if Chem.MolToInchiKey(Chem.MolFromSmiles(s))==q["InChIKey"]:ss={s}
        for s in sorted(ss):v21.link_anchor(u,c,s,warnings)
    root=lambda r:u.find("CAS:"+r["CAS"])
    for r in nist+main:
        if root(r)!=r["component"]:raise ValueError("Replayed component mismatch: "+r["CAS"])
    if len(historical)!=249 or len({r["CAS"] for r in historical})!=249:
        raise ValueError("Historical 249 required")
    blocked={root(r) for r in nist+historical+test}
    # Also exclude all original non-fit structures, even when not in primary target.
    blocked.update(root(r) for r in coverage+oldmain if r["split"]!="fit")
    blocked.update(root(r) for r in main if r["split"]!="fit")
    fit=blood.split(main,"fit")
    if blocked & {root(r) for r in fit}:raise ValueError("Primary fit intersects exclusion graph")
    return root,blocked,locks
def filter_aux(rows,fit,root,blocked,allowed):
    kept=[{**r,"task":TARGET} for r in fit];audit=[]
    seen=set()
    for r in rows:
        if r["split"]!="fit" or r["label"] not in (P,N):
            raise ValueError("Non-fit or unconfirmed frozen task record")
        if r["task"]==TARGET:continue
        key=(r["SMILES"],r["task"])
        if key in seen:raise ValueError("Duplicate frozen auxiliary structure/task")
        seen.add(key)
        g=root(r)
        reason=("not_active_v20" if r["task"] not in allowed else
                "excluded_component" if g in blocked else "")
        audit.append({"CAS":r["CAS"],"SMILES":r["SMILES"],"task":r["task"],"label":r["label"],"component":g,
                      "evidence_id":r["evidence_id"],"status":reason or "retained"})
        if not reason:kept.append({**r,"component":g})
    return kept,audit
def prepare(src):
    upstream,old,main,panel,nist=source(src)
    root,blocked,locks=reconstruct(upstream,old,nist,main)
    _,_,f,_,rows=blood.load_frozen(old)
    c=f["methods"]["M3_ghs_organs"];d=f["methods"]["M4_assays"]
    if c[0]!=TARGET or d[0]!=TARGET or not set(c)<set(d):
        raise ValueError("Unexpected v20 task definitions")
    if set(d)-set(c)!={"ames","chromosome_aberration","micronucleus"}:
        raise ValueError("Expected three reviewed v20 assay tasks")
    kept,audit=filter_aux(rows,blood.split(main,"fit"),root,blocked,set(d))
    v21.assert_disjoint(kept,nist)
    counts=Counter((r["task"],r["label"]) for r in kept)
    # Freeze active tasks before model fitting; identical regulatory tasks in C and D.
    active={t for t in d if min(counts[t,P],counts[t,N])>=blood.MIN_AUX}
    c_active=[t for t in c if t in active];d_active=[t for t in d if t in active]
    methods={"B_single":[TARGET],"C_regulatory":c_active,"D_assays":d_active}
    failures=[]
    if TARGET not in active:failures.append("Primary insufficient P/N")
    if not active.intersection(blood.ORG):failures.append("No supported organ task")
    if not active.intersection(blood.GHS):failures.append("No supported GHS task")
    if not active.intersection(set(d)-set(c)):failures.append("No supported reviewed assay task")
    for r in audit:
        if r["status"]=="retained" and r["task"] not in active:r["status"]="insufficient_task_support"
    kept=[r for r in kept if r["task"] in active]
    detail=[{"task":t,"P_after_component_filter":counts[t,P],"N_after_component_filter":counts[t,N],
             "active":int(t in active),"P_used":counts[t,P] if t in active else 0,"N_used":counts[t,N] if t in active else 0} for t in d]
    hold=[r for r in main if r["split"]!="fit"]
    for key in ("CAS","SMILES","component"):
        if {r[key] for r in kept}&{r[key] for r in hold}:raise ValueError("Auxiliary heldout overlap: "+key)
    if {sh.fp_hash(fp_for(r["SMILES"])) for r in kept}&{sh.fp_hash(fp_for(r["SMILES"])) for r in hold}:
        raise ValueError("Auxiliary heldout fingerprint overlap")
    return main,panel,kept,audit,detail,methods,failures,upstream,old,locks
def gate(src,out):
    if out.exists() and any(out.iterdir()):raise ValueError("Use fresh run; no overwrite")
    main,panel,kept,audit,detail,methods,failures,upstream,old,locks=prepare(src)
    out.mkdir(parents=True,exist_ok=True)
    write(out,"primary.csv",main,blood.MAIN)
    write(out,"reference.csv",panel,v24.FIELDS)
    write(out,"fit_labels.csv",kept,blood.LABEL)
    write(out,"aux_exclusion.csv",audit)
    write(out,"task_counts.csv",detail)
    cs=Counter((r["task"],r["label"],r["status"]) for r in audit)
    write(out,"aux_exclusion_counts.csv",[{"task":t,"label":l,"status":s,"n":n} for (t,l,s),n in sorted(cs.items())])
    files=("primary.csv","reference.csv","fit_labels.csv","aux_exclusion.csv","task_counts.csv","aux_exclusion_counts.csv")
    atomic_json(out/"gate_manifest.json",{"rules":RULES,"code":code_lock(),"versions":mt.versions(),
       "v24_run":src.name,"v21_run":upstream.name,"v20_run":old.name,"v20_locks":locks,
       "v21_sha":sha(upstream/"audit_manifest.json"),"v24_locks":LOCK,"methods":methods,"blockers":failures,
       "hashes":{n:sha(out/n) for n in files},"created_utc":now(),"study_overlap":"No study-ID cross-source proof; molecule/component isolation only."})
    print("GATE",detail,"BLOCKERS",failures,flush=True)
    if failures:raise ValueError("TRAIN BLOCKED; inspect task_counts.csv; do not relax")
def load_gate(out):
    g=eu.jread(out/"gate_manifest.json")
    if g["rules"]!=RULES or g["code"]!=code_lock() or g["versions"]!=mt.versions() or g["v24_locks"]!=LOCK:
        raise ValueError("Gate code/environment changed")
    eu.verify(out,g["hashes"])
    upstream,old,main,panel,nist=source(safe_run(g["v24_run"],"semiconductor_reference_v24"))
    if upstream.name!=g["v21_run"] or old.name!=g["v20_run"] or sha(upstream/"audit_manifest.json")!=g["v21_sha"]:
        raise ValueError("Upstream changed")
    eu.verify(old,g["v20_locks"])
    if g["blockers"]:raise ValueError("TRAIN BLOCKED: "+str(g["blockers"]))
    if main!=read_csv(out/"primary.csv") or panel!=read_csv(out/"reference.csv"):
        raise ValueError("Gate cohort changed")
    labels=read_csv(out/"fit_labels.csv")
    v21.assert_disjoint(labels,nist)
    return g,main,panel,labels
def task_arrays(labels,tasks,fp,dev):
    arrays={}
    for task in tasks:
        rs=sorted((r for r in labels if r["task"]==task),key=lambda r:(r["SMILES"],r["CAS"]))
        if len({r["SMILES"] for r in rs})!=len(rs):raise ValueError("Duplicate task input")
        y=blood.y_of(rs).astype(np.float32)
        w=mt.class_weights(y[:,None])[0]
        arrays[task]=(torch.from_numpy(mt.matrix(rs,fp)).to(dev),torch.from_numpy(y).to(dev),
                      torch.from_numpy(w).to(dev))
    return arrays
def task_batch(net,j,x,y,w,ii):
    z=net(x[ii])[:,j]
    target=y[ii]
    weights=torch.where(target==1,w[1],w[0])
    return (torch.nn.functional.binary_cross_entropy_with_logits(z,target,reduction="none")*weights).mean()
def train(out,dev):
    g,main,_,labels=load_gate(out)
    if (out/"models").exists():raise ValueError("Use fresh run; no overwrite")
    (out/"models").mkdir()
    fit=blood.split(main,"fit");val=blood.split(main,"validation");vy=blood.y_of(val)
    fp={s:fp_for(s) for s in {r["SMILES"] for r in labels+main}}
    tasks=g["methods"]["D_assays"]
    arrays=task_arrays(labels,tasks,fp,dev)
    steps=max(math.ceil(len(x[1])/BATCH) for x in arrays.values())
    records=[];ranks=[];curves=[]
    def checkpoint(model,method,seed,epoch,ts):
        p=out/"models"/f"{method}_{seed}_{epoch}"
        if method==METHODS[0]:
            p=p.with_suffix(".joblib");joblib.dump(model,p,compress=3)
            s=model.decision_function(mt.matrix(val,fp))
        else:
            p=p.with_suffix(".pt");mt.save_net(p,model,ts,method,seed,epoch)
            s=mt.predict(model,val,fp,dev)[:,0]
        auc,ap=blood.stats(vy,s)
        ranks.append({"method":method,"seed":seed,"epoch":epoch,"ROC_AUC":auc,"AP":ap})
        records.append({"method":method,"seed":seed,"epoch":epoch,"tasks":ts,"file":p.relative_to(out).as_posix(),"sha256":sha(p)})
    for seed in SEEDS:
        svm=SVC(C=1.,kernel="rbf",gamma="scale",class_weight="balanced").fit(mt.matrix(fit,fp),blood.y_of(fit))
        checkpoint(svm,METHODS[0],seed,0,[TARGET])
        for method,ts in g["methods"].items():
            mt.seed_all(seed);net=mt.Net(len(ts)).to(dev);opt=mt.optimizer(net)
            rng={t:np.random.default_rng(seed*1000+tasks.index(t)) for t in ts}
            for epoch in range(1,max(EPOCHS)+1):
                net.train();total=0.
                batches={t:iter(mt.batch_indices(len(arrays[t][1]),BATCH,rng[t],total=steps*BATCH)) for t in ts}
                for _ in range(steps):
                    loss=0.
                    for j,t in enumerate(ts):
                        x,y,w=arrays[t]
                        weight=1. if len(ts)==1 else .5 if j==0 else .5/(len(ts)-1)
                        loss=loss+weight*task_batch(net,j,x,y,w,next(batches[t]))
                    if not torch.isfinite(loss):raise ValueError("Nonfinite loss")
                    opt.zero_grad(set_to_none=True);loss.backward();opt.step();total+=float(loss.detach())
                curves.append({"method":method,"seed":seed,"epoch":epoch,"loss":total/steps,"updates":steps,"draws_per_task":steps*BATCH})
                if epoch in EPOCHS:
                    checkpoint(net,method,seed,epoch,ts)
                    print(method,seed,epoch,"loss",round(total/steps,5),flush=True)
    best=[]
    for method in METHODS:
        candidates=[]
        for e in ((0,) if method==METHODS[0] else EPOCHS):
            rr=[r for r in ranks if r["method"]==method and r["epoch"]==e]
            if len(rr)!=len(SEEDS):raise ValueError("Missing validation result")
            candidates.append({"method":method,"epoch":e,"ROC_AUC":float(np.mean([r["ROC_AUC"] for r in rr])),"AP":float(np.mean([r["AP"] for r in rr]))})
        best.append(min(candidates,key=lambda r:(-r["ROC_AUC"],-r["AP"],r["epoch"])))
    selected=min(best,key=lambda r:(-r["ROC_AUC"],-r["AP"],r["method"]))
    models=[r for r in records if r["epoch"]==next(b["epoch"] for b in best if b["method"]==r["method"])]
    write(out,"checkpoint_validation.csv",ranks);write(out,"learning_curves.csv",curves)
    atomic_json(out/"selection.json",{"selected":selected,"per_method":best,"selection_unit":"mean seed validation AUC"})
    atomic_json(out/"training_manifest.json",{"gate_sha":sha(out/"gate_manifest.json"),"models":models,
      "hashes":{n:sha(out/n) for n in ("checkpoint_validation.csv","learning_curves.csv","selection.json")},
      "device":str(dev),"steps_per_epoch":steps,"created_utc":now()})
    print("TRAIN COMPLETE",selected,flush=True)
def load_model(out,q,dev):
    p=out/q["file"]
    if not p.resolve().is_relative_to(out.resolve()) or sha(p)!=q["sha256"]:raise ValueError("Model integrity failure")
    if q["method"]==METHODS[0]:return joblib.load(p)
    model,tasks=mt.load_net(p,dev)
    if tasks!=q["tasks"]:raise ValueError("Model task mismatch")
    return model
def pairs(y,s):
    p=s[y==1];n=s[y==0]
    w=int((p[:,None]>n).sum());t=int((p[:,None]==n).sum())
    return w,t,len(p)*len(n)
def evaluate(out,dev):
    g,main,panel,labels=load_gate(out)
    if (out/"evaluation_manifest.json").exists():raise ValueError("Already evaluated")
    tm=eu.jread(out/"training_manifest.json")
    if tm["gate_sha"]!=sha(out/"gate_manifest.json"):raise ValueError("Gate changed")
    eu.verify(out,tm["hashes"])
    fit=blood.split(main,"fit");val=blood.split(main,"validation")
    stages={"validation":val,"general_evaluation":blood.split(main,"general_evaluation"),"reference":panel}
    fp={s:fp_for(s) for s in {r["SMILES"] for r in main+panel}}
    sim={k:ad(rs,fit,fp) for k,rs in stages.items()}
    preds=[];metrics=[];retrieval=[];summary=[]
    def emit(method,seed,scores):
        threshold=thresholds(blood.y_of(val),scores["validation"],sim["validation"],.4,.8,10,False)
        for stage,rs in stages.items():
            for r,s,d in zip(rs,scores[stage],sim[stage]):
                dec,why=decision(float(s),float(d),threshold,.4)
                preds.append({"method":method,"seed":seed,"stage":stage,"CAS":r["CAS"],"component":r["component"],
                    "primary_label":r.get("label",""),"test_A_NITE":r.get("test_A_NITE",""),
                    "test_B1_NTP":r.get("test_B1_NTP",""),"test_B2_AI_SHIPS":r.get("test_B2_AI_SHIPS",""),
                    "score":float(s),"AD_similarity":float(d),"decision":dec,"reason":why})
        def binary(stage,y,s,d):
            auc,ap=blood.stats(y,s);w,t,n=pairs(y,s)
            if n==0 or abs(auc-(w+.5*t)/n)>1e-10:raise ValueError("AUC pair check failed")
            metrics.append({"method":method,"seed":seed,"stage":stage,"P":int(y.sum()),"N":int(len(y)-y.sum()),
                "ROC_AUC":auc,"AP":ap,"concordant":w,"ties":t,"pairs":n,"AD_n":int((d>=.4).sum()),
                "coverage":float(np.mean([decision(float(a),float(b),threshold,.4)[0]=="P" for a,b in zip(s,d)])),
                "P_threshold":threshold["p"],"validation_P_support":threshold["p_support"]})
        for k in ("validation","general_evaluation"):binary(k,blood.y_of(stages[k]),scores[k],sim[k])
        s=scores["reference"];d=sim["reference"]
        for name,field,pos,neg in (("A_NITE","test_A_NITE","P","N"),("B1_NTP","test_B1_NTP","P_obs","N_study")):
            ii=[i for i,r in enumerate(panel) if r[field]]
            binary(name,v24.binary_labels([panel[i] for i in ii],field,pos,neg),s[ii],d[ii])
        for name,positives in (("B2_AI_SHIPS_LOEL",[bool(r["test_B2_AI_SHIPS"]) for r in panel]),
             ("observed_not_formal_P",[r["test_A_NITE"]!="P" and (r["test_B1_NTP"]=="P_obs" or bool(r["test_B2_AI_SHIPS"])) for r in panel])):
            for k in (2,3,7):
                retrieval.append({"method":method,"seed":seed,"stage":name,"k":k,"pool_n":14,"observed_P":sum(positives),
                   "recall_at_k":v24.rank_recall(s,positives,k),"random_expected_recall":k/14})
    for method in METHODS:
        qq=[q for q in tm["models"] if q["method"]==method]
        if sorted(q["seed"] for q in qq)!=sorted(SEEDS):raise ValueError("Missing model seed")
        all_scores=[]
        for q in sorted(qq,key=lambda r:r["seed"]):
            model=load_model(out,q,dev)
            scores={k:(model.decision_function(mt.matrix(rs,fp)) if method==METHODS[0] else mt.predict(model,rs,fp,dev)[:,0]) for k,rs in stages.items()}
            emit(method,str(q["seed"]),scores);all_scores.append(scores)
        emit(method,"ensemble",{k:np.mean([s[k] for s in all_scores],axis=0) for k in stages})
    for method in METHODS:
        for stage in ("validation","general_evaluation","A_NITE","B1_NTP"):
            rr=[r for r in metrics if r["method"]==method and r["stage"]==stage and r["seed"]!="ensemble"]
            ens=next(r for r in metrics if r["method"]==method and r["stage"]==stage and r["seed"]=="ensemble")
            summary.append({"method":method,"stage":stage,"mean_seed_AUC":float(np.mean([r["ROC_AUC"] for r in rr])),
                "mean_seed_AP":float(np.mean([r["AP"] for r in rr])),"ensemble_AUC":ens["ROC_AUC"],"ensemble_AP":ens["AP"],
                "P":ens["P"],"N":ens["N"],"concordant":ens["concordant"],"ties":ens["ties"],"pairs":ens["pairs"],"AD_n":ens["AD_n"],"coverage":ens["coverage"]})
    contrast=[]
    for stage in ("validation","general_evaluation","A_NITE","B1_NTP"):
        c=next(r for r in summary if r["method"]==METHODS[2] and r["stage"]==stage)
        d=next(r for r in summary if r["method"]==METHODS[3] and r["stage"]==stage)
        contrast.append({"stage":stage,"D_minus_C_mean_seed_AUC":d["mean_seed_AUC"]-c["mean_seed_AUC"],
                         "D_minus_C_ensemble_AUC":d["ensemble_AUC"]-c["ensemble_AUC"],"P":c["P"],"N":c["N"],
                         "note":"Descriptive within-stage comparison; no independent panel or cross-stage significance claim"})
    write(out,"evaluation_predictions.csv",preds);write(out,"evaluation_metrics.csv",metrics)
    write(out,"evaluation_summary.csv",summary);write(out,"retrieval_metrics.csv",retrieval);write(out,"D_vs_C.csv",contrast)
    atomic_json(out/"evaluation_manifest.json",{"training_sha":sha(out/"training_manifest.json"),
        "hashes":{n:sha(out/n) for n in ("evaluation_predictions.csv","evaluation_metrics.csv","evaluation_summary.csv","retrieval_metrics.csv","D_vs_C.csv")},
        "warning":RULES["warning"],"created_utc":now()})
    print("EVALUATION COMPLETE",summary,flush=True)
def smoke():
    from screening_model import Union
    u=Union();u.join("CAS:a","shared");u.join("CAS:b","shared")
    row=lambda c,s,t:{"CAS":c,"SMILES":s,"component":c,"split":"fit","task":t,"label":P,"basis":"test","evidence_id":""}
    fit=[row("z","CC",TARGET)]
    kept,audit=filter_aux([row("a","CCC","ames"),row("q","CO","ames")],fit,lambda r:u.find("CAS:"+r["CAS"]),{u.find("CAS:b")},{"ames"})
    assert len(kept)==2 and audit[0]["status"]=="excluded_component"
    assert pairs(np.array([1,1,0]),np.array([.5,.8,.5]))==(1,1,2)
    assert v24.rank_recall([1,1,0],[True,False,False],1)==.5
    mt.seed_all(42);net=mt.Net(2);x=torch.zeros(4,2048);y=torch.tensor([0.,1.,0.,1.]);w=torch.ones(2)
    loss=task_batch(net,0,x,y,w,np.arange(4));loss.backward()
    assert torch.isfinite(loss) and torch.count_nonzero(net.head.weight.grad[1])==0
    print("v2.8 SMOKE OK (transitive exclusion, pair ties, task gradient)",flush=True)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("command",choices=("smoke","gate","train","evaluate"))
    p.add_argument("--v24-run",default="semiconductor_reference_v24_fix1")
    p.add_argument("--run",default="semiconductor_integrated_v28")
    p.add_argument("--device",choices=("cpu","cuda"),default="cpu")
    p.add_argument("--threads",type=int,default=4)
    a=p.parse_args()
    if a.threads<1:p.error("Positive threads required")
    torch.set_num_threads(a.threads)
    if a.device=="cuda" and not torch.cuda.is_available():p.error("CUDA unavailable")
    dev=torch.device(a.device);out=safe_run(a.run,"semiconductor_integrated_v28")
    if a.command=="smoke":smoke()
    elif a.command=="gate":gate(safe_run(a.v24_run,"semiconductor_reference_v24"),out)
    elif a.command=="train":train(out,dev)
    else:evaluate(out,dev)
if __name__=="__main__":main()
