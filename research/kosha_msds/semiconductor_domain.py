"""KM-RET v1.8: fixed target-structure-aware Morgan-SVM experiment.
No new data, no target labels used for fitting, hyperparameters or thresholds.
Transductive adaptation to the historical semiconductor panel, NOT blind external validation.
"""
import argparse
import math
import re
from collections import defaultdict
from pathlib import Path

import joblib
import numpy as np
from rdkit import DataStructs
from sklearn.svm import SVC
from sklearn.metrics import roc_auc_score, average_precision_score

from collect import write_csv, now
from expand500 import read_csv, sha
from ghs_gap import atomic_json
from screening_model import P, N, thresholds
from all_data_benchmark import fit_bundle
import optimization_benchmark as ob
import semiconductor_holdout as sh
import semiconductor_echa as eu

BASE=eu.BASE
EPS=sh.EPS
METHODS=("A_global","B_target_subset","C_target_weighted","D_random_subset")
PRIMARY="C_target_weighted"
CONTROL="A_global"
SEEDS=sh.SEEDS
TOP=5
FRACTION=.5
MIN_CLASS=10
BOOT=5000
RULES={"model":"morgan_svm","regime":"PN","target_similarity":"mean top 5 Tanimoto to unique target components",
       "subset_fraction":FRACTION,"minimum_per_class":MIN_CLASS,
       "weight":"0.5 + within-class midrank percentile, normalized within class to mean 1",
       "primary_contrast":[PRIMARY,CONTROL],"random_control":"class-stratified size-matched subset",
       "selection":"none on target labels; C vs A fixed primary; B/D secondary",
       "bootstrap":BOOT,"gap":"KOSHA U endpoint_not_listed, NITE P/N reference, structure-group deduplication within gap",
       "threshold":"original validation only; original AD/precision/support; positive or abstain"}
PROFILE=["CAS","SMILES","component","eligibility"]
WEIGHTS=["endpoint","CAS","SMILES","component","label","target_similarity","weight","subset_selected"]
COUNTS=["method","seed","endpoint","train_P","train_N","mean_target_similarity","mean_weight_P","mean_weight_N",
        "min_weight","max_weight","effective_n_P","effective_n_N"]
METRICS=["method"]+sh.METRICS
PRED=["method"]+sh.PRED
SUMMARY=["method"]+sh.SUMMARY
GAP=["method","seed","endpoint","n","P","N","AUC","AP","P_detected","P_recall","P_precision","coverage","AD_fraction"]
BUDGET=["method","seed","endpoint","stage","fraction","n","P","N","k","expected_P","precision","recall","enrichment","random_expected_P"]
SOURCES=("semiconductor_domain.py","semiconductor_echa.py","semiconductor_holdout.py","optimization_benchmark.py",
         "all_data_benchmark.py","screening_model.py","graph_benchmark.py","external_validation_prepare.py","qsar_dataset.py")

def jread(p):return eu.jread(p)

def write(out,name,fields,rows):
    write_csv(out/name,fields,rows)

def code_hashes():
    return {n:sha(Path(__file__).with_name(n)) for n in SOURCES}

def resolve_workbook(p,local=None):
    """Allow moving the whole repository to another drive without editing manifests."""
    recorded=Path(p["excel"])
    local=eu.DEFAULT_EXCEL if local is None else Path(local)
    if recorded.is_file():
        excel=recorded
    elif recorded.name==local.name and local.is_file():
        excel=local
        print("RELOCATED WORKBOOK:",recorded,"->",excel,flush=True)
    else:
        raise FileNotFoundError(f"Workbook missing: recorded={recorded}; current repository={local}")
    if p["source_sha256"]!=eu.SOURCE_SHA or sha(excel)!=p["source_sha256"]:
        raise ValueError("Original workbook checksum mismatch: "+str(excel))
    return excel

def portable_echa_load(source):
    # Same integrity checks as v1.7 eu.load/prep_context. Do not edit the frozen
    # v1.7 script or manifest: doing so would invalidate downstream hashes.
    from screening_model import fp_for
    p=jread(source/"prepare_manifest.json")
    if p["script_sha256"]!=sha(Path(eu.__file__)) or p["versions"]!=sh.software_versions():
        raise ValueError("Frozen v1.7 script/software changed")
    resolve_workbook(p)
    eu.verify(source,p["hashes"])
    old=BASE/p["previous_run"]
    for f,k in (("audit_manifest.json","previous_audit_sha256"),
                ("training_manifest.json","previous_training_sha256"),
                ("evaluation_manifest.json","previous_evaluation_sha256")):
        if sha(old/f)!=p[k]:raise ValueError("Previous run changed: "+f)
    eu.original_sources()
    a=jread(source/"audit_manifest.json")
    if a["prepare_sha256"]!=sha(source/"prepare_manifest.json") or a["collection_sha256"]!=sha(source/"collection_manifest.json"):
        raise ValueError("Audit linkage changed")
    eu.verify(source,a["hashes"])
    cm=jread(source/"collection_manifest.json")
    if cm["identity_sha256"]!=sha(source/"pubchem_identity.csv"):raise ValueError("Identity table changed")
    if a["blocked"]:raise ValueError("TRAIN BLOCKED")
    _,kept,refs,fp=sh.load_audit(BASE,old,False)
    added=read_csv(source/"echa_added_fit.csv")
    for r in added:
        if r["label"]!=P or r["split"]!="fit":raise ValueError("Unexpected EU label/split")
        r.update(learning_label=P,label_candidate=P)
        if r["SMILES"] not in fp:fp[r["SMILES"]]=fp_for(r["SMILES"])
    return a,kept,refs,fp,added

def inputs(source):
    # Preserve the original v1.7 snapshot and selected PN configuration.
    a,kept,refs,fp,added=portable_echa_load(source)
    tm=jread(source/"training_manifest.json");em=jread(source/"evaluation_manifest.json")
    if tm["audit_sha256"]!=sha(source/"audit_manifest.json") or em["training_sha256"]!=sha(source/"training_manifest.json"):
        raise ValueError("v1.7 linkage mismatch")
    eu.verify(source,tm["hashes"]);eu.verify(source,em["hashes"])
    selected=jread(source/"selection.json")["validation"]
    if (selected["dataset"],selected["regime"])!=("echa_added","PN"):
        raise ValueError("Expected frozen v1.7 EU-added PN selection")
    if a["params"]!={"C":1.,"kernel":"rbf","gamma":"scale","class_weight":"balanced"}:
        raise ValueError("Unexpected baseline parameters")
    if (a["settings"]["min_ad"],a["settings"]["target_precision"],a["settings"]["min_decisions"])!=(.4,.8,10):
        raise ValueError("Unexpected original threshold settings")
    locks={n:sha(source/n) for n in ("prepare_manifest.json","collection_manifest.json","audit_manifest.json",
                                    "training_manifest.json","evaluation_manifest.json","selection.json")}
    return a,kept,refs,fp,added,locks

def target_profile(refs):
    # Projection to structure-only fields: do not inspect reference labels.
    candidates={}
    for r in refs:
        if r["eligibility"]=="hold":continue
        x={k:r[k] for k in PROFILE}
        key=(x["CAS"],x["component"])
        if key in candidates and candidates[key]!=x:raise ValueError("Inconsistent target structure")
        candidates[key]=x
    by=defaultdict(list)
    for x in candidates.values():by[x["component"]].append(x)
    profile=[sorted(rs,key=lambda r:(r["CAS"],r["SMILES"]))[0] for _,rs in sorted(by.items())]
    if len(profile)<TOP:raise ValueError("Insufficient target groups")
    return profile

def similarity(s,targets,fp):
    vals=np.array(DataStructs.BulkTanimotoSimilarity(fp[s],targets),dtype=float)
    return float(np.mean(np.sort(vals)[-min(TOP,len(vals)):]))

def midranks(vals):
    """Tie-aware percentile, (midrank - 0.5) / n, in [0,1]."""
    x=np.asarray(vals,dtype=float)
    if not len(x) or not np.isfinite(x).all():raise ValueError("Invalid similarities")
    order=np.argsort(x,kind="stable");r=np.empty(len(x),dtype=float);i=0
    while i<len(x):
        j=i+1
        while j<len(x) and x[order[j]]==x[order[i]]:j+=1
        r[order[i:j]]=(i+j)/(2*len(x));i=j
    return r

def pn_rows(kept,added,ep):
    rows=[r for r in eu.fit_rows("echa_added",kept,added,ep) if r["label"] in (P,N)]
    if len({r["component"] for r in rows})!=len(rows):raise ValueError("Duplicate fit group")
    return rows

def assign(rows,sim):
    w=np.ones(len(rows),dtype=float);selected=np.zeros(len(rows),dtype=bool)
    for lab in (P,N):
        ii=[i for i,r in enumerate(rows) if r["label"]==lab]
        if len(ii)<MIN_CLASS:raise ValueError("Too few original PN records")
        # Each class retains the same total weight as unweighted global learning.
        z=.5+midranks([sim[i] for i in ii]);z/=z.mean();w[ii]=z
        k=min(len(ii),max(MIN_CLASS,math.ceil(FRACTION*len(ii))))
        best=sorted(ii,key=lambda i:(-sim[i],rows[i]["component"],rows[i]["CAS"]))[:k]
        selected[best]=True
    return w,selected

def profile_and_weights(kept,added,refs,fp):
    profile=target_profile(refs)
    fit_cas={r["CAS"] for r in kept+added}
    fit_components={r["component"] for r in kept+added}
    if any(r["CAS"] in fit_cas or r["component"] in fit_components for r in profile):
        raise ValueError("Target CAS/component overlap")
    targets=[fp[r["SMILES"]] for r in profile];cache={}
    rows=[]
    for ep in EPS:
        tr=pn_rows(kept,added,ep)
        for r in tr:
            s=r["SMILES"]
            if s not in cache:cache[s]=similarity(s,targets,fp)
        sim=[cache[r["SMILES"]] for r in tr];w,selected=assign(tr,sim)
        for r,v,weight,b in zip(tr,sim,w,selected):
            rows.append({**r,"target_similarity":v,"weight":float(weight),"subset_selected":int(b)})
    return profile,rows

def audit(source,out):
    if out.exists() and any(out.iterdir()):raise ValueError("Choose fresh run; no overwrite")
    a,kept,refs,fp,added,locks=inputs(source)
    profile,rows=profile_and_weights(kept,added,refs,fp)
    out.mkdir(parents=True,exist_ok=True)
    write(out,"target_profile.csv",PROFILE,profile)
    write(out,"source_weights.csv",WEIGHTS,rows)
    counts=[]
    for ep in EPS:
        for lab in (P,N):
            rr=[r for r in rows if r["endpoint"]==ep and r["label"]==lab]
            counts.append({"endpoint":ep,"label":lab,"n":len(rr),"subset_n":sum(r["subset_selected"] for r in rr),
                           "mean_similarity":float(np.mean([r["target_similarity"] for r in rr])),
                           "mean_subset_similarity":float(np.mean([r["target_similarity"] for r in rr if r["subset_selected"]]))})
    write(out,"audit_counts.csv",["endpoint","label","n","subset_n","mean_similarity","mean_subset_similarity"],counts)
    atomic_json(out/"audit_manifest.json",{"source_run":source.name,"source_hashes":locks,"rules":RULES,
       "code":code_hashes(),"versions":sh.software_versions(),"target_groups":len(profile),"counts":counts,
       "hashes":{f:sha(out/f) for f in ("target_profile.csv","source_weights.csv","audit_counts.csv")},
       "created_utc":now(),"warning":"Target structure profile is transductive. Historical target labels not used to compute weights."})
    print("AUDIT COMPLETE",len(profile),"unique eligible target components",counts,flush=True)

def load(out):
    m=jread(out/"audit_manifest.json")
    if m["code"]!=code_hashes() or m["versions"]!=sh.software_versions() or m["rules"]!=RULES:
        raise ValueError("Code/settings/environment changed after audit")
    eu.verify(out,m["hashes"])
    source=BASE/m["source_run"]
    a,kept,refs,fp,added,locks=inputs(source)
    if locks!=m["source_hashes"]:raise ValueError("Source changed")
    return a,kept,refs,fp,added,read_csv(out/"source_weights.csv"),source

def design(method,seed,ep,kept,added,weight_rows):
    tr=pn_rows(kept,added,ep)
    tab={(r["CAS"],r["component"]):r for r in weight_rows if r["endpoint"]==ep}
    if set(tab)!={(r["CAS"],r["component"]) for r in tr}:raise ValueError("Weight/fit mismatch")
    z=[tab[r["CAS"],r["component"]] for r in tr]
    if any(q["SMILES"]!=r["SMILES"] or q["label"]!=r["label"] for q,r in zip(z,tr)):
        raise ValueError("Weight identity mismatch")
    w=np.array([float(q["weight"]) for q in z]);b=np.array([int(q["subset_selected"])==1 for q in z])
    sim=np.array([float(q["target_similarity"]) for q in z])
    if method==CONTROL:idx=np.arange(len(tr));w=np.ones(len(tr))
    elif method==PRIMARY:idx=np.arange(len(tr))
    elif method=="B_target_subset":idx=np.flatnonzero(b);w=np.ones(len(tr))
    elif method=="D_random_subset":
        rng=np.random.default_rng(seed+1000*EPS.index(ep))
        indices=[]
        for lab in (P,N):
            ii=np.array([i for i,r in enumerate(tr) if r["label"]==lab])
            indices.extend(rng.choice(ii,int(b[ii].sum()),replace=False).tolist())
        idx=np.array(sorted(indices));w=np.ones(len(tr))
    else:raise ValueError("Unknown method")
    rr=[tr[i] for i in idx];ww=w[idx]
    def ess(lab):
        a=np.array([v for r,v in zip(rr,ww) if r["label"]==lab]);return float(a.sum()**2/(a@a))
    q={"method":method,"seed":seed,"endpoint":ep,"train_P":sum(r["label"]==P for r in rr),
       "train_N":sum(r["label"]==N for r in rr),"mean_target_similarity":float(sim[idx].mean()),
       "mean_weight_P":float(np.mean([v for r,v in zip(rr,ww) if r["label"]==P])),
       "mean_weight_N":float(np.mean([v for r,v in zip(rr,ww) if r["label"]==N])),
       "min_weight":float(ww.min()),"max_weight":float(ww.max()),"effective_n_P":ess(P),"effective_n_N":ess(N)}
    return rr,ww,q

def fit(method,seed,rows,w,fp,params,threads):
    if method!=PRIMARY:
        return fit_bundle(sh.METHOD,"PN",0.,rows,fp,{},params,seed,threads)
    xx,prep=ob.transform(rows,fp,{},"morgan","svm")
    y=np.array([int(r["label"]==P) for r in rows])
    model=SVC(C=params["C"],kernel=params["kernel"],gamma=params["gamma"],class_weight=params["class_weight"])
    model.fit(xx,y,sample_weight=w)
    return {"pn":{"model":model,"prep":prep,"method":sh.METHOD},"bags":1}

def summary(metrics):
    result=[]
    for method in METHODS:
        result.extend({"method":method,**r} for r in sh.summarize([r for r in metrics if r["method"]==method]))
    return result

def train(out,threads):
    a,kept,refs,fp,added,weights,_=load(out)
    if (out/"training_manifest.json").exists():raise ValueError("Training already locked")
    (out/"models").mkdir(exist_ok=True)
    metrics=[];preds=[];models=[];counts=[]
    # PN SVC is deterministic; A/B/C are repeated only for matching v1.7 seed schema.
    # D has genuine seed variation. No endpoint-specific selection.
    for method in METHODS:
        for seed in SEEDS:
            for ep in EPS:
                tr,w,q=design(method,seed,ep,kept,added,weights);counts.append(q)
                b=fit(method,seed,tr,w,fp,a["params"],threads)
                vv=sh.split_rows(kept,ep,"validation")
                s,sim=sh.score_rows(b,vv,tr,fp)
                t=thresholds(np.array([int(r["label"]==P) for r in vv]),s,sim,
                    a["settings"]["min_ad"],a["settings"]["target_precision"],a["settings"]["min_decisions"],False)
                mm,pp=sh.measure("PN",seed,ep,"validation",tr,vv,s,sim,t,a["settings"],1)
                metrics.append({"method":method,**mm});preds.extend({"method":method,**r} for r in pp)
                path=out/"models"/f"{method}__{seed}__{ep}.joblib"
                joblib.dump(b,path,compress=3)
                models.append({"method":method,"seed":seed,"endpoint":ep,"file":path.relative_to(out).as_posix(),
                               "sha256":sha(path),"threshold":t})
            print("TRAIN",method,seed,flush=True)
    write(out,"training_counts.csv",COUNTS,counts)
    write(out,"validation_metrics.csv",METRICS,metrics)
    write(out,"validation_predictions.csv",PRED,preds)
    write(out,"validation_overall.csv",SUMMARY,summary(metrics))
    files=("training_counts.csv","validation_metrics.csv","validation_predictions.csv","validation_overall.csv")
    atomic_json(out/"training_manifest.json",{"audit_sha256":sha(out/"audit_manifest.json"),
        "models":models,"primary":PRIMARY,"control":CONTROL,"hashes":{f:sha(out/f) for f in files},"created_utc":now()})
    print("TRAIN COMPLETE; fixed primary C vs A, no panel-based selection",flush=True)

def gap_keys(refs):
    # Restrict to explicitly endpoint-not-listed KOSHA entries; unknown domestic
    # identity/availability is NOT treated as an actual endpoint gap.
    by=defaultdict(list)
    for r in refs:
        if (r["eligibility"]!="hold" and r["reference_status"]=="candidate_reference"
            and r["domestic_label"]=="U" and r["domestic_status"]=="endpoint_not_listed"
            and r["reference_label"] in (P,N) and "NITE" in r["reference_source"].split(";")):
            by[r["endpoint"],r["component"]].append(r)
    keys=set()
    for rr in by.values():
        if len({r["reference_label"] for r in rr})!=1:raise ValueError("Gap reference conflict")
        r=min(rr,key=lambda r:r["CAS"]);keys.add((r["endpoint"],r["CAS"],r["component"]))
    return keys

def reference_rows(preds,method,seed,ep,stage,gap):
    base=[r for r in preds if (r["method"],r["seed"],r["endpoint"])==(method,seed,ep)
            and r["reference_label"] in (P,N)]
    if stage=="domestic_gap":
        return [r for r in base if r["stage"]=="semiconductor" and (ep,r["CAS"],r["component"]) in gap]
    return [r for r in base if r["stage"]==stage and int(r["metric_representative"])==1]

def arrays(rr):
    return np.array([int(r["reference_label"]==P) for r in rr],dtype=int),np.array([float(r["score"]) for r in rr])

def gap_metrics(preds,gap,min_ad):
    rows=[]
    for method in METHODS:
        for seed in SEEDS:
            for ep in EPS:
                rr=reference_rows(preds,method,seed,ep,"domestic_gap",gap)
                y,s=arrays(rr);n=len(y);p=int(y.sum());neg=n-p
                d=np.array([r["decision"]=="P" for r in rr],dtype=bool);tp=int(y[d].sum())
                rows.append({"method":method,"seed":seed,"endpoint":ep,"n":n,"P":p,"N":neg,
                    "AUC":float(roc_auc_score(y,s)) if p and neg else "",
                    "AP":float(average_precision_score(y,s)) if p and neg else "",
                    "P_detected":tp,"P_recall":tp/p if p else "",
                    "P_precision":tp/int(d.sum()) if d.any() else "",
                    "coverage":float(d.mean()) if n else "",
                    "AD_fraction":float(np.mean([r["nearest_train_similarity"]>=min_ad for r in rr])) if n else ""})
    return rows

def budget_metrics(preds,gap):
    rows=[]
    for method in METHODS:
        for seed in SEEDS:
            for ep in EPS:
                for stage in ("semiconductor","domestic_gap"):
                    rr=reference_rows(preds,method,seed,ep,stage,gap);y,s=arrays(rr)
                    n=len(y);p=int(y.sum())
                    if not n:continue
                    for fraction in (.1,.2,.3,.5,1.):
                        k=math.ceil(fraction*n);cut=np.sort(s)[-k];above=s>cut;ties=s==cut
                        found=float(y[above].sum()+(k-above.sum())*y[ties].mean())
                        rows.append({"method":method,"seed":seed,"endpoint":ep,"stage":stage,"fraction":fraction,
                            "n":n,"P":p,"N":n-p,"k":k,"expected_P":found,"precision":found/k,
                            "recall":found/p if p else "","enrichment":(found/k)/(p/n) if p else "",
                            "random_expected_P":k*p/n})
    return rows

def paired_bootstrap(preds,gap,stage):
    """Primary C-A; group bootstrap shared across endpoints, fixed fitted scores.
    A/C deterministic seed repetitions are averaged, not independent replicates.
    Weighted Mann-Whitney AUC from P/N score comparisons; omit draws without both classes.
    """
    data={};groups=set();endpoint_status={}
    for ep in EPS:
        tab={}
        for method in (CONTROL,PRIMARY):
            by=defaultdict(list)
            for seed in SEEDS:
                for r in reference_rows(preds,method,seed,ep,stage,gap):
                    by[r["component"],r["CAS"],r["reference_label"]].append(float(r["score"]))
            if any(len(v)!=len(SEEDS) for v in by.values()):raise ValueError("Incomplete seed scores")
            tab[method]={k:float(np.mean(v)) for k,v in by.items()}
        if set(tab[CONTROL])!=set(tab[PRIMARY]):raise ValueError("Paired cohort mismatch")
        keys=sorted(tab[CONTROL]);pos=[k for k in keys if k[2]==P];neg=[k for k in keys if k[2]==N]
        endpoint_status[ep]={"P":len(pos),"N":len(neg)}
        if not pos or not neg:continue
        if len({k[0] for k in keys})!=len(keys):raise ValueError("Duplicate group within endpoint")
        groups.update(k[0] for k in keys)
        kernels=[]
        for method in (CONTROL,PRIMARY):
            a=np.array([tab[method][k] for k in pos])[:,None];b=np.array([tab[method][k] for k in neg])[None,:]
            kernels.append((a>b).astype(float)+.5*(a==b))
        data[ep]=(pos,neg,kernels[1]-kernels[0])
    # Gap may not contain both classes for all endpoints: explicitly report; do not invent macro.
    if len(data)!=len(EPS):
        return {"stage":stage,"status":"incomplete_four_endpoint_classes","endpoint_counts":endpoint_status,
                "macro_delta":None,"ci95":None,"valid_draws":0}
    groups=sorted(groups);idx={g:i for i,g in enumerate(groups)};rng=np.random.default_rng(1801)
    counts=rng.multinomial(len(groups),np.full(len(groups),1/len(groups)),size=BOOT)
    deltas=[];observed=[]
    for ep,(pos,neg,kernel) in data.items():
        cp=counts[:,[idx[k[0]] for k in pos]];cn=counts[:,[idx[k[0]] for k in neg]]
        denom=cp.sum(axis=1)*cn.sum(axis=1)
        numer=np.einsum("bi,ij,bj->b",cp,kernel,cn,optimize=True)
        v=np.full(BOOT,np.nan);np.divide(numer,denom,out=v,where=denom>0)
        deltas.append(v);observed.append(float(kernel.mean()))
    matrix=np.stack(deltas);valid=np.isfinite(matrix).all(axis=0)
    v=matrix[:,valid].mean(axis=0)
    return {"stage":stage,"status":"ok" if len(v) else "no_valid_draws","endpoint_counts":endpoint_status,
            "macro_delta":float(np.mean(observed)),"endpoint_deltas":dict(zip(data,observed)),
            "ci95":np.quantile(v,[.025,.975]).tolist() if len(v) else None,"valid_draws":int(len(v)),
            "groups":len(groups),"warning":"Fixed fitted models; historical panel; no training uncertainty."}

def baseline_parity(preds,source):
    old={}
    for r in read_csv(source/"evaluation_predictions.csv"):
        if r["dataset"]=="echa_added" and r["regime"]=="PN":
            old[(int(r["seed"]),r["endpoint"],r["stage"],r["CAS"],r["component"])]=r
    new={(r["seed"],r["endpoint"],r["stage"],r["CAS"],r["component"]):r for r in preds if r["method"]==CONTROL}
    if set(old)!=set(new):raise ValueError("Baseline v1.7 cohort parity failure")
    maxdiff=0.
    for k,r in new.items():
        q=old[k];diff=abs(float(q["score"])-r["score"]);maxdiff=max(maxdiff,diff)
        if diff>1e-8 or abs(float(q["nearest_train_similarity"])-r["nearest_train_similarity"])>1e-8 or q["decision"]!=r["decision"]:
            raise ValueError("Baseline prediction parity failure: "+str(k))
    return {"n":len(new),"max_abs_score_diff":maxdiff}

def evaluate(out):
    a,kept,refs,fp,added,weights,source=load(out)
    tm=jread(out/"training_manifest.json")
    if tm["audit_sha256"]!=sha(out/"audit_manifest.json"):raise ValueError("Audit changed")
    eu.verify(out,tm["hashes"])
    expected={(m,s,e) for m in METHODS for s in SEEDS for e in EPS}
    if len(tm["models"])!=len(expected) or {(q["method"],q["seed"],q["endpoint"]) for q in tm["models"]}!=expected:
        raise ValueError("Incomplete models")
    if (out/"evaluation_manifest.json").exists():raise ValueError("Evaluation already locked")
    metrics=[];preds=[]
    for q in tm["models"]:
        method,seed,ep=q["method"],q["seed"],q["endpoint"]
        path=out/q["file"]
        if not path.resolve().is_relative_to(out.resolve()) or sha(path)!=q["sha256"]:raise ValueError("Model integrity")
        b=joblib.load(path)
        tr,w,_=design(method,seed,ep,kept,added,weights)
        t=q["threshold"]
        if t["n"] is not None:raise ValueError("Negative decisions prohibited")
        for stage,rs in (("general_evaluation",sh.split_rows(kept,ep,"general_evaluation")),
                         ("semiconductor",[r for r in refs if r["endpoint"]==ep and r["eligibility"]!="hold"])):
            s,sim=sh.score_rows(b,rs,tr,fp)
            mm,pp=sh.measure("PN",seed,ep,stage,tr,rs,s,sim,t,a["settings"],1)
            metrics.append({"method":method,**mm});preds.extend({"method":method,**r} for r in pp)
    parity=baseline_parity(preds,source)
    gap=gap_keys(refs)
    boot=[paired_bootstrap(preds,gap,s) for s in ("semiconductor","domestic_gap")]
    write(out,"evaluation_metrics.csv",METRICS,metrics)
    write(out,"evaluation_predictions.csv",PRED,preds)
    write(out,"evaluation_overall.csv",SUMMARY,summary(metrics))
    write(out,"domestic_gap_metrics.csv",GAP,gap_metrics(preds,gap,a["settings"]["min_ad"]))
    write(out,"budget_metrics.csv",BUDGET,budget_metrics(preds,gap))
    atomic_json(out/"paired_bootstrap.json",{"primary":PRIMARY,"control":CONTROL,"results":boot})
    files=("evaluation_metrics.csv","evaluation_predictions.csv","evaluation_overall.csv","domestic_gap_metrics.csv",
           "budget_metrics.csv","paired_bootstrap.json")
    atomic_json(out/"evaluation_manifest.json",{"training_sha256":sha(out/"training_manifest.json"),
        "baseline_parity":parity,"gap_groups_endpoint_records":len(gap),
        "hashes":{f:sha(out/f) for f in files},"created_utc":now(),
        "warning":"Historical, transductive evaluation; no new independent external test. N is nonclassification candidate; no negative output."})
    print("EVALUATION COMPLETE",parity,boot,flush=True)

def smoke():
    from tempfile import TemporaryDirectory
    from unittest.mock import patch
    with TemporaryDirectory() as tmp:
        root=Path(tmp);local=root/"annex_vi_clp_table_atp23_en.xlsx"
        local.write_bytes(b"synthetic original")
        digest=sha(local)
        p={"excel":str(root/"old_drive"/local.name),"source_sha256":digest}
        with patch.object(eu,"SOURCE_SHA",digest):
            assert resolve_workbook(p,local)==local
            local.write_bytes(b"modified")
            try:resolve_workbook(p,local)
            except ValueError:pass
            else:raise AssertionError("Changed workbook accepted")
    print("SMOKE OK: relocated path and checksum rejection")
    assert np.allclose(midranks([0.,0.,1.,2.]),[.25,.25,.625,.875])
    rr=[{"label":lab,"CAS":str(i),"component":str(i)} for lab in (P,N) for i in range(20)]
    w,b=assign(rr,np.tile(np.linspace(0,1,20),2))
    assert np.isclose(w[:20].mean(),1) and np.isclose(w[20:].mean(),1)
    assert b[:20].sum()==b[20:].sum()==10 and w[0]<w[19]
    r={"CAS":"1","SMILES":"CC","component":"c","eligibility":"ledger_structure_match"}
    r2={**r,"reference_label":P};r3={**r,"reference_label":N}
    assert target_profile([dict(r2,CAS=str(i),component=str(i)) for i in range(5)])==target_profile([dict(r3,CAS=str(i),component=str(i)) for i in range(5)])
    # Exercise the real training and scoring interfaces on synthetic molecules.
    from screening_model import fp_for
    smiles=["CC","CCC","CCCC","CCCCC","CCO","CCCO","CCCCO","CCN","CCCN","CCCCN"]
    f={s:fp_for(s) for s in smiles}
    tr=[{"SMILES":s,"learning_label":P if i<5 else N,"label":P if i<5 else N} for i,s in enumerate(smiles)]
    params={"C":1.,"kernel":"rbf","gamma":"scale","class_weight":"balanced"}
    global_b=fit(CONTROL,42,tr,np.ones(len(tr)),f,params,1)
    weighted_b=fit(PRIMARY,42,tr,np.ones(len(tr)),f,params,1)
    sg,ag=sh.score_rows(global_b,tr,tr,f)
    sw,aw=sh.score_rows(weighted_b,tr,tr,f)
    assert np.allclose(sg,sw,atol=1e-10) and np.allclose(ag,aw)
    # Paired bootstrap: identical A/C scores imply exactly zero delta.
    synth=[]
    for method in (CONTROL,PRIMARY):
        for seed in SEEDS:
            for ep in EPS:
                for i in range(4):
                    synth.append({"method":method,"seed":seed,"endpoint":ep,"stage":"semiconductor",
                        "CAS":str(i),"component":str(i),"reference_label":P if i>=2 else N,
                        "metric_representative":1,"score":float(i)})
    check=paired_bootstrap(synth,set(),"semiconductor")
    assert check["macro_delta"]==0 and check["ci95"]==[0.,0.]
    print("SMOKE OK: ranks, class mass, target-label invariance, SVM parity, paired bootstrap")

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("command",choices=("smoke","audit","train","evaluate"))
    ap.add_argument("--source-run",default="semiconductor_echa_v17_fix")
    ap.add_argument("--run",default="semiconductor_domain_v18")
    ap.add_argument("--threads",type=int,default=2)
    a=ap.parse_args()
    if not re.fullmatch(r"semiconductor_echa_v17(?:_[A-Za-z0-9_-]+)?",a.source_run):ap.error("Use v1.7 source name")
    if not re.fullmatch(r"semiconductor_domain_v18(?:_[A-Za-z0-9_-]+)?",a.run):ap.error("Use v1.8 run name")
    if a.threads<1:ap.error("threads must be positive")
    out=BASE/a.run
    if a.command=="smoke":smoke()
    elif a.command=="audit":audit(BASE/a.source_run,out)
    elif a.command=="train":train(out,a.threads)
    else:evaluate(out)

if __name__=="__main__":main()
