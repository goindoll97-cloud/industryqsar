"""v3.1: prespecified robustness checks of v30 motif analog retrieval."""
import argparse
import hashlib
import itertools
import re
from collections import defaultdict
from pathlib import Path
import numpy as np
import semiconductor_readacross_v30 as v30
import semiconductor_fewshot_v29 as v29

BASE=v29.BASE
PREV=BASE/"semiconductor_readacross_v30"
LOCK="235ba346da4701784db798586d2079a109fabe7cfc7da91bc6015577c3ae47de"
R2,R3=v30.METHODS[3:]
PEN="C_penalty_only"
SHARED="C_shared_only"
DRAWS=32
RULES={"scope":"post-v30 exploratory robustness, no independent replication or regulatory guarantee",
 "contexts":"same frozen 27 v29 contexts; no evaluation-based selection",
 "ablation":"remove one of 17 flags from both query and training; recompute Jaccard and union",
 "penalty_only":"if either has any motif, .75*R2, otherwise R2; no shared identity term",
 "shared_only":"if motif Jaccard>0, .75*R2+.25*Jaccard, otherwise R2",
 "random_control":"32 seeded generic Morgan-bit sets per context; 17 distinct bits selected in motif order from 16 closest available bits by absolute train prevalence difference; if nearest set fewer than16 use all; matching approximate; query flags computed structurally; no label or query-based selection",
 "negative_pairs":"enumerate all unordered pairs of N in each outer training fold; hold original 25% P sample and held fold fixed; recompute all train-only features; E0/E1/R2/R3/penalty controls; sensitivity conditional on fixed P and previously inspected data",
 "metrics":"paired within-fold P*N weighted AUC, mean AP_N, same Morgan AD bins; summarize across random draws and N pairs; no inferential p-values from dependent draws",
 "fixed":"same 111 known evaluation molecules; ablation and penalty/shared diagnostics only; not for selecting a model",
 "AD":"v30 selective calibration unchanged and not reestimated here"}
def code_match(p,expected):
    raw=Path(p).read_bytes();lf=raw.replace(b"\r\n",b"\n")
    hashes={k:hashlib.sha256(b).hexdigest() for k,b in (("raw",raw),("LF",lf),("CRLF",lf.replace(b"\n",b"\r\n")))}
    if expected not in hashes.values():raise ValueError("Historical source code mismatch: "+str(p))
    return hashes
def source():
    v29.verify(PREV,{"run_manifest.json":LOCK});m=v29.jread(PREV/"run_manifest.json")
    v29.verify(PREV,m["hashes"])
    if m["rules"]!=v30.RULES or m["versions"]!=v29.versions():raise ValueError("v30 rules or environment changed")
    checks={n:code_match(Path(__file__).with_name(n),h) for n,h in m["code"].items()}
    data,plan,prior=v30.check_source()
    return data,plan,checks
def score(sim,y):
    # Top2 similarity means equal to v30 analog scores, including ties.
    p=sim[:,y==1];n=sim[:,y==0]
    if min(p.shape[1],n.shape[1])<2:raise ValueError("Both classes need >=2 analogs")
    return np.partition(p,-2,axis=1)[:,-2:].mean(1)-np.partition(n,-2,axis=1)[:,-2:].mean(1)
def motif_mix(multi,mt,mq,mode="full"):
    h=v30.tanimoto(mq,mt);union=mq.any(1)[:,None]|mt.any(1)[None,:]
    if mode=="penalty":return np.where(union,.75*multi,multi)
    if mode=="shared":return np.where(h>0,.75*multi+.25*h,multi)
    return np.where(union,.75*multi+.25*h,multi)
def context(train,query,bits,base,flags):
    y=v29.yof(train);xb=v29.matrix(train,bits);qb=v29.matrix(query,bits)
    mt=v29.matrix(train,flags);mq=v29.matrix(query,flags)
    vv=v30.views(train,query,bits,base,flags)
    return y,xb,qb,mt,mq,vv[0].max(1),vv[4],vv[5]
def variants(multi,mt,mq,y,names):
    out={R2:score(multi,y),R3:score(motif_mix(multi,mt,mq),y),
         PEN:score(motif_mix(multi,mt,mq,"penalty"),y),
         SHARED:score(motif_mix(multi,mt,mq,"shared"),y)}
    for j,name in enumerate(names):
        keep=np.arange(len(names))!=j
        out["drop_"+name]=score(motif_mix(multi,mt[:,keep],mq[:,keep]),y)
    return out
def random_bits(x,mt,rng):
    p=x.mean(0);target=mt.mean(0);used=set();ids=[]
    for t in target:
        # Stable sort by distance, randomly sample among closest available candidates.
        order=np.argsort(np.abs(p-t),kind="stable")
        near=[int(i) for i in order if i not in used][:16]
        i=int(rng.choice(near));used.add(i);ids.append(i)
    return np.array(ids)
def bands(y,s,sim,common,method):
    return [{**common,"method":method,**r} for r in v29.bins(y,s,sim) if r["band"] in ("all","AD_lt_0.4","AD_ge_0.4")]
def summary(rows,keys):
    by=defaultdict(list)
    for r in rows:
        if r["AUC"]!="":by[tuple(r[k] for k in keys)].append(r)
    out=[]
    for k,rr in sorted(by.items()):
        w=[r["P"]*r["N"] for r in rr]
        out.append({**dict(zip(keys,k)),"valid_contexts":len(rr),"pairs":sum(w),
                    "pair_weighted_AUC":float(np.average([r["AUC"] for r in rr],weights=w)),
                    "mean_AP_N":float(np.mean([r["AP_N"] for r in rr]))})
    return out
def paired(rows,ref,keys):
    refmap={tuple(r[k] for k in keys):r for r in ref if r["AUC"]!=""}
    result=[]
    for r in rows:
        k=tuple(r[a] for a in keys)
        if r["AUC"]=="" or k not in refmap:continue
        b=refmap[k]
        if (r["P"],r["N"])!=(b["P"],b["N"]):raise ValueError("Paired metric cohort mismatch")
        result.append({**r,"delta_AUC":r["AUC"]-b["AUC"],"delta_AP_N":r["AP_N"]-b["AP_N"]})
    return result
def delta_summary(rows,keys):
    by=defaultdict(list)
    for r in rows:by[tuple(r[k] for k in keys)].append(r)
    out=[]
    for k,rr in sorted(by.items()):
        w=[r["P"]*r["N"] for r in rr]
        out.append({**dict(zip(keys,k)),"valid_contexts":len(rr),"pairs":sum(w),
                    "pair_weighted_delta_AUC":float(np.average([r["delta_AUC"] for r in rr],weights=w)),
                    "mean_delta_AP_N":float(np.mean([r["delta_AP_N"] for r in rr])),
                    "wins":sum(r["delta_AUC"]>1e-12 for r in rr),"ties":sum(abs(r["delta_AUC"])<=1e-12 for r in rr)})
    return out
def fixed_eval(fit,query,bits,base,flags,names):
    y,xb,qb,mt,mq,sim,multi,full=context(fit,query,bits,base,flags)
    scores=variants(multi,mt,mq,y,names);rows=[];preds=[]
    for m,s in scores.items():
        for i,r in enumerate(query):
            preds.append({"method":m,"stage":r["split"],"CAS":r["CAS"],"score":float(s[i]),
                "label":r.get("label",""),"A_NITE":r.get("test_A_NITE",""),"B1_NTP":r.get("test_B1_NTP",""),"Morgan_max":float(sim[i])})
        for st,field,pos,neg in (("validation","label",v29.P,v29.N),("general_evaluation","label",v29.P,v29.N),
              ("A_NITE","test_A_NITE","P","N"),("B1_NTP","test_B1_NTP","P_obs","N_study")):
            ix=[i for i,r in enumerate(query) if r.get(field) in (pos,neg) and r["split"]==(st if field=="label" else "reference")]
            yy=np.array([int(query[i][field]==pos) for i in ix])
            rows.extend(bands(yy,s[ix],sim[ix],{"stage":st},m))
    old={(r["stage"],r["method"],r["CAS"]):float(r["score"]) for r in v29.read(PREV/"fixed_rank_predictions.csv") if r["method"] in (R2,R3)}
    new={(r["stage"],r["method"],r["CAS"]):r["score"] for r in preds if r["method"] in (R2,R3)}
    return rows,preds,v30.check_parity(old,new,"v30 fixed R2/R3")
def pair_experiment(plan,bits,base,flags,fps):
    full={(seed,fold):tr for seed,fold,f,tr,va,ss,sc in plan if f==100}
    metrics=[];members=[];original_scores={}
    old={(int(r["seed"]),int(r["fold"]),r["method"],r["CAS"]):float(r["score"])
        for r in v29.read(PREV/"cv_rank_predictions.csv")
        if int(r["fraction"])==25 and r["method"] in (v30.METHODS[0],v30.METHODS[1],R2,R3)}
    for seed,fold,f,tr,va,ss,sc in plan:
        if f!=25:continue
        pp=[r for r in tr if r["label"]==v29.P]
        nn=sorted([r for r in full[seed,fold] if r["label"]==v29.N],key=lambda r:r["CAS"])
        expected={r["CAS"] for r in tr if r["label"]==v29.N}
        if len(nn)!=8 or len(expected)!=2:raise ValueError("Unexpected frozen minority count")
        for pair_i,pair in enumerate(itertools.combinations(nn,2)):
            target={r["CAS"] for r in pp+list(pair)}
            fit=[r for r in full[seed,fold] if r["CAS"] in target]
            y,xb,qb,mt,mq,sim,multi,mix=context(fit,va,bits,base,flags)
            a,b=v29.prep(v29.matrix(fit,base),v29.matrix(va,base))
            scores={v30.METHODS[0]:v29.svm(xb,y).decision_function(qb),
                    v30.METHODS[1]:v29.svm(a,y).decision_function(b),
                    R2:score(multi,y),R3:score(mix,y),PEN:score(motif_mix(multi,mt,mq,"penalty"),y)}
            common={"seed":seed,"fold":fold,"pair":pair_i,"original_pair":int({r["CAS"] for r in pair}==expected),
                    "train_P":len(pp),"train_N":2}
            members.append({**common,"N1":pair[0]["CAS"],"N2":pair[1]["CAS"]})
            for m,s in scores.items():
                metrics.extend(bands(v29.yof(va),s,sim,common,m))
                if common["original_pair"] and m!=PEN:
                    original_scores.update({(seed,fold,m,r["CAS"]):float(v) for r,v in zip(va,s)})
        print("N-PAIR",seed,fold,math_comb(len(nn),2),"complete",flush=True)
    if len(members)!=252 or sum(r["original_pair"] for r in members)!=9:raise ValueError("Incomplete pair enumeration")
    return metrics,members,v30.check_parity(old,original_scores,"original minority pair")
def math_comb(n,k):
    from math import comb
    return comb(n,k)
def pair_summary(rows):
    lookup={(r["seed"],r["fold"],r["pair"],r["method"],r["band"]):r for r in rows if r["AUC"]!=""}
    out=[]
    for control in (v30.METHODS[0],v30.METHODS[1],R2,PEN):
        for band in ("all","AD_lt_0.4"):
            for seed in v29.SEEDS:
                for fold in (1,2,3):
                    dd=[];ap=[];abs_auc=[];orig=None
                    for k,r in lookup.items():
                        if k[0]!=seed or k[1]!=fold or k[3]!=R3 or k[4]!=band:continue
                        b=lookup.get((seed,fold,k[2],control,band))
                        if b is None:continue
                        d=r["AUC"]-b["AUC"];dd.append(d);ap.append(r["AP_N"]-b["AP_N"]);abs_auc.append(r["AUC"])
                        if r["original_pair"]:orig=d
                    if dd:out.append({"seed":seed,"fold":fold,"band":band,"control":control,"valid_pairs":len(dd),
                       "R3_AUC_min":float(min(abs_auc)),"R3_AUC_median":float(np.median(abs_auc)),"R3_AUC_max":float(max(abs_auc)),
                       "delta_min":float(min(dd)),"delta_q05":float(np.quantile(dd,.05)),"delta_median":float(np.median(dd)),
                       "delta_q95":float(np.quantile(dd,.95)),"delta_max":float(max(dd)),"win_fraction":float(np.mean(np.array(dd)>1e-12)),
                       "mean_delta_AP_N":float(np.mean(ap)),"original_pair_delta":orig})
    return out
def run(out):
    if out.exists() and any(out.iterdir()):raise ValueError("Use fresh output")
    (fit,aux,tasks,main,panel,fps,bits,base,groups),plan,checks=source()
    patterns=v30.motifs();names=[n for n,_ in patterns];flags=v30.cache_motifs(main+panel,patterns)
    old={(int(r["seed"]),int(r["fold"]),int(r["fraction"]),r["method"],r["CAS"]):float(r["score"])
         for r in v29.read(PREV/"cv_rank_predictions.csv") if r["method"] in (R2,R3)}
    new={};metrics=[];random=[];matches=[];motif_counts=[]
    for seed,fold,f,tr,va,ss,sc in plan:
        y,xb,qb,mt,mq,sim,multi,full=context(tr,va,bits,base,flags)
        yy=v29.yof(va);common={"seed":seed,"fold":fold,"fraction":f}
        out_scores=variants(multi,mt,mq,y,names)
        for m,s in out_scores.items():
            metrics.extend(bands(yy,s,sim,common,m))
            if m in (R2,R3):new.update({(seed,fold,f,m,r["CAS"]):float(v) for r,v in zip(va,s)})
        for j,n in enumerate(names):
            motif_counts.append({**common,"motif":n,"train_P_present":int(mt[y==1,j].sum()),"train_N_present":int(mt[y==0,j].sum()),
                                 "test_present":int(mq[:,j].sum()),"train_present":int(mt[:,j].sum())})
        for d in range(DRAWS):
            rng=np.random.default_rng(np.random.SeedSequence([310,seed,fold,f,d]))
            ids=random_bits(xb,mt,rng);a=xb[:,ids].astype(bool);b=qb[:,ids].astype(bool)
            s=score(motif_mix(multi,a,b),y)
            random.extend(bands(yy,s,sim,{**common,"draw":d},"generic_Morgan_bits"))
            matches.extend({**common,"draw":d,"motif":n,"bit":int(i),"motif_prevalence":float(mt[:,j].mean()),
                            "bit_prevalence":float(a[:,j].mean()),"abs_gap":float(abs(mt[:,j].mean()-a[:,j].mean()))}
                            for j,(n,i) in enumerate(zip(names,ids)))
        print("ABLATION/RANDOM",seed,fold,f,"complete",flush=True)
    parity=v30.check_parity(old,new,"v30 CV R2/R3")
    r2=[r for r in metrics if r["method"]==R2];r3=[r for r in metrics if r["method"]==R3]
    keys=("seed","fold","fraction","band")
    # Drop minus R3 < 0 means removal lowers AUC; other contrasts are variant minus R2.
    abl=delta_summary(paired(metrics,r2,keys),("method","fraction","band"))
    drop=delta_summary(paired([r for r in metrics if r["method"].startswith("drop_")],r3,keys),("method","fraction","band"))
    rand=delta_summary(paired(random,r2,keys),("draw","fraction","band"))
    real={(r["fraction"],r["band"]):r["pair_weighted_delta_AUC"] for r in abl if r["method"]==R3}
    rr=[]
    for k,x in sorted(real.items()):
        v=[r["pair_weighted_delta_AUC"] for r in rand if (r["fraction"],r["band"])==k]
        if v:rr.append({"fraction":k[0],"band":k[1],"draws":len(v),"R3_delta":x,
                    "generic_delta_min":float(min(v)),"generic_delta_median":float(np.median(v)),
                    "generic_delta_q95":float(np.quantile(v,.95)),"generic_delta_max":float(max(v)),
                    "generic_ge_R3":sum(t>=x-1e-12 for t in v),"descriptive_percentile":float(np.mean(np.array(v)<x-1e-12))})
    pair,pair_members,pair_parity=pair_experiment(plan,bits,base,flags,fps)
    query=[r for r in main if r["split"]!="fit"]+[{**r,"split":"reference"} for r in panel]
    fm,fp,fpar=fixed_eval(fit,query,bits,base,flags,names)
    files={"ablation_metrics.csv":metrics,"ablation_summary.csv":summary(metrics,("method","fraction","band")),
           "contrasts_vs_R2.csv":abl,"drop_minus_R3.csv":drop,"motif_counts.csv":motif_counts,
           "generic_metrics.csv":random,"generic_matches.csv":matches,"generic_draw_summary.csv":rand,"generic_comparison.csv":rr,
           "negative_pair_metrics.csv":pair,"negative_pair_members.csv":pair_members,"negative_pair_summary.csv":pair_summary(pair),
           "fixed_diagnostics.csv":fm,"fixed_predictions.csv":fp}
    out.mkdir(parents=True,exist_ok=True)
    for n,r in files.items():v29.write(out/n,r)
    v29.jwrite(out/"run_manifest.json",{"rules":RULES,"versions":v29.versions(),"source_v30_manifest":LOCK,
       "historical_code_checks":checks,"code_sha":v29.sha(__file__),"CV_R2_R3_parity":parity,"fixed_R2_R3_parity":fpar,
       "negative_pair_contexts":len(pair_members),"original_pair_parity":pair_parity,"hashes":{n:v29.sha(out/n) for n in files}})
    print("V31 COMPLETE",flush=True)
def smoke():
    y=np.array([1,1,0,0]);multi=np.array([[.8,.6,.5,.3],[.2,.3,.7,.9]])
    mt=np.array([[1,0],[1,0],[0,1],[0,0]],bool);mq=np.array([[1,0],[0,0]],bool)
    f=motif_mix(multi,mt,mq)
    assert np.allclose(f,[[.85,.7,.375,.225],[.15,.225,.525,.9]])
    assert np.allclose(score(multi,y),[.3,-.55])
    assert np.allclose(score(f,y),v30.analog(f,y,["a","b","c","d"])[0])
    assert np.allclose(motif_mix(multi,mt,mq,"penalty")[0],.75*multi[0])
    assert np.allclose(motif_mix(multi,mt,mq,"shared")[1],multi[1])
    rng=np.random.default_rng(42);x=rng.integers(0,2,(12,64));m=rng.integers(0,2,(12,17))
    a=random_bits(x,m,rng);assert len(set(a))==17
    assert math_comb(8,2)==28 and len(v30.motifs())==17
    print("V31 SMOKE OK: motif removal, penalty/shared separation, generic controls, pair enumeration",flush=True)
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("command",choices=("smoke","run"));p.add_argument("--run",default="semiconductor_robustness_v31");a=p.parse_args()
    if not re.fullmatch(r"semiconductor_robustness_v31(?:_[A-Za-z0-9_-]+)?",a.run):p.error("Invalid run name")
    if a.command=="smoke":smoke()
    else:run(BASE/a.run)
if __name__=="__main__":main()
