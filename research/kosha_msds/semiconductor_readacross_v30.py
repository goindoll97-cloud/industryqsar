"""v3.0: multi-view local analog retrieval and held-group selective prediction."""
import argparse
import ast
import hashlib
import math
import re
from collections import defaultdict
from pathlib import Path
import numpy as np
from rdkit import Chem, DataStructs
import semiconductor_fewshot_v29 as v29

BASE=v29.BASE
PREV=BASE/"semiconductor_fewshot_v29_fix1"
P,N=v29.P,v29.N
LOCK={"audit_manifest.json":"b7d3b8373b74bf97cb36c5f73a53f475409d350c5e37bb93bd70709154a1946d",
      "cv_manifest.json":"4a6a6b5b5807ffcf190ea240652d13d0d1bd186dae0f03d6566f7d6e83a225d9",
      "fixed_manifest.json":"ee60be93589453c201739e72f1fe65a9527d5ebe2a941e11749f19fafe359200"}
METHODS=("E0_Morgan_SVM","E1_SVM_base","R1_Morgan_analog","R2_multiview_analog","R3_motif_analog")
POLICIES=("legacy80","adaptive80","adaptive95")
K=2
RULES={"methods":list(METHODS),"K_per_class":K,"rank":"same v29 27 frozen contexts; no tuning or new split",
       "R1":"Morgan Tanimoto; mean top2 P minus mean top2 N",
       "R2":"equal-weight Morgan/MACCS/physchem similarity; physchem exp(-mean abs train-standardized difference), fit-only preprocessing",
       "R3":"R2 plus 25% Jaccard of frozen v25 motif flags when union nonempty; both absent means no motif contribution",
       "support":"min of R2 mean top2 P and mean top2 N; training-only leave-group-out 10th percentile; >=10 valid and >=2 each label; otherwise no adaptive domain",
       "selective_cv":"rotate three original held folds as disjoint fit/calibration/test, 9 contexts; fit one fold only; separate from 27 ranking contexts",
       "fixed":"fit181, calibration45, general52/reference14; all previously seen",
       "policy":"legacy Morgan >=.4; adaptive R2 support threshold. positive-only empirical precision >=.8 or .95, min10 decisions, both classes in calibration domain (>=2 N for 95); maximize accepted count; no forced labels",
       "warning":"Regulatory classification candidates, not actual toxicity probabilities. Empirical error only, no distribution-free or regulatory guarantee. Motifs not confirmed mechanisms; analog ranking not regulatory read-across dossier. Repeated CV dependent."}
def check_source():
    v29.verify(PREV,LOCK)
    a=v29.jread(PREV/"audit_manifest.json");c=v29.jread(PREV/"cv_manifest.json");f=v29.jread(PREV/"fixed_manifest.json")
    if c["audit_sha"]!=LOCK["audit_manifest.json"] or f["cv_sha"]!=LOCK["cv_manifest.json"]:
        raise ValueError("Prior manifest chain mismatch")
    v29.verify(PREV,c["hashes"]);v29.verify(PREV,f["hashes"])
    # Preserve the original v29 audit byte-for-byte. Only allow exact line-ending
    # equivalence for the imported Python source; all data hashes remain strict.
    v29.verify(PREV,a["hashes"])
    raw=Path(v29.__file__).read_bytes()
    lf=raw.replace(b"\r\n",b"\n")
    code_hashes={kind:hashlib.sha256(b).hexdigest() for kind,b in
                 (("raw",raw),("LF",lf),("CRLF",lf.replace(b"\n",b"\r\n")))}
    matches=[kind for kind,h in code_hashes.items() if h==a["code"]]
    versions=v29.versions()
    mismatch={}
    if a["rules"]!=v29.RULES:mismatch["rules"]="different"
    if not matches:mismatch["code"]={"expected":a["code"],"actual":code_hashes}
    if a["versions"]!=versions:
        mismatch["versions"]={k:{"expected":a["versions"].get(k),"actual":versions.get(k)}
                              for k in sorted(set(a["versions"])|set(versions))
                              if a["versions"].get(k)!=versions.get(k)}
    if a["source_gate"]!=v29.GATE_SHA:mismatch["source_gate"]="different"
    if a["source_training"]!=v29.TRAIN_SHA:mismatch["source_training"]="different"
    if mismatch:
        raise ValueError("Audit lock changed: "+str(mismatch))
    print("V29 AUDIT LOCK OK", "code matching form:", ",".join(matches),
          "versions:", versions,flush=True)
    data=v29.init(v29.SOURCE)
    if data[2]!=a["tasks"]:raise ValueError("Tasks changed")
    fit,aux,tasks,main,panel,fps,bits,base,groups=data
    plan=v29.plan(fit,groups);expected=v29.read(PREV/"fold_membership.csv");actual=[]
    for seed,fold,frac,tr,va,ss,sc in plan:
        for role,rs in (("train",tr),("test",va)):
            actual.extend({"seed":str(seed),"split_seed":str(ss),"split_candidate":str(sc),"fold":str(fold),"fraction":str(frac),"role":role,"CAS":r["CAS"],"group":v29.group(r,groups)} for r in rs)
    if actual!=expected:raise ValueError("Frozen v29 membership mismatch")
    return data,plan,{"expected_code_sha":a["code"],"actual_code_hashes":code_hashes,"matching_forms":matches,"versions":versions}
def motifs():
    # Read literal v25 patterns without importing/executing its pipeline.
    p=Path(__file__).with_name("semiconductor_features_v25.py")
    tree=ast.parse(p.read_text(encoding="utf-8-sig"));rows=None
    for node in tree.body:
        if isinstance(node,ast.Assign) and any(isinstance(t,ast.Name) and t.id=="PATTERNS" for t in node.targets):
            rows=ast.literal_eval(node.value);break
    if rows is None or len(rows)!=17:raise ValueError("Expected 17 frozen v25 motifs")
    out=[(r[0],Chem.MolFromSmarts(r[1])) for r in rows]
    if any(q is None for _,q in out):raise ValueError("Invalid SMARTS")
    return out
def cache_motifs(rs,patterns):
    out={}
    for s in sorted({r["SMILES"] for r in rs}):
        m=Chem.MolFromSmiles(s);out[s]=np.array([m.HasSubstructMatch(q) for _,q in patterns],dtype=bool)
    return out
def tanimoto(a,b):
    # binary vectors, 0/0 is not positive similarity evidence.
    a=np.asarray(a,dtype=float);b=np.asarray(b,dtype=float)
    dot=a@b.T;den=a.sum(1)[:,None]+b.sum(1)[None,:]-dot
    return np.divide(dot,den,out=np.zeros_like(dot),where=den>0)
def physchem(train,query):
    # Base features contain 167 MACCS bits followed by the 20 descriptors.
    # Keep train-varying finite descriptor columns, with train-only imputation/scaling.
    x,q=train[:,167:],query[:,167:]
    keep=np.isfinite(x).any(axis=0);x=x[:,keep];q=q[:,keep]
    if x.shape[1]==0:return np.zeros((len(query),len(train)))
    med=np.nanmedian(np.where(np.isfinite(x),x,np.nan),axis=0)
    x=np.where(np.isfinite(x),x,med);q=np.where(np.isfinite(q),q,med)
    sd=x.std(0);keep=sd>1e-12
    if not keep.any():return np.zeros((len(query),len(train)))
    d=np.abs((q[:,keep][:,None,:]-x[:,keep][None,:,:])/sd[keep]).mean(axis=2)
    return np.exp(-d)
def views(train,query,bits,base,flags):
    x=v29.matrix(train,base);q=v29.matrix(query,base)
    m=tanimoto(v29.matrix(query,bits),v29.matrix(train,bits))
    a=tanimoto(q[:,:167],x[:,:167]);d=physchem(x,q)
    mt=v29.matrix(train,flags);mq=v29.matrix(query,flags);h=tanimoto(mq,mt)
    union=mq.any(1)[:,None]|mt.any(1)[None,:]
    multi=(m+a+d)/3.
    mech=np.where(union,.75*multi+.25*h,multi)
    return m,a,d,h,multi,mech
def analog(sim,y,cas):
    # Stable CAS tie-break; top K per class rather than majority-dominated global kNN.
    pos=np.flatnonzero(y==1);neg=np.flatnonzero(y==0)
    if min(len(pos),len(neg))<K:raise ValueError("Need two analog candidates in each class")
    pp=[];nn=[]
    for s in sim:
        pp.append(sorted(pos,key=lambda i:(-s[i],cas[i]))[:K])
        nn.append(sorted(neg,key=lambda i:(-s[i],cas[i]))[:K])
    pp=np.array(pp);nn=np.array(nn)
    p=np.take_along_axis(sim,pp,axis=1).mean(1);n=np.take_along_axis(sim,nn,axis=1).mean(1)
    return p-n,np.minimum(p,n),pp,nn,p,n
def predict(train,query,bits,base,flags):
    # Preserve v29 training order for SVC score parity; analog ties use CAS separately.
    y=v29.yof(train)
    x=v29.matrix(train,bits);q=v29.matrix(query,bits)
    a,b=v29.prep(v29.matrix(train,base),v29.matrix(query,base))
    scores={METHODS[0]:v29.svm(x,y).decision_function(q),METHODS[1]:v29.svm(a,y).decision_function(b)}
    vv=views(train,query,bits,base,flags);details={}
    for method,s in zip(METHODS[2:],(vv[0],vv[4],vv[5])):
        result=analog(s,y,[r["CAS"] for r in train]);scores[method]=result[0];details[method]=result
    if not all(np.isfinite(s).all() for s in scores.values()):raise ValueError("Nonfinite score")
    return scores,vv[0].max(1),details[METHODS[3]][1],details,vv,train
def support_cut(train,groups,bits,base,flags):
    by=defaultdict(list)
    for r in train:by[v29.group(r,groups)].append(r)
    valid=[];labs=[];skipped=0
    for g,held in sorted(by.items()):
        tr=[r for r in train if v29.group(r,groups)!=g]
        y=v29.yof(tr)
        if min(sum(y==0),sum(y==1))<K:skipped+=len(held);continue
        s=views(tr,held,bits,base,flags)[4]
        support=analog(s,y,[r["CAS"] for r in tr])[1]
        valid.extend(support.tolist());labs.extend(v29.yof(held).tolist())
    eligible=len(valid)>=10 and min(labs.count(0),labs.count(1))>=2
    return (float(np.quantile(valid,.1)) if eligible else None),len(valid),labs.count(0),skipped
def calibrate(y,s,domain,precision,min_neg):
    # Same empirical positive-only screening rule as v28; additional 95% sensitivity.
    p=int(sum(y[domain]==1));n=int(sum(y[domain]==0))
    candidates=[]
    if p>=1 and n>=min_neg:
        for t in np.unique(s[domain]):
            a=domain&(s>=t);k=int(a.sum())
            if k>=10 and float(y[a].mean())>=precision:candidates.append((k,float(t)))
    k,t=max(candidates,default=(0,None))
    acc=domain&(s>=t) if t is not None else np.zeros(len(y),dtype=bool)
    return {"threshold":t,"cal_domain_P":p,"cal_domain_N":n,"cal_accepted":k,
            "cal_accepted_N":int(sum(y[acc]==0)),"cal_precision":float(y[acc].mean()) if k else ""}
def accepted(s,domain,t):
    return domain&(s>=t) if t is not None else np.zeros(len(s),dtype=bool)
def decision_stats(y,acc,domain,sim):
    p=int(sum(y==1));n=len(y)-p;k=int(acc.sum());tp=int(sum(y[acc]==1));fp=k-tp
    base=p/len(y)
    return {"n":len(y),"P":p,"N":n,"domain_n":int(domain.sum()),"accepted":k,"accepted_P":tp,"accepted_N":fp,
            "coverage":k/len(y),"precision":tp/k if k else "",
            "false_discovery_fraction":fp/k if k else "","precision_lift":tp/k-base if k else "",
            "P_recall":tp/p if p else "","N_selected_fraction":fp/n if n else "",
            "AD_lt_0.4_n":int(sum(sim<.4)),"AD_lt_0.4_accepted":int(sum(acc&(sim<.4))),
            "AD_lt_0.4_accepted_N":int(sum(acc&(sim<.4)&(y==0)))}
def domains(sim,support,cut,policy):
    return sim>=.4 if policy=="legacy80" else support>=cut if cut is not None else np.zeros(len(sim),dtype=bool)
def neighbor_rows(query,pred,flags,patterns,aux_index,common):
    scores,sim,support,details,vv,train=pred
    rows=[]
    for method,result in details.items():
        _,_,pp,nn,p,n=result
        for i,r in enumerate(query):
            for lab,ix in ((P,pp[i]),(N,nn[i])):
                for rank,j in enumerate(ix,1):
                    a=train[int(j)];shared=[name for (name,_),b in zip(patterns,flags[r["SMILES"]]&flags[a["SMILES"]]) if b]
                    assays=aux_index.get(a["SMILES"],[])
                    rows.append({**common,"method":method,"query_CAS":r["CAS"],"analog_CAS":a["CAS"],
                        "analog_label":lab,"rank_in_class":rank,"Morgan":float(vv[0][i,j]),"MACCS":float(vv[1][i,j]),
                        "physchem":float(vv[2][i,j]),"motif_jaccard":float(vv[3][i,j]),"composite":float(vv[4][i,j]),
                        "motif_composite":float(vv[5][i,j]),"shared_motifs":";".join(shared),
                        "analog_basis":a.get("basis",""),"analog_evidence_id":a.get("evidence_id",""),
                        "analog_reviewed_assays":";".join(sorted(assays))})
    return rows
def metric_rows(y,pred,common):
    scores,sim,*_=pred;rows=[]
    for m,s in scores.items():rows.extend({**common,"method":m,**r} for r in v29.bins(y,s,sim))
    return rows
def aggregate(rows):
    return v29.aggregate(rows)
def comparison(rows):
    by={(r["method"],r["seed"],r["fold"],r["fraction"],r["band"]):r for r in rows if r["AUC"]!=""};out=[]
    for a,b in ((METHODS[3],METHODS[2]),(METHODS[4],METHODS[3]),(METHODS[3],METHODS[0]),(METHODS[3],METHODS[1])):
        for f in v29.FRACTIONS:
            for band in ("all","AD_lt_0.4","AD_ge_0.4"):
                pairs=[(r,by[(b,*k[1:])]) for k,r in by.items() if k[0]==a and k[3]==f and k[4]==band and (b,*k[1:]) in by]
                if any((u["P"],u["N"])!=(v["P"],v["N"]) for u,v in pairs):raise ValueError("Paired cohort mismatch")
                d=[u["AUC"]-v["AUC"] for u,v in pairs];w=[u["P"]*u["N"] for u,v in pairs]
                out.append({"proposed":a,"control":b,"fraction":f,"band":band,"paired_folds":len(d),
                    "mean_delta_AUC":float(np.mean(d)) if d else "","pair_weighted_delta_AUC":float(np.average(d,weights=w)) if d else "",
                    "mean_delta_AP_N":float(np.mean([u["AP_N"]-v["AP_N"] for u,v in pairs])) if d else "",
                    "within_fold_pairs":sum(w),"wins":sum(x>0 for x in d)})
    return out
def selective(train,cal,test,groups,bits,base,flags,common,stage,labels=None):
    cp=predict(train,cal,bits,base,flags);tp=predict(train,test,bits,base,flags)
    cut,valid,n,skipped=support_cut(train,groups,bits,base,flags)
    yc=v29.yof(cal);ys=labels if labels is not None else v29.yof(test)
    rows=[];preds=[];rules=[]
    for m in METHODS:
        for policy in POLICIES:
            dc=domains(cp[1],cp[2],cut,policy);dt=domains(tp[1],tp[2],cut,policy)
            t=calibrate(yc,cp[0][m],dc,.95 if policy=="adaptive95" else .8,2 if policy=="adaptive95" else 1)
            acc=accepted(tp[0][m],dt,t["threshold"])
            rule={**common,"method":m,"policy":policy,"support_cut":cut,"support_fit_valid":valid,"support_fit_N":n,"support_fit_skipped":skipped,**t}
            rules.append(rule)
            if ys is not None:
                rows.append({**common,"stage":stage,"method":m,"policy":policy,**decision_stats(ys,acc,dt,tp[1])})
            for i,r in enumerate(test):
                preds.append({**common,"stage":stage,"method":m,"policy":policy,"CAS":r["CAS"],"score":float(tp[0][m][i]),
                    "Morgan_max":float(tp[1][i]),"R2_support":float(tp[2][i]),"domain":int(dt[i]),"decision":"P" if acc[i] else "U",
                    "reference_label":r.get("label","")})
    return rows,preds,rules,tp
def check_parity(old,new,stage):
    if set(old)!=set(new):raise ValueError(stage+" baseline key mismatch")
    err=max(abs(old[k]-new[k]) for k in old)
    if err>1e-6:raise ValueError(stage+" baseline score mismatch: "+str(err))
    return {"n":len(old),"max_abs_delta":err}
def run(out):
    if out.exists() and any(out.iterdir()):raise ValueError("Use fresh run; prior outputs preserved")
    (fit,aux,tasks,main,panel,fps,bits,base,groups),plan,source_lock=check_source()
    patterns=motifs();flags=cache_motifs(main+panel,patterns)
    rank=[];metrics=[];neighbors=[];sel=[];sp=[];calrows=[];fixed_metrics=[];fixed_pred=[];retrieval=[]
    prior={(int(r["seed"]),int(r["fold"]),int(r["fraction"]),r["method"],r["CAS"]):float(r["score"])
           for r in v29.read(PREV/"cv_predictions.csv") if r["method"] in METHODS[:2]}
    new={};folds={}
    for seed,fold,f,tr,va,ss,sc in plan:
        common={"seed":seed,"fold":fold,"fraction":f}
        if {v29.group(r,groups) for r in tr}&{v29.group(r,groups) for r in va}:raise ValueError("Group leakage")
        v29.assert_fp_disjoint(tr,va,fps)
        pred=predict(tr,va,bits,base,flags)
        metrics.extend(metric_rows(v29.yof(va),pred,common))
        for m,s in pred[0].items():
            for i,r in enumerate(va):
                rank.append({**common,"method":m,"CAS":r["CAS"],"label":r["label"],"score":float(s[i]),"Morgan_max":float(pred[1][i]),"R2_support":float(pred[2][i])})
                if m in METHODS[:2]:new[seed,fold,f,m,r["CAS"]]=float(s[i])
        if f==100:folds[seed,fold]=va
        print("RANK",seed,fold,f,flush=True)
    parity=check_parity(prior,new,"CV")
    # Each original fold serves once as test, once as calibration and once as fit per seed.
    for seed in v29.SEEDS:
        for fold in (1,2,3):
            test=folds[seed,fold];cal=folds[seed,fold%3+1];tr=folds[seed,(fold+1)%3+1]
            gs=[{v29.group(r,groups) for r in rs} for rs in (tr,cal,test)]
            if any(gs[i]&gs[j] for i,j in ((0,1),(0,2),(1,2))):raise ValueError("Selective group leakage")
            v29.assert_fp_disjoint(tr,cal+test,fps);v29.assert_fp_disjoint(cal,test,fps)
            common={"seed":seed,"fold":fold,"fit_n":len(tr),"cal_n":len(cal),"test_n":len(test)}
            a,b,c,_=selective(tr,cal,test,groups,bits,base,flags,common,"CV_selective")
            sel.extend(a);sp.extend(b);calrows.extend(c)
            print("SELECTIVE",seed,fold,flush=True)
    cal=[r for r in main if r["split"]=="validation"]
    general=[r for r in main if r["split"]=="general_evaluation"]
    query=cal+general+[{**r,"split":"reference"} for r in panel]
    pred=predict(fit,query,bits,base,flags)
    old={(r["stage"],r["method"],r["CAS"]):float(r["score"]) for r in v29.read(PREV/"fixed_predictions.csv") if r["method"] in METHODS[:2]}
    new={}
    for m,s in pred[0].items():
        for i,r in enumerate(query):
            fixed_pred.append({"method":m,"stage":r["split"],"CAS":r["CAS"],"primary_label":r.get("label",""),
               "A_NITE":r.get("test_A_NITE",""),"B1_NTP":r.get("test_B1_NTP",""),"B2_AI_SHIPS":r.get("test_B2_AI_SHIPS",""),
               "score":float(s[i]),"Morgan_max":float(pred[1][i]),"R2_support":float(pred[2][i])})
            if m in METHODS[:2]:new[r["split"],m,r["CAS"]]=float(s[i])
        for st,field,pos,neg in (("validation","label",P,N),("general_evaluation","label",P,N),("A_NITE","test_A_NITE","P","N"),("B1_NTP","test_B1_NTP","P_obs","N_study")):
            ix=[i for i,r in enumerate(query) if r.get(field) in (pos,neg) and r["split"]==(st if field=="label" else "reference")]
            y=np.array([int(query[i][field]==pos) for i in ix]);fixed_metrics.extend({"method":m,"stage":st,**r} for r in v29.bins(y,s[ix],pred[1][ix]))
        ix=[i for i,r in enumerate(query) if r["split"]=="reference"]
        for st,positive in (("B2_AI_SHIPS",[bool(query[i]["test_B2_AI_SHIPS"]) for i in ix]),("observed_not_formal_P",[query[i]["test_A_NITE"]!="P" and (query[i]["test_B1_NTP"]=="P_obs" or bool(query[i]["test_B2_AI_SHIPS"])) for i in ix])):
            for k in (2,3,7):
                retrieval.append({"method":m,"stage":st,"k":k,"pool_n":len(ix),"observed_P":sum(positive),"recall_at_k":v29.recall(s[ix],positive,k),"random_expected":k/len(ix)})
    fixed_parity=check_parity(old,new,"fixed")
    # Annotation only: no actual query assay or auxiliary prediction enters any model.
    aux_index=defaultdict(list)
    for r in aux:
        if r["task"] in ("ames","chromosome_aberration","micronucleus"):
            aux_index[r["SMILES"]].append(r["task"]+":"+r["label"]+":"+r.get("evidence_id",""))
    neighbors=neighbor_rows(query,pred,flags,patterns,aux_index,{"stage":"fixed"})
    common={"seed":0,"fold":0,"fit_n":len(fit),"cal_n":len(cal),"test_n":len(general)}
    a,b,c,_=selective(fit,cal,general,groups,bits,base,flags,common,"general_evaluation")
    sel.extend(a);sp.extend(b);calrows.extend(c)
    # Apply the same frozen calibration rules to reference14 without interpreting NTP outcomes as regulatory N.
    ref=[r for r in query if r["split"]=="reference"];rp=predict(fit,ref,bits,base,flags)
    for rule in c:
        m=rule["method"];policy=rule["policy"];dt=domains(rp[1],rp[2],rule["support_cut"],policy);acc=accepted(rp[0][m],dt,rule["threshold"])
        for i,r in enumerate(ref):
            sp.append({**common,"test_n":len(ref),"stage":"reference","method":m,"policy":policy,"CAS":r["CAS"],"score":float(rp[0][m][i]),
                "Morgan_max":float(rp[1][i]),"R2_support":float(rp[2][i]),"domain":int(dt[i]),"decision":"P" if acc[i] else "U","reference_label":r.get("test_A_NITE","")})
        for st,field,pos,neg in (("A_NITE","test_A_NITE","P","N"),("B1_NTP","test_B1_NTP","P_obs","N_study")):
            ix=[i for i,r in enumerate(ref) if r[field] in (pos,neg)]
            y=np.array([int(ref[i][field]==pos) for i in ix])
            sel.append({**common,"test_n":len(ix),"stage":st,"method":m,"policy":policy,**decision_stats(y,acc[ix],dt[ix],rp[1][ix])})
    # Sum counts, not percentages; repeated records are not independent compounds.
    summary=[]
    for m in METHODS:
        for policy in POLICIES:
            rr=[r for r in sel if r["stage"]=="CV_selective" and r["method"]==m and r["policy"]==policy]
            s={k:sum(r[k] for r in rr) for k in ("n","P","N","domain_n","accepted","accepted_P","accepted_N","AD_lt_0.4_n","AD_lt_0.4_accepted","AD_lt_0.4_accepted_N")}
            k=s["accepted"];summary.append({"method":m,"policy":policy,"folds":len(rr),**s,
                "coverage":k/s["n"],"precision":s["accepted_P"]/k if k else "",
                "precision_lift":s["accepted_P"]/k-s["P"]/s["n"] if k else "",
                "false_discovery_fraction":s["accepted_N"]/k if k else "",
                "P_recall":s["accepted_P"]/s["P"],"N_selected_fraction":s["accepted_N"]/s["N"]})
    files={"cv_rank_predictions.csv":rank,"cv_rank_metrics.csv":metrics,"cv_rank_summary.csv":aggregate(metrics),
       "cv_rank_contrasts.csv":comparison(metrics),"selective_metrics.csv":sel,"selective_predictions.csv":sp,"calibration_rules.csv":calrows,
       "selective_cv_summary.csv":summary,"fixed_rank_predictions.csv":fixed_pred,"fixed_rank_metrics.csv":fixed_metrics,
       "fixed_retrieval.csv":retrieval,"fixed_analog_evidence.csv":neighbors}
    out.mkdir(parents=True,exist_ok=True)
    for n,rows in files.items():v29.write(out/n,rows)
    v29.jwrite(out/"run_manifest.json",{"rules":RULES,"versions":v29.settings(),"prior_locks":LOCK,"source_lock_check":source_lock,
        "code":{p.name:v29.sha(p) for p in (Path(__file__),Path(v29.__file__),Path(__file__).with_name("semiconductor_features_v25.py"))},
        "CV_baseline_parity":parity,"fixed_baseline_parity":fixed_parity,"hashes":{n:v29.sha(out/n) for n in files}})
    print("V30 COMPLETE",flush=True)
def smoke():
    y=np.array([1,1,0,0]);s=np.array([[.9,.7,.4,.2],[.2,.1,.7,.9]])
    score,support,pp,nn,*_=analog(s,y,["a","b","c","d"])
    assert np.allclose(score,[.5,-.65]) and np.allclose(support,[.3,.15])
    assert np.allclose(tanimoto([[1,0],[0,0]],[[1,1],[0,0]]),[[.5,0],[0,0]])
    x=np.zeros((3,187));x[:,167]=[0,1,2];q=x[:1].copy()
    d=physchem(x,q);assert d.shape==(1,3) and d[0,0]==1 and d[0,2]<d[0,1]
    yy=np.array([1]*12+[0]*2);ss=np.arange(14)[::-1].astype(float);domain=np.ones(14,dtype=bool)
    t=calibrate(yy,ss,domain,.95,2);assert t["cal_accepted"]==12
    assert calibrate(yy,ss,np.arange(14)<9,.8,1)["threshold"] is None
    assert not domains(np.zeros(2),np.ones(2),None,"adaptive80").any()
    assert len(motifs())==17
    print("V30 SMOKE OK: analog ranking, missing motifs, descriptors, calibration",flush=True)
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("command",choices=("smoke","run"))
    p.add_argument("--run",default="semiconductor_readacross_v30")
    a=p.parse_args()
    if not re.fullmatch(r"semiconductor_readacross_v30(?:_[A-Za-z0-9_-]+)?",a.run):p.error("Invalid run name")
    if a.command=="smoke":smoke()
    else:run(BASE/a.run)
if __name__=="__main__":main()
