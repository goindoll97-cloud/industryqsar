"""v2.9 fixed few-shot/OOD benchmark. Local TabPFN, no toxicity downloads."""
import argparse
import csv
import hashlib
import importlib.metadata as md
import json
import math
import os
import re
from collections import Counter, defaultdict
from pathlib import Path

os.environ.setdefault("TABPFN_DISABLE_TELEMETRY","1")

import numpy as np
from rdkit import Chem, DataStructs, rdBase
from rdkit.Chem import Descriptors, MACCSkeys, rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
from sklearn.metrics import roc_auc_score, average_precision_score
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/"outputs"/"kosha_msds"
SOURCE=BASE/"semiconductor_integrated_v28"
GATE_SHA="523466e86381575df5fec81279cc57e2283f3977f04cb23c44d713122cf0422c"
TRAIN_SHA="34b9ab2e4f46ddd84a1e1db23c70a0718c904bee30cf3b284b80558778f3a06c"
PKG="6.2.0"
CHECKPOINT="tabpfn-v2.5-classifier-v2.5_default-2.ckpt"
P,N="P_candidate","N_candidate"
TARGET="blood_stot_re"
SEEDS=(42,43,44)
FRACTIONS=(25,50,100)
METHODS=("E0_Morgan_SVM","E1_SVM_base","E1_TabPFN_base","E2_SVM_evidence","E2_TabPFN_evidence")
GEN=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048)
DESC=("MolWt","MolLogP","TPSA","NumHDonors","NumHAcceptors","NumRotatableBonds",
      "HeavyAtomCount","NumHeteroatoms","FractionCSP3","NumAromaticRings","NumAliphaticRings",
      "RingCount","BertzCT","BalabanJ","Chi0v","Chi1v","Kappa1","Kappa2","LabuteASA","MolMR")
RULES={"seeds":list(SEEDS),"fractions":list(FRACTIONS),"methods":list(METHODS),"outer":"3-fold scaffold/component-group CV within frozen fit181; 512 deterministic seeded greedy candidates, choose minimum sum squared fold-size deviations +25*sum squared N-count deviations, subject to >=2 P/N per test and >=4 P/N per train; no score-based split selection; preserve all groups", "aggregation":"report equal-fold and P*N within-fold pair-weighted AUC and paired deltas; never pool raw scores across models fitted on different folds",
       "inner":"3-fold GroupKFold cross-fitting of auxiliary SVM scores; all held groups excluded from every auxiliary task",
       "fraction":"target labels only, nested class-stratified subset within each outer train; full eligible auxiliary pool fixed; no pseudo-labels",
       "base_features":"MACCS 167 + 20 descriptors; train-only median/constant filtering and scaling",
       "evidence_features":"16 frozen auxiliary task SVM margins transformed by tanh, plus availability indicators; min5 per class; no target or study labels as features",
       "pfn":"TabPFN 2.5 synthetic checkpoint; tabpfn 6.2.0; 4 estimators; no tuning",
       "svm":"RBF C=1 gamma=scale class_weight=balanced; E0 raw Morgan2048; E1/E2 standardized common features",
       "primary_contrasts":["E1_TabPFN_base-E1_SVM_base","E2_TabPFN_evidence-E1_TabPFN_base","E2_TabPFN_evidence-E2_SVM_evidence"],
       "scope":"regulatory candidate ranking; fixed external sets previously seen; no independent test or new AD certification",
       "risk":"descriptive positive-priority false discovery fraction vs fraction reviewed; not calibrated probabilities or operational risk"}
def sha(p):
    h=hashlib.sha256()
    with Path(p).open("rb") as f:
        for b in iter(lambda:f.read(1024*1024),b""):h.update(b)
    return h.hexdigest()
def read(p):
    with Path(p).open(encoding="utf-8-sig",newline="") as f:return list(csv.DictReader(f))
def jread(p):
    return json.loads(Path(p).read_text(encoding="utf-8-sig"))
def jwrite(p,d):
    Path(p).write_text(json.dumps(d,indent=2,ensure_ascii=False,allow_nan=False)+"\n",encoding="utf-8")
def write(p,rows,fields=None):
    if not rows and fields is None:raise ValueError("Empty output: "+str(p))
    with Path(p).open("w",encoding="utf-8-sig",newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields or list(rows[0]));w.writeheader();w.writerows(rows)
def verify(root,hashes):
    for n,h in hashes.items():
        p=root/n
        if not p.is_file() or sha(p)!=h:raise ValueError("Missing or modified frozen file: "+str(p))
def versions():
    return {**{p:md.version(p) for p in ("tabpfn","torch","numpy","scikit-learn")}, "rdkit":str(rdBase.rdkitVersion)}
def settings():
    v=versions()
    if v["tabpfn"]!=PKG:raise ValueError("Use tabpfn=="+PKG+" in separate environment")
    return v
def source(src):
    verify(src,{"gate_manifest.json":GATE_SHA,"training_manifest.json":TRAIN_SHA})
    g=jread(src/"gate_manifest.json");tm=jread(src/"training_manifest.json")
    if g["blockers"] or tm["gate_sha"]!=GATE_SHA:raise ValueError("v28 incomplete")
    verify(src,g["hashes"])
    main=read(src/"primary.csv");panel=read(src/"reference.csv");labels=read(src/"fit_labels.csv")
    counts=Counter((r["split"],r["label"]) for r in main)
    if counts!=Counter({("fit",P):169,("fit",N):12,("validation",P):39,("validation",N):6,("general_evaluation",P):43,("general_evaluation",N):9}):
        raise ValueError("Unexpected v28 primary cohort")
    fit=[r for r in main if r["split"]=="fit"]
    aux=[r for r in labels if r["task"]!=TARGET]
    tasks=sorted(set(g["methods"]["D_assays"])-{TARGET})
    if len(tasks)!=16 or set(r["task"] for r in aux)!=set(tasks):raise ValueError("Frozen tasks mismatch")
    if {(r["CAS"],r["SMILES"],r["component"],r["label"]) for r in fit}!={(r["CAS"],r["SMILES"],r["component"],r["label"]) for r in labels if r["task"]==TARGET}:
        raise ValueError("Target fit mismatch")
    if any(r["split"]!="fit" or r["label"] not in (P,N) for r in labels):raise ValueError("Unknown or non-fit label")
    if len({(r["SMILES"],r["task"]) for r in labels})!=len(labels):raise ValueError("Duplicate task input")
    if len(panel)!=14 or len({r["CAS"] for r in panel})!=14 or any(r["status"]!="admitted_provisional" for r in panel):raise ValueError("Reference14 mismatch")
    hold=[r for r in main if r["split"]!="fit"]+panel
    for key in ("CAS","SMILES","component"):
        if {r[key] for r in labels}&{r[key] for r in hold}:raise ValueError("Heldout overlap: "+key)
    if len({r["CAS"] for r in main})!=len(main) or len({r["component"] for r in main})!=len(main):raise ValueError("Primary duplicate")
    return fit,aux,tasks,main,panel
def yof(rs):
    if any(r["label"] not in (P,N) for r in rs):raise ValueError("Non-binary primary label")
    return np.array([int(r["label"]==P) for r in rs],dtype=int)
def arr(fp):
    a=np.zeros(fp.GetNumBits(),dtype=np.float32)
    DataStructs.ConvertToNumpyArray(fp,a);return a
def molecular(rs):
    fps={};bits={};base={};scaff={}
    for s in sorted({r["SMILES"] for r in rs}):
        m=Chem.MolFromSmiles(s)
        if m is None or len(Chem.GetMolFrags(m))!=1 or not any(a.GetAtomicNum()==6 for a in m.GetAtoms()):raise ValueError("Invalid structure")
        fps[s]=GEN.GetFingerprint(m);bits[s]=arr(fps[s])
        vals=[]
        for name in DESC:
            try:v=float(getattr(Descriptors,name)(m))
            except Exception:v=float("nan")
            vals.append(v if math.isfinite(v) else float("nan"))
        base[s]=np.r_[arr(MACCSkeys.GenMACCSKeys(m)),vals].astype(float)
        scaff[s]=MurckoScaffold.MurckoScaffoldSmiles(mol=m,includeChirality=False)
    return fps,bits,base,scaff
def assert_fp_disjoint(train,hold,fps):
    def keys(rs):return {DataStructs.BitVectToBinaryText(fps[r["SMILES"]]) for r in rs}
    if keys(train)&keys(hold):raise ValueError("Exact Morgan fingerprint overlap")
def matrix(rs,cache):
    return np.stack([cache[r["SMILES"]] for r in rs])
def group_map(rs,scaff):
    # Transitive closure across components and nonempty scaffolds; acyclic only component.
    parent={}
    def root(x):
        parent.setdefault(x,x)
        while parent[x]!=x:
            parent[x]=parent[parent[x]];x=parent[x]
        return x
    def join(a,b):
        a,b=root(a),root(b)
        if a!=b:parent[max(a,b)]=min(a,b)
    for r in rs:
        c="C:"+r["component"];root(c);s=scaff[r["SMILES"]]
        if s:join(c,"S:"+s)
    return {r["component"]:root("C:"+r["component"]) for r in rs}
def group(r,groups):return groups[r["component"]]
def svm(x,y):
    if len(set(y))!=2:raise ValueError("Both classes required")
    return SVC(C=1.,kernel="rbf",gamma="scale",class_weight="balanced").fit(x,y)
def aux_features(train_aux,query,tasks,bits):
    # Each task predicts only from structures and its own fit labels. Missing support is explicit.
    x=matrix(query,bits);z=np.zeros((len(query),2*len(tasks)),dtype=float);audit=[]
    for j,t in enumerate(tasks):
        rr=[r for r in train_aux if r["task"]==t]
        p=sum(r["label"]==P for r in rr);n=len(rr)-p;active=min(p,n)>=5
        if active:
            m=svm(matrix(rr,bits),yof(rr));z[:,2*j]=np.tanh(m.decision_function(x));z[:,2*j+1]=1
        audit.append({"task":t,"P":p,"N":n,"active":int(active),"query_n":len(query)})
    return z,audit
def exclude_aux(aux,held,groups):
    blocked={group(r,groups) for r in held}
    kept=[r for r in aux if group(r,groups) not in blocked]
    if blocked & {group(r,groups) for r in kept}:raise ValueError("Aux group leakage")
    return kept
def oof(train,query,aux,tasks,bits,groups):
    gg=np.array([group(r,groups) for r in train])
    if len(set(gg))<3:raise ValueError("Insufficient inner groups")
    z=np.zeros((len(train),2*len(tasks)));seen=np.zeros(len(train),dtype=int);logs=[]
    for f,(_,ix) in enumerate(GroupKFold(3).split(np.zeros(len(train)),groups=gg)):
        held=[train[i] for i in ix]
        a=exclude_aux(aux,held,groups)
        pred,log=aux_features(a,held,tasks,bits);z[ix]=pred;seen[ix]+=1
        logs.extend({"inner":f+1,**r} for r in log)
    if not np.all(seen==1):raise ValueError("OOF coverage mismatch")
    q,log=aux_features(aux,query,tasks,bits)
    logs.extend({"inner":"query",**r} for r in log)
    return z,q,logs
def prep(x,q):
    # No query-driven statistics; omit all-missing/constant columns from training only.
    keep=np.isfinite(x).any(axis=0)
    x=x[:,keep];q=q[:,keep]
    med=np.nanmedian(np.where(np.isfinite(x),x,np.nan),axis=0)
    x=np.where(np.isfinite(x),x,med);q=np.where(np.isfinite(q),q,med)
    keep=np.std(x,axis=0)>1e-12
    if not keep.any():raise ValueError("No varying features")
    scaler=StandardScaler().fit(x[:,keep])
    return scaler.transform(x[:,keep]),scaler.transform(q[:,keep])
def model_path(p):
    p=Path(p).resolve()
    if p.name!=CHECKPOINT or not p.is_file():raise ValueError("Download exact synthetic checkpoint: "+CHECKPOINT)
    return p
def pfn(x,y,q,seed,device,path):
    from tabpfn import TabPFNClassifier
    model=TabPFNClassifier(model_path=path,device=device,n_estimators=4,random_state=seed,fit_mode="low_memory")
    model.fit(x,y)
    out=model.predict_proba(q)[:,list(model.classes_).index(1)]
    if not np.isfinite(out).all():raise ValueError("Nonfinite TabPFN score")
    return out
def predict_all(train,query,aux,tasks,bits,base,groups,seed,device,path):
    y=yof(train);x=matrix(train,bits);q=matrix(query,bits)
    xb,qb=matrix(train,base),matrix(query,base)
    z,zq,logs=oof(train,query,aux,tasks,bits,groups)
    a,b=prep(xb,qb);c,d=prep(np.c_[xb,z],np.c_[qb,zq])
    out={METHODS[0]:svm(x,y).decision_function(q),METHODS[1]:svm(a,y).decision_function(b),
         METHODS[2]:pfn(a,y,b,seed,device,path),METHODS[3]:svm(c,y).decision_function(d),
         METHODS[4]:pfn(c,y,d,seed,device,path)}
    if not all(len(v)==len(query) and np.isfinite(v).all() for v in out.values()):raise ValueError("Invalid prediction")
    return out,logs
def similarity(train,query,fps):
    ff=[fps[r["SMILES"]] for r in train]
    return np.array([max(DataStructs.BulkTanimotoSimilarity(fps[r["SMILES"]],ff)) for r in query])
def subset(train,fraction,seed):
    # Same nested within-class order for all fractions and all models.
    y=yof(train);rng=np.random.default_rng(seed);idx=[]
    for lab in (0,1):
        k=np.flatnonzero(y==lab);k=rng.permutation(k)
        n=len(k) if fraction==100 else min(len(k),max(2,int(round(len(k)*fraction/100))))
        idx.extend(k[:n])
    return [train[i] for i in sorted(idx)]
def balanced_folds(y,g,seed):
    # Partition whole transitive groups. Search ONLY membership counts and labels.
    # A large group is indivisible. The target size is not a hard requirement.
    keys=sorted(set(g)); members={k:np.flatnonzero(g==k) for k in keys}
    records=[(k,len(members[k]),int(sum(y[members[k]]==0))) for k in keys]
    if len(records)<3:raise ValueError("At least three intact groups required")
    total=len(y);neg=int(sum(y==0));pos=total-neg
    size_target=total/3.;neg_target=neg/3.
    rng=np.random.default_rng(seed);best=None
    for attempt in range(512):
        # Vary order and tie-breaking; prioritize large and minority-bearing groups.
        jitter=rng.uniform(0,8,len(records));minority_weight=(0.,3.,8.,16.)[attempt%4]
        order=sorted(range(len(records)),key=lambda i:-(records[i][1]+minority_weight*records[i][2]+jitter[i]))
        sizes=[0,0,0];ns=[0,0,0];parts=[[],[],[]]
        for i in order:
            k,n,nn=records[i]
            fold_order=rng.permutation(3)
            # Marginal change in the prespecified balance objective.
            f=min(fold_order,key=lambda f:(2*n*(sizes[f]-size_target)+n*n+
                  25*(2*nn*(ns[f]-neg_target)+nn*nn)))
            f=int(f);sizes[f]+=n;ns[f]+=nn;parts[f].append(k)
        ps=[n-nn for n,nn in zip(sizes,ns)]
        if any(min(p,n)<2 or min(pos-p,neg-n)<4 for p,n in zip(ps,ns)):continue
        obj=sum((n-size_target)**2 for n in sizes)+25*sum((n-neg_target)**2 for n in ns)
        score=(obj,max(sizes)-min(sizes),max(ns)-min(ns))
        if best is None or score<best[0]:best=(score,attempt,parts)
    if best is None:raise ValueError("No eligible intact-group split among 512 count-balanced candidates; no silent relaxation")
    _,attempt,parts=best;folds=[]
    for part in parts:
        iv=np.sort(np.concatenate([members[k] for k in part]))
        it=np.flatnonzero(~np.isin(np.arange(total),iv))
        if set(g[it])&set(g[iv]):raise ValueError("Group leakage")
        folds.append((it,iv))
    if not np.array_equal(np.sort(np.concatenate([iv for _,iv in folds])),np.arange(total)):
        raise ValueError("Held-fold coverage mismatch")
    return folds,attempt

def plan(fit,groups):
    g=np.array([group(r,groups) for r in fit]);y=yof(fit);result=[]
    for seed in SEEDS:
        chosen,attempt=balanced_folds(y,g,seed)
        for fold,(it,iv) in enumerate(chosen,1):
            tr=[fit[i] for i in it];va=[fit[i] for i in iv]
            for f in FRACTIONS:
                sub=subset(tr,f,seed*100+fold)
                if len({group(r,groups) for r in sub})<3:raise ValueError("Insufficient groups for OOF")
                # split_seed now equals actual RNG seed; split_candidate records search index.
                result.append((seed,fold,f,sub,va,seed,attempt))
    return result

def metrics(y,s):
    return {"P":int(sum(y)),"N":int(len(y)-sum(y)),"AUC":float(roc_auc_score(y,s)) if len(set(y))==2 else "",
            "AP":float(average_precision_score(y,s)) if len(y) and sum(y)>0 else "",
            "AP_N":float(average_precision_score(1-y,-s)) if len(y) and sum(1-y)>0 else ""}
def bins(y,s,sim):
    for name,mask in (("all",np.ones(len(y),dtype=bool)),("AD_lt_0.4",sim<.4),("AD_ge_0.4",sim>=.4),
                      ("lt_0.2",sim<.2),("0.2_to_0.4",(sim>=.2)&(sim<.4)),
                      ("0.4_to_0.6",(sim>=.4)&(sim<.6)),("0.6_to_0.8",(sim>=.6)&(sim<.8)),("ge_0.8",sim>=.8)):
        if mask.any():yield {"band":name,"n":int(mask.sum()),**metrics(y[mask],s[mask])}
def risk(y,s):
    for frac in (.1,.2,.3,.5,.75,1.):
        k=max(1,math.ceil(frac*len(y)));cut=np.sort(s)[-k];a=s>cut;t=s==cut
        pos=float(y[a].sum()+(k-a.sum())*y[t].mean())
        yield {"requested_fraction":frac,"k":k,"coverage":k/len(y),"positive_precision":pos/k,
               "false_discovery_fraction":1-pos/k,"reference_positive_fraction":float(y.mean())}
def recall(s,positive,k):
    p=np.asarray(positive,dtype=bool);cut=np.sort(s)[-k];a=s>cut;t=s==cut
    return float((p[a].sum()+(k-a.sum())*p[t].mean())/p.sum())
def init(src):
    fit,aux,tasks,main,panel=source(src)
    fps,bits,base,scaff=molecular(main+aux+panel)
    assert_fp_disjoint(fit+aux,[r for r in main if r["split"]!="fit"]+panel,fps)
    groups=group_map(fit+aux,scaff)
    fp_groups=defaultdict(set)
    for r in fit+aux:fp_groups[DataStructs.BitVectToBinaryText(fps[r["SMILES"]])].add(group(r,groups))
    if any(len(v)>1 for v in fp_groups.values()):raise ValueError("Identical fingerprint across scaffold/component groups")
    return fit,aux,tasks,main,panel,fps,bits,base,groups
def audit(src,out):
    if out.exists() and any(out.iterdir()):raise ValueError("Use fresh output run")
    v=settings();fit,aux,tasks,main,panel,fps,bits,base,groups=init(src)
    pp=plan(fit,groups);rows=[];members=[]
    for seed,fold,f,tr,va,split_seed,split_candidate in pp:
        aa=exclude_aux(aux,va,groups);assert_fp_disjoint(tr+aa,va,fps)
        sim=similarity(tr,va,fps)
        rows.append({"seed":seed,"split_seed":split_seed,"split_candidate":split_candidate,"fold":fold,"fraction":f,"train_P":int(yof(tr).sum()),"train_N":int(len(tr)-yof(tr).sum()),
                     "test_P":int(yof(va).sum()),"test_N":int(len(va)-yof(va).sum()),"aux_rows":len(aa),"AD_lt_0.4_n":int((sim<.4).sum()),
                     "train_groups":len({group(r,groups) for r in tr}),"test_groups":len({group(r,groups) for r in va})})
        for role,rs in (("train",tr),("test",va)):
            members.extend({"seed":seed,"split_seed":split_seed,"split_candidate":split_candidate,"fold":fold,"fraction":f,"role":role,"CAS":r["CAS"],"group":group(r,groups)} for r in rs)
    out.mkdir(parents=True,exist_ok=True);write(out/"fold_plan.csv",rows);write(out/"fold_membership.csv",members)
    gc=Counter(group(r,groups) for r in fit)
    print("MAX GROUP",max(gc.values()),"groups",len(gc),flush=True)
    for r in rows:
        if r["fraction"]==100:print("BALANCED FOLD",r["seed"],r["fold"],"test P/N",r["test_P"],r["test_N"],flush=True)
    jwrite(out/"audit_manifest.json",{"rules":RULES,"versions":v,"code":sha(__file__),"source_gate":GATE_SHA,
        "source_training":TRAIN_SHA,"tasks":tasks,"fit_n":len(fit),"aux_n":len(aux),"groups":len(gc),"largest_group_n":max(gc.values()),
        "hashes":{n:sha(out/n) for n in ("fold_plan.csv","fold_membership.csv")}})
    print("AUDIT OK",len(pp),"contexts",len(tasks),"auxiliary tasks",flush=True)
def load_audit(out,src):
    a=jread(out/"audit_manifest.json");verify(out,a["hashes"])
    if a["rules"]!=RULES or a["code"]!=sha(__file__) or a["versions"]!=settings() or a["source_gate"]!=GATE_SHA or a["source_training"]!=TRAIN_SHA:
        raise ValueError("Audit lock changed")
    data=init(src)
    if data[2]!=a["tasks"]:raise ValueError("Tasks changed")
    return data
def aggregate(rows):
    out=[];by=defaultdict(list)
    for r in rows:by[(r["method"],r["fraction"],r["band"])].append(r)
    for (m,f,b),rr in sorted(by.items()):
        valid=[r for r in rr if r["AUC"]!=""]
        out.append({"method":m,"fraction":f,"band":b,"folds_present":len(rr),"folds_both_classes":len(valid),
                    "mean_AUC":float(np.mean([r["AUC"] for r in valid])) if valid else "",
                    "pair_weighted_AUC":float(np.average([r["AUC"] for r in valid],weights=[r["P"]*r["N"] for r in valid])) if valid else "",
                    "within_fold_pairs":sum(r["P"]*r["N"] for r in valid),
                    "mean_AP_same_folds":float(np.mean([r["AP"] for r in valid])) if valid else "",
                    "mean_AP_N_same_folds":float(np.mean([r["AP_N"] for r in valid])) if valid else "",
                    "mean_positive_fraction":float(np.mean([r["P"]/r["n"] for r in valid])) if valid else ""})
    return out
def contrasts(rows):
    lookup={(r["method"],r["seed"],r["fold"],r["fraction"],r["band"]):r for r in rows if r["AUC"]!=""}
    out=[]
    for a,b in ((METHODS[2],METHODS[1]),(METHODS[4],METHODS[2]),(METHODS[4],METHODS[3]),(METHODS[4],METHODS[0])):
        for f in FRACTIONS:
            for band in ("all","AD_lt_0.4","AD_ge_0.4"):
                paired=[(v,lookup[(b,*k[1:])]) for k,v in lookup.items() if k[0]==a and k[3]==f and k[4]==band and (b,*k[1:]) in lookup]
                if any((u["P"],u["N"])!=(v["P"],v["N"]) for u,v in paired):raise ValueError("Contrast cohort mismatch")
                dd=[u["AUC"]-v["AUC"] for u,v in paired];ww=[u["P"]*u["N"] for u,v in paired]
                out.append({"proposed":a,"control":b,"fraction":f,"band":band,"paired_folds":len(dd),
                            "mean_delta_AUC":float(np.mean(dd)) if dd else "",
                            "pair_weighted_delta_AUC":float(np.average(dd,weights=ww)) if dd else "",
                            "within_fold_pairs":sum(ww),"wins":sum(x>0 for x in dd),"ties":sum(x==0 for x in dd)})
    return out
def cv(src,out,path,device):
    if (out/"cv_manifest.json").exists():raise ValueError("CV already frozen")
    fit,aux,tasks,main,panel,fps,bits,base,groups=load_audit(out,src)
    pp=plan(fit,groups);expected=read(out/"fold_membership.csv");actual=[]
    for seed,fold,f,tr,va,split_seed,split_candidate in pp:
        for role,rs in (("train",tr),("test",va)):
            actual.extend({"seed":str(seed),"split_seed":str(split_seed),"split_candidate":str(split_candidate),"fold":str(fold),"fraction":str(f),"role":role,"CAS":r["CAS"],"group":group(r,groups)} for r in rs)
    if actual!=expected:raise ValueError("Fold plan changed")
    preds=[];mm=[];rr=[];logs=[];h=sha(path)
    for seed,fold,f,tr,va,split_seed,split_candidate in pp:
        aa=exclude_aux(aux,va,groups);assert_fp_disjoint(tr+aa,va,fps)
        scores,log=predict_all(tr,va,aa,tasks,bits,base,groups,seed,device,path)
        sim=similarity(tr,va,fps);y=yof(va);common={"seed":seed,"split_seed":split_seed,"split_candidate":split_candidate,"fold":fold,"fraction":f}
        for m,s in scores.items():
            preds.extend({**common,"method":m,"CAS":r["CAS"],"label":r["label"],"score":float(v),"similarity":float(d)} for r,v,d in zip(va,s,sim))
            mm.extend({**common,"method":m,**r} for r in bins(y,s,sim))
            rr.extend({**common,"method":m,**r} for r in risk(y,s))
        logs.extend({**common,**r} for r in log)
        print("CV",seed,fold,f,"complete",flush=True)
    if sha(path)!=h:raise ValueError("Checkpoint changed")
    files={"cv_predictions.csv":preds,"cv_metrics.csv":mm,"cv_summary.csv":aggregate(mm),
           "cv_contrasts.csv":contrasts(mm),"cv_risk_coverage.csv":rr,"cv_aux_support.csv":logs}
    for n,r in files.items():write(out/n,r)
    jwrite(out/"cv_manifest.json",{"audit_sha":sha(out/"audit_manifest.json"),"checkpoint":path.name,"checkpoint_sha":h,
        "device":device,"hashes":{n:sha(out/n) for n in files},"warning":"Repeated folds overlap; means and wins are descriptive, not independent significance tests."})
    print("CV COMPLETE",flush=True)
def fixed(src,out,path,device):
    if (out/"fixed_manifest.json").exists():raise ValueError("Fixed evaluation already frozen")
    fit,aux,tasks,main,panel,fps,bits,base,groups=load_audit(out,src)
    c=jread(out/"cv_manifest.json");verify(out,c["hashes"])
    if c["audit_sha"]!=sha(out/"audit_manifest.json") or c["checkpoint_sha"]!=sha(path) or c["device"]!=device:
        raise ValueError("CV/fixed configuration mismatch")
    query=[r for r in main if r["split"]!="fit"]+[{**r,"split":"reference"} for r in panel]
    scores,logs=predict_all(fit,query,aux,tasks,bits,base,groups,42,device,path)
    sim=similarity(fit,query,fps);preds=[];mm=[];rr=[];ret=[]
    for m,s in scores.items():
        preds.extend({"method":m,"stage":r["split"],"CAS":r["CAS"],"primary_label":r.get("label",""),
                      "A_NITE":r.get("test_A_NITE",""),"B1_NTP":r.get("test_B1_NTP",""),"B2_AI_SHIPS":r.get("test_B2_AI_SHIPS",""),
                      "score":float(v),"similarity":float(d)} for r,v,d in zip(query,s,sim))
        for st,field,pos,neg in (("validation","label",P,N),("general_evaluation","label",P,N),
              ("A_NITE","test_A_NITE","P","N"),("B1_NTP","test_B1_NTP","P_obs","N_study")):
            ix=[i for i,r in enumerate(query) if r.get(field) in (pos,neg) and (r["split"]==st if field=="label" else r["split"]=="reference")]
            y=np.array([int(query[i][field]==pos) for i in ix])
            mm.extend({"method":m,"stage":st,**r} for r in bins(y,s[ix],sim[ix]))
            rr.extend({"method":m,"stage":st,**r} for r in risk(y,s[ix]))
        ix=[i for i,r in enumerate(query) if r["split"]=="reference"]
        for st,positive in (("B2_AI_SHIPS",[bool(query[i]["test_B2_AI_SHIPS"]) for i in ix]),
             ("observed_not_formal_P",[query[i]["test_A_NITE"]!="P" and (query[i]["test_B1_NTP"]=="P_obs" or bool(query[i]["test_B2_AI_SHIPS"])) for i in ix])):
            for k in (2,3,7):
                ret.append({"method":m,"stage":st,"k":k,"pool_n":len(ix),"observed_P":sum(positive),"recall_at_k":recall(s[ix],positive,k),"random_expected":k/len(ix)})
    if sha(path)!=c["checkpoint_sha"]:raise ValueError("Checkpoint changed during evaluation")
    prior=src/"evaluation_predictions.csv"
    parity={"status":"prior_predictions_unavailable"}
    if prior.is_file():
        verify(src,{"evaluation_predictions.csv":"229da1ab6549c422128111cbb332d9d4ffab5e94ac0c752bae6f4c2effe88348"})
        old={(r["stage"],r["CAS"]):float(r["score"]) for r in read(prior) if r["method"]=="A_svm" and r["seed"]=="ensemble"}
        new={(r["stage"],r["CAS"]):r["score"] for r in preds if r["method"]==METHODS[0]}
        if set(old)!=set(new):raise ValueError("Historical baseline cohort mismatch")
        err=max(abs(old[k]-new[k]) for k in old)
        parity={"status":"matched" if err<=1e-6 else "numeric_difference_check_required","n":len(old),"max_abs_score_delta":err}
    files={"fixed_predictions.csv":preds,"fixed_metrics.csv":mm,"fixed_risk_coverage.csv":rr,"fixed_retrieval.csv":ret,"fixed_aux_support.csv":logs}
    for n,r in files.items():write(out/n,r)
    jwrite(out/"fixed_manifest.json",{"cv_sha":sha(out/"cv_manifest.json"),"checkpoint_sha":sha(path),"seed":42,"historical_baseline_parity":parity,
        "hashes":{n:sha(out/n) for n in files},"warning":"Previously seen panel, not independent; fixed original fit181 allows shared scaffolds. No new decision thresholds."})
    print("FIXED COMPLETE",flush=True)
def smoke(path,device):
    settings()
    # Synthetic molecule-group transitivity and task exclusion regression.
    rs=[{"component":"a","SMILES":"s1"},{"component":"b","SMILES":"s2"},{"component":"b","SMILES":"s3"},{"component":"c","SMILES":"s4"}]
    g=group_map(rs,{"s1":"ring1","s2":"ring1","s3":"ring2","s4":"ring2"})
    assert len(set(g.values()))==1 and not exclude_aux(rs,[rs[0]],g)
    gg=np.array(["big"]*73+["g"+str(i) for i in range(108)])
    yy=np.ones(181,dtype=int);yy[[0,1,2,3,73,74,75,76,77,78,79,80]]=0
    folds,_=balanced_folds(yy,gg,42)
    assert max(len(v) for _,v in folds)-min(len(v) for _,v in folds)<=24
    assert all(min(sum(yy[v]==0),sum(yy[v]==1))>=2 for _,v in folds)
    x=np.array([[0.,1.,np.nan],[1.,1.,2.],[2.,1.,4.],[3.,1.,6.]])
    a,b=prep(x,x[:1]);assert a.shape==(4,2) and np.isfinite(b).all()
    rng=np.random.default_rng(42);x=rng.normal(size=(24,6));y=np.array([0,1]*12)
    s=pfn(x,y,x[:3],42,device,path);assert s.shape==(3,) and np.all((s>=0)&(s<=1))
    print("SMOKE OK: group leakage, preprocessing, real local TabPFN inference",flush=True)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("command",choices=("smoke","audit","cv","evaluate"))
    p.add_argument("--run",default="semiconductor_fewshot_v29")
    p.add_argument("--model-path",type=Path,default=ROOT/"data"/"private"/"tabpfn"/CHECKPOINT)
    p.add_argument("--device",choices=("cpu","cuda"),default="cpu")
    a=p.parse_args()
    if not re.fullmatch(r"semiconductor_fewshot_v29(?:_[A-Za-z0-9_-]+)?",a.run):p.error("Invalid run")
    out=BASE/a.run
    if a.command=="audit":audit(SOURCE,out);return
    path=model_path(a.model_path)
    import torch
    torch.set_num_threads(4)
    if a.device=="cuda" and not torch.cuda.is_available():p.error("CUDA unavailable")
    if a.command=="smoke":smoke(path,a.device)
    elif a.command=="cv":cv(SOURCE,out,path,a.device)
    else:fixed(SOURCE,out,path,a.device)
if __name__=="__main__":main()
