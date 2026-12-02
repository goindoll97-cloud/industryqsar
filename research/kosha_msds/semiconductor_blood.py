"""KM-RET v2.0: hematotoxicity-first evidence audit and auxiliary-task experiment.
Target is repeated-exposure GHS blood/hematopoietic organ classification, NOT leukemia.
No other-organ-only positive is automatically negative. Review before model fitting.
"""
import argparse
import hashlib
import math
import re
from collections import Counter, defaultdict
from pathlib import Path

import joblib
import numpy as np
import torch
from sklearn.svm import SVC
from sklearn.metrics import roc_auc_score, average_precision_score
from rdkit import DataStructs

from collect import write_csv, now
from expand500 import read_csv, sha
from ghs_gap import atomic_json
from screening_model import P,N,thresholds,decision,metric
from graph_benchmark import ad
from nite_evidence import stot_parts, ORGANS
import semiconductor_multitask as mt
import semiconductor_domain as dom
import semiconductor_echa as eu
import semiconductor_holdout as sh

BASE=eu.BASE
BLOOD="blood_stot_re"
EP="stot_re"
GHS=list(sh.EPS)
ORG=["organ_"+k for k in ORGANS if k!="blood_hematopoietic"]
ASSAYS={
    "ames":r"\b(?:Ames(?:\s+test)?|bacterial reverse mutation(?:\s+test)?|reverse mutation test[s]?\s+(?:using|in)\s+bacteria)\b",
    "chromosome_aberration":r"\bchromosom(?:e|al)\s+aberration(?:\s+(?:test|assay)s?)?\b",
    "micronucleus":r"\bmicronucleus(?:\s+(?:test|assay)s?)?\b",
    "gene_mutation":r"\b(?:mammalian cell gene mutation|mouse lymphoma|HPRT)(?:\s+(?:test|assay)s?)?\b",
    "blood_observation":r"\b(?:erythrocytes?|red blood cells?|white blood cells?|leukocytes?|ha?emoglobin|ha?ematocrit|methemoglobin|methaemoglobin|platelets?|bone marrow|ha?ematolog\w+|ha?ematopoiet\w+)\b",
    "tumor_observation":r"\b(?:carcinogenicity (?:test|study)|tumou?rs?|neoplasms?)\b",
    "fertility_observation":r"\b(?:fertility|reproductive performance|mating index|fertility index)\b",
    "development_observation":r"\b(?:developmental toxicity|teratogenicity|malformations?|foetal abnormalities|fetal abnormalities)\b",
}
# broad retrieval only; review must determine test, direction, direct substance, adequacy.
RESULT=r"\b(?:positive|negative|no (?:significant |treatment.related |adverse )?(?:effects?|changes?|increase|decrease|abnormalities|toxicity|findings|tumou?rs?)|increas\w+|decreas\w+|reduc\w+|observed|induced|not observed|not detected)\b"
BLOOD_PATTERN=r"\b(?:blood(?: system| coagulation system)?(?!\s+vessels?)|ha?emal(?: system)?|ha?ematopoietic(?: system)?|ha?ematological(?: system)?|bone marrow)\b"
ASSAY_EP={k:("mutagenicity" if k in ("ames","chromosome_aberration","micronucleus","gene_mutation") else EP if k=="blood_observation" else "carcinogenicity" if k=="tumor_observation" else "reproductive") for k in ASSAYS}
METHODS=("M0_svm","M1_blood_mlp","M2_organs","M3_ghs_organs","M4_assays")
SEEDS=list(sh.SEEDS)
EPOCHS=(5,10,20,40)
MIN_FIT=5
MIN_VAL=2
MIN_AUX=5
WORKBOOK_SHA="e57ac6c4b6d8f105f913c6a94827888920f3605c3869b2f9370d30235bb68789"
RULES={"target":BLOOD,"positive":"explicit blood/hematopoietic STOT-RE category 1/2; exact source identity",
       "negative":"explicit global STOT-RE Not classified candidate or reviewed sufficient blood-specific nonclassification evidence",
       "other_organs":"never automatic target negative","assays":"reviewed direct study results only; not GHS negative labels",
       "methods":list(METHODS),"seeds":SEEDS,"epochs":list(EPOCHS),"min_fit":MIN_FIT,"min_val":MIN_VAL,"min_aux":MIN_AUX,
       "selection":"blood validation ROC-AUC then AP; no panel tuning","primary_contrast":["M4_assays","M3_ghs_organs"],
       "supervised":"masked class-balanced BCE; target half and auxiliaries half for MTL; same target examples once per epoch",
       "workbook_sha":WORKBOOK_SHA}
EVID=["evidence_id","CAS","SMILES","component","split","task","endpoint","candidate_kind","classification",
      "substance_id","fiscal_year","rationale_rows","excerpt","rationale_text"]
REVIEW=["evidence_id","review_label","review_note"]
LABEL=["CAS","SMILES","component","split","task","label","basis","evidence_id"]
MAIN=["CAS","SMILES","component","split","label","basis","evidence_id"]
CURVE=["method","seed","epoch","loss","updates","n_structures"]
RANK=["method","seed","epoch","ROC_AUC","AP"]
METRIC=["method","seed","stage","reference_P","reference_N","ROC_AUC","AP","precision_top_10pct",
        "P_recall_all","P_precision","coverage","AD_fraction","P_threshold","validation_P_support"]
PRED=["method","seed","stage","CAS","SMILES","component","reference_label","score","nearest_train_similarity","decision","reason"]
def write(out,name,fields,rows):write_csv(out/name,fields,rows)
def read(p):return read_csv(p)
def jread(p):return eu.jread(p)
def code_hashes():
    return {n:sha(Path(__file__).with_name(n)) for n in dict.fromkeys(("semiconductor_blood.py","nite_evidence.py","nite_ghs.py")+mt.SOURCES)}
def verify_source(source):
    a,kept,refs,fp,added,locks=dom.inputs(source)
    cfg=jread(BASE/"qsar_dataset_v07"/"dataset_manifest.json")["config"]
    jp=BASE/cfg["nite_run"]/"nite_evidence_labels.csv"
    if sha(jp)!=cfg["sources"]["jp_labels"]:raise ValueError("Frozen NITE labels changed")
    rows=read(jp)
    hashes={r["rationale_sha256"] for r in rows}
    if hashes!={WORKBOOK_SHA}:raise ValueError("Uploaded rationale workbook differs from frozen NITE evidence: "+str(hashes))
    ledger=read(BASE/"qsar_dataset_v07"/"source_candidates.csv")
    # sh.load_audit via dom.inputs already verifies the exact v0.7 ledger hash.
    return a,kept,refs,fp,added,locks,rows,ledger,sha(jp)

def organ_tags(raw):
    parts=stot_parts(raw)
    if not parts:return set()
    tags=set()
    for cat,clause in parts:
        if not clause or re.search(r"\*|\b(?:unknown|unspecified|not applicable)\b",clause,re.I):continue
        if re.search(BLOOD_PATTERN,clause,re.I):tags.add(BLOOD)
        for k,pat in ORGANS.items():
            if k!="blood_hematopoietic" and re.search(pat,clause,re.I):tags.add("organ_"+k)
    return tags

def candidates(txt,pattern):
    # Do not claim that a co-mention proves the direction or test validity.
    ss=re.split(r"(?<=[.!?;])\s+|[\r\n]+",txt)
    return [s.strip() for s in ss if re.search(pattern,s,re.I) and re.search(RESULT,s,re.I)]

def eid(row,task,kind):
    return hashlib.sha256("|".join(str(row[k]) for k in ("CAS","SMILES","component","split","endpoint","substance_id","fiscal_year","rationale_rows")).encode()+("|"+task+"|"+kind).encode()).hexdigest()[:24]

def build(source):
    a,kept,refs,fp,added,locks,jp,ledger,jpsha=verify_source(source)
    # Use frozen exact input molecules and components, not similar structures' labels.
    allrows=kept+added
    identity={}
    for r in allrows+[dict(r,split="semiconductor") for r in refs if r["eligibility"]!="hold"]:
        key=(r["CAS"],r["SMILES"])
        val={k:r[k] for k in ("CAS","SMILES","component","split")}
        if key in identity and identity[key]!=val:raise ValueError("Identity split conflict")
        identity[key]=val
    fit=[r for r in identity.values() if r["split"]=="fit"]
    hold=[r for r in identity.values() if r["split"]!="fit"]
    for k in ("CAS","SMILES","component"):
        if {r[k] for r in fit}&{r[k] for r in hold}:raise ValueError("Cross-split leakage: "+k)
    def fkey(r):return DataStructs.BitVectToBinaryText(fp[r["SMILES"]])
    if {fkey(r) for r in fit}&{fkey(r) for r in hold}:raise ValueError("Cross-split fingerprint overlap")
    index={}
    for r in jp:
        key=(r["CAS"],r["endpoint"])
        if key in index:raise ValueError("Duplicate NITE source key")
        index[key]=r
    allowed=defaultdict(set)
    for r in ledger:
        if r["source"]=="NITE" and r["partition"] not in ("identity_conflict_hold","cross_source_label_conflict_hold"):
            allowed[(r["CAS"],r["SMILES"])].add(r["endpoint"])
    labels=[];ev=[];coverage=[]
    def label(idr,task,lab,basis,id=""):
        labels.append({**idr,"task":task,"label":lab,"basis":basis,"evidence_id":id})
    for r in allrows:
        if r["split"]=="fit" and r["label"] in (P,N):
            label({k:r[k] for k in ("CAS","SMILES","component","split")},r["endpoint"],r["label"],"frozen_GHS")
    for key,idr in sorted(identity.items()):
        blood_state="no_exact_NITE_STOT"
        for ep in sorted(allowed.get(key,set()) & set(GHS)):
            r=index.get((key[0],ep))
            if not r or r["rationale_match"]!="matched" or not r["rationale_text"].strip():continue
            row={**idr,"endpoint":ep,"classification":r["classification_raw"],
                 "substance_id":r["substance_id"],"fiscal_year":r["fiscal_year"],
                 "rationale_rows":r["rationale_rows"],"rationale_text":r["rationale_text"]}
            raw=row["classification"];txt=row["rationale_text"]
            def evidence(task,kind,excerpt):
                ident=eid(row,task,kind)
                ev.append({**row,"task":task,"candidate_kind":kind,"evidence_id":ident,"excerpt":" | ".join(excerpt)})
                return ident
            if ep==EP:
                tags=organ_tags(raw) if r["label_candidate"]==P else set()
                if BLOOD in tags:
                    blood_state="explicit_blood_category"
                    label(idr,BLOOD,P,blood_state,evidence(BLOOD,"explicit_P",[raw]))
                elif r["label_candidate"]==N and re.fullmatch(r"not classified(?: into (?:a |any )?category)?|not in category|not classed",raw.strip(),re.I):
                    blood_state="global_STOT_nonclassification"
                    label(idr,BLOOD,N,blood_state,evidence(BLOOD,"global_N",[raw]))
                else:
                    blood_state="other_organ_or_unknown"
                    # Retrieve potential blood-specific negatives, NOT automatic labels.
                    ex=candidates(txt,ASSAYS["blood_observation"])
                    if ex:evidence(BLOOD,"review_blood_N",ex)
                if idr["split"]=="fit":
                    for task in ORG:
                        if task in tags:label(idr,task,P,"explicit_organ_category")
                        elif blood_state=="global_STOT_nonclassification":label(idr,task,N,"global_STOT_nonclassification")
            if idr["split"]=="fit":
                for task,pat in ASSAYS.items():
                    if ASSAY_EP[task]!=ep:continue
                    ex=candidates(txt,pat)
                    if ex:evidence(task,"review_assay",ex)
        coverage.append({**idr,"blood_source_state":blood_state})
    if len({r["evidence_id"] for r in ev})!=len(ev):raise ValueError("Duplicate evidence IDs")
    return a,fp,identity,labels,ev,coverage,locks,jpsha

def audit(source,out):
    if out.exists() and any(out.iterdir()):raise ValueError("Use fresh run")
    a,fp,identity,labels,ev,coverage,locks,jpsha=build(source)
    out.mkdir(parents=True,exist_ok=True)
    write(out,"base_labels.csv",LABEL,labels);write(out,"evidence_candidates.csv",EVID,ev)
    write(out,"coverage.csv",["CAS","SMILES","component","split","blood_source_state"],coverage)
    write(out,"review.csv",REVIEW,[{"evidence_id":r["evidence_id"],"review_label":"","review_note":""} for r in ev if r["candidate_kind"].startswith("review_")])
    counts=Counter((r["split"],r["task"],r["candidate_kind"]) for r in ev)
    write(out,"evidence_counts.csv",["split","task","candidate_kind","records"],[{"split":s,"task":t,"candidate_kind":k,"records":n} for (s,t,k),n in sorted(counts.items())])
    cs=Counter((r["split"],r["blood_source_state"]) for r in coverage)
    write(out,"blood_coverage_counts.csv",["split","blood_source_state","records"],[{"split":s,"blood_source_state":k,"records":n} for (s,k),n in sorted(cs.items())])
    atomic_json(out/"audit_manifest.json",{"source_run":source.name,"source_locks":locks,"jp_labels_sha":jpsha,
       "rules":RULES,"code":code_hashes(),"versions":mt.versions(),
       "hashes":{n:sha(out/n) for n in ("base_labels.csv","evidence_candidates.csv","coverage.csv","evidence_counts.csv","blood_coverage_counts.csv")},
       "created_utc":now(),"warning":"Candidate evidence, not verified assay outcomes. Review before fitting; no other-organ negatives."})
    print("AUDIT COMPLETE",dict(cs),flush=True)

def load_audit(out):
    m=jread(out/"audit_manifest.json")
    if m["rules"]!=RULES or m["code"]!=code_hashes() or m["versions"]!=mt.versions():raise ValueError("Audit code/environment changed")
    eu.verify(out,m["hashes"])
    a,kept,refs,fp,added,locks=dom.inputs(BASE/m["source_run"])
    if locks!=m["source_locks"]:raise ValueError("Frozen source changed")
    return a,fp,m

def freeze(out):
    a,fp,m=load_audit(out)
    if (out/"freeze_manifest.json").exists():raise ValueError("Already frozen; new run required for revised labels")
    labels=read(out/"base_labels.csv");ev={r["evidence_id"]:r for r in read(out/"evidence_candidates.csv")}
    review=read(out/"review.csv");seen=set()
    expected={k for k,r in ev.items() if r["candidate_kind"].startswith("review_")}
    for r in review:
        k=r["evidence_id"]
        if k not in expected or k in seen:raise ValueError("Unexpected or duplicate review ID")
        seen.add(k);v=r["review_label"].strip().upper()
        if v in ("","HOLD","U"):continue
        e=ev[k]
        if v not in ("P","N") or not r["review_note"].strip():raise ValueError("Reviewed labels require P/N and evidence note")
        if e["candidate_kind"]=="review_blood_N" and v!="N":raise ValueError("Blood-specific review queue accepts N only; positive target requires explicit category")
        if e["candidate_kind"]=="review_assay" and e["split"]!="fit":raise ValueError("Assay reviews must be fit only")
        labels.append({**{k:e[k] for k in ("CAS","SMILES","component","split","task")},
                       "label":P if v=="P" else N,"basis":"reviewed_"+e["candidate_kind"],"evidence_id":e["evidence_id"]})
    if seen!=expected:raise ValueError("Review queue IDs changed")
    # Main target: one reference per component, drop conflicting components.
    g=defaultdict(list)
    for r in labels:
        if r["task"]==BLOOD:g[(r["split"],r["component"])].append(r)
    main=[];conflicts=[]
    for key,rs in sorted(g.items()):
        if len({r["label"] for r in rs})>1:
            conflicts.append({"split":key[0],"component":key[1],"task":BLOOD,"reason":"conflicting_target_labels"})
        else:main.append(min(rs,key=lambda r:(r["CAS"],r["SMILES"])))
    # Only exact structures receive auxiliary labels, no label copy within components.
    aux=defaultdict(list)
    for r in labels:
        if r["task"]!=BLOOD and r["split"]=="fit":aux[(r["SMILES"],r["task"])].append(r)
    clean=[r for r in main if r["split"]=="fit"]
    for key,rs in sorted(aux.items()):
        if len({r["label"] for r in rs})==1:clean.append(min(rs,key=lambda r:r["CAS"]))
        else:conflicts.append({"split":"fit","component":rs[0]["component"],"task":key[1],"reason":"conflicting_aux_labels"})
    counts=Counter((r["task"],r["label"]) for r in clean)
    active={t for t in set(ORG+GHS+list(ASSAYS)) if min(counts[t,P],counts[t,N])>=MIN_AUX}
    methods={"M1_blood_mlp":[BLOOD],"M2_organs":[BLOOD]+sorted(active&set(ORG)),
             "M3_ghs_organs":[BLOOD]+sorted(active&set(ORG+GHS)),
             "M4_assays":[BLOOD]+sorted(active&set(ORG+GHS+list(ASSAYS)))}
    c=Counter((r["split"],r["label"]) for r in main)
    blockers=[]
    for s,minn in (("fit",MIN_FIT),("validation",MIN_VAL)):
        if min(c[s,P],c[s,N])<minn:blockers.append(s+" insufficient blood P/N")
    for t1,t2 in (("M2_organs","M1_blood_mlp"),("M3_ghs_organs","M2_organs"),("M4_assays","M3_ghs_organs")):
        if methods[t1]==methods[t2]:blockers.append(t1+" has no eligible new auxiliary tasks")
    write(out,"primary_cohort.csv",MAIN,main)
    write(out,"fit_task_labels.csv",LABEL,clean)
    write(out,"label_conflicts.csv",["split","component","task","reason"],conflicts)
    write(out,"target_counts.csv",["split","P","N"],[{"split":s,"P":c[s,P],"N":c[s,N]} for s in ("fit","validation","general_evaluation","semiconductor")])
    write(out,"task_counts.csv",["task","P","N","active"],[{"task":t,"P":counts[t,P],"N":counts[t,N],"active":int(t in active or t==BLOOD)} for t in [BLOOD]+ORG+GHS+list(ASSAYS)])
    files=("primary_cohort.csv","fit_task_labels.csv","label_conflicts.csv","target_counts.csv","task_counts.csv")
    atomic_json(out/"freeze_manifest.json",{"audit_sha":sha(out/"audit_manifest.json"),"review_sha":sha(out/"review.csv"),
       "methods":methods,"blockers":blockers,"hashes":{f:sha(out/f) for f in files},"created_utc":now()})
    print("FREEZE",dict(c),"active",sorted(active),"BLOCKERS",blockers,flush=True)

def load_frozen(out,allow_block=False):
    a,fp,m=load_audit(out);f=jread(out/"freeze_manifest.json")
    if f["audit_sha"]!=sha(out/"audit_manifest.json") or f["review_sha"]!=sha(out/"review.csv"):raise ValueError("Frozen review/audit changed")
    eu.verify(out,f["hashes"])
    if f["blockers"] and not allow_block:raise ValueError("TRAIN BLOCKED: "+str(f["blockers"]))
    return a,fp,f,read(out/"primary_cohort.csv"),read(out/"fit_task_labels.csv")

def split(main,stage):return [r for r in main if r["split"]==stage]
def y_of(rows):return np.array([int(r["label"]==P) for r in rows])
def scores(model,method,rows,fp,dev):
    if not rows:return np.array([])
    if method=="M0_svm":return model.decision_function(mt.matrix(rows,fp))
    return mt.predict(model,rows,fp,dev)[:,0]
def stats(y,s):
    return (float(roc_auc_score(y,s)),float(average_precision_score(y,s))) if len(set(y))==2 else ("","")

def train(out,dev,threads):
    a,fp,f,main,labels=load_frozen(out)
    if (out/"models").exists():raise ValueError("Fresh run required")
    (out/"models").mkdir()
    tr=split(main,"fit");vv=split(main,"validation");vy=y_of(vv)
    records=[];curves=[];ranks=[]
    def checkpoint(model,method,seed,epoch,tasks):
        p=out/"models"/f"{method}__{seed}__e{epoch}"
        if method=="M0_svm":p=p.with_suffix(".joblib");joblib.dump(model,p,compress=3)
        else:p=p.with_suffix(".pt");mt.save_net(p,model,tasks,method,seed,epoch)
        s=scores(model,method,vv,fp,dev);auc,ap=stats(vy,s)
        ranks.append({"method":method,"seed":seed,"epoch":epoch,"ROC_AUC":auc,"AP":ap})
        records.append({"method":method,"seed":seed,"epoch":epoch,"tasks":tasks,"file":p.relative_to(out).as_posix(),"sha256":sha(p)})
    for seed in SEEDS:
        model=SVC(C=1.,kernel="rbf",gamma="scale",class_weight="balanced").fit(mt.matrix(tr,fp),y_of(tr))
        checkpoint(model,"M0_svm",seed,0,[BLOOD])
        for method,tasks in f["methods"].items():
            rs=[r for r in labels if r["task"] in tasks];sm=sorted({r["SMILES"] for r in rs})
            ix={s:i for i,s in enumerate(sm)};y=np.full((len(sm),len(tasks)),-1,dtype=np.float32)
            for r in rs:y[ix[r["SMILES"]],tasks.index(r["task"])]=int(r["label"]==P)
            x=torch.from_numpy(mt.matrix([{"SMILES":s} for s in sm],fp)).to(dev)
            yt=torch.from_numpy(y).to(dev);w=torch.from_numpy(mt.class_weights(y)).to(dev)
            task_weight=torch.ones(len(tasks),device=dev)
            if len(tasks)>1:
                task_weight[0]=len(tasks)/2.;task_weight[1:]=len(tasks)/(2.*(len(tasks)-1))
            mt.seed_all(seed);rng=np.random.default_rng(seed);net=mt.Net(len(tasks)).to(dev);opt=mt.optimizer(net)
            for epoch in range(1,max(EPOCHS)+1):
                net.train();total=0.;updates=0
                for ii in mt.batch_indices(len(sm),128,rng):
                    z=net(x[ii]);target=yt[ii].clamp_min(0);known=yt[ii]>=0
                    weights=torch.where(target==1,w[:,1],w[:,0])*task_weight
                    loss=(torch.nn.functional.binary_cross_entropy_with_logits(z,target,reduction="none")*weights*known).mean()
                    if not torch.isfinite(loss):raise ValueError("Nonfinite loss")
                    opt.zero_grad(set_to_none=True);loss.backward();opt.step();total+=float(loss.detach())*len(ii);updates+=1
                curves.append({"method":method,"seed":seed,"epoch":epoch,"loss":total/len(sm),"updates":updates,"n_structures":len(sm)})
                if epoch in EPOCHS:
                    checkpoint(net,method,seed,epoch,tasks)
                    print(method,seed,epoch,"loss",round(total/len(sm),5),flush=True)
    best=[]
    for method in METHODS:
        rows=[]
        for e in ((0,) if method=="M0_svm" else EPOCHS):
            r=[r for r in ranks if r["method"]==method and r["epoch"]==e]
            if len(r)!=len(SEEDS):raise ValueError("Missing seed results")
            rows.append({"method":method,"epoch":e,"ROC_AUC":float(np.mean([x["ROC_AUC"] for x in r])),"AP":float(np.mean([x["AP"] for x in r]))})
        best.append(min(rows,key=lambda r:(-r["ROC_AUC"],-r["AP"],r["epoch"])))
    selected=sorted(best,key=lambda r:(-r["ROC_AUC"],-r["AP"],r["method"]))[0]
    sel={r["method"]:r["epoch"] for r in best};models=[r for r in records if r["epoch"]==sel[r["method"]]]
    sim=ad(vv,tr,fp)
    for r in models:
        model=load_model(out,r,dev);s=scores(model,r["method"],vv,fp,dev)
        r["threshold"]=thresholds(vy,s,sim,.4,.8,10,False)
    write(out,"learning_curves.csv",CURVE,curves);write(out,"checkpoint_validation.csv",RANK,ranks)
    atomic_json(out/"selection.json",{"selected":selected,"per_method":best,"primary_contrast":RULES["primary_contrast"]})
    atomic_json(out/"training_manifest.json",{"freeze_sha":sha(out/"freeze_manifest.json"),"models":models,
       "hashes":{n:sha(out/n) for n in ("learning_curves.csv","checkpoint_validation.csv","selection.json")},
       "created_utc":now(),"device":str(dev),"warning":"Validation selection only; historical panel is exploratory."})
    print("TRAIN COMPLETE",selected,flush=True)

def load_model(out,q,dev):
    path=out/q["file"]
    if not path.resolve().is_relative_to(out.resolve()) or sha(path)!=q["sha256"]:raise ValueError("Model hash mismatch")
    if q["method"]=="M0_svm":return joblib.load(path)
    model,tasks=mt.load_net(path,dev)
    if tasks!=q["tasks"]:raise ValueError("Task mismatch")
    return model

def evaluate(out,dev):
    a,fp,f,main,labels=load_frozen(out);tm=jread(out/"training_manifest.json")
    if tm["freeze_sha"]!=sha(out/"freeze_manifest.json"):raise ValueError("Frozen labels changed")
    eu.verify(out,tm["hashes"])
    if (out/"evaluation_manifest.json").exists():raise ValueError("Evaluation already locked")
    tr=split(main,"fit");metrics=[];preds=[]
    # Score all eligible target structures, including U; metrics use only component-deduplicated reference P/N.
    panel=[r for r in read(out/"coverage.csv") if r["split"]=="semiconductor"]
    refs={(r["CAS"],r["SMILES"]):r for r in split(main,"semiconductor")}
    target=[{**r,"label":refs.get((r["CAS"],r["SMILES"]),{}).get("label","U")} for r in panel]
    for q in tm["models"]:
        method=q["method"];seed=q["seed"];model=load_model(out,q,dev);t=q["threshold"]
        for stage,rs in (("validation",split(main,"validation")),("general_evaluation",split(main,"general_evaluation")),("semiconductor",target)):
            if not rs:continue
            s=scores(model,method,rs,fp,dev);sim=ad(rs,tr,fp);dec=[decision(float(v),float(d),t,.4) for v,d in zip(s,sim)]
            for r,v,d,(p,reason) in zip(rs,s,sim,dec):
                preds.append({"method":method,"seed":seed,"stage":stage,**{k:r[k] for k in ("CAS","SMILES","component")},
                              "reference_label":r["label"],"score":float(v),"nearest_train_similarity":float(d),"decision":p,"reason":reason})
            ix=np.array([i for i,r in enumerate(rs) if r["label"] in (P,N)],dtype=int)
            y=y_of([rs[i] for i in ix]);m={"method":method,"seed":seed,"stage":stage,"reference_P":int(y.sum()),"reference_N":len(y)-int(y.sum()),
                 "P_threshold":t["p"],"validation_P_support":t["p_support"]}
            if len(ix):m.update(metric(y,s[ix],[dec[i][0] for i in ix]),AD_fraction=float(np.mean(sim[ix]>=.4)))
            metrics.append(m)
    write(out,"evaluation_metrics.csv",METRIC,metrics);write(out,"evaluation_predictions.csv",PRED,preds)
    # Paired bootstrap fixed fitted models, average seed scores per component.
    boot=[]
    for stage in ("general_evaluation","semiconductor"):
        by=defaultdict(list);labs={}
        for r in preds:
            if r["stage"]!=stage or r["reference_label"] not in (P,N):continue
            key=r["component"];labs[key]=int(r["reference_label"]==P);by[r["method"],key].append(r["score"])
        keys=sorted(labs);y=np.array([labs[k] for k in keys]);rng=np.random.default_rng(42)
        for proposed,control in [RULES["primary_contrast"],["M2_organs","M1_blood_mlp"],["M3_ghs_organs","M2_organs"],["M4_assays","M0_svm"]]:
            if len(set(y))!=2:continue
            if any(len(by[m,k])!=len(SEEDS) for m in (proposed,control) for k in keys):raise ValueError("Incomplete paired reference scores")
            x=np.array([np.mean(by[proposed,k]) for k in keys]);z=np.array([np.mean(by[control,k]) for k in keys])
            delta=roc_auc_score(y,x)-roc_auc_score(y,z);draws=[]
            for _ in range(5000):
                ii=rng.integers(0,len(y),len(y))
                if len(set(y[ii]))==2:draws.append(roc_auc_score(y[ii],x[ii])-roc_auc_score(y[ii],z[ii]))
            boot.append({"stage":stage,"proposed":proposed,"control":control,"P":int(y.sum()),"N":len(y)-int(y.sum()),
                         "delta":float(delta),"CI95":np.quantile(draws,[.025,.975]).tolist() if draws else None,"valid_draws":len(draws)})
    atomic_json(out/"paired_bootstrap.json",{"results":boot,"warning":"Fixed-fit component bootstrap; small reference samples, not independent external validation."})
    atomic_json(out/"evaluation_manifest.json",{"training_sha":sha(out/"training_manifest.json"),
       "hashes":{n:sha(out/n) for n in ("evaluation_metrics.csv","evaluation_predictions.csv","paired_bootstrap.json")},
       "created_utc":now(),"warning":"U references never treated as negative. Only positive screening/abstain; not a safety classification."})
    print("EVALUATION COMPLETE",flush=True)

def smoke():
    assert BLOOD in organ_tags("Category 1 (blood system, liver)")
    assert BLOOD in organ_tags("Category 1 (liver), Category 2 (haemal system)")
    assert BLOOD not in organ_tags("Category 1 (liver, kidney)")
    assert BLOOD not in organ_tags("Category 2 (blood vessels)")
    assert not organ_tags("Classification not possible")
    assert candidates("The Ames test was negative.",ASSAYS["ames"])
    assert not candidates("Ames test data were unavailable.",ASSAYS["ames"])
    mt.smoke()
    print("BLOOD SMOKE OK",flush=True)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("command",choices=("smoke","audit","freeze","train","evaluate"))
    ap.add_argument("--run",default="semiconductor_blood_v20")
    ap.add_argument("--source-run",default="semiconductor_echa_v17_fix")
    ap.add_argument("--device",choices=("cpu","cuda"),default="cpu")
    ap.add_argument("--threads",type=int,default=4)
    a=ap.parse_args()
    if not re.fullmatch(r"semiconductor_blood_v20(?:_[A-Za-z0-9_-]+)?",a.run):ap.error("Use v2.0 run name")
    if not re.fullmatch(r"semiconductor_echa_v17(?:_[A-Za-z0-9_-]+)?",a.source_run):ap.error("Use v1.7 source")
    if a.threads<1:ap.error("Positive threads required")
    torch.set_num_threads(a.threads)
    if a.device=="cuda" and not torch.cuda.is_available():ap.error("CUDA unavailable")
    dev=torch.device(a.device);out=BASE/a.run
    if a.command=="smoke":smoke()
    elif a.command=="audit":audit(BASE/a.source_run,out)
    elif a.command=="freeze":freeze(out)
    elif a.command=="train":train(out,dev,a.threads)
    else:evaluate(out,dev)
if __name__=="__main__":main()
