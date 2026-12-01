"""KM-RET v1.5: semiconductor-domain holdout using frozen v1.3 cohorts.
Only candidate GHS labels; historical industry panel is not a blind external test.
"""
import argparse
import hashlib
import json
import re
from collections import defaultdict, Counter
from pathlib import Path
from packaging.version import Version

import joblib
import numpy as np
from rdkit import Chem, DataStructs, rdBase
from collect import ROOT, valid_cas, write_csv, now
from expand500 import read_csv, sha
from ghs_gap import atomic_json
from qsar_dataset import EPS
from screening_model import P, N, Union, fp_for, scaffold, load_inputs, metric, thresholds, decision
from graph_benchmark import ad
from external_validation_prepare import structure
from all_data_benchmark import fit_bundle, score_bundle

PANEL = ROOT/"data/supplementary/hematotoxicity_v18/dataset_B_semiconductor_249.csv"
METHOD = "morgan_svm"
REGIMES = {"PN":("PN",0.), "PNU25":("PNU",.25)}
SEEDS = (42,43,44)
SPLITS = ("fit","validation","general_evaluation")
COHORT = ["CAS","SMILES","endpoint","label","split","component","scaffold","origin_source","original_component","original_representation_group"]
PURGED = COHORT+["exclusion_reason","representative_CAS","merged_group_size"]
TARGET = ["target_id","CAS","chemical","SMILES","structure_status","process","process_source_ids",
          "process_evidence_level","structure_source","component","scaffold","eligibility","reason"]
REF = TARGET+["endpoint","reference_label","reference_source","reference_status","metric_representative","domestic_status","domestic_label"]
PRED = ["regime","seed","endpoint","stage","CAS","SMILES","component","reference_label","reference_status",
        "metric_representative","score","nearest_train_similarity","decision","reason"]
METRICS = ["regime","seed","endpoint","stage","train_P","train_N","train_U","bags","reference_P","reference_N",
           "reference_status","P_threshold","validation_P_support","AD_fraction","AP","ROC_AUC","positive_fraction",
           "precision_top_10pct","P_recall_all","P_precision","N_precision","coverage","MCC_decided","n_P","n_N_candidate","n_U"]
SUMMARY = ["regime","stage","endpoints_with_both_classes","macro_ROC_AUC","macro_AP",
           "macro_precision_top_10pct","macro_P_recall_all","macro_coverage","macro_AD_fraction"]
KEYS = ("SMILES","connectivity","group","fp","scaffold")

def jread(p):
    return json.loads(p.read_text(encoding="utf-8"))

def checked_inputs(base):
    src=base/"qsar_dataset_v07"; prev=base/"all_data_benchmark_v13"
    v12=base/"optimization_benchmark_v12"/"training_manifest.json"
    m=jread(prev/"training_manifest.json")
    # Distribution metadata may omit leading zeroes (2025.9.5 vs 2025.09.5).
    saved_rdkit=m["versions"]["rdkit"]
    if Version(saved_rdkit)!=Version(rdBase.rdkitVersion):
        raise ValueError(f"Use original v1.3 RDKit version: saved={saved_rdkit}, current={rdBase.rdkitVersion}")
    if sha(v12)!=m["inputs"]["v12_manifest"]:raise ValueError("v1.2 linkage mismatch")
    for f,h in m["hashes"].items():
        if sha(prev/f)!=h:raise ValueError("v1.3 locked output changed: "+f)
    old=jread(v12)["inputs"]["v08"]
    if sha(src/"dataset_manifest.json")!=old["dataset_manifest"] or sha(src/"review_queue.csv")!=old["review"]:
        raise ValueError("v0.7 source or review changed")
    rows,test,review,_=load_inputs(src)
    files=[src/"dataset_manifest.json",src/"source_candidates.csv",src/"evaluation_candidates.csv",
           src/"review_queue.csv",prev/"training_manifest.json",prev/"cohort_audit.csv",
           prev/"pool_partition_audit.csv",v12,PANEL]
    inputs={str(f.relative_to(ROOT)).replace("\\","/"):sha(f) for f in files}
    inputs["script_sha256"]=sha(Path(__file__))
    for name in ("all_data_benchmark.py","optimization_benchmark.py","screening_model.py","graph_benchmark.py",
                 "external_validation_prepare.py","qsar_dataset.py","collect.py","expand500.py","ghs_gap.py"):
        f=Path(__file__).resolve().parent/name
        inputs[f.relative_to(ROOT).as_posix()]=sha(f)
    params=m["params"][METHOD]
    if params!={"C":1.,"kernel":"rbf","gamma":"scale","class_weight":"balanced"}:
        raise ValueError("Unexpected v1.3 Morgan-SVM configuration; protocol fixes the baseline, no tuning")
    settings=m["settings"]
    if (settings["min_ad"],settings["target_precision"],settings["min_decisions"])!=(.4,.8,10):
        raise ValueError("Unexpected v1.3 threshold settings")
    selection=jread(prev/"selection.json")["validation"]
    if (selection["source"],selection["algorithm"])!=("C_combined_PNU25",METHOD):
        raise ValueError("Unexpected v1.3 primary selection")
    return rows,test,review,read_csv(prev/"cohort_audit.csv"),read_csv(prev/"pool_partition_audit.csv"),params,settings,inputs

def fp_hash(f):
    return hashlib.sha256(DataStructs.BitVectToBinaryText(f)).hexdigest()

def join_keys(u,cas,vals):
    node="CAS:"+cas;u.find(node)
    for k in KEYS[:-1]:
        if vals.get(k):u.join(node,k+":"+vals[k])
    return node

def grouping(raw,pool,panel,strict=False):
    """All original ledger rows are bridges, including holds; all 249 CAS are anchors."""
    u=Union();cache={};sc=[]
    for r in raw:
        s=r["SMILES"]
        if s not in cache:cache[s]=(fp_hash(fp_for(s)),scaffold(s))
        fp,ss=cache[s]
        vals={"SMILES":s,"connectivity":r["connectivity"],"group":r["group"],"fp":fp,"scaffold":ss}
        node=join_keys(u,r["CAS"],vals);sc.append((node,ss))
    for r in pool:
        # Preserve all v1.3 exact-token/embedding/component links, even for discarded rows.
        node="CAS:"+r["CAS"]
        u.join(node,"v13_component:"+r["component"])
        u.join(node,"v13_representation:"+r["representation_group"])
        u.join(node,"SMILES:"+r["SMILES"])
    targets=[]
    for r in panel:
        cas=r["CAS"]
        if not valid_cas(cas):raise ValueError("Invalid CAS in fixed panel: "+cas)
        node="CAS:"+cas;u.find(node)
        x={**r,"eligibility":"hold","reason":"","scaffold":""}
        try:
            z=structure(r["SMILES"])
            vals={"SMILES":z["canonical_SMILES"],"connectivity":z["connectivity"],
                  "group":z["group"],"fp":z["fp_sha256"],"scaffold":z["scaffold"]}
            join_keys(u,cas,vals);sc.append((node,z["scaffold"]))
            x.update(SMILES=z["canonical_SMILES"],scaffold=z["scaffold"])
            if r["structure_status"]=="provisional_organic_single_component":
                x.update(eligibility="provisional_structure",reason="")
            else:x["reason"]="original_scope_hold"
        except Exception as e:
            x["reason"]="structure_hold:"+str(e)
        targets.append(x)
    exact={r["CAS"]:u.find("CAS:"+r["CAS"]) for r in raw+panel}
    blocked={exact[r["CAS"]] for r in panel}
    if strict:
        # Extra scaffold isolation only; do not collapse distinct molecules for metrics.
        su=Union()
        for node,ss in sc:
            g=u.find(node);su.find(g)
            if ss:su.join(g,"scaffold:"+ss)
        held={su.find(g) for g in blocked}
        blocked={g for g in set(exact.values()) if su.find(g) in held}
    for r in targets:r["component"]=exact[r["CAS"]]
    return exact,blocked,targets

def references(raw,review,targets,exact):
    reviewed={(r["source"],r["CAS"],r["endpoint"]):r for r in review}
    bycas=defaultdict(list);byep=defaultdict(list);states=defaultdict(set)
    for r in raw:
        bycas[r["CAS"]].append(r)
        ep=r["endpoint"];key=(r["source"],r["CAS"],ep)
        if reviewed.get(key,{}).get("review_status") in ("rejected","excluded"):continue
        if r["label_candidate"] in (P,N,"U"):
            byep[r["CAS"],ep].append(r)
            if r["label_candidate"] in (P,N):
                states[exact[r["CAS"]],ep].add(r["label_candidate"])
    refs=[]
    for r in targets:
        same=bycas[r["CAS"]]
        if r["eligibility"]=="provisional_structure" and same:
            if {q["SMILES"] for q in same}!={r["SMILES"]}:
                r.update(eligibility="hold",reason="CAS_structure_disagreement_with_ledger")
            else:r["eligibility"]="ledger_structure_match"
        if r["eligibility"]=="provisional_structure":
            r["reason"]="no_same_CAS_structure_in_v07; provisional_only"
        for ep in EPS:
            domestic=[q for q in same if q["source"]=="KOSHA" and q["endpoint"]==ep]
            x={**r,"endpoint":ep,"reference_label":"","reference_source":"",
               "reference_status":"structure_hold","metric_representative":0,
               "domestic_status":";".join(sorted({q.get("source_status","") for q in domestic})),
               "domestic_label":";".join(sorted({q["label_candidate"] for q in domestic}))}
            if r["eligibility"]!="hold":
                direct=byep[r["CAS"],ep]
                labels={q["label_candidate"] for q in direct}&{P,N}
                gs=states[r["component"],ep]
                if len(gs)>1 or len(labels)>1:x["reference_status"]="label_conflict_hold"
                elif labels and r["eligibility"]=="ledger_structure_match":
                    label=next(iter(labels))
                    x.update(reference_label=label,reference_status="candidate_reference",
                             reference_source=";".join(sorted({q["source"] for q in direct if q["label_candidate"]==label})))
                elif any(q["label_candidate"]=="U" for q in direct) and not gs:
                    x.update(reference_label="U",reference_status="explicit_unlabeled")
                elif gs:x["reference_status"]="related_group_label_only_hold"
                else:x["reference_status"]="no_eligible_reference"
            refs.append(x)
    groups=defaultdict(list)
    for r in refs:
        if r["reference_status"]=="candidate_reference":groups[r["component"],r["endpoint"]].append(r)
    for rs in groups.values():
        if len({r["reference_label"] for r in rs})!=1:raise ValueError("Conflicting reference group")
        sorted(rs,key=lambda r:(r["CAS"],r["target_id"]))[0]["metric_representative"]=1
    return refs

def deduplicate_cohort(rows):
    """Resolve same-split, same-endpoint duplicates after expanding exact components.
    P/N conflict: hold all. One known label: prefer known over U. Otherwise retain U.
    Deterministic representative, no score-based selection and no new label assignment.
    Cross-split leakage must be checked BEFORE calling this helper.
    """
    by=defaultdict(list)
    for r in rows:by[r["split"],r["endpoint"],r["component"]].append(r)
    kept=[];removed=[]
    for key,rs in sorted(by.items()):
        if len(rs)==1:
            kept.append(rs[0]);continue
        labels={r["label"] for r in rs}&{P,N}
        if len(labels)>1:
            removed.extend({**r,"exclusion_reason":"merged_PN_conflict_hold","representative_CAS":"",
                            "merged_group_size":len(rs)} for r in rs)
            continue
        target=next(iter(labels)) if labels else "U"
        representative=min((r for r in rs if r["label"]==target),
                           key=lambda r:(r["CAS"],r["SMILES"],r.get("origin_source",""),
                                         r.get("original_representation_group",""),r.get("original_component","")))
        kept.append(representative)
        for r in rs:
            if r is representative:continue
            removed.append({**r,"exclusion_reason":"merged_U_superseded" if r["label"]=="U" and target!= "U"
                            else "merged_same_label_duplicate",
                            "representative_CAS":representative["CAS"],"merged_group_size":len(rs)})
    if len(kept)+len(removed)!=len(rows):raise ValueError("Cohort reconciliation failed")
    if len({(r["split"],r["endpoint"],r["component"]) for r in kept})!=len(kept):
        raise ValueError("Residual duplicate cohort component")
    return kept,removed

def build(base,strict):
    raw,test,review,cohort,pool,params,settings,inputs=checked_inputs(base)
    panel=read_csv(PANEL)
    if len(panel)!=249 or len({r["CAS"] for r in panel})!=249:raise ValueError("Original 249-CAS panel required")
    exact,blocked,targets=grouping(raw+test,pool,panel,strict)
    # Reference candidates are derived only from source ledger, not blood toxicity labels or predictions.
    refs=references(raw,review,targets,exact)
    kept=[];purged=[]
    for r in cohort:
        if r["source"]!="C_combined":continue
        if r["label"] not in (P,N,"U"):raise ValueError("Unexpected cohort label")
        x={**r,"original_component":r["component"],"original_representation_group":r["representation_group"],
           "component":exact[r["CAS"]],
           "split":"general_evaluation" if r["split"]=="evaluation" else r["split"]}
        if x["split"] not in SPLITS:raise ValueError("Unexpected cohort split")
        if x["component"] in blocked:
            purged.append({**x,"exclusion_reason":"semiconductor_or_linked_group","representative_CAS":"","merged_group_size":""})
        else:kept.append(x)
    # Do not let deduplication hide any cross-partition leakage.
    assert_disjoint(kept,targets)
    kept,duplicates=deduplicate_cohort(kept)
    purged.extend(duplicates)
    assert_disjoint(kept,targets)
    if len(kept)+len(purged)!=sum(r["source"]=="C_combined" for r in cohort):
        raise ValueError("Full v1.3 cohort reconciliation failed")
    # No new training labels, no resurrection of v1.3 purged records.
    counts=[]
    for split in SPLITS:
        for ep in EPS:
            rs=[r for r in kept if r["split"]==split and r["endpoint"]==ep]
            rm=[r for r in purged if r["split"]==split and r["endpoint"]==ep]
            counts.append({"split":split,"endpoint":ep,"P":sum(r["label"]==P for r in rs),
              "N":sum(r["label"]==N for r in rs),"U":sum(r["label"]=="U" for r in rs),"excluded":len(rm)})
    for ep in EPS:
        rs=[r for r in refs if r["endpoint"]==ep and r["metric_representative"]==1]
        counts.append({"split":"semiconductor_reference","endpoint":ep,"P":sum(r["reference_label"]==P for r in rs),
                       "N":sum(r["reference_label"]==N for r in rs),"U":sum(r["reference_label"]=="U" for r in refs if r["endpoint"]==ep),
                       "excluded":""})
    return kept,purged,targets,refs,counts,params,settings,inputs

def assert_disjoint(kept,targets):
    allsets=[{r["component"] for r in kept if r["split"]==s} for s in SPLITS]+[{r["component"] for r in targets}]
    if any(allsets[i]&allsets[j] for i in range(len(allsets)) for j in range(i+1,len(allsets))):
        raise ValueError("Cross-partition component overlap; stop rather than weaken exclusion")
    cases={r["CAS"] for r in targets}
    if any(r["CAS"] in cases for r in kept):raise ValueError("Panel CAS leakage")

def audit(base,out,strict):
    if out.exists() and any(out.iterdir()):raise ValueError("Use a new --run; audit never overwrites")
    kept,purged,targets,refs,counts,params,settings,inputs=build(base,strict)
    out.mkdir(parents=True,exist_ok=True)
    for f,fields,rs in (("cohort.csv",COHORT,kept),("purged_cohort.csv",PURGED,purged),
                       ("panel_audit.csv",TARGET,targets),("panel_references.csv",REF,refs),
                       ("cohort_counts.csv",["split","endpoint","P","N","U","excluded"],counts)):
        write_csv(out/f,fields,rs)
    files=["cohort.csv","purged_cohort.csv","panel_audit.csv","panel_references.csv","cohort_counts.csv"]
    failures=[r["endpoint"] for r in counts if r["split"]=="fit" and min(r["P"],r["N"],r["U"])<10]
    atomic_json(out/"audit_manifest.json",{"inputs":inputs,"params":params,"settings":settings,
      "strict_scaffold":strict,"versions":software_versions(),"hashes":{f:sha(out/f) for f in files},"fit_class_failure":failures,
      "panel_status":dict(Counter(r["eligibility"] for r in targets)),
      "exclusion_counts":dict(Counter(r["exclusion_reason"] for r in purged)),
      "retained_rows":len(kept),"excluded_rows":len(purged),"created_utc":now(),
      "warning":"Historical panel; selection previously explored. Candidate references only; no independent external claim."})
    for r in counts:print(r)
    print("Panel eligibility",dict(Counter(r["eligibility"] for r in targets)))
    print("Exclusion reasons",dict(Counter(r["exclusion_reason"] for r in purged)))
    if failures:print("TRAIN BLOCKED: insufficient fit class:",failures)

def load_audit(base,out,strict):
    m=jread(out/"audit_manifest.json")
    if strict!=m["strict_scaffold"]:raise ValueError("Use the same --strict-scaffold option")
    # Verify frozen inputs directly, without rerunning data-dependent decisions.
    for path,h in m["inputs"].items():
        p=Path(__file__) if path=="script_sha256" else ROOT/path
        if sha(p)!=h:raise ValueError("Locked source changed: "+path)
    for f,h in m["hashes"].items():
        if sha(out/f)!=h:raise ValueError("Locked audit changed: "+f)
    if m["fit_class_failure"]:raise ValueError("Audit reported insufficient fit classes; do not silently relax")
    if m["versions"]!=software_versions():raise ValueError("Software versions changed since audit")
    kept=read_csv(out/"cohort.csv");targets=read_csv(out/"panel_audit.csv");refs=read_csv(out/"panel_references.csv")
    assert_disjoint(kept,targets)
    if len({(r["split"],r["endpoint"],r["component"]) for r in kept})!=len(kept):
        raise ValueError("Residual duplicate cohort component in locked audit")
    for r in kept:r.update(learning_label=r["label"],label_candidate=r["label"])
    for r in refs:r["metric_representative"]=int(r["metric_representative"])
    fp={s:fp_for(s) for s in sorted({r["SMILES"] for r in kept}|{r["SMILES"] for r in refs if r["eligibility"]!="hold"})}
    return m,kept,refs,fp

def split_rows(kept,ep,split):
    return [r for r in kept if r["endpoint"]==ep and r["split"]==split]

def score_rows(bundle,rows,anchors,fp):
    if not rows:return np.array([]),np.array([])
    s=score_bundle(bundle,rows,fp,{})
    sim=ad(rows,anchors,fp)
    if not np.isfinite(s).all() or not np.isfinite(sim).all():raise ValueError("Nonfinite scores")
    return s,sim

def measure(regime,seed,ep,stage,tr,rows,s,sim,t,settings,bags):
    dec=[decision(float(v),float(a),t,settings["min_ad"]) for v,a in zip(s,sim)]
    preds=[]
    for r,v,a,(d,reason) in zip(rows,s,sim,dec):
        lab=r.get("reference_label",r.get("label",""))
        preds.append({"regime":regime,"seed":seed,"endpoint":ep,"stage":stage,"CAS":r["CAS"],
           "SMILES":r["SMILES"],"component":r["component"],"reference_label":lab,
           "reference_status":r.get("reference_status","candidate_reference"),
           "metric_representative":r.get("metric_representative",1),"score":float(v),
           "nearest_train_similarity":float(a),"decision":d,"reason":reason})
    indices=[i for i,r in enumerate(preds) if r["reference_label"] in (P,N) and r["metric_representative"]==1]
    y=np.array([int(preds[i]["reference_label"]==P) for i in indices],dtype=int)
    result={"regime":regime,"seed":seed,"endpoint":ep,"stage":stage,
       "train_P":sum(r["label"]==P for r in tr),"train_N":sum(r["label"]==N for r in tr),
       "train_U":sum(r["label"]=="U" for r in tr) if regime=="PNU25" else 0,
       "bags":bags,"reference_P":int(y.sum()),"reference_N":len(y)-int(y.sum()),
       "reference_status":"both_classes" if len(set(y))==2 else "single_class" if len(y) else "no_reference",
       "P_threshold":t["p"],"validation_P_support":t["p_support"],
       "AD_fraction":float(np.mean(sim[indices]>=settings["min_ad"])) if indices else ""}
    if indices:result.update(metric(y,s[indices],[dec[i][0] for i in indices]))
    return result,preds

def summarize(metrics):
    result=[]
    for (regime,stage) in sorted({(r["regime"],r["stage"]) for r in metrics}):
        rs=[r for r in metrics if (r["regime"],r["stage"])==(regime,stage)]
        if {(r["seed"],r["endpoint"]) for r in rs}!={(s,e) for s in SEEDS for e in EPS} or len(rs)!=12:
            raise ValueError("Incomplete endpoint/seed results")
        count=sum(all(r["reference_status"]=="both_classes" for r in rs if r["endpoint"]==ep) for ep in EPS)
        row={"regime":regime,"stage":stage,"endpoints_with_both_classes":count}
        for k in ("ROC_AUC","AP","precision_top_10pct","P_recall_all","coverage","AD_fraction"):
            vals=[r.get(k,"") for r in rs]
            # All 4 endpoints must have the metric; never silently use fewer tasks.
            row["macro_"+k]=float(np.mean([float(v) for v in vals])) if all(v!="" and v is not None for v in vals) else ""
        result.append(row)
    return result

def software_versions():
    import sklearn
    return {"rdkit":rdBase.rdkitVersion,"numpy":np.__version__,"scikit-learn":sklearn.__version__,"joblib":joblib.__version__}

def train(base,out,strict,threads):
    m,kept,refs,fp=load_audit(base,out,strict)
    modeldir=out/"models"
    if modeldir.exists() or (out/"training_manifest.json").exists():raise ValueError("Use a fresh audited --run")
    modeldir.mkdir()
    metrics=[];preds=[];models=[]
    for regime,(mode,weak) in REGIMES.items():
        for seed in SEEDS:
            for ep in EPS:
                tr=split_rows(kept,ep,"fit");vv=split_rows(kept,ep,"validation")
                anchors=[r for r in tr if r["label"] in (P,N)]
                bundle=fit_bundle(METHOD,mode,weak,tr,fp,{},m["params"],seed,threads)
                s,sim=score_rows(bundle,vv,anchors,fp)
                y=np.array([int(r["label"]==P) for r in vv])
                t=thresholds(y,s,sim,m["settings"]["min_ad"],m["settings"]["target_precision"],m["settings"]["min_decisions"],False)
                rec,pp=measure(regime,seed,ep,"validation",tr,vv,s,sim,t,m["settings"],bundle["bags"])
                path=modeldir/f"{regime}__{seed}__{ep}.joblib"
                joblib.dump(bundle,path,compress=3)
                models.append({"regime":regime,"seed":seed,"endpoint":ep,"file":path.relative_to(out).as_posix(),
                               "sha256":sha(path),"threshold":t,"bags":bundle["bags"]})
                metrics.append(rec);preds.extend(pp)
            print(regime,seed,"trained",flush=True)
    write_csv(out/"validation_metrics.csv",METRICS,metrics)
    write_csv(out/"validation_predictions.csv",PRED,preds)
    write_csv(out/"validation_overall.csv",SUMMARY,summarize(metrics))
    atomic_json(out/"training_manifest.json",{"audit_sha256":sha(out/"audit_manifest.json"),
        "models":models,"params":m["params"],"settings":m["settings"],"created_utc":now(),
        "hashes":{f:sha(out/f) for f in ("validation_metrics.csv","validation_predictions.csv","validation_overall.csv")},
        "primary":"PNU25","control":"PN","algorithm":METHOD,"versions":software_versions(),
        "warning":"Fixed configurations from prior exploratory v1.3; no tuning or selection on industry data."})

def triage(preds,refs,settings):
    groups=defaultdict(list)
    meta={(r["CAS"],r["endpoint"]):r for r in refs}
    for r in preds:
        if r["stage"]=="semiconductor":groups[r["regime"],r["CAS"],r["endpoint"]].append(r)
    result=[]
    for (regime,cas,ep),rs in sorted(groups.items()):
        if sorted(r["seed"] for r in rs)!=list(SEEDS):raise ValueError("Missing seed prediction")
        r=meta[cas,ep];votes=sum(q["decision"]=="P" for q in rs)
        status=r["reference_status"]
        action=("existing_overseas_positive_domestic_gap" if status=="candidate_reference" and r["reference_label"]==P and r["domestic_label"]=="U" else
                "reference_only" if status=="candidate_reference" else
                "resolve_reference_conflict" if status in ("label_conflict_hold","related_group_label_only_hold") else
                "verify_structure_first" if r["eligibility"]=="provisional_structure" else
                "priority_evidence_review" if votes>=2 else "additional_evidence_needed")
        result.append({"regime":regime,"CAS":cas,"endpoint":ep,"chemical":r["chemical"],"process":r["process"],
                       "reference_status":status,"structure_eligibility":r["eligibility"],
                       "domestic_status":r["domestic_status"],"domestic_label":r["domestic_label"],
                       "mean_score":float(np.mean([q["score"] for q in rs])),
                       "score_sd":float(np.std([q["score"] for q in rs],ddof=1)),
                       "nearest_train_similarity":min(q["nearest_train_similarity"] for q in rs),
                       "P_votes":votes,"action":action})
    # Within endpoint and regime only; no cross-endpoint score comparison.
    by=defaultdict(list)
    for r in result:
        if r["action"]=="priority_evidence_review":by[r["regime"],r["endpoint"]].append(r)
    for rs in by.values():
        for i,r in enumerate(sorted(rs,key=lambda r:(-r["mean_score"],r["CAS"])),1):r["within_endpoint_priority"]=i
    return result

def evaluate(base,out,strict):
    m,kept,refs,fp=load_audit(base,out,strict)
    tm=jread(out/"training_manifest.json")
    if tm["audit_sha256"]!=sha(out/"audit_manifest.json"):raise ValueError("Audit changed")
    for f,h in tm["hashes"].items():
        if sha(out/f)!=h:raise ValueError("Training output changed")
    if tm["params"]!=m["params"] or tm["settings"]!=m["settings"]:raise ValueError("Training configuration changed")
    expected={(r,s,e) for r in REGIMES for s in SEEDS for e in EPS}
    if len(tm["models"])!=len(expected) or {(r["regime"],r["seed"],r["endpoint"]) for r in tm["models"]}!=expected:
        raise ValueError("Incomplete model manifest")
    if (out/"evaluation_manifest.json").exists():raise ValueError("Evaluation already recorded")
    if tm.get("versions")!=software_versions():raise ValueError("Software versions changed")
    metrics=[];preds=[]
    for r in tm["models"]:
        regime,seed,ep=r["regime"],r["seed"],r["endpoint"]
        path=out/r["file"]
        if not path.resolve().is_relative_to(out.resolve()) or sha(path)!=r["sha256"]:raise ValueError("Model integrity mismatch")
        bundle=joblib.load(path) # only locally generated, hash-checked models
        tr=split_rows(kept,ep,"fit");anchors=[q for q in tr if q["label"] in (P,N)]
        t=r["threshold"]
        if t["n"] is not None:raise ValueError("Negative decisions disabled")
        for stage,rs in (("general_evaluation",split_rows(kept,ep,"general_evaluation")),
                         ("semiconductor",[q for q in refs if q["endpoint"]==ep and q["eligibility"]!="hold"])):
            s,sim=score_rows(bundle,rs,anchors,fp)
            mm,pp=measure(regime,seed,ep,stage,tr,rs,s,sim,t,m["settings"],r["bags"])
            metrics.append(mm);preds.extend(pp)
    write_csv(out/"evaluation_metrics.csv",METRICS,metrics)
    write_csv(out/"evaluation_predictions.csv",PRED,preds)
    write_csv(out/"evaluation_overall.csv",SUMMARY,summarize(metrics))
    fields=["regime","CAS","endpoint","chemical","process","reference_status","structure_eligibility","mean_score",
            "score_sd","nearest_train_similarity","P_votes","action","within_endpoint_priority","domestic_status","domestic_label"]
    write_csv(out/"semiconductor_triage.csv",fields,triage(preds,refs,m["settings"]))
    files=["evaluation_metrics.csv","evaluation_predictions.csv","evaluation_overall.csv","semiconductor_triage.csv"]
    atomic_json(out/"evaluation_manifest.json",{"training_sha256":sha(out/"training_manifest.json"),
        "hashes":{f:sha(out/f) for f in files},"created_utc":now(),
        "warning":"Historical industry holdout, candidate labels, not independent evidence or safety classification."})
    print("Evaluation complete. Missing macro values mean insufficient reference classes; do not impute.")

def smoke():
    assert Version("2025.9.5")==Version("2025.09.5")
    assert Version("2025.9.4")!=Version("2025.09.5")
    assert Version("2025.9.5rc1")!=Version("2025.09.5")
    # Test merged same-label, P/U, N/U, U/U, and conflicting P/N groups.
    synthetic=[]
    for i,labels in enumerate(((P,P),(P,"U"),(N,"U"),("U","U"),(P,N,"U"))):
        for j,lab in enumerate(labels):
            synthetic.append({"split":"fit","endpoint":EPS[0],"component":str(i),
                              "CAS":str(j),"SMILES":"CC","label":lab})
    selected,removed=deduplicate_cohort(synthetic)
    assert [r["label"] for r in selected]==[P,P,N,"U"]
    assert Counter(r["exclusion_reason"] for r in removed)=={"merged_same_label_duplicate":2,"merged_U_superseded":2,"merged_PN_conflict_hold":3}
    assert deduplicate_cohort(list(reversed(synthetic)))[0]==selected
    # Same component in different endpoints must not be merged.
    extra={**synthetic[0],"endpoint":EPS[1]}
    assert len(deduplicate_cohort(synthetic+[extra])[0])==5
    # Cross-split overlap remains a hard failure, even if labels match.
    try:
        assert_disjoint([synthetic[0],{**synthetic[0],"split":"validation"}],[])
    except ValueError:pass
    else:raise AssertionError("Cross-split overlap not rejected")
    # Synthetic CAS/structure alias and transitive scaffold checks; no real labels.
    def r(c,s):
        z=structure(s)
        return {"CAS":c,"SMILES":z["canonical_SMILES"],"connectivity":z["connectivity"],"group":z["group"]}
    raw=[r("64-17-5","CCO"),r("67-56-1","CO"),r("71-43-2","c1ccccc1"),r("108-88-3","Cc1ccccc1")]
    panel=[{"CAS":"64-17-5","SMILES":"OCC","structure_status":"provisional_organic_single_component"},
           {"CAS":"71-43-2","SMILES":"c1ccccc1","structure_status":"provisional_organic_single_component"}]
    ex,bl,_=grouping(raw,[],panel)
    assert ex["64-17-5"] in bl and ex["67-56-1"] not in bl and ex["108-88-3"] not in bl
    ex,bl,_=grouping(raw,[],panel,True)
    assert ex["108-88-3"] in bl
    # PN and PNU use the same training P/N anchors and PNU consumes U.
    ss=["CC","CCC","CCCC","CCO","CCCO","CCN","CCCN","CCCl","CCBr","CCF","CO","CN"]
    rs=[{"SMILES":s,"learning_label":([P]*4+[N]*4+["U"]*4)[i]} for i,s in enumerate(ss)]
    fp={s:fp_for(s) for s in ss};params={"C":1.,"kernel":"rbf","gamma":"scale","class_weight":"balanced"}
    for mode,weak in REGIMES.values():
        bundle=fit_bundle(METHOD,mode,weak,rs,fp,{},params,42,1)
        assert np.isfinite(score_bundle(bundle,rs,fp,{})).all()
    assert summarize([{"regime":"PN","stage":"semiconductor","seed":s,"endpoint":e,"reference_status":"single_class"}
                      for s in SEEDS for e in EPS])[0]["macro_ROC_AUC"]==""
    print("Smoke OK: structural isolation, strict scaffold, merged component reconciliation, PN/PNU fit, undefined macro handling.")

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("command",choices=["smoke","audit","train","evaluate"])
    p.add_argument("--run",default="semiconductor_holdout_v15")
    p.add_argument("--strict-scaffold",action="store_true")
    p.add_argument("--threads",type=int,default=2)
    a=p.parse_args()
    if a.command=="smoke":smoke();return
    if not re.fullmatch(r"semiconductor_holdout_v15(?:_[A-Za-z0-9_-]+)?",a.run):p.error("Use a v15-specific run name")
    if a.threads<1:p.error("Positive threads required")
    base=ROOT/"outputs/kosha_msds";out=base/a.run
    if a.command=="audit":audit(base,out,a.strict_scaffold)
    elif a.command=="train":train(base,out,a.strict_scaffold,a.threads)
    else:evaluate(base,out,a.strict_scaffold)

if __name__=="__main__":main()
