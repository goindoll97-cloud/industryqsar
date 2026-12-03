"""v2.1 source-restricted semiconductor hematotoxicity: NIST Table D-1.
Audit -> independent identity review -> freeze -> fixed SVM baseline.
No new toxicity labels, no ordinary industrial target candidates.
"""
import argparse
from collections import Counter, defaultdict
from pathlib import Path
import re
import joblib
import numpy as np
from rdkit import Chem
from sklearn.svm import SVC
from screening_model import P,N,fp_for,thresholds,decision,metric
from graph_benchmark import ad
from external_validation_prepare import structure
from collect import ROOT,valid_cas,now
from expand500 import read_csv,sha
from ghs_gap import atomic_json
import semiconductor_blood as blood
import semiconductor_echa as eu
import semiconductor_holdout as sh
import semiconductor_multitask as mt

BASE=eu.BASE
SOURCE_SHA="cdb26503a1e024add35812e5a8e56a8b709d8d18d268fa69421041b9e33242a9"
RULES={"scope":"NIST-CPO/EA-001 2024 Table D-1 only","target":blood.BLOOD,
       "source_count":185,"previous_panel_exclusion":249,
       "identity":"exact CAS plus unique single component carbon-containing molecular structure; manual source name and registry review",
       "model":"fixed Morgan SVM C=1 RBF balanced","min_ad":.4,"precision":.8,"min_decisions":10,
       "min_fit_class":5,"min_validation_class":2,
       "reference":"exact v2.0 base P/N or frozen primary P/N; no new label inference",
       "warning":"NIST lists historical/current representative uses, not a complete/current workplace inventory. Held-out after refit, not prospective external validation."}
SOURCE_FIELDS=["CAS","systematic_name_as_extracted","alternate_names_as_extracted","purpose_as_extracted","source","report_page","pdf_page","source_url"]
AUDIT=SOURCE_FIELDS+["chemical","SMILES","InChIKey","component","old_panel","old_split","structure_sources","eligibility","reason","reference_candidate","reference_basis","registry_CID"]
REVIEW=["CAS","identity_decision","review_note"]
MAIN=["CAS","SMILES","component","split","label","basis","evidence_id"]
TARGET=AUDIT+["reference_label","metric_representative"]
PRED=["stage","CAS","SMILES","component","reference_label","metric_representative","score","nearest_train_similarity","decision","reason"]
COUNTS=["stage","P","N","U","n"]
def write(out,name,fields,rows):blood.write(out,name,fields,rows)
def jread(p):return eu.jread(p)
def code_hashes():
    return {**blood.code_hashes(),Path(__file__).name:sha(Path(__file__))}

def source_rows(path):
    if sha(path)!=SOURCE_SHA:raise ValueError("NIST extraction SHA mismatch; use unchanged supplied CSV")
    rows=read_csv(path)
    # expand500.read_csv may use utf-8 rather than utf-8-sig
    for r in rows:
        if "\ufeffCAS" in r:r["CAS"]=r.pop("\ufeffCAS")
    if len(rows)!=185 or len({r["CAS"] for r in rows})!=185 or not all(valid_cas(r["CAS"]) for r in rows):
        raise ValueError("Expected 185 distinct valid CAS")
    for r in rows:
        if r["source"]!="NIST-CPO/EA-001 (2024), Table D-1" or not 177<=int(r["pdf_page"])<=188:
            raise ValueError("Source or page mismatch")
    return [{k:r[k] for k in SOURCE_FIELDS} for r in rows]

def context(v20):
    a,fp,f,main,aux=blood.load_frozen(v20)
    m=jread(v20/"audit_manifest.json")
    source=BASE/m["source_run"]
    _,kept,refs,_,added,locks=blood.dom.inputs(source)
    old=BASE/jread(source/"prepare_manifest.json")["previous_run"]
    _,_,_,raw,test,pool,panel,original=eu.previous(old)
    # The original v1.7 identity table and every old anchor are retained as bridges.
    eua=read_csv(source/"structure_audit.csv")
    u,known,warnings=eu.known_index(raw,test,pool,panel,kept,refs,original+eua+added)
    base=read_csv(v20/"base_labels.csv")
    coverage=read_csv(v20/"coverage.csv")
    for r in main+aux+coverage:
        u.join("CAS:"+r["CAS"],"v20_component:"+r["component"])
    lock={n:sha(v20/n) for n in ("audit_manifest.json","freeze_manifest.json","review.csv","primary_cohort.csv","fit_task_labels.csv","base_labels.csv","coverage.csv")}
    return main,base,coverage,u,warnings,raw,test,panel,original,eua,added,lock

def canonical(s):
    m=Chem.MolFromSmiles(s)
    if m is None:raise ValueError("invalid SMILES")
    return Chem.MolToSmiles(m,isomericSmiles=True)

def fingerprint_scope(mol):
    return mol is not None and len(Chem.GetMolFrags(mol))==1 and any(a.GetAtomicNum()==6 for a in mol.GetAtoms())

def link_anchor(u,cas,s,warnings):
    """Keep exact CAS/structure links even for out-of-model anchors."""
    node="CAS:"+cas
    u.find(node)
    mol=Chem.MolFromSmiles(s)
    keys={"CAS"}
    if mol is not None:
        for k,v in (("canonical_SMILES",Chem.MolToSmiles(mol,isomericSmiles=True)),
                    ("connectivity",Chem.MolToSmiles(mol,isomericSmiles=False))):
            u.join(node,k+":"+v);keys.add(k)
    if not fingerprint_scope(mol):
        warnings.append({"CAS":cas,"SMILES":s,"reason":"NIST anchor outside fingerprint scope",
                         "blocked_keys":";".join(sorted(keys))})
        return
    # Eligible fingerprints remain mandatory, even if tautomer enumeration fails.
    u.join(node,"fp_sha256:"+sh.fp_hash(fp_for(s)));keys.add("fp_sha256")
    try:
        z=structure(s)
    except Exception as e:
        warnings.append({"CAS":cas,"SMILES":s,"reason":"NIST anchor partial structure keys: "+str(e),
                         "blocked_keys":";".join(sorted(keys))})
    else:
        u.join(node,"group:"+z["group"])

def molecular(s):
    m=Chem.MolFromSmiles(s)
    if m is None or len(Chem.GetMolFrags(m))!=1 or not any(a.GetAtomicNum()==6 for a in m.GetAtoms()):
        raise ValueError("not single-component carbon-containing molecule")
    z=structure(s)
    return z,Chem.MolToInchiKey(m)

def audit(v20,src,out,resolve):
    if out.exists() and any(out.iterdir()):raise ValueError("Use a new run; no overwrite")
    rows=source_rows(src)
    main,base,coverage,u,warnings,raw,test,panel,original,eua,added,lock=context(v20)
    old={r["CAS"]:r for r in panel}
    candidate=defaultdict(list);names=defaultdict(set)
    for name,rs in (("v07_ledger",raw+test),("v20_coverage",coverage),("old_panel",panel),("v07_original",original),("v17_ECHA",eua+added)):
        for r in rs:
            if r.get("chemical"):names[r["CAS"]].add(r["chemical"])
            if r.get("SMILES"):
                try:candidate[r["CAS"]].append((canonical(r["SMILES"]),name))
                except Exception:pass
    states=defaultdict(set)
    for r in coverage:states[r["CAS"]].add(r["split"])
    direct=defaultdict(list)
    for r in base+main:
        if r.get("task",blood.BLOOD)==blood.BLOOD and r["label"] in (P,N):
            direct[(r["CAS"],canonical(r["SMILES"]))].append(r)
    # Hold every NIST CAS even when structure is absent or outside scope.
    records=[];lookup=[]
    for r in rows:
        cas=r["CAS"];u.find("CAS:"+cas)
        x={**r,"chemical":"; ".join(sorted(names[cas])),"SMILES":"","InChIKey":"",
           "old_panel":int(cas in old),"old_split":";".join(sorted(states[cas])),
           "structure_sources":"","eligibility":"hold","reason":"","reference_candidate":"U","reference_basis":"","registry_CID":""}
        cs=candidate[cas];ss={s for s,_ in cs}
        if not ss and resolve:
            q=eu.resolve_cas(cas);lookup.append(q)
            if q["status"]=="resolved_candidate":
                try:
                    s=canonical(q["SMILES"])
                    if Chem.MolToInchiKey(Chem.MolFromSmiles(s))!=q["InChIKey"]:raise ValueError("registry key mismatch")
                    cs=[(s,"PubChem_exact_CAS_candidate")];ss={s};x["registry_CID"]=q["CID"]
                except Exception as e:x["reason"]=str(e)
        x["structure_sources"]=";".join(sorted({n for _,n in cs}))
        # All available molecular keys are bridges, including competing/held structures.
        for s in sorted(ss):
            link_anchor(u,cas,s,warnings)
        if len(ss)!=1:
            x["reason"]=x["reason"] or ("no_structure" if not ss else "multiple_structures_identity_conflict")
        else:
            s=next(iter(ss));x["SMILES"]=s
            try:
                z,key=molecular(s);x["SMILES"]=z["canonical_SMILES"];x["InChIKey"]=key
                if cas in old and old[cas]["structure_status"]!="provisional_organic_single_component":
                    raise ValueError("original_panel_scope_or_identity_hold")
                if re.search(r"\b(?:homopolymer|copolymer|polymer|reaction mass|mixture|alloy|UVCB)\b",r["systematic_name_as_extracted"],re.I):
                    raise ValueError("source_complex_material_hold")
                if cas=="120-92-3":raise ValueError("NIST alternate-name conflict Cyclopentanone/Cyclopentane")
                x["eligibility"]="review_required"
                labs=direct.get((cas,x["SMILES"]),[])
                if len({z["label"] for z in labs})==1:
                    x["reference_candidate"]=labs[0]["label"]
                    x["reference_basis"]=";".join(sorted({z["basis"] for z in labs}))
                elif labs:x["reference_basis"]="conflicting_exact_reference_hold"
            except Exception as e:x["reason"]=str(e)
        records.append(x)
    # Transitive closure AFTER all NIST structures are connected.
    blocked={u.find("CAS:"+r["CAS"]) for r in rows+panel}
    for x in records:x["component"]=u.find("CAS:"+x["CAS"])
    old_main=[{**r,"component":u.find("CAS:"+r["CAS"])} for r in main if r["split"]!="semiconductor"]
    # Expanded groups might also join non-target partitions. Hold all such components.
    groups=defaultdict(set)
    for r in coverage:
        groups[u.find("CAS:"+r["CAS"])].add(r["split"])
    cross={g for g,ss in groups.items() if len(ss)>1}
    kept=[];removed=[]
    for r in old_main:
        reason="NIST_or_historical_panel_component" if r["component"] in blocked else "cross_partition_component" if r["component"] in cross else ""
        if reason:removed.append({**r,"reason":reason})
        else:kept.append(r)
    # Component conflict and duplication handled before any fitting.
    gg=defaultdict(list)
    for r in kept:gg[(r["split"],r["component"])].append(r)
    clean=[]
    for rs in gg.values():
        if len({r["label"] for r in rs})!=1:
            removed.extend({**r,"reason":"merged_reference_conflict"} for r in rs)
        else:
            q=min(rs,key=lambda r:(r["CAS"],r["SMILES"]))
            clean.append(q);removed.extend({**r,"reason":"merged_duplicate"} for r in rs if r is not q)
    if len(clean)+len(removed)!=len(old_main):raise ValueError("Cohort reconciliation failed")
    # A conflicting label anywhere in the connected reference component invalidates a target metric.
    grefs=defaultdict(set)
    for r in base+main:
        if r.get("task",blood.BLOOD)==blood.BLOOD and r["label"] in (P,N):
            grefs[u.find("CAS:"+r["CAS"])].add(r["label"])
    for r in records:
        if len(grefs[r["component"]])>1:
            r.update(reference_candidate="U",reference_basis="component_reference_conflict_hold")
    assert_disjoint(clean,records)
    out.mkdir(parents=True,exist_ok=True)
    write(out,"nist_source_audit.csv",AUDIT,records)
    write(out,"identity_review.csv",REVIEW,[{"CAS":r["CAS"],"identity_decision":"","review_note":""} for r in records if r["eligibility"]=="review_required"])
    write(out,"retained_primary.csv",MAIN,clean)
    write(out,"excluded_primary.csv",MAIN+["reason"],removed)
    write(out,"registry_lookup.csv",eu.IDENT,lookup)
    write(out,"anchor_warnings.csv",["CAS","SMILES","reason","blocked_keys"],warnings)
    counts=Counter((r["eligibility"],r["reason"],r["reference_candidate"]) for r in records)
    write(out,"audit_counts.csv",["eligibility","reason","reference_candidate","n"],[{"eligibility":a,"reason":b,"reference_candidate":c,"n":n} for (a,b,c),n in sorted(counts.items())])
    files=("nist_source_audit.csv","retained_primary.csv","excluded_primary.csv","registry_lookup.csv","anchor_warnings.csv","audit_counts.csv")
    atomic_json(out/"audit_manifest.json",{"rules":RULES,"source_sha":sha(src),"v20_run":v20.name,"v20_locks":lock,
       "code":code_hashes(),"versions":mt.versions(),"resolved_missing":resolve,"hashes":{n:sha(out/n) for n in files},
       "created_utc":now(),"counts":dict(Counter(r["eligibility"] for r in records)),
       "old_overlap":sum(r["old_panel"] for r in records),"removed_primary":len(removed)})
    print("AUDIT COMPLETE",dict(counts),"removed",len(removed),flush=True)

def assert_disjoint(main,panel):
    for key in ("CAS","component","SMILES"):
        vals={r[key] for r in panel if r.get(key)}
        if any(r[key] in vals for r in main):raise ValueError("NIST overlap: "+key)
    # Fingerprints may coincide for distinct SMILES.
    f=set()
    for r in panel:
        s=r.get("SMILES","")
        if not s:continue
        mol=Chem.MolFromSmiles(s)
        if not fingerprint_scope(mol):
            if r.get("eligibility") not in ("hold",):raise ValueError("Non-held target outside fingerprint scope: "+r["CAS"])
            continue
        f.add(sh.fp_hash(fp_for(s)))
    if any(sh.fp_hash(fp_for(r["SMILES"])) in f for r in main):raise ValueError("NIST fingerprint overlap")
    splits=defaultdict(set)
    for r in main:splits[r["component"]].add(r["split"])
    if any(len(x)>1 for x in splits.values()):raise ValueError("Cross-partition group")

def check(out):
    m=jread(out/"audit_manifest.json")
    if m["rules"]!=RULES or m["code"]!=code_hashes() or m["versions"]!=mt.versions():raise ValueError("Code or environment changed")
    eu.verify(out,m["hashes"])
    v20=BASE/m["v20_run"];eu.verify(v20,m["v20_locks"])
    blood.load_frozen(v20)
    return m

def freeze(out):
    m=check(out)
    if (out/"freeze_manifest.json").exists():raise ValueError("Already frozen")
    records=read_csv(out/"nist_source_audit.csv")
    review=read_csv(out/"identity_review.csv")
    ids=[r["CAS"] for r in review]
    expected={r["CAS"] for r in records if r["eligibility"]=="review_required"}
    if len(ids)!=len(set(ids)) or set(ids)!=expected:raise ValueError("Review queue CAS changed")
    approved=set()
    for r in review:
        d=r["identity_decision"].strip().upper()
        if d not in ("","APPROVE","HOLD"):raise ValueError("Invalid review decision")
        if d=="APPROVE":
            if not r["review_note"].strip():raise ValueError("Approval requires source-name and structure identity evidence note")
            approved.add(r["CAS"])
    target=[{**r,"reference_label":r["reference_candidate"],"metric_representative":0} for r in records if r["CAS"] in approved]
    by=defaultdict(list)
    for r in target:
        if r["reference_label"] in (P,N):by[r["component"]].append(r)
    for rs in by.values():
        if len({r["reference_label"] for r in rs})!=1:raise ValueError("Conflicting target labels")
        min(rs,key=lambda r:r["CAS"])["metric_representative"]=1
    main=read_csv(out/"retained_primary.csv")
    assert_disjoint(main,records)
    counts=[]
    for s in sh.SPLITS+("nist_semiconductor",):
        rs=[r for r in main if r["split"]==s] if s!="nist_semiconductor" else [r for r in target if r["metric_representative"]==1 or r["reference_label"]=="U"]
        labs=[r.get("label",r.get("reference_label")) for r in rs]
        counts.append({"stage":s,"P":labs.count(P),"N":labs.count(N),"U":labs.count("U"),"n":len(rs)})
    blockers=[]
    for r in counts:
        minn={"fit":5,"validation":2}.get(r["stage"],0)
        if min(r["P"],r["N"])<minn:blockers.append(r["stage"]+" insufficient class support")
    if not target:blockers.append("No approved NIST identities")
    write(out,"nist_target.csv",TARGET,target)
    write(out,"target_counts.csv",COUNTS,counts)
    atomic_json(out/"freeze_manifest.json",{"audit_sha":sha(out/"audit_manifest.json"),"review_sha":sha(out/"identity_review.csv"),
       "hashes":{n:sha(out/n) for n in ("nist_target.csv","target_counts.csv")},
       "blockers":blockers,"approved_targets":len(target),"created_utc":now()})
    print("FREEZE",counts,"approved",len(target),"BLOCKERS",blockers,flush=True)

def run(out):
    check(out);f=jread(out/"freeze_manifest.json")
    if f["audit_sha"]!=sha(out/"audit_manifest.json") or f["review_sha"]!=sha(out/"identity_review.csv"):raise ValueError("Frozen review changed")
    eu.verify(out,f["hashes"])
    if f["blockers"]:raise ValueError("TRAIN BLOCKED: "+str(f["blockers"]))
    if (out/"run_manifest.json").exists():raise ValueError("Run already locked")
    main=read_csv(out/"retained_primary.csv");target=read_csv(out/"nist_target.csv")
    assert_disjoint(main,read_csv(out/"nist_source_audit.csv"))
    fp={s:fp_for(s) for s in {r["SMILES"] for r in main+target}}
    tr=[r for r in main if r["split"]=="fit"];vv=[r for r in main if r["split"]=="validation"]
    y=blood.y_of(tr);model=SVC(C=1.,kernel="rbf",gamma="scale",class_weight="balanced").fit(mt.matrix(tr,fp),y)
    vs=model.decision_function(mt.matrix(vv,fp));va=ad(vv,tr,fp)
    t=thresholds(blood.y_of(vv),vs,va,.4,.8,10,False)
    joblib.dump(model,out/"model.joblib",compress=3)
    preds=[];metrics=[]
    for stage,rs in [(s,[r for r in main if r["split"]==s]) for s in ("validation","general_evaluation")]+[("nist_semiconductor",target)]:
        if not rs:continue
        scores=model.decision_function(mt.matrix(rs,fp));sim=ad(rs,tr,fp)
        ds=[decision(float(v),float(d),t,.4) for v,d in zip(scores,sim)]
        idx=[]
        for i,r in enumerate(rs):
            lab=r.get("label",r.get("reference_label","U"));rep=int(r.get("metric_representative",1))
            if lab in (P,N) and rep==1:idx.append(i)
            preds.append({"stage":stage,**{k:r[k] for k in ("CAS","SMILES","component")},"reference_label":lab,
              "metric_representative":rep,"score":float(scores[i]),"nearest_train_similarity":float(sim[i]),"decision":ds[i][0],"reason":ds[i][1]})
        yy=np.array([int(rs[i].get("label",rs[i].get("reference_label"))==P) for i in idx])
        z={"stage":stage,"reference_P":int(yy.sum()),"reference_N":len(yy)-int(yy.sum()),"target_n":len(rs),
           "AD_fraction_all":float(np.mean(sim>=.4)),"P_threshold":t["p"],"validation_P_support":t["p_support"]}
        if idx:z.update(metric(yy,scores[idx],[ds[i][0] for i in idx]),AD_fraction_reference=float(np.mean(sim[idx]>=.4)))
        metrics.append(z)
    fields=["stage","reference_P","reference_N","target_n","AD_fraction_all","AD_fraction_reference","P_threshold","validation_P_support",
            "AP","ROC_AUC","positive_fraction","precision_top_10pct","P_recall_all","P_precision","N_precision","coverage","MCC_decided","n_P","n_N_candidate","n_U"]
    write(out,"evaluation_predictions.csv",PRED,preds);write(out,"evaluation_metrics.csv",fields,metrics)
    atomic_json(out/"run_manifest.json",{"freeze_sha":sha(out/"freeze_manifest.json"),"thresholds":t,
       "hashes":{n:sha(out/n) for n in ("evaluation_predictions.csv","evaluation_metrics.csv","model.joblib")},
       "created_utc":now(),"warning":"Exploratory source-restricted baseline; no comparison with v2.0 AUC as same cohort; not exposure risk or safety."})
    print("COMPLETE",metrics,flush=True)

def smoke(src):
    rows=source_rows(src)
    assert len(rows)==185
    z,key=molecular("CCO");assert key and z["canonical_SMILES"]=="CCO"
    for s in ("[Na+].[Cl-]","N#N"):
        try:molecular(s)
        except ValueError:pass
        else:raise AssertionError("Expected scope rejection")
    try:assert_disjoint([{"CAS":"64-17-5","SMILES":"CCO","component":"x","split":"fit"}],[{"CAS":"64-17-5","SMILES":"CCO","component":"y"}])
    except ValueError:pass
    else:raise AssertionError("Expected overlap rejection")
    from screening_model import Union
    u=Union();warnings=[]
    for cas,s in (("7647-14-5","[Na+].[Cl-]"),("7727-37-9","N#N"),("64-17-5","CCO")):
        link_anchor(u,cas,s,warnings)
        assert u.find("CAS:"+cas)==u.find("canonical_SMILES:"+canonical(s))
    assert len(warnings)==2
    assert u.find("CAS:64-17-5")==u.find("fp_sha256:"+sh.fp_hash(fp_for("CCO")))
    main=[{"CAS":"64-17-5","SMILES":"CCO","component":"fit1","split":"fit"}]
    held=[{"CAS":"7647-14-5","SMILES":"[Na+].[Cl-]","component":"salt","eligibility":"hold"},
          {"CAS":"7727-37-9","SMILES":"N#N","component":"gas","eligibility":"hold"}]
    assert_disjoint(main,held)
    try:
        assert_disjoint(main,held+[{"CAS":"999-99-9","SMILES":"OCC","component":"other","eligibility":"hold"}])
    except ValueError as e:
        assert "fingerprint overlap" in str(e)
    else:raise AssertionError("Fingerprint overlap must still be rejected")
    print("NIST v2.1 SMOKE OK",flush=True)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("command",choices=("smoke","audit","freeze","run"))
    ap.add_argument("--source",type=Path,default=ROOT/"NIST_2024_semiconductor_185_source_audit.csv")
    ap.add_argument("--v20-run",default="semiconductor_blood_v20")
    ap.add_argument("--run",default="semiconductor_nist_v21")
    ap.add_argument("--resolve-missing",action="store_true",help="Optional PubChem identity lookup only; no toxicity data collection")
    a=ap.parse_args()
    if not re.fullmatch(r"semiconductor_nist_v21(?:_[A-Za-z0-9_-]+)?",a.run):ap.error("Invalid run name")
    if not re.fullmatch(r"semiconductor_blood_v20(?:_[A-Za-z0-9_-]+)?",a.v20_run):ap.error("Invalid v2.0 run")
    out=BASE/a.run
    if a.command=="smoke":smoke(a.source)
    elif a.command=="audit":audit(BASE/a.v20_run,a.source,out,a.resolve_missing)
    elif a.command=="freeze":freeze(out)
    else:run(out)
if __name__=="__main__":main()
