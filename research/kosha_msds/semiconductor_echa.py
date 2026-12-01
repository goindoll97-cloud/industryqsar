"""v1.7: additive EU Annex VI candidate P-only expansion; frozen v1.5 evaluation.
No missing H-code is interpreted as N or as a new training U.
Keep workbook, cache and derived tables local; no EU material committed.
"""
import argparse
import datetime as dt
import json
import re
import time
from collections import Counter, defaultdict
from pathlib import Path
from urllib.parse import quote
from urllib.request import Request, urlopen
from urllib.error import HTTPError, URLError

import joblib
import numpy as np
from openpyxl import load_workbook
from rdkit import Chem
from collect import ROOT, valid_cas, write_csv, now
from expand500 import read_csv, sha
from ghs_gap import atomic_json
from qsar_dataset import EPS
from screening_model import P, N, Union, fp_for, thresholds
from external_validation_prepare import structure
from all_data_benchmark import fit_bundle, score_bundle
from graph_benchmark import ad
import semiconductor_holdout as sh

BASE=ROOT/"outputs/kosha_msds"
DEFAULT_EXCEL=ROOT/"data/private/echa/annex_vi_clp_table_atp23_en.xlsx"
SOURCE_SHA="2a273b00c0bb97c58989964cfce1a622e5a6129fd04e5455e050a8939b6fce8f"
CUTOFF=dt.date(2026,12,1)
SETS=("baseline","echa_added")
REGIMES=("PN","PNU25")
COLUMNS=("Index No","ATP","CELEX","Chemical Name","EC No","CAS No","Hazard Class and Category Code(s)",
         "Classification Hazard Statement Code(s)","Labelling Pictogram, Signal Word Code(s)",
         "Labelling Hazard Statement Code(s)","Labelling Suppl. Hazard Statement Code(s)",
         "M, SCL, ATE","Notes","Comment","In application","EUR-Lex Link")
PATTERNS={"carcinogenicity":r"H35[01]i?","mutagenicity":r"H34[01]",
          "reproductive":r"H36[01][FfDd]*","stot_re":r"H37[23]"}
CLASS_PATTERNS={"carcinogenicity":r"\bCarc\.","mutagenicity":r"\bMuta\.",
                "reproductive":r"\bRepr\.","stot_re":r"\bSTOT\s+RE\b"}
COMPLEX=re.compile(r"\b(?:reaction mass|reaction product[s]?|mixture|extract[s]?|residue[s]?|distillate[s]?|petroleum|coal tar|crude|polymer[s]?|oligomer[s]?|isomer[s]? mixture|compounds of|salts of|with the exception|containing|UVCB|hydrocarbon[s]?[, ]+C\d|technical grade|stabilised|stabilized|solution)\b",re.I)
ENTRY=["index","ATP","CELEX","chemical","EC","CAS","raw_CAS","hazard_classes","classification_codes",
       "notes","specific_limits","application","source_url","source_sheet","source_row","endpoint","H_codes","entry_status"]
IDENT=["CAS","status","CID","SMILES","InChIKey","exact_cas_synonym","n_name_hits","detail"]
AUDIT=IDENT+["component","connectivity","group","fp_sha256","scaffold","endpoints","eligibility","reason"]
ADDED=sh.COHORT+["CID","InChIKey","index","CELEX","application","H_codes","source_url"]
METRICS=["dataset"]+sh.METRICS
PRED=["dataset"]+sh.PRED
SUMMARY=["dataset"]+sh.SUMMARY

def jread(p):return json.loads(p.read_text(encoding="utf-8"))
def verify(folder,hashes):
    for f,h in hashes.items():
        if sha(folder/f)!=h:raise ValueError("Locked file changed: "+str(folder/f))
def raw_table(sheet,header_row):
    it=iter(sheet.values)
    for _ in range(header_row-1):next(it)
    if tuple(next(it))!=COLUMNS:raise ValueError("Unexpected workbook schema: "+sheet.title)
    out=[]
    for i,row in enumerate(it,header_row+1):
        if not any(v is not None for v in row):continue
        if len(row)!=16 or not isinstance(row[14],dt.datetime):raise ValueError("Unexpected row/date")
        x=dict(zip(COLUMNS,row));x["source_row"]=i;x["source_sheet"]=sheet.title
        out.append(x)
    return out
def atp_order(r):
    # Equal-date amendments: use numbered amendment, then correction/update suffix.
    m=re.fullmatch(r"(?:CLP|ATP)(\d+)(?:(corr)|upd(\d+))?",str(r["ATP"]))
    if not m:raise ValueError("Unrecognized amendment "+str(r["ATP"]))
    return (r["In application"],int(m[1]),1 if m[2] else 0,int(m[3] or 0))
def asof(latest,history,cutoff):
    h=defaultdict(list)
    for r in history:
        if r["In application"].date()<=cutoff:h[r["Index No"]].append(r)
    seen=set();active=[];future=[]
    for r in latest:
        idx=r["Index No"]
        if idx in seen:raise ValueError("Duplicate index in ATP23")
        seen.add(idx)
        if r["In application"].date()<=cutoff:active.append(r);continue
        candidates=h[idx];status="future_new_excluded"
        if candidates:
            key=max(map(atp_order,candidates))
            best=[q for q in candidates if atp_order(q)==key]
            if len(best)!=1:raise ValueError("Ambiguous historical version "+idx)
            active.append(best[0]);status="future_replaced_by_history"
        future.append({"index":idx,"ATP":r["ATP"],"application":r["In application"].date().isoformat(),"status":status})
    # No revival of indices already removed from latest table.
    return active,future

def hazard_entries(active):
    # Hold every CAS with multiple active index entries, even if only one is positive.
    index_count=Counter(str(r["CAS No"] or "").strip() for r in active)
    result=[]
    for r in active:
        raw_cas=str(r["CAS No"] or "").strip()
        cas=raw_cas if valid_cas(raw_cas) else ""
        htext=str(r["Classification Hazard Statement Code(s)"] or "")
        classes=str(r["Hazard Class and Category Code(s)"] or "")
        name=str(r["Chemical Name"] or "")
        notes=str(r["Notes"] or "").strip()
        for ep,pat in PATTERNS.items():
            codes=sorted(set(re.findall(r"\b(?:"+pat+r")\b",htext)))
            if not codes:continue
            status=("non_single_valid_CAS" if not cas else
                    "multiple_active_indices" if index_count[raw_cas]>1 else
                    "classification_note_hold" if notes else
                    "complex_name_hold" if COMPLEX.search(name) else
                    "class_code_mismatch_hold" if not re.search(CLASS_PATTERNS[ep],classes,re.I) else
                    "provisional_entry")
            result.append({"index":r["Index No"],"ATP":r["ATP"],"CELEX":r["CELEX"],"chemical":name,
              "EC":r["EC No"],"CAS":cas,"raw_CAS":raw_cas,"hazard_classes":classes,
              "classification_codes":htext,"notes":notes,"specific_limits":r["M, SCL, ATE"],
              "application":r["In application"].date().isoformat(),"source_url":r["EUR-Lex Link"],
              "source_sheet":r["source_sheet"],"source_row":r["source_row"],"endpoint":ep,
              "H_codes":";".join(codes),"entry_status":status})
    return result

def original_sources():
    # The v0.7 manifest identifies the original KOSHA/NITE inputs including
    # CAS without eligible QSAR structures. These are all exclusion anchors.
    cfg=jread(BASE/"qsar_dataset_v07"/"dataset_manifest.json")["config"]
    kr=BASE/cfg["domestic_run"];jp=BASE/cfg["nite_run"]
    files={"kr_inventory":kr/"inventory.csv","kr_labels":kr/"ghs_labels.csv",
           "kr_structures":kr/"structure_candidates.csv","jp_labels":jp/"nite_evidence_labels.csv",
           "jp_structures":jp/"structure_candidates.csv"}
    anchors=[]
    for k,f in files.items():
        if not f.resolve().is_relative_to(BASE.resolve()) or sha(f)!=cfg["sources"][k]:
            raise ValueError("Original source snapshot changed: "+k)
        for r in read_csv(f):
            if valid_cas(r.get("CAS","")):
                anchors.append({"CAS":r["CAS"],"SMILES":r.get("SMILES","") if k.endswith("_structures") else ""})
    return anchors

def previous(old):
    m,kept,refs,fp=sh.load_audit(BASE,old,False)
    tm=jread(old/"training_manifest.json");em=jread(old/"evaluation_manifest.json")
    if tm["audit_sha256"]!=sha(old/"audit_manifest.json") or em["training_sha256"]!=sha(old/"training_manifest.json"):
        raise ValueError("Previous manifest linkage mismatch")
    verify(old,tm["hashes"]);verify(old,em["hashes"])
    raw,test,review,cohort,pool,params,settings,inputs=sh.checked_inputs(BASE)
    panel=read_csv(sh.PANEL)
    return m,kept,refs,raw,test,pool,panel,original_sources()

def known_index(raw,test,pool,panel,kept,refs,original):
    """Use the hash-verified v0.7 standardization ledger, as in v1.5.
    Recomputing its tautomer enumeration is unnecessary and can hit RDKit limits.
    Exact molecular keys remain mandatory for previously retained QSAR records.
    """
    u=Union();known=set();cache={};trusted=defaultdict(set);warnings=[]
    for r in raw+test:
        if not all(r.get(k) for k in ("SMILES","connectivity","group")):
            raise ValueError("Missing frozen ledger keys: "+r["CAS"])
        trusted[r["SMILES"]].add((r["connectivity"],r["group"]))
    strict_count=len(raw)+len(test)+len(pool)+len(kept)
    for i,r in enumerate(raw+test+pool+kept+panel+refs+original):
        cas=r["CAS"];node="CAS:"+cas;known.add(cas);u.find(node)
        s=r.get("SMILES","")
        if s:
            if s not in cache:
                try:
                    mol=Chem.MolFromSmiles(s)
                    if mol is None:raise ValueError("invalid SMILES")
                    canonical=Chem.MolToSmiles(mol,isomericSmiles=True)
                    z={"canonical_SMILES":canonical,"connectivity":Chem.MolToSmiles(mol,isomericSmiles=False),
                       "fp_sha256":sh.fp_hash(fp_for(canonical))}
                    groups=trusted.get(s,set())|trusted.get(canonical,set())
                    if groups:
                        for conn,g in groups:
                            if conn!=z["connectivity"]:
                                raise ValueError("Frozen connectivity mismatch")
                        z["groups"]=sorted({g for _,g in groups})
                        cache[s]=(z,"frozen_ledger")
                    else:
                        try:
                            full=structure(s);z["groups"]=[full["group"]]
                            cache[s]=(z,"recomputed")
                        except Exception as e:
                            cache[s]=(z,"tautomer_hold:"+str(e))
                except Exception as e:cache[s]=(None,str(e))
            z,status=cache[s]
            if z:
                for k in ("canonical_SMILES","connectivity","fp_sha256"):
                    u.join(node,k+":"+z[k])
                for g in z.get("groups",[]):u.join(node,"group:"+g)
                if not z.get("groups"):
                    if i<strict_count:
                        raise ValueError("Missing frozen tautomer group for retained original: "+cas+" "+status)
                    warnings.append({"CAS":cas,"SMILES":s,"reason":status,
                                     "blocked_keys":"CAS;canonical_SMILES;connectivity;fp_sha256"})
            elif i<strict_count:
                raise ValueError("Unresolved original structure: "+cas+" "+status)
            else:
                warnings.append({"CAS":cas,"SMILES":s,"reason":status,"blocked_keys":"CAS"})
        elif i<strict_count:
            raise ValueError("Missing original SMILES: "+cas)
        for k in ("connectivity","group"):
            if r.get(k):u.join(node,k+":"+r[k])
    for r in pool:
        u.join("CAS:"+r["CAS"],"v13_component:"+r["component"])
        u.join("CAS:"+r["CAS"],"v13_representation:"+r["representation_group"])
    for r in kept+refs:
        u.join("CAS:"+r["CAS"],"v15_component:"+r["component"])
    return u,known,warnings

def prepare(excel,old,out):
    if out.exists() and any(out.iterdir()):raise ValueError("Use fresh run; prepare never overwrites")
    if sha(excel)!=SOURCE_SHA:raise ValueError("Expected exact user-supplied ATP23 workbook")
    m,kept,refs,raw,test,pool,panel,original=previous(old)
    known={r["CAS"] for r in raw+test+pool+panel+kept+refs+original}
    w=load_workbook(excel,read_only=True,data_only=True)
    try:
        latest=raw_table(w["ATP23"],3);history=raw_table(w["History"],1)
    finally:w.close()
    active,future=asof(latest,history,CUTOFF)
    entries=hazard_entries(active)
    positives={r["CAS"] for r in entries if r["CAS"]}
    targets=sorted({r["CAS"] for r in entries if r["CAS"] not in known and r["entry_status"]=="provisional_entry"})
    out.mkdir(parents=True,exist_ok=True)
    write_csv(out/"echa_entries.csv",ENTRY,entries)
    write_csv(out/"future_entries.csv",["index","ATP","application","status"],future)
    write_csv(out/"collection_targets.csv",["CAS"],[{"CAS":c} for c in targets])
    epos={(r["CAS"],r["endpoint"]) for r in entries if r["CAS"]}
    conflicts=[{**r,"echa_entry_status":";".join(sorted({q["entry_status"] for q in entries if (q["CAS"],q["endpoint"])==(r["CAS"],r["endpoint"])}))}
               for r in kept if r["label"]==N and (r["CAS"],r["endpoint"]) in epos]
    write_csv(out/"existing_N_conflicts.csv",sh.COHORT+["echa_entry_status"],conflicts)
    panel_conflicts=[r for r in refs if r["reference_label"]==N and (r["CAS"],r["endpoint"]) in epos]
    write_csv(out/"panel_N_conflicts.csv",sh.REF,panel_conflicts)
    files=("echa_entries.csv","future_entries.csv","collection_targets.csv","existing_N_conflicts.csv","panel_N_conflicts.csv")
    atomic_json(out/"prepare_manifest.json",{"source_sha256":sha(excel),"excel":str(excel.resolve()),
        "previous_run":old.name,"previous_audit_sha256":sha(old/"audit_manifest.json"),
        "previous_training_sha256":sha(old/"training_manifest.json"),"previous_evaluation_sha256":sha(old/"evaluation_manifest.json"),
        "script_sha256":sha(Path(__file__)),"cutoff":CUTOFF.isoformat(),"versions":sh.software_versions(),
        "counts":{"latest":len(latest),"history":len(history),"active":len(active),"future":len(future),
          "positive_CAS":len(positives),"new_CAS_before_entry_filter":len(positives-known),
          "collection_targets":len(targets),"existing_N_conflicts":len(conflicts),"panel_N_conflicts":len(panel_conflicts)},
        "entry_status":dict(Counter(r["entry_status"] for r in entries)),
        "hashes":{f:sha(out/f) for f in files},"created_utc":now()})
    print(jread(out/"prepare_manifest.json")["counts"],flush=True)
    print("PREPARE COMPLETE. Positive candidates only; existing N conflicts recorded, not relabelled.")

def prep_context(out):
    p=jread(out/"prepare_manifest.json")
    if p["script_sha256"]!=sha(Path(__file__)) or p["versions"]!=sh.software_versions():
        raise ValueError("Script/software changed since prepare; new run required")
    if sha(Path(p["excel"]))!=p["source_sha256"]:raise ValueError("Source workbook changed")
    verify(out,p["hashes"]);old=BASE/p["previous_run"]
    for f,k in (("audit_manifest.json","previous_audit_sha256"),("training_manifest.json","previous_training_sha256"),("evaluation_manifest.json","previous_evaluation_sha256")):
        if sha(old/f)!=p[k]:raise ValueError("Previous run changed")
    original_sources()
    return p,old

def pug(path):
    url="https://pubchem.ncbi.nlm.nih.gov/rest/pug/"+path
    for i in range(6):
        time.sleep(.27)
        try:
            with urlopen(Request(url,headers={"User-Agent":"KM-RET-research/1.7","Accept":"application/json"}),timeout=45) as response:
                return json.load(response)
        except HTTPError as e:
            if e.code==404:return None
            if e.code not in (429,500,502,503,504):raise
            delay=e.headers.get("Retry-After","")
            time.sleep(max(2**i,float(delay) if delay.isdigit() else 0))
        except (URLError,TimeoutError):
            time.sleep(2**i)
    raise RuntimeError("PubChem temporary failure; rerun collect to resume: "+path)

def resolve_cas(cas):
    result={"CAS":cas,"status":"","CID":"","SMILES":"","InChIKey":"","exact_cas_synonym":False,"n_name_hits":0,"detail":""}
    x=pug("compound/name/"+quote(cas,safe="")+"/cids/JSON")
    if x is None:result["status"]="no_name_match";return result
    ids=sorted(set(x["IdentifierList"]["CID"]));result["n_name_hits"]=len(ids)
    if len(ids)!=1:
        result.update(status="ambiguous_CID_hold",detail=";".join(map(str,ids)));return result
    cid=ids[0];result["CID"]=cid
    syn=pug(f"compound/cid/{cid}/synonyms/JSON")
    if syn is None:result["status"]="no_synonyms_hold";return result
    info=[q for q in syn["InformationList"]["Information"] if q["CID"]==cid]
    exact=len(info)==1 and cas in {str(s).strip() for s in info[0].get("Synonym",[])}
    result["exact_cas_synonym"]=exact
    if not exact:result["status"]="CAS_synonym_hold";return result
    z=pug(f"compound/cid/{cid}/property/SMILES,InChIKey/JSON")
    if z is None:result["status"]="no_structure_hold";return result
    props=z["PropertyTable"]["Properties"]
    if len(props)!=1 or props[0]["CID"]!=cid:raise ValueError("Unexpected PubChem identity")
    result.update(SMILES=props[0].get("SMILES",props[0].get("IsomericSMILES","")),
                  InChIKey=props[0].get("InChIKey",""))
    result["status"]="resolved_candidate" if result["SMILES"] and result["InChIKey"] else "missing_property_hold"
    return result

def collect(out):
    p,old=prep_context(out)
    if (out/"collection_manifest.json").exists():raise ValueError("Collection already locked")
    cache=out/"pubchem_cache";cache.mkdir(exist_ok=True)
    caslist=[r["CAS"] for r in read_csv(out/"collection_targets.csv")]
    records=[]
    for i,cas in enumerate(caslist,1):
        f=cache/(cas+".json")
        if not f.exists():atomic_json(f,resolve_cas(cas))
        r=jread(f)
        if r["CAS"]!=cas or r["status"] not in ("no_name_match","ambiguous_CID_hold","no_synonyms_hold","CAS_synonym_hold","no_structure_hold","resolved_candidate","missing_property_hold"):
            raise ValueError("Cache identity/status mismatch")
        records.append(r)
        if i%20==0 or i==len(caslist):print("PubChem",i,"/",len(caslist),flush=True)
    write_csv(out/"pubchem_identity.csv",IDENT,records)
    atomic_json(out/"collection_manifest.json",{"prepare_sha256":sha(out/"prepare_manifest.json"),
      "identity_sha256":sha(out/"pubchem_identity.csv"),"cache_hashes":{c:sha(cache/(c+".json")) for c in caslist},
      "counts":dict(Counter(r["status"] for r in records)),"created_utc":now()})
    print("COLLECTION COMPLETE",dict(Counter(r["status"] for r in records)))

def reuse_collection(out,source):
    """Create a new run from locked prior collection without network requests."""
    import hashlib
    import subprocess
    import shutil
    if out.resolve()==source.resolve():raise ValueError("Choose a distinct new --run")
    p=jread(source/"prepare_manifest.json");cm=jread(source/"collection_manifest.json")
    # Only accept the exact previous code blob, allowing Git Windows CRLF checkout.
    blob=subprocess.check_output(["git","cat-file","blob","09d89c0ec5ea22daade254d006710d0d416193f5"],cwd=ROOT)
    allowed={hashlib.sha256(blob).hexdigest(),
             hashlib.sha256(blob.replace(b"\r\n",b"\n").replace(b"\n",b"\r\n")).hexdigest()}
    if p["script_sha256"] not in allowed:raise ValueError("Not the supported pre-fix script snapshot")
    if p["versions"]!=sh.software_versions():raise ValueError("Use unchanged original environment")
    if p["source_sha256"]!=SOURCE_SHA or sha(Path(p["excel"]))!=SOURCE_SHA:
        raise ValueError("Original workbook changed")
    verify(source,p["hashes"])
    if cm["prepare_sha256"]!=sha(source/"prepare_manifest.json") or cm["identity_sha256"]!=sha(source/"pubchem_identity.csv"):
        raise ValueError("Original collection linkage mismatch")
    caslist=[r["CAS"] for r in read_csv(source/"collection_targets.csv")]
    if len(caslist)!=len(set(caslist)) or set(caslist)!=set(cm["cache_hashes"]):
        raise ValueError("Original cache coverage mismatch")
    for cas in caslist:
        if not valid_cas(cas):raise ValueError("Invalid cached CAS")
        f=source/"pubchem_cache"/(cas+".json")
        if sha(f)!=cm["cache_hashes"][cas] or jread(f)["CAS"]!=cas:
            raise ValueError("Original cache integrity mismatch: "+cas)
    old=BASE/p["previous_run"]
    for f,k in (("audit_manifest.json","previous_audit_sha256"),("training_manifest.json","previous_training_sha256"),("evaluation_manifest.json","previous_evaluation_sha256")):
        if sha(old/f)!=p[k]:raise ValueError("Original v1.5 run changed")
    prepare(Path(p["excel"]),old,out)
    new=jread(out/"prepare_manifest.json")
    if new["hashes"]!=p["hashes"]:raise ValueError("New preparation differs; do not reuse cache")
    cache=out/"pubchem_cache";cache.mkdir()
    for cas in caslist:shutil.copy2(source/"pubchem_cache"/(cas+".json"),cache/(cas+".json"))
    collect(out) # every target is present; no network requests
    if sha(out/"pubchem_identity.csv")!=cm["identity_sha256"]:raise ValueError("Reused identity table differs")
    atomic_json(out/"reuse_manifest.json",{"source_run":source.name,"source_prepare_sha256":sha(source/"prepare_manifest.json"),
        "source_collection_sha256":sha(source/"collection_manifest.json"),"reused_CAS":len(caslist),
        "new_prepare_sha256":sha(out/"prepare_manifest.json"),"new_collection_sha256":sha(out/"collection_manifest.json"),
        "created_utc":now()})
    print("CACHE REUSE COMPLETE",len(caslist),"CAS; run audit next.")

def audit(out):
    p,old=prep_context(out)
    if (out/"audit_manifest.json").exists():raise ValueError("Audit already locked")
    cm=jread(out/"collection_manifest.json")
    if cm["prepare_sha256"]!=sha(out/"prepare_manifest.json") or cm["identity_sha256"]!=sha(out/"pubchem_identity.csv"):
        raise ValueError("Collection linkage mismatch")
    for c,h in cm["cache_hashes"].items():
        if sha(out/"pubchem_cache"/(c+".json"))!=h:raise ValueError("Cache changed")
    m,kept,refs,raw,test,pool,panel,original=previous(old)
    u,known,anchor_warnings=known_index(raw,test,pool,panel,kept,refs,original)
    entries=defaultdict(list)
    for r in read_csv(out/"echa_entries.csv"):
        if r["entry_status"]=="provisional_entry":entries[r["CAS"]].append(r)
    identity=read_csv(out/"pubchem_identity.csv")
    if {r["CAS"] for r in identity}!=set(cm["cache_hashes"]):raise ValueError("Collection coverage mismatch")
    records=[]
    for r in identity:
        cas=r["CAS"];x={**r,"component":"","eligibility":"hold","reason":r["status"],"endpoints":""}
        if r["status"]=="resolved_candidate":
            try:
                mol=Chem.MolFromSmiles(r["SMILES"])
                if mol is None:raise ValueError("invalid_SMILES")
                z=structure(r["SMILES"])
                x.update(SMILES=z["canonical_SMILES"],connectivity=z["connectivity"],group=z["group"],
                         fp_sha256=z["fp_sha256"],scaffold=z["scaffold"])
                # Even a resolved structure outside scope is a bridge for exclusion.
                for k in ("canonical_SMILES","connectivity","group","fp_sha256"):
                    u.join("CAS:"+cas,k+":"+z[k])
                if len(Chem.GetMolFrags(mol))!=1:raise ValueError("multi_fragment_hold")
                if not any(a.GetAtomicNum()==6 for a in mol.GetAtoms()):raise ValueError("no_carbon")
                if Chem.MolToInchiKey(mol)!=r["InChIKey"]:raise ValueError("InChIKey_mismatch")
                if r["exact_cas_synonym"].lower()!="true" or r["n_name_hits"]!="1":raise ValueError("identity_hold")
                x.update(eligibility="candidate",reason="")
            except Exception as e:x.update(eligibility="hold",reason=str(e))
        records.append(x)
    roots={u.find("CAS:"+cas) for cas in known}
    by=defaultdict(list)
    for x in records:
        x["component"]=u.find("CAS:"+x["CAS"]);by[x["component"]].append(x)
    added=[]
    for x in records:
        cas=x["CAS"];g=x["component"]
        if g in roots:x.update(eligibility="hold",reason="known_ledger_or_panel_group")
        elif len(by[g])>1:x.update(eligibility="hold",reason="multiple_new_CAS_same_structure_group")
        if x["eligibility"]!="candidate":continue
        rr=entries[cas]
        if not rr or len({r["endpoint"] for r in rr})!=len(rr):raise ValueError("Ambiguous eligible entry")
        x["endpoints"]=";".join(sorted(r["endpoint"] for r in rr))
        for r in rr:
            added.append({"CAS":cas,"SMILES":x["SMILES"],"endpoint":r["endpoint"],"label":P,
              "split":"fit","component":"EU:"+g,"scaffold":x["scaffold"],"origin_source":"ECHA_AnnexVI",
              "original_component":"","original_representation_group":"","CID":x["CID"],"InChIKey":x["InChIKey"],
              **{k:r[k] for k in ("index","CELEX","application","H_codes","source_url")}})
    # Existing fit/evaluation remain unchanged. Only novel, isolated P candidate records are added.
    # No resurrection of prior purges, no changes to references, no EU absent-endpoint U.
    if {r["CAS"] for r in added}&known:raise ValueError("Known CAS leaked")
    if any(u.find("CAS:"+r["CAS"]) in roots for r in added):raise ValueError("Known component leaked")
    if len({(r["component"],r["endpoint"]) for r in added})!=len(added):raise ValueError("Duplicate EU group/endpoint")
    counts=[]
    for dataset in SETS:
        allrows=kept+(added if dataset=="echa_added" else [])
        for ep in EPS:
            for split in sh.SPLITS:
                labs=[r["label"] for r in allrows if r["endpoint"]==ep and r["split"]==split]
                counts.append({"dataset":dataset,"endpoint":ep,"split":split,"P":labs.count(P),"N":labs.count(N),"U":labs.count("U")})
    fails=[r for r in counts if r["split"]=="fit" and min(r["P"],r["N"],r["U"])<10]
    if not added:fails.append({"reason":"No new eligible EU P candidates"})
    write_csv(out/"structure_audit.csv",AUDIT,records)
    write_csv(out/"echa_added_fit.csv",ADDED,added)
    write_csv(out/"cohort_counts.csv",["dataset","endpoint","split","P","N","U"],counts)
    write_csv(out/"original_anchor_warnings.csv",["CAS","SMILES","reason","blocked_keys"],anchor_warnings)
    files=("structure_audit.csv","echa_added_fit.csv","cohort_counts.csv","original_anchor_warnings.csv")
    atomic_json(out/"audit_manifest.json",{"prepare_sha256":sha(out/"prepare_manifest.json"),
       "collection_sha256":sha(out/"collection_manifest.json"),"hashes":{f:sha(out/f) for f in files},
       "settings":m["settings"],"params":m["params"],"new_CAS":len({r["CAS"] for r in added}),
       "new_P":len(added),"added_by_endpoint":dict(Counter(r["endpoint"] for r in added)),
       "status_counts":dict(Counter(r["reason"] or "provisional_candidate" for r in records)),
       "original_anchor_warning_rows":len(anchor_warnings),"blocked":fails,"created_utc":now(),"warning":"Automated identity/classification candidates, not expert-reviewed regulatory ground truth. Existing conflicts unchanged."})
    print("AUDIT COMPLETE",jread(out/"audit_manifest.json"))
    if fails:print("TRAIN BLOCKED",fails)

def load(out):
    p,old=prep_context(out);a=jread(out/"audit_manifest.json")
    if a["prepare_sha256"]!=sha(out/"prepare_manifest.json") or a["collection_sha256"]!=sha(out/"collection_manifest.json"):
        raise ValueError("Audit linkage changed")
    verify(out,a["hashes"])
    cm=jread(out/"collection_manifest.json")
    if cm["identity_sha256"]!=sha(out/"pubchem_identity.csv"):raise ValueError("Identity table changed")
    if a["blocked"]:raise ValueError("TRAIN BLOCKED")
    m,kept,refs,fp=sh.load_audit(BASE,old,False)
    added=read_csv(out/"echa_added_fit.csv")
    for r in added:
        if r["label"]!=P or r["split"]!="fit":raise ValueError("Unexpected EU label/split")
        r.update(learning_label=P,label_candidate=P)
        if r["SMILES"] not in fp:fp[r["SMILES"]]=fp_for(r["SMILES"])
    return a,kept,refs,fp,added

def summary(metrics):
    result=[]
    for d in SETS:
        result.extend({"dataset":d,**r} for r in sh.summarize([r for r in metrics if r["dataset"]==d]))
    return result

def fit_rows(d,kept,added,ep):
    return sh.split_rows(kept,ep,"fit")+([r for r in added if r["endpoint"]==ep] if d=="echa_added" else [])

def train(out,threads,accept):
    if not accept:raise ValueError("Inspect audit first; use --accept-candidates to acknowledge provisional labels")
    a,kept,refs,fp,added=load(out)
    if (out/"training_manifest.json").exists():raise ValueError("Training already complete")
    modeldir=out/"models";modeldir.mkdir(exist_ok=True)
    metrics=[];preds=[];models=[]
    for d in SETS:
        for regime in REGIMES:
            mode,weak=sh.REGIMES[regime]
            for seed in sh.SEEDS:
                for ep in EPS:
                    tr=fit_rows(d,kept,added,ep);vv=sh.split_rows(kept,ep,"validation")
                    anchors=[r for r in tr if r["label"] in (P,N)]
                    bundle=fit_bundle(sh.METHOD,mode,weak,tr,fp,{},a["params"],seed,threads)
                    s,sim=sh.score_rows(bundle,vv,anchors,fp)
                    y=np.array([int(r["label"]==P) for r in vv])
                    t=thresholds(y,s,sim,a["settings"]["min_ad"],a["settings"]["target_precision"],a["settings"]["min_decisions"],False)
                    mm,pp=sh.measure(regime,seed,ep,"validation",tr,vv,s,sim,t,a["settings"],bundle["bags"])
                    metrics.append({"dataset":d,**mm});preds.extend({"dataset":d,**r} for r in pp)
                    path=modeldir/f"{d}__{regime}__{seed}__{ep}.joblib"
                    joblib.dump(bundle,path,compress=3)
                    models.append({"dataset":d,"regime":regime,"seed":seed,"endpoint":ep,"file":path.relative_to(out).as_posix(),
                                   "sha256":sha(path),"threshold":t,"bags":bundle["bags"]})
                print("TRAIN",d,regime,seed,flush=True)
    rank=summary(metrics)
    if any(r["macro_ROC_AUC"]=="" or r["macro_AP"]=="" for r in rank):raise ValueError("Incomplete validation classes")
    rank.sort(key=lambda r:(-r["macro_ROC_AUC"],-r["macro_AP"],r["dataset"],r["regime"]))
    for i,r in enumerate(rank,1):r["rank"]=i
    write_csv(out/"validation_metrics.csv",METRICS,metrics)
    write_csv(out/"validation_predictions.csv",PRED,preds)
    write_csv(out/"validation_ranking.csv",["rank"]+SUMMARY,rank)
    atomic_json(out/"selection.json",{"validation":rank[0],"criterion":"macro validation ROC_AUC then AP; one dataset/regime for four endpoints",
        "warning":"Exploratory; no selection using evaluation results"})
    files=("validation_metrics.csv","validation_predictions.csv","validation_ranking.csv","selection.json")
    atomic_json(out/"training_manifest.json",{"audit_sha256":sha(out/"audit_manifest.json"),"models":models,
       "hashes":{f:sha(out/f) for f in files},"created_utc":now(),"accepted_provisional_candidates":True})
    print("TRAIN COMPLETE",rank[0])

def evaluate(out):
    a,kept,refs,fp,added=load(out);tm=jread(out/"training_manifest.json")
    if tm["audit_sha256"]!=sha(out/"audit_manifest.json"):raise ValueError("Audit changed")
    verify(out,tm["hashes"])
    expected={(d,r,s,e) for d in SETS for r in REGIMES for s in sh.SEEDS for e in EPS}
    if len(tm["models"])!=len(expected) or {(r["dataset"],r["regime"],r["seed"],r["endpoint"]) for r in tm["models"]}!=expected:
        raise ValueError("Incomplete training manifest")
    if (out/"evaluation_manifest.json").exists():raise ValueError("Evaluation already complete")
    metrics=[];preds=[]
    for q in tm["models"]:
        d,regime,seed,ep=(q[k] for k in ("dataset","regime","seed","endpoint"))
        path=out/q["file"]
        if not path.resolve().is_relative_to(out.resolve()) or sha(path)!=q["sha256"]:raise ValueError("Model integrity mismatch")
        model=joblib.load(path) # trusted local artifacts only
        tr=fit_rows(d,kept,added,ep);anchors=[r for r in tr if r["label"] in (P,N)]
        t=q["threshold"]
        if t["n"] is not None:raise ValueError("Negative decision prohibited")
        for stage,rs in (("general_evaluation",sh.split_rows(kept,ep,"general_evaluation")),
                         ("semiconductor",[r for r in refs if r["endpoint"]==ep and r["eligibility"]!="hold"])):
            s,sim=sh.score_rows(model,rs,anchors,fp)
            mm,pp=sh.measure(regime,seed,ep,stage,tr,rs,s,sim,t,a["settings"],q["bags"])
            metrics.append({"dataset":d,**mm});preds.extend({"dataset":d,**r} for r in pp)
    selected=jread(out/"selection.json")["validation"]
    write_csv(out/"evaluation_metrics.csv",METRICS,metrics)
    write_csv(out/"evaluation_predictions.csv",PRED,preds)
    write_csv(out/"evaluation_overall.csv",SUMMARY,summary(metrics))
    sel=[r for r in preds if r["dataset"]==selected["dataset"] and r["regime"]==selected["regime"]]
    tri=sh.triage(sel,refs,a["settings"])
    fields=["dataset","regime","CAS","endpoint","chemical","process","reference_status","structure_eligibility",
        "mean_score","score_sd","nearest_train_similarity","P_votes","action","within_endpoint_priority","domestic_status","domestic_label"]
    write_csv(out/"selected_semiconductor_triage.csv",fields,[{"dataset":selected["dataset"],**r} for r in tri])
    files=("evaluation_metrics.csv","evaluation_predictions.csv","evaluation_overall.csv","selected_semiconductor_triage.csv")
    atomic_json(out/"evaluation_manifest.json",{"training_sha256":sha(out/"training_manifest.json"),
       "selection":selected,"hashes":{f:sha(out/f) for f in files},"created_utc":now(),
       "warning":"Same historical evaluation panel; no independent external claim; no safety classification."})
    print("EVALUATION COMPLETE")

def smoke(excel):
    assert valid_cas("64-19-7") and not valid_cas("64-19-8")
    assert set(PATTERNS)==set(EPS)
    # Regression test: frozen keys must work even if tautomer recomputation fails.
    from unittest.mock import patch
    frozen={"CAS":"64-19-7","SMILES":"CC(=O)O","connectivity":"CC(=O)O","group":"CC(=O)O"}
    with patch(__name__+".structure",side_effect=ValueError("simulated tautomer limit")):
        u,known,warnings=known_index([frozen],[],[],[],[],[],[])
    assert known=={"64-19-7"} and not warnings
    assert u.find("CAS:64-19-7")==u.find("group:CC(=O)O")
    assert u.find("CAS:64-19-7")==u.find("fp_sha256:"+sh.fp_hash(fp_for("CC(=O)O")))
    print("Frozen structure-key regression smoke OK")
    if excel.exists():
        assert sha(excel)==SOURCE_SHA
        w=load_workbook(excel,read_only=True,data_only=True)
        try:a,h=raw_table(w["ATP23"],3),raw_table(w["History"],1)
        finally:w.close()
        active,future=asof(a,h,CUTOFF)
        entries=hazard_entries(active)
        assert (len(a),len(h),len(active),len(future))==(4441,6281,4419,32)
        assert sum(r["status"]=="future_replaced_by_history" for r in future)==10
        assert len({r["CAS"] for r in entries if r["CAS"]})==1598
        print("Workbook smoke OK",Counter(r["endpoint"] for r in entries))
    print("Smoke OK; no PubChem queries or training.")

def probe():
    r=resolve_cas("64-19-7")
    if r["status"]!="resolved_candidate" or int(r["CID"])!=176:
        raise ValueError("PubChem probe failed: "+str(r))
    print("PubChem probe OK: CAS 64-19-7, CID 176, exact synonym, SMILES/InChIKey")

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("command",choices=("smoke","probe","prepare","collect","reuse","audit","train","evaluate"))
    ap.add_argument("--excel",type=Path,default=DEFAULT_EXCEL)
    ap.add_argument("--run",default="semiconductor_echa_v17")
    ap.add_argument("--previous-run",default="semiconductor_holdout_v15")
    ap.add_argument("--reuse-from",default="semiconductor_echa_v17")
    ap.add_argument("--threads",type=int,default=2)
    ap.add_argument("--accept-candidates",action="store_true")
    a=ap.parse_args()
    if not re.fullmatch(r"semiconductor_echa_v17(?:_[A-Za-z0-9_-]+)?",a.run):ap.error("Use v17 run name")
    if not re.fullmatch(r"semiconductor_holdout_v15(?:_[A-Za-z0-9_-]+)?",a.previous_run):ap.error("Use v15 run name")
    if a.threads<1:ap.error("Positive threads required")
    out=BASE/a.run
    if a.command=="smoke":smoke(a.excel)
    elif a.command=="probe":probe()
    elif a.command=="prepare":prepare(a.excel,BASE/a.previous_run,out)
    elif a.command=="collect":collect(out)
    elif a.command=="reuse":
        if not re.fullmatch(r"semiconductor_echa_v17(?:_[A-Za-z0-9_-]+)?",a.reuse_from):ap.error("Use v17 source run")
        reuse_collection(out,BASE/a.reuse_from)
    elif a.command=="audit":audit(out)
    elif a.command=="train":train(out,a.threads,a.accept_candidates)
    else:evaluate(out)

if __name__=="__main__":main()
