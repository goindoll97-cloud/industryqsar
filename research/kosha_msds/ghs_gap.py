"""Korean GHS information-gap study v0.4: inventory, section 2, evidence audit.
No hazard negatives or final toxicological conclusions are inferred automatically.
"""
import argparse
import csv
import json
import re
import shutil
from collections import Counter, defaultdict
from pathlib import Path
from collect import (ROOT, Client, ApiResultError, valid_cas, parse_xml,
                     validate_detail, detail_endpoint, detail_fields, write_csv, now)
from expand500 import FIELDS, STOP_CODES, read_csv, sha, eligible

ENDPOINTS = {
    "carcinogenicity": (r"발암성", {"1":"H350","1A":"H350","1B":"H350","2":"H351"}),
    "mutagenicity": (r"생식세포\s*변이원성", {"1":"H340","1A":"H340","1B":"H340","2":"H341"}),
    "reproductive": (r"생식독성", {"1":"H360","1A":"H360","1B":"H360","2":"H361"}),
    "stot_re": (r"특정\s*표적\s*장기\s*독성\s*\(\s*반복\s*노출\s*\)", {"1":"H372","2":"H373"}),
}
LABEL_FIELDS = ["CAS","chem_id","name","endpoint","label","status","category","hazard_codes",
                "classification_raw","hazard_raw","source_file","source_sha256"]
INV_FIELDS=FIELDS+["selection_group","competing_ids"]
NO_INFO = re.compile(r"^(?:자료\s*없음|해당\s*없음|분류\s*되지\s*않음|미분류|없음|[-–—])\.?$")
H_CODE = re.compile(r"^\s*(H\d{3}[A-Za-z]*)\s*[:：]",re.I)

def atomic_json(path,data):
    tmp=path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data,ensure_ascii=False,indent=2),encoding="utf-8")
    tmp.replace(path)

def choose_inventory(candidates, previous):
    by_cas=defaultdict(dict)
    by_id=defaultdict(set)
    for row in [*previous,*candidates]:
        if eligible(row):
            by_cas[row["CAS"]].setdefault(row["chem_id"],row)
            by_id[row["chem_id"]].add(row["CAS"])
    conflict={cid for cid,cases in by_id.items() if len(cases)>1}
    old={r["CAS"]:r["chem_id"] for r in previous if eligible(r)}
    inventory=[]; audit=[]
    for cas,group in sorted(by_cas.items()):
        ids=sorted(cid for cid in group if cid not in conflict)
        if not ids: continue
        cid=old[cas] if old.get(cas) in ids else ids[0]
        inventory.append(dict(group[cid],competing_ids=len(ids)))
        for other in group:
            audit.append({"CAS":cas,"chem_id":other,"status":"conflicting_id" if other in conflict else
                          "selected" if other==cid else "alternate_id_hold"})
    return inventory,audit

def verify_inventory(out):
    info=json.loads((out/"selection.json").read_text(encoding="utf-8"))
    if sha(out/"inventory.csv")!=info["inventory_sha256"]:
        raise ValueError("Frozen inventory changed; use new run")
    rows=read_csv(out/"inventory.csv")
    if len(rows)!=info["selected"] or len({r["CAS"] for r in rows})!=len(rows):
        raise ValueError("Inventory count/uniqueness mismatch")
    return rows

def checked_detail(path,cid,sec):
    data=path.read_bytes()
    meta=json.loads(path.with_suffix(".json").read_text(encoding="utf-8"))
    if (meta.get("sha256")!=sha(path) or meta.get("endpoint")!=detail_endpoint(sec)
        or str(meta.get("parameters",{}).get("chemId"))!=cid):
        raise ValueError("Detail cache provenance mismatch")
    rows,_=parse_xml(data)
    validate_detail(rows,sec)
    return rows

def reuse_cache(out,source,rows):
    known={(r["CAS"],r["chem_id"]) for r in read_csv(source/"inventory.csv")}
    counts=Counter()
    for r in rows:
        cas,cid=r["CAS"],r["chem_id"]
        if (cas,cid) not in known: continue
        for sec in (1,2,3,11,15,16):
            rel=Path("raw/detail_v02")/cid/f"{sec:02}.xml"
            src,dst=source/rel,out/rel
            if not src.exists() or dst.exists(): continue
            try: checked_detail(src,cid,sec)
            except (ValueError,OSError,KeyError): continue
            dst.parent.mkdir(parents=True,exist_ok=True)
            shutil.copy2(src,dst);shutil.copy2(src.with_suffix(".json"),dst.with_suffix(".json"))
            counts[str(sec)]+=1
        src=source/"raw/pubchem"/(cas+".json");dst=out/"raw/pubchem"/(cas+".json")
        if src.exists() and not dst.exists():
            try:
                if json.loads(src.read_text(encoding="utf-8")).get("CAS")==cas:
                    dst.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(src,dst);counts["pubchem"]+=1
            except (ValueError,OSError): pass
    return dict(counts)

def prepare(args,out):
    if (out/"selection.json").exists():
        verify_inventory(out);print("Frozen inventory exists.");return
    source=ROOT/"outputs/kosha_msds"/args.source_run
    path=source/"discovery_candidates.csv"
    if not path.exists(): raise ValueError("Missing existing expanded discovery_candidates.csv; keep original run")
    old=read_csv(source/"inventory.csv")
    if (source/"selection.json").exists():
        manifest=json.loads((source/"selection.json").read_text(encoding="utf-8"))
        for f,k in (("inventory.csv","inventory_sha256"),("discovery_candidates.csv","candidate_sha256")):
            if manifest.get(k)!=sha(source/f): raise ValueError("Source selection checksum mismatch: "+f)
    rows,audit=choose_inventory(read_csv(path),old)
    if not rows: raise ValueError("No eligible candidates")
    write_csv(out/"inventory.csv",INV_FIELDS,rows)
    write_csv(out/"identity_audit.csv",["CAS","chem_id","status"],audit)
    reused=reuse_cache(out,source,rows)
    atomic_json(out/"selection.json",{"version":"0.4","selected":len(rows),"source_run":args.source_run,
        "source_candidates_sha256":sha(path),"inventory_sha256":sha(out/"inventory.csv"),"reused":reused,
        "created_utc":now(),"scope":"all eligible unique CAS in existing name-query candidate snapshot, not complete KOSHA catalog; no hazard selection"})
    print(f"Frozen CAS count: {len(rows)}; reused: {reused}")

def classify(b02,b0406,available=True,identity_hold=False):
    """Record observed GHS labels, not biological truth.
    Only concordant category+H code produces a provisional P.
    Explicit nonclassification is retained for review but never auto-N.
    """
    clauses=[x.strip() for x in re.split(r"[|\r\n]+",b02) if x.strip()]
    codes={m.group(1).upper() for x in re.split(r"[|\r\n]+",b0406)
           if (m:=H_CODE.match(x))}
    result={}
    for endpoint,(pattern,mapping) in ENDPOINTS.items():
        relevant=[];cats=set();negative_claim=False;unparsed=False
        for clause in clauses:
            m=re.match(r"^"+pattern+r"\s*[:：]\s*(.*)$",clause)
            if not m: continue
            value=m.group(1).strip()
            if endpoint=="reproductive" and "수유" in value and not re.search(r"구분\s*[12]",value): continue
            relevant.append(clause)
            cm=re.match(r"^구분\s*([12](?:[ABab])?)(?![A-Za-z0-9])",value)
            if cm and cm.group(1).upper() in mapping: cats.add(cm.group(1).upper())
            elif NO_INFO.fullmatch(value): negative_claim=True
            else: unparsed=True
        relevant_codes=sorted(c for c in codes if c[:4] in set(mapping.values()))
        category=next(iter(cats)) if len(cats)==1 else ""
        expected=mapping.get(category,"")
        actual={c[:4] for c in relevant_codes}
        label="U"
        if not available: status="not_collected"
        elif identity_hold: status="identity_hold"
        elif len(cats)>1 or unparsed or (cats and negative_claim): status="classification_conflict_or_unparsed"
        elif category and actual=={expected}: label,status="P","concordant_positive"
        elif category and not actual: status="category_only_review"
        elif category and actual!={expected}: status="category_code_conflict"
        elif actual: status="hazard_code_only_review"
        elif negative_claim: status="explicit_nonclassification_review"
        elif not b02.strip() or NO_INFO.fullmatch(b02.strip()): status="classification_data_missing"
        else: status="endpoint_not_listed"
        result[endpoint]={"label":label,"status":status,"category":category,
             "hazard_codes":"|".join(relevant_codes)}
    return result

def build_labels(out):
    records=verify_inventory(out)
    labels=[]; raw_rows=[];counts=defaultdict(Counter)
    for r in records:
        cid=r["chem_id"];cas=r["CAS"]
        path=out/"raw/detail_v02"/cid/"02.xml"
        b02=b0406=""; digest=""; status="not_collected";available=False
        if path.exists():
            rows=checked_detail(path,cid,2)
            fields=[detail_fields(x) for x in rows]
            a=[v for n,v,c,p in fields if c=="B02"]
            b=[v for n,v,c,p in fields if c=="B0406"]
            if len(a)==1 and len(b)==1:
                b02,b0406=a[0],b[0];available=True;status="ok"
            else: status="empty_or_schema_review"
            digest=sha(path)
        identity_hold=int(r.get("competing_ids") or 1)>1
        raw_rows.append({"CAS":cas,"chem_id":cid,"name":r["name"],"status":status,
                         "B02":b02,"B0406":b0406,"source_sha256":digest})
        for endpoint,val in classify(b02,b0406,available,identity_hold).items():
            if status=="empty_or_schema_review": val["status"]=status
            row={k:r[k] for k in ("CAS","chem_id","name")}
            row.update(endpoint=endpoint,**val,classification_raw=b02,hazard_raw=b0406,
                       source_file=str(path.relative_to(out)) if path.exists() else "",source_sha256=digest)
            labels.append(row);counts[endpoint][val["status"]]+=1
    write_csv(out/"ghs_raw.csv",["CAS","chem_id","name","status","B02","B0406","source_sha256"],raw_rows)
    write_csv(out/"ghs_labels.csv",LABEL_FIELDS,labels)
    # Review ledger is separate; automated reruns never change expert decisions.
    review=out/"label_review.csv"
    if not review.exists():
        write_csv(review,["CAS","chem_id","endpoint","reviewed_label","review_status","evidence_source","notes"],
                  [{"CAS":r["CAS"],"chem_id":r["chem_id"],"endpoint":r["endpoint"],
                    "review_status":"pending"} for r in labels])
    summary={"inventory":len(records),"section2_parsed":sum(r["status"]=="ok" for r in raw_rows),
             "endpoints":{k:dict(v) for k,v in counts.items()},
             "provisional_positive":{k:v["concordant_positive"] for k,v in counts.items()},
             "automatic_negative":0,"label_scope":"observed KOSHA GHS classification, not clinical toxicity",
             "generated_utc":now()}
    atomic_json(out/"ghs_summary.json",summary);print(json.dumps(summary,ensure_ascii=False,indent=2))

def collect_sections(args,out):
    records=verify_inventory(out);client=Client(args,out)
    stopped="";consecutive=0;states=[]
    for sec in args.sections:
        for i,r in enumerate(records,1):
            cid=r["chem_id"];rel=Path("raw/detail_v02")/cid/f"{sec:02}.xml";path=out/rel
            if path.exists():
                rows=checked_detail(path,cid,sec); status="ok" if rows else "empty"
            elif stopped or client.calls>=client.limit:
                status="pending_budget_or_stop"
            else:
                try:
                    rows,_=client.get(detail_endpoint(sec),{"chemId":cid},rel)
                    status="ok" if rows else "empty";consecutive=0
                except (ValueError,RuntimeError) as e:
                    status=str(e);consecutive+=1
                    if isinstance(e,RuntimeError) or (isinstance(e,ApiResultError) and e.code in STOP_CODES) or consecutive>=5:
                        stopped=status
                if i%100==0 or stopped: print(f"Section {sec}: {i}/{len(records)}, new calls {client.calls}")
            states.append({"CAS":r["CAS"],"chem_id":cid,"section":sec,"status":status})
        write_csv(out/"ghs_collection_audit.csv",["CAS","chem_id","section","status"],states)
    progress={"new_api_attempts":client.calls,"stop_reason":stopped,
              "by_section":{str(s):dict(Counter(r["status"] for r in states if r["section"]==s)) for s in args.sections}}
    atomic_json(out/"ghs_progress.json",progress);print(json.dumps(progress,ensure_ascii=False,indent=2))
    build_labels(out)

def external_audit(args,out):
    """Compare a manually normalized, source-traceable foreign classification ledger.
    Outside snapshot does not mean absent from KOSHA. No training is performed here.
    """
    if not args.foreign: raise ValueError("--foreign CSV required")
    rows=verify_inventory(out);known={r["CAS"] for r in rows}
    labels={(r["CAS"],r["endpoint"]):r for r in read_csv(out/"ghs_labels.csv")}
    foreign=read_csv(Path(args.foreign))
    result=[];hold=set()
    for r in foreign:
        cas=r["CAS"].strip();ep=r["endpoint"].strip();cat=r["category"].strip().upper()
        if not valid_cas(cas) or ep not in ENDPOINTS or cat not in ENDPOINTS[ep][1]:
            raise ValueError("Invalid foreign CAS/endpoint/category")
        if not all(r.get(k,"").strip() for k in ("jurisdiction","source_url","source_version","review_status")):
            raise ValueError("Foreign provenance fields required")
        if r["review_status"]!="accepted": continue
        hold.add(cas);local=labels.get((cas,ep),{})
        if cas not in known: group="outside_sample_lookup_required"
        elif local.get("status") in ("not_collected","empty_or_schema_review"): group="domestic_collection_pending"
        elif local.get("label")=="P": group="concordant" if local.get("category")==cat else "category_difference_review"
        elif local.get("status")=="endpoint_not_listed": group="domestic_endpoint_not_listed"
        elif local.get("status")=="classification_data_missing": group="domestic_classification_data_missing"
        else: group="domestic_review_required"
        result.append(dict(r,domestic_category=local.get("category",""),domestic_status=local.get("status",""),test_group=group))
    write_csv(out/"foreign_comparison.csv",["CAS","endpoint","category","jurisdiction","source_url",
        "source_version","review_status","domestic_category","domestic_status","test_group"],result)
    write_csv(out/"external_holdout_cas.csv",["CAS"],[{"CAS":x} for x in sorted(hold)])
    print("CAS holdout list only. Before training also exclude duplicate structures and audit shared sources.")

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("command",choices=["prepare","collect","build","external"])
    p.add_argument("--run",default="ghs_gap_v04")
    p.add_argument("--source-run",default="expanded_500_v03")
    p.add_argument("--max-calls",type=int,default=1500)
    p.add_argument("--delay",type=float,default=0.35)
    p.add_argument("--key-var")
    p.add_argument("--sections",type=int,nargs="+",default=[2],choices=[1,2,3,11,15,16])
    p.add_argument("--foreign")
    a=p.parse_args()
    if not all(re.fullmatch(r"[A-Za-z0-9_-]+",v) for v in (a.run,a.source_run)) or a.run==a.source_run:
        p.error("Use distinct safe run names")
    if a.max_calls<1 or a.delay<0 or len(set(a.sections))!=len(a.sections): p.error("Invalid limits or duplicate sections")
    out=ROOT/"outputs/kosha_msds"/a.run;out.mkdir(parents=True,exist_ok=True)
    if a.command=="prepare": prepare(a,out);build_labels(out)
    elif a.command=="collect": collect_sections(a,out)
    elif a.command=="build": build_labels(out)
    else: external_audit(a,out)

if __name__=="__main__":
    try: main()
    except (ValueError,RuntimeError,OSError,KeyError) as exc: raise SystemExit(str(exc)) from None
