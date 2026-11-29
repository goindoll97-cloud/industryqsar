"""NITE government GHS workbook snapshot and domestic comparison, v0.5.
No network credentials, no training, no automatic confirmed negatives.
"""
import argparse
import csv
import hashlib
import json
import re
import shutil
import unicodedata
from collections import Counter, defaultdict
from pathlib import Path
from urllib.parse import urlparse
from zipfile import is_zipfile

import requests
from openpyxl import load_workbook
from collect import ROOT, valid_cas, write_csv, now
from ghs_gap import ENDPOINTS, atomic_json
from expand500 import read_csv, sha

BASE="https://www.chem-info.nite.go.jp/chem/english/ghs/files/"
SOURCES={"classification":BASE+"list_all_e.xlsx",
         "rationale":BASE+"list_all_rationale_e.xlsx"}
PAGE="https://www.chem-info.nite.go.jp/chem/english/ghs/ghs_download.html"
FIELDS=["CAS","cas_raw","name","substance_id","fiscal_year","year_raw","endpoint",
        "category","label_candidate","status","classification_raw","sheet","row","column",
        "source_url","source_sha256","source_version"]
KEYS=("carcinogenicity","mutagenicity","reproductive","stot_re")
CAS_RE=re.compile(r"(?<!\d)\d{2,7}-\d{2}-\d(?!\d)")
def norm(value):
    return re.sub(r"\s+"," ",unicodedata.normalize("NFKC",str(value or "")).replace("\u2212","-")).strip()
def compact(value):
    return re.sub(r"[^a-z0-9\u3040-\u30ff\u3400-\u9fff]","",norm(value).lower())
def cas_list(value):
    return sorted({c for c in CAS_RE.findall(norm(value)) if valid_cas(c)})
def fiscal_year(value):
    s=norm(value)
    m=re.search(r"(?<!\d)(20\d{2})(?!\d)",s)
    if m: return int(m.group(1))
    m=re.fullmatch(r"(?:FY\s*)?([HR]|平成|令和)\s*(\d{1,2}|元)\s*(?:年度)?",s,re.I)
    if m:
        n=1 if m.group(2)=="元" else int(m.group(2))
        return (1988 if m.group(1).upper() in ("H","平成") else 2018)+n
    return None
def category(value,ep):
    s=norm(value);low=s.lower()
    if not s or low in ("-","—","–","n/a","na"): return "","U","blank_or_dash"
    if re.search(r"not classifiable|classification (?:is )?not possible|cannot be classified|insufficient data|分類できない|分類不能",low):
        return "","U","classification_not_possible"
    if re.search(r"not applicable|分類対象外",low): return "","U","not_applicable"
    if re.fullmatch(r"(?:not classified|not classed|not in category|not classified into (?:a |any )?category|区分に該当しない|区分外)(?:[.。])?",low):
        return "","N_candidate","explicit_not_classified_review"
    if ep=="reproductive" and re.search(r"lactation|授乳",low) and not re.search(r"(?:category|区分)\s*[12]",low):
        return "","U","lactation_only_out_of_scope"
    cats={x.upper() for x in re.findall(r"(?:category\s*|区分\s*)([12](?:[ab])?)(?![a-z0-9])",low)}
    if not cats and re.fullmatch(r"[12][AB]?",s,re.I): cats={s.upper()}
    if len(cats)==1:
        c=next(iter(cats))
        if c in ENDPOINTS[ep][1] and not re.search(r"not classified|not applicable|分類できない|区分外|区分に該当しない",low):
            return c,"P_candidate","category_positive_review"
    return "","U","complex_or_unparsed_review"
def header_key(value):
    x=compact(value)
    if "carcinogenicity" in x or "発がん性" in x or "発癌性" in x: return "carcinogenicity"
    if "germcellmutagenicity" in x or "生殖細胞変異原性" in x: return "mutagenicity"
    if ("reproductivetoxicity" in x or "生殖毒性" in x) and not any(y in x for y in ("lactation","授乳")): return "reproductive"
    if (("specifictargetorgantoxicity" in x or "stot" in x or "特定標的臓器毒性" in x) and
        ("repeated" in x or "反復" in x)): return "stot_re"
    if x in ("cas","casrn","casno","casnumber","casregistrynumber","cas登録番号","cas番号"): return "CAS"
    if x in ("substancename","chemicalname","name","物質名","物質名称","化学物質名","化学物質名称"): return "name"
    if x in ("substanceid","id","物質id","分類id","分類番号"): return "substance_id"
    if x in ("fy","fiscalyear","classificationyear","year","分類年度","年度"): return "year"
    return None
def inspect_workbook(path,out):
    wb=load_workbook(path,read_only=True,data_only=True)
    info=[]
    for ws in wb:
        first=[]
        for i,row in enumerate(ws.iter_rows(min_row=1,max_row=min(ws.max_row or 25,25),values_only=True),1):
            first.append({"row":i,"cells":[[j,norm(v)[:240]] for j,v in enumerate(row,1) if norm(v)]})
        info.append({"sheet":ws.title,"max_row":ws.max_row,"max_column":ws.max_column,"first_rows":first})
    wb.close()
    atomic_json(out/"workbook_layout.json",info)
    return info
def detect_layout(info):
    options=[]
    for ws in info:
        hits=defaultdict(set);headrows=[]
        for r in ws["first_rows"]:
            for col,v in r["cells"]:
                key=header_key(v)
                if key:
                    hits[key].add(col);headrows.append(r["row"])
        required={"CAS",*KEYS}
        if not required.issubset(hits) or any(len(hits[k])!=1 for k in required): continue
        cols={k:next(iter(v)) for k,v in hits.items() if len(v)==1}
        if len(set(cols[k] for k in required))!=len(required): continue
        options.append({"sheet":ws["sheet"],"header_row":max(headrows),"columns":cols})
    if len(options)!=1:
        raise ValueError("Cannot uniquely identify workbook header. See workbook_layout.json; supply --layout JSON (sheet, header_row, columns).")
    return options[0]
def get_source(out,kind,local=None):
    raw=out/"raw";raw.mkdir(exist_ok=True)
    dst=raw/(kind+".xlsx");meta=raw/(kind+".json")
    if dst.exists():
        if not meta.exists(): raise ValueError("Workbook metadata missing; use a new run")
        info=json.loads(meta.read_text(encoding="utf-8"))
        if sha(dst)!=info["sha256"]: raise ValueError("Workbook checksum mismatch; use a new run")
        if local and sha(Path(local))!=info["sha256"]: raise ValueError("Existing snapshot differs; use a new --run")
        return dst,info
    tmp=raw/(kind+".part")
    try:
        if local:
            shutil.copyfile(local,tmp);url="local_input:"+Path(local).name
            info={"source_url":url,"source_version":"local_snapshot"}
        else:
            url=SOURCES[kind]
            with requests.get(url,stream=True,timeout=(15,120),headers={"User-Agent":"KM-RET research dataset collector/0.5"}) as r:
                r.raise_for_status()
                host=urlparse(r.url)
                if host.scheme!="https" or not (host.hostname=="nite.go.jp" or (host.hostname or "").endswith(".nite.go.jp")):
                    raise ValueError("Unexpected download host")
                with tmp.open("wb") as f:
                    for chunk in r.iter_content(1024*256): f.write(chunk)
                info={"source_url":r.url,"source_version":r.headers.get("Last-Modified") or "downloaded_snapshot"}
        if not is_zipfile(tmp): raise ValueError("Download is not an XLSX workbook. Use --classification-file or --rationale-file from official page.")
        # Close both the workbook archive and the caller-owned file handle
        # before renaming the temporary file (required on Windows).
        with tmp.open("rb") as handle:
            wb=load_workbook(handle,read_only=True,data_only=True)
            wb.close()
        tmp.replace(dst)
        info.update(sha256=sha(dst),retrieved_utc=now(),official_page=PAGE)
        atomic_json(meta,info)
    finally:
        if tmp.exists(): tmp.unlink()
    return dst,info
def extract(path,meta,layout):
    cols=layout["columns"];required={"CAS",*KEYS}
    if not required.issubset(cols) or any(not isinstance(v,int) or v<1 for v in cols.values()):
        raise ValueError("Invalid column mapping (1-based integers)")
    if len(set(cols[k] for k in required))!=len(required): raise ValueError("Overlapping required columns")
    wb=load_workbook(path,read_only=True,data_only=True)
    ws=wb[layout["sheet"]];rows=[];excluded=[]
    for i,row in enumerate(ws.iter_rows(min_row=int(layout["header_row"])+1,values_only=True),int(layout["header_row"])+1):
        def at(k):
            j=cols.get(k,0)
            return norm(row[j-1]) if j and j<=len(row) else ""
        casraw=at("CAS");cases=cas_list(casraw)
        if not cases:
            if any(at(k) for k in ("CAS","name","substance_id",*KEYS)):
                excluded.append({"sheet":ws.title,"row":i,"cas_raw":casraw,"name":at("name"),"reason":"no_valid_cas"})
            continue
        # A multi-CAS or annotated CAS cell cannot be a single-substance label without review.
        identity_ok=len(cases)==1 and norm(casraw)==cases[0]
        for cas in cases:
            for ep in KEYS:
                raw=at(ep);cat,label,status=category(raw,ep)
                if not identity_ok: label,status="U","multi_or_annotated_cas_hold"
                rows.append({"CAS":cas,"cas_raw":casraw,"name":at("name"),"substance_id":at("substance_id"),
                    "fiscal_year":fiscal_year(at("year")) or "","year_raw":at("year"),"endpoint":ep,
                    "category":cat,"label_candidate":label,"status":status,"classification_raw":raw,
                    "sheet":ws.title,"row":i,"column":cols[ep],"source_url":meta["source_url"],
                    "source_sha256":meta["sha256"],"source_version":meta["source_version"]})
    wb.close()
    if not rows: raise ValueError("No valid CAS rows parsed; inspect column mapping")
    return rows,excluded
def collapse(rows):
    groups=defaultdict(list)
    for r in rows: groups[(r["CAS"],r["endpoint"])].append(r)
    result=[]
    for key,group in sorted(groups.items()):
        # Blank later entries may be partial reclassifications. Never assume they replace earlier data.
        nonblank=[r for r in group if r["status"]!="blank_or_dash"] or group
        years=[r["fiscal_year"] for r in nonblank]
        dated=all(isinstance(y,int) for y in years)
        selected=[r for r in nonblank if r["fiscal_year"]==max(years)] if dated else nonblank
        signatures={(r["category"],r["label_candidate"],r["status"]) for r in selected}
        row=dict(selected[0])
        if len(signatures)>1 or (len(group)>1 and not dated and len({r["classification_raw"] for r in nonblank})>1):
            row.update(category="",label_candidate="U",status="historical_or_duplicate_conflict_hold")
        elif any(r["status"]=="multi_or_annotated_cas_hold" for r in selected):
            row.update(category="",label_candidate="U",status="multi_or_annotated_cas_hold")
        row.update(n_source_rows=len(group),selected_rows="|".join(str(r["row"]) for r in selected),
                   resolution="latest_nonblank_fiscal_year_candidate" if dated else "year_not_verified")
        result.append(row)
    return result
def build_nite(args,out):
    path,meta=get_source(out,"classification",args.classification_file)
    info=inspect_workbook(path,out)
    layout=json.loads(Path(args.layout).read_text(encoding="utf-8")) if args.layout else detect_layout(info)
    atomic_json(out/"selected_layout.json",layout)
    rows,excluded=extract(path,meta,layout);latest=collapse(rows)
    write_csv(out/"nite_history.csv",FIELDS,rows)
    write_csv(out/"nite_excluded_rows.csv",["sheet","row","cas_raw","name","reason"],excluded)
    write_csv(out/"nite_labels.csv",FIELDS+["n_source_rows","selected_rows","resolution"],latest)
    cases=sorted({r["CAS"] for r in latest})
    write_csv(out/"inventory.csv",["CAS","name"],[{"CAS":cas,"name":next(r["name"] for r in latest if r["CAS"]==cas)} for cas in cases])
    review=out/"nite_review.csv"
    if not review.exists():
        write_csv(review,["CAS","endpoint","reviewed_label","review_status","evidence_source","notes"],
            [{"CAS":r["CAS"],"endpoint":r["endpoint"],"review_status":"pending"} for r in latest])
    counts={k:dict(Counter(r["status"] for r in latest if r["endpoint"]==k)) for k in KEYS}
    summary={"unique_cas":len(cases),"historical_endpoint_rows":len(rows),"excluded_rows":len(excluded),
             "endpoint_status":counts,"confirmed_negative":0,"source":meta,"layout":layout,
             "limitation":"Government all-fiscal-year workbook; latest nonblank fiscal-year candidates, not official integrated NITE Japan-GHS. Review partial revisions, errata and substance identity.",
             "generated_utc":now()}
    atomic_json(out/"nite_summary.json",summary);print(json.dumps(summary,ensure_ascii=False,indent=2))
def compare(args,out):
    domestic=ROOT/"outputs/kosha_msds"/args.domestic_run
    inv={r["CAS"] for r in read_csv(domestic/"inventory.csv")}
    labels={(r["CAS"],r["endpoint"]):r for r in read_csv(domestic/"ghs_labels.csv")}
    nite=read_csv(out/"nite_labels.csv");result=[];hold=set()
    for r in nite:
        cas,ep=r["CAS"],r["endpoint"];kr=labels.get((cas,ep),{})
        if r["label_candidate"] not in ("P_candidate","N_candidate"): continue
        if cas not in inv: group="outside_domestic_snapshot_lookup_required"
        elif not kr or kr["status"] in ("not_collected","empty_or_schema_review"): group="domestic_collection_pending"
        elif r["label_candidate"]=="P_candidate":
            if kr["label"]=="P":
                group="concordant_positive" if kr["category"]==r["category"] else "category_difference_review"
            elif kr["status"]=="endpoint_not_listed": group="domestic_endpoint_not_listed"
            elif kr["status"]=="classification_data_missing": group="domestic_classification_data_missing"
            else: group="domestic_review_required"
        elif kr["label"]=="P": group="domestic_positive_foreign_nonclassification_review"
        else: group="foreign_nonclassification_candidate"
        result.append(dict(r,domestic_label=kr.get("label",""),domestic_category=kr.get("category",""),
                           domestic_status=kr.get("status",""),comparison_group=group))
        # Candidate only; hold out all potentially evaluated CAS until final test selection.
        if group!="concordant_positive":hold.add(cas)
    write_csv(out/"nite_kosha_comparison.csv",FIELDS+["domestic_label","domestic_category","domestic_status","comparison_group"],result)
    write_csv(out/"external_candidate_holdout_cas.csv",["CAS"],[{"CAS":x} for x in sorted(hold)])
    atomic_json(out/"comparison_summary.json",{"domestic_run":args.domestic_run,
        "domestic_inventory":len(inv),"domestic_labels_sha256":sha(domestic/"ghs_labels.csv"),
        "nite_labels_sha256":sha(out/"nite_labels.csv"),"comparison_rows":len(result),
        "groups":dict(Counter(r["comparison_group"] for r in result)),"candidate_holdout_cas":len(hold),
        "warning":"Candidate ledger only; outside snapshot is not KOSHA absence. Verify foreign source, exact CAS lookup, structure overlaps and shared evidence before external testing."})
    print("Comparison saved; candidate holdout CAS:",len(hold))
def reuse_structures(args,out):
    domestic=ROOT/"outputs/kosha_msds"/args.domestic_run/"raw/pubchem"
    dst=out/"raw/pubchem";dst.mkdir(parents=True,exist_ok=True)
    copied=0
    for r in read_csv(out/"inventory.csv"):
        cas=r["CAS"]
        if not valid_cas(cas):continue
        a,b=domestic/(cas+".json"),dst/(cas+".json")
        if a.exists() and not b.exists():
            try:
                record=json.loads(a.read_text(encoding="utf-8"))
                if record.get("CAS")==cas:shutil.copyfile(a,b);copied+=1
            except (ValueError,OSError):pass
    print("PubChem caches reused:",copied)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("command",choices=["download","inspect","build","compare","reuse-structures"])
    p.add_argument("--run",default="nite_ghs_v05")
    p.add_argument("--domestic-run",default="ghs_gap_v04")
    p.add_argument("--classification-file")
    p.add_argument("--rationale-file")
    p.add_argument("--with-rationale",action="store_true")
    p.add_argument("--layout",help="Explicit JSON sheet/header_row/columns mapping")
    a=p.parse_args()
    if not all(re.fullmatch(r"[A-Za-z0-9_-]+",s) for s in (a.run,a.domestic_run)) or a.run==a.domestic_run:p.error("Invalid run names")
    out=ROOT/"outputs/kosha_msds"/a.run;out.mkdir(parents=True,exist_ok=True)
    if a.command=="download":
        get_source(out,"classification",a.classification_file)
        if a.with_rationale or a.rationale_file:get_source(out,"rationale",a.rationale_file)
        print("Saved workbook snapshot(s) to",out/"raw")
    elif a.command=="inspect":
        path,_=get_source(out,"classification",a.classification_file)
        inspect_workbook(path,out);print(out/"workbook_layout.json")
    elif a.command=="build":build_nite(a,out)
    elif a.command=="compare":compare(a,out)
    else:reuse_structures(a,out)
if __name__=="__main__":
    try:main()
    except (ValueError,RuntimeError,OSError,KeyError,requests.RequestException) as e:raise SystemExit(str(e)) from None
