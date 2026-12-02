"""v2.2: source-restricted NIST/NITE/NTP CEBS reference audit.
No automatic toxicity labels. Audit BEFORE model predictions or training.
Requires openpyxl for streaming official XLSX; CSV export also supported.
"""
import argparse
import csv
import hashlib
import io
import json
import math
import re
import statistics
import tempfile
import zipfile
from collections import Counter, defaultdict
from pathlib import Path
from datetime import datetime, timezone

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/"outputs/kosha_msds/semiconductor_cebs_v22"
NIST_SHA="cdb26503a1e024add35812e5a8e56a8b709d8d18d268fa69421041b9e33242a9"
NITE_AUDIT_SHA="22c8ee67aab7cbbab6dd741a13f9364ed170a876ba15c8a5928b43a19ff6cf9b"
CEBS_URL="https://cebs-ext.niehs.nih.gov/cahs/file/download/datasets/Hematology_IAD/202602_Hematology_IAD.xlsx"
DOI="10.22427/NTP-DATA-110-021-001-000-6"
REQUIRED=("Study Test Article","DTXSID","Species","Strain","Sex","Tissue","Assay Name",
    "Dose","Dose Unit","Exposure Duration","Exposure Duration Unit","Assay Result","Assay Unit",
    "Removal Reason","Study Type","Dose Response Study Flag","Route","Vehicle","Study Start Year",
    "Subject Treatment","Treatment Role","CAS Registry Number","Publication",
    "Original Assay Name","Original Assay Result","Original Assay Result Unit",
    "NIEHS CEBS Accession Number","Unique CEBS Subject Identifier","DTT Original Study ID","Study Title")
# Group only descriptive summaries, not inferential comparisons. Keep full raw rows.
GROUP=("CAS Registry Number","Study Test Article","DTXSID","NIEHS CEBS Accession Number",
    "DTT Original Study ID","Study Title","Publication","Study Start Year","Study Type",
    "Dose Response Study Flag","Species","Strain","Sex","Route","Vehicle","Tissue",
    "Assay Name","Assay Unit","Exposure Duration","Exposure Duration Unit",
    "Treatment Role","Subject Treatment","Dose","Dose Unit","Removal Reason")
# Preserve exact labels and separate formal classification and assay outcome.
PSTATE="P_candidate_blood_STOT_RE"
NSTATE="N_candidate_global_STOT_RE"
POP_FIELDS=("CAS","systematic_name_as_extracted","alternate_names_as_extracted",
    "purpose_as_extracted","report_page","pdf_page","source_url")
def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1024*1024),b""):h.update(b)
    return h.hexdigest()
def cell(v):
    return "" if v is None else str(v).strip()
def valid_cas(s):
    if not re.fullmatch(r"[1-9]\d{1,6}-\d{2}-\d",s):return False
    a=s.replace("-","")
    return sum((i+1)*int(v) for i,v in enumerate(a[-2::-1]))%10==int(a[-1])
def cas_key(s):
    # Exact single CAS only. No split multi-CAS, no name-only join.
    x=cell(s).replace("\u2013","-").replace("\u2011","-")
    return x if valid_cas(x) else ""
def read_csv(p):
    with p.open(encoding="utf-8-sig",newline="") as f:return list(csv.DictReader(f))
def write(p,fields,rows):
    with p.open("w",encoding="utf-8-sig",newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields,extrasaction="ignore");w.writeheader();w.writerows(rows)
def load_population(nist,prior):
    if sha(nist)!=NIST_SHA:raise ValueError("NIST source SHA mismatch")
    p=read_csv(nist)
    if len(p)!=185 or len({r["CAS"] for r in p})!=185 or not all(valid_cas(r["CAS"]) for r in p):
        raise ValueError("Expected exact NIST 185 CAS")
    with zipfile.ZipFile(prior) as z:
        m=json.loads(z.read("audit_manifest.json"))
        name="nist185_integrated_reference_audit.csv";data=z.read(name)
        h=hashlib.sha256(data).hexdigest()
        if h!=NITE_AUDIT_SHA or h!=m["output_hashes"][name]:
            raise ValueError("Prior NITE reference audit hash mismatch")
        a=list(csv.DictReader(io.StringIO(data.decode("utf-8-sig"))))
    if len(a)!=185 or {r["CAS"] for r in a}!={r["CAS"] for r in p}:raise ValueError("NITE population mismatch")
    return {r["CAS"]:r for r in p},{r["CAS"]:r for r in a}
def header(row):
    h=[cell(x).lstrip("\ufeff") for x in row]
    while h and not h[-1]:h.pop()
    return h
def validate_header(h):
    missing=sorted(set(REQUIRED)-set(h))
    if missing or len(set(h))!=len(h) or "" in h:
        raise ValueError("CEBS schema mismatch; missing="+str(missing)+"; actual="+str(h))
def source_sheets(path):
    # XLSX streamed; read-only, no spreadsheet modification.
    if path.suffix.lower()==".xlsx":
        from openpyxl import load_workbook
        wb=load_workbook(path,read_only=True,data_only=True)
        try:
            for ws in wb.worksheets:
                yield ws.title,iter(ws.values)
        finally:wb.close()
    elif path.suffix.lower()==".csv":
        with path.open(encoding="utf-8-sig",newline="") as f:yield path.name,iter(csv.reader(f))
    else:raise ValueError("Use unmodified official XLSX or CSV")
def scan(path):
    # Locate header within first 20 rows; skip only genuinely empty sheets.
    for sheet,it in source_sheets(path):
        found=False;nonempty=False
        for i,row in enumerate(it,1):
            h=header(row)
            nonempty|=bool(h)
            if set(REQUIRED).issubset(h):
                validate_header(h);found=True
                yield sheet,i,h,it
                break
            if i>=20:break
        if not found and nonempty:raise ValueError("No recognized full CEBS hematology header in "+sheet+"; inspect actual schema")
def inspect(path):
    for sheet,it in source_sheets(path):
        print("SHEET",sheet,flush=True)
        for i,row in enumerate(it,1):
            if any(cell(v) for v in row):
                print("ROW",i,header(row),flush=True)
                if i>=3 or set(REQUIRED).issubset(header(row)):break
def numeric(s):
    try:
        x=float(s)
        return x if math.isfinite(x) else None
    except (ValueError,TypeError):return None
def group_summary(key,rows):
    d=dict(zip(GROUP,key))
    ids=[r["Unique CEBS Subject Identifier"] for r in rows]
    values=[numeric(r["Assay Result"]) for r in rows]
    # Duplicate/repeated animals, censored original values, missing IDs/results
    # are retained as raw observations but no mean or SD is emitted.
    issues=[]
    if not all(ids):issues.append("missing_subject_id")
    if len(set(ids))!=len(ids):issues.append("repeated_subject_in_group")
    if any(v is None for v in values):issues.append("missing_or_nonnumeric_result")
    if any(re.search(r"[<>≤≥]",r["Original Assay Result"]) for r in rows):
        issues.append("censored_original_result")
    if not all(d[k] for k in ("NIEHS CEBS Accession Number","DTT Original Study ID","Assay Unit","Exposure Duration","Exposure Duration Unit","Treatment Role")):
        issues.append("incomplete_group_metadata")
    if not issues and values:
        mean=statistics.mean(values);sd=statistics.stdev(values) if len(values)>1 else ""
    else:mean=sd=""
    return {**d,"n_rows":len(rows),"n_unique_subjects":len(set(ids)-{""}),
        "mean":mean,"sd":sd,"summary_status":";".join(issues) or "descriptive_only_no_inference"}
def audit(nist,prior,cebs,out):
    p,a=load_population(nist,prior)
    if out.exists() and any(out.iterdir()):raise ValueError("Run directory is not empty; use --out NEW")
    if not cebs.is_file():raise FileNotFoundError(cebs)
    # Validate header across all sheets in a temporary directory; no partial run published.
    out.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="cebs_v22_",dir=out.parent) as td:
        tmp=Path(td);matched=[];headers=[];rowcounts=Counter();invalid=Counter();allcas=set()
        for sheet,start,h,it in scan(cebs):
            headers.append({"sheet":sheet,"header_row":start,"columns":h})
            k=h.index("CAS Registry Number")
            for i,row in enumerate(it,start+1):
                if not any(cell(v) for v in row):continue
                rowcounts[sheet]+=1
                c=cas_key(row[k] if k<len(row) else "")
                if not c:
                    invalid[sheet]+=1;continue
                allcas.add(c)
                if c not in p:continue
                if len(row)>len(h) and any(cell(v) for v in row[len(h):]):
                    raise ValueError("Unmapped data after header at "+sheet+":"+str(i))
                r={name:cell(row[j]) if j<len(row) else "" for j,name in enumerate(h)}
                r.update({"CAS Registry Number":c,"_source_sheet":sheet,"_source_row":i})
                matched.append(r)
            print("SHEET COMPLETE",sheet,"rows",rowcounts[sheet],"matched cumulative",len(matched),flush=True)
        if not headers or not sum(rowcounts.values()):raise ValueError("Empty CEBS source")
        extra=sorted(set().union(*(set(x["columns"]) for x in headers))-set(REQUIRED))
        if {"_source_sheet","_source_row"}&set(extra):raise ValueError("Reserved provenance column collision")
        write(tmp/"cebs_nist185_raw.csv",["_source_sheet","_source_row"]+list(REQUIRED)+extra,matched)
        groups=defaultdict(list);bycas=defaultdict(list);studies=defaultdict(list)
        for r in matched:
            c=r["CAS Registry Number"];bycas[c].append(r)
            groups[tuple(r[k] for k in GROUP)].append(r)
            key=(c,r["NIEHS CEBS Accession Number"],r["DTT Original Study ID"])
            studies[key].append(r)
        summary=[group_summary(k,rs) for k,rs in sorted(groups.items())]
        write(tmp/"cebs_descriptive_groups.csv",list(GROUP)+["n_rows","n_unique_subjects","mean","sd","summary_status"],summary)
        studyrows=[]
        def uniq(rs,k):return "; ".join(sorted({r[k] for r in rs if r[k]}))
        for (c,accession,sid),rs in sorted(studies.items()):
            studyrows.append({"CAS":c,"accession":accession,"study_id":sid,"n_rows":len(rs),
                "n_subjects":len({r["Unique CEBS Subject Identifier"] for r in rs}-{""}),
                "test_article":uniq(rs,"Study Test Article"),"DTXSID":uniq(rs,"DTXSID"),
                "study_title":uniq(rs,"Study Title"),"publication":uniq(rs,"Publication"),
                "study_type":uniq(rs,"Study Type"),"dose_response_flag":uniq(rs,"Dose Response Study Flag"),
                "species":uniq(rs,"Species"),"sex":uniq(rs,"Sex"),"route":uniq(rs,"Route"),
                "durations":uniq(rs,"Exposure Duration"),"duration_units":uniq(rs,"Exposure Duration Unit"),
                "assays":uniq(rs,"Assay Name"),"treatment_roles":uniq(rs,"Treatment Role"),
                "nite_status":a[c]["nite_candidate_status"],
                "identity_review":"","repeat_exposure_review":"","control_and_timepoint_review":"",
                "effect_direction_and_magnitude":"","study_overlap_with_training":"",
                "assay_evidence_label":"","review_note":""})
        sf=["CAS","accession","study_id","n_rows","n_subjects","test_article","DTXSID","study_title","publication","study_type",
            "dose_response_flag","species","sex","route","durations","duration_units","assays","treatment_roles","nite_status",
            "identity_review","repeat_exposure_review","control_and_timepoint_review","effect_direction_and_magnitude",
            "study_overlap_with_training","assay_evidence_label","review_note"]
        write(tmp/"cebs_study_review.csv",sf,studyrows)
        pop=[]
        for c,r in sorted(p.items()):
            q=a[c];rs=bycas[c]
            pop.append({**{k:r[k] for k in POP_FIELDS},
                "nite_classification":q["nite_last_non_dash_classification"],
                "nite_year":q["nite_last_non_dash_year"],"nite_workbook_row":q["nite_last_non_dash_row"],
                "nite_candidate_status":q["nite_candidate_status"],"cebs_rows":len(rs),
                "cebs_study_keys":len({(z["NIEHS CEBS Accession Number"],z["DTT Original Study ID"]) for z in rs}),
                "cebs_assays":uniq(rs,"Assay Name"),"cebs_test_articles":uniq(rs,"Study Test Article"),
                "approved_test_A_label":"","approved_test_B_label":"","review_status":"pending"})
        pf=list(POP_FIELDS)+["nite_classification","nite_year","nite_workbook_row","nite_candidate_status","cebs_rows",
            "cebs_study_keys","cebs_assays","cebs_test_articles","approved_test_A_label","approved_test_B_label","review_status"]
        write(tmp/"nist185_cebs_reference_audit.csv",pf,pop)
        coverage=Counter(("CEBS_matched" if r["cebs_rows"] else "CEBS_absent",r["nite_candidate_status"]) for r in pop)
        write(tmp/"coverage_counts.csv",["cebs_coverage","nite_status","n_CAS"],
            [{"cebs_coverage":k[0],"nite_status":k[1],"n_CAS":v} for k,v in sorted(coverage.items())])
        m={"created_utc":datetime.now(timezone.utc).isoformat(),"version":"v2.2-audit",
           "source_url":CEBS_URL,"dataset_doi":DOI,"release":"2026-02 intended; local source bytes recorded, release authenticity requires review",
           "source_filename":cebs.name,"source_sha256":sha(cebs),"source_bytes":cebs.stat().st_size,
           "nist_sha256":sha(nist),"prior_audit_zip_sha256":sha(prior),"nite_integrated_sha256":NITE_AUDIT_SHA,
           "script_sha256":sha(Path(__file__)),"headers":headers,"all_nonempty_rows":sum(rowcounts.values()),
           "row_counts_by_sheet":dict(rowcounts),"invalid_or_missing_CAS_rows":dict(invalid),
           "all_valid_CAS":len(allcas),"nist_CAS":len(p),"matched_CAS":sum(bool(rs) for rs in bycas.values()),"matched_raw_rows":len(matched),
           "study_keys":len(studies),"descriptive_groups":len(groups),"approved_labels":0,
           "warnings":["Exact CAS association is not identity approval; mixtures, salts, metals, polymers and mismatched test articles need review.",
              "Study keys are provisional, not count of independent studies. Missing keys can merge studies.",
              "No control matching, timepoint reconstruction, dose-response inference or GHS conversion performed.",
              "No matched data is not a negative; non-significance is not a GHS negative.",
              "CEBS is a preliminary curated dataset. Shared NITE rationale studies cannot establish independent validation.",
              "No model scores used. No model fitting performed."],
           "output_sha256":{f.name:sha(f) for f in tmp.glob("*.csv")}}
        (tmp/"audit_manifest.json").write_text(json.dumps(m,indent=2,ensure_ascii=False),encoding="utf-8")
        out.mkdir(exist_ok=True)
        for f in tmp.iterdir():f.replace(out/f.name)
    print("AUDIT COMPLETE",json.dumps({k:m[k] for k in ("matched_CAS","matched_raw_rows","study_keys","descriptive_groups","approved_labels")}),flush=True)
def smoke():
    assert valid_cas("78-79-5") and not valid_cas("78-79-6")
    assert cas_key(" 78-79-5 ")=="78-79-5" and not cas_key("78-79-5; 67-64-1")
    assert numeric("NaN") is None and numeric("1.2")==1.2
    h=list(REQUIRED);validate_header(h)
    try:validate_header(h[:-1])
    except ValueError:pass
    else:raise AssertionError("Schema hold failed")
    d={k:"x" for k in GROUP};key=tuple(d[k] for k in GROUP)
    rs=[{"Unique CEBS Subject Identifier":"a","Assay Result":"2","Original Assay Result":"2"},
        {"Unique CEBS Subject Identifier":"b","Assay Result":"4","Original Assay Result":"4"}]
    assert group_summary(key,rs)["mean"]==3
    rs[1]["Unique CEBS Subject Identifier"]="a"
    assert group_summary(key,rs)["mean"]==""
    with tempfile.TemporaryDirectory() as td:
        folder=Path(td)
        xlsx=folder/"202602_Hematology_IAD.xlsx"
        csv_path=folder/"202602_Hematology_IAD.csv"
        xlsx.touch()
        assert resolve_cebs_path(folder=folder)==xlsx
        csv_path.touch()
        assert resolve_cebs_path(folder=folder)==xlsx
        assert resolve_cebs_path(csv_path,folder=folder)==csv_path
        assert resolve_cebs_path(xlsx,folder=folder)==xlsx
        csv_path.unlink();xlsx.unlink()
        alternate=folder/"202602_Hematology_IAD (1).xlsx"
        alternate.touch()
        assert resolve_cebs_path(folder=folder)==alternate
        alternate.unlink()
        renamed=folder/"Hematology_download.XLSX"
        renamed.touch()
        assert resolve_cebs_path(folder=folder)==renamed
        csv_path.touch()
        assert resolve_cebs_path(folder=folder)==renamed
        another=folder/"other.xlsx"
        another.touch()
        try:resolve_cebs_path(folder=folder)
        except ValueError:pass
        else:raise AssertionError("Ambiguous XLSX selection must stop")
    print("CEBS v2.2 SMOKE OK (synthetic data only)")
def resolve_cebs_path(explicit=None, folder=None):
    """Prefer XLSX in dedicated CEBS directory; CSV remains an explicit/fallback option."""
    if explicit is not None:
        p=Path(explicit)
        if not p.is_file():raise FileNotFoundError(str(p))
        if p.suffix.lower() not in (".xlsx",".csv"):
            raise ValueError("CEBS input must be .xlsx or .csv")
        return p
    folder=Path(folder) if folder is not None else ROOT/"data/private/cebs"
    # Prefer official filename, then downloaded variants, then a unique XLSX.
    # Never silently choose among multiple ambiguous files.
    files=sorted(p for p in folder.iterdir() if p.is_file() and not p.name.startswith("~$")) if folder.is_dir() else []
    for suffix in (".xlsx",".csv"):
        exact=[p for p in files if p.name.lower()=="202602_hematology_iad"+suffix]
        if len(exact)==1:return exact[0]
        if len(exact)>1:raise ValueError("Multiple exact CEBS files; specify --cebs: "+str(exact))
        candidates=[p for p in files if p.suffix.lower()==suffix]
        named=[p for p in candidates if p.stem.lower().startswith("202602_hematology_iad")]
        choices=named or candidates
        if len(choices)==1:return choices[0]
        if len(choices)>1:raise ValueError("Multiple CEBS files; specify --cebs: "+str(choices))
    raise FileNotFoundError("Expected CEBS Hematology .xlsx (or .csv) in "+str(folder))

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("command",choices=["smoke","inspect","audit"])
    ap.add_argument("--nist",type=Path,default=ROOT/"NIST_2024_semiconductor_185_source_audit.csv")
    ap.add_argument("--prior-audit",type=Path,default=ROOT/"nist_blood_reference_v21_audit.zip")
    ap.add_argument("--cebs",type=Path,default=None,help="Explicit CEBS CSV/XLSX path; default detects XLSX first")
    ap.add_argument("--out",type=Path,default=OUT)
    x=ap.parse_args()
    if x.command=="smoke":smoke()
    else:
        cebs=resolve_cebs_path(x.cebs)
        print("CEBS INPUT",cebs,flush=True)
        if x.command=="inspect":inspect(cebs)
        else:audit(x.nist,x.prior_audit,cebs,x.out)
if __name__=="__main__":main()
