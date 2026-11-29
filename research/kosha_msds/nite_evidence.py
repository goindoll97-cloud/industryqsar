"""KM-RET v0.6: source-linked NITE evidence, CAS lookup and structure overlap audit.
All labels, organ tags and evidence mentions are review candidates, not confirmed toxicity.
"""
import argparse
import json
import re
import shutil
from collections import Counter, defaultdict
from pathlib import Path

from openpyxl import load_workbook
from collect import ROOT, Client, ApiResultError, valid_cas, now, write_csv, val, parse_xml
from expand500 import read_csv, sha, STOP_CODES
from ghs_gap import atomic_json
from nite_ghs import KEYS, norm, fiscal_year, header_key, category, FIELDS

EXTRA=["category_set","rationale_match","rationale_rows","rationale_text","rationale_classification",
       "rationale_sha256","human_mention","animal_mention","in_vitro_mention","review_status"]
ORGANS={
 "blood_hematopoietic":r"\b(?:blood|haemal|hemal|haematopoietic|hematopoietic|haematological|hematological|bone marrow|erythrocytes?|red blood cells?)\b",
 "nervous":r"\b(?:nervous system|neuro(?:toxicity|logical)|brain|spinal cord|peripheral nerves?)\b",
 "liver":r"\b(?:liver|hepatic)\b",
 "kidney":r"\b(?:kidneys?|renal)\b",
 "respiratory":r"\b(?:respiratory (?:system|organs?|tract)|lungs?|bronch[ia][il]?|nasal (?:cavity|mucosa))\b",
 "cardiovascular":r"\b(?:cardiovascular|heart|cardiac|blood vessels?)\b",
 "reproductive_organs":r"\b(?:reproductive organs?|genetic organs?|test(?:is|es|icles)|ovaries|ovary|uterus)\b",
 "endocrine":r"\b(?:thyroid|adrenal|endocrine|pituitary)\b",
 "immune":r"\b(?:immune system|immunotoxicity|spleen|thymus)\b",
 "gastrointestinal":r"\b(?:gastrointestinal|digestive|stomach|intestines?)\b",
}
HUMAN=r"\b(?:humans?|workers?|patients?|volunteers?|epidemiolog\w*|occupational exposure)\b"
ANIMAL=r"\b(?:rats?|mice|mouse|rabbits?|dogs?|monkeys?|hamsters?|guinea pigs?|animal experiments?|animal studies)\b"
IN_VITRO=r"\b(?:in vitro|cell cultures?|cultured cells?|bacterial reverse mutation|ames test)\b"
CAT=re.compile(r"\bCategory\s+([12])(?:\s*)(?=\(|[,;]|$)",re.I)

def textnorm(v):
    return norm(v).replace("_x000D_"," ").replace("_x000A_"," ").strip()

def stot_parts(raw):
    """Only an explicitly stated category and balanced parenthetical organ clause.
    Unknown text, qualifiers and asterisks are retained; no organ negatives inferred.
    """
    s=textnorm(raw)
    matches=list(CAT.finditer(s))
    if not matches or s[:matches[0].start()].strip(): return []
    parts=[]
    for i,m in enumerate(matches):
        end=matches[i+1].start() if i+1<len(matches) else len(s)
        tail=s[m.end():end].strip(" ,;")
        if not tail:
            parts.append((m.group(1),""));continue
        if not tail.startswith("(") or not tail.endswith(")"): return []
        depth=0
        for j,ch in enumerate(tail):
            if ch=="(": depth+=1
            elif ch==")": depth-=1
            if depth<0 or (depth==0 and j<len(tail)-1):return []
        if depth:return []
        parts.append((m.group(1),tail[1:-1]))
    return parts

def signature(raw,ep):
    s=textnorm(raw)
    if ep=="stot_re":
        parts=stot_parts(s)
        if parts:return ("stot",tuple(sorted((c,re.sub(r"\s+"," ",t.lower()).strip()) for c,t in parts)))
    # Do not silently equate different qualifiers merely because their numeric category agrees.
    return ("raw",re.sub(r"\s+"," ",s.lower()).strip())

def source_key(row):
    return (row["CAS"],norm(row["substance_id"]),str(row["fiscal_year"]),row["endpoint"])

def verify_source(source,kind):
    p=source/"raw"/(kind+".xlsx")
    m=json.loads(p.with_suffix(".json").read_text(encoding="utf-8"))
    if sha(p)!=m["sha256"]:raise ValueError("NITE workbook checksum mismatch: "+kind)
    return p,m

def rationale_index(path):
    wb=load_workbook(path,read_only=True,data_only=True);index=defaultdict(list)
    try:
        ws=wb["all_fy_rationale"]
        itr=ws.iter_rows(values_only=True);header=next(itr)
        expected={0:"CAS RN",2:"Substance Name",3:"Substance ID",4:"Fiscal Year",5:"New/Revised",
                  6:"Hazard class",7:"Classification",8:"Rationale"}
        if any(norm(header[i])!=v for i,v in expected.items()):
            raise ValueError("Unexpected rationale header; inspect workbook before matching")
        for n,r in enumerate(itr,2):
            if n%20000==0:print("Rationale rows scanned:",n,flush=True)
            ep=header_key(r[6])
            if ep not in KEYS:continue
            cas=norm(r[0]);yr=fiscal_year(r[4]);sid=norm(r[3])
            if not valid_cas(cas) or not sid or not yr:continue
            key=(cas,sid,str(yr),ep)
            index[key].append({"row":n,"classification":textnorm(r[7]),"rationale":textnorm(r[8]),
                               "revision":norm(r[5])})
    finally:wb.close()
    return index

def match_evidence(row,index):
    candidates=index.get(source_key(row),[])
    # No fuzzy join, no switching years or IDs, no selecting a convenient rationale.
    if not candidates:return "missing_exact_key",[]
    same=[r for r in candidates if signature(r["classification"],row["endpoint"])==signature(row["classification_raw"],row["endpoint"])]
    if len(candidates)!=len(same):return "classification_mismatch_or_key_collision",candidates
    if len({(x["classification"],x["rationale"]) for x in same})!=1:return "ambiguous_rationale",same
    if not same[0]["rationale"] or same[0]["rationale"] in ("-","*"):return "rationale_empty",same
    return "matched",same

def enrich(row,index,digest):
    row=dict(row);ep=row["endpoint"];raw=row["classification_raw"]
    status,evidence=match_evidence(row,index)
    cats=row["category"];parts=[]
    if ep=="stot_re":parts=stot_parts(raw)
    if parts:cats="|".join(sorted({c for c,t in parts}))
    # Multi-category positives only with matched rationale and intact source identity.
    if (ep=="stot_re" and row["status"]=="complex_or_unparsed_review" and status=="matched"
            and len(set(c for c,t in parts))>1 and all(t for c,t in parts)):
        row.update(label_candidate="P_candidate",status="multi_category_positive_review",category=cats)
    if raw.strip()=="*":row.update(label_candidate="U",status="asterisk_unresolved_hold")
    # All links and text preserved; mentions only, not evidence of a causal adverse effect.
    txt="\n\n".join(dict.fromkeys(r["rationale"] for r in evidence))
    row.update(category_set=cats,rationale_match=status,rationale_rows="|".join(str(r["row"]) for r in evidence),
        rationale_text=txt,rationale_classification=" | ".join(dict.fromkeys(r["classification"] for r in evidence)),
        rationale_sha256=digest,human_mention=int(bool(re.search(HUMAN,txt,re.I))) if status=="matched" else "",
        animal_mention=int(bool(re.search(ANIMAL,txt,re.I))) if status=="matched" else "",
        in_vitro_mention=int(bool(re.search(IN_VITRO,txt,re.I))) if status=="matched" else "",
        review_status="pending")
    organs=[]
    if ep=="stot_re" and row["label_candidate"]=="P_candidate" and status=="matched":
        for cat,t in parts:
            groups=[g for g,p in ORGANS.items() if re.search(p,t,re.I)]
            for group in groups or ["unmapped_or_unspecified"]:
                organs.append({"CAS":row["CAS"],"substance_id":row["substance_id"],"fiscal_year":row["fiscal_year"],
                  "category":cat,"organ_group":group,"organ_clause":t,"classification_raw":raw,
                  "classification_row":row["row"],"rationale_rows":row["rationale_rows"],"review_status":"pending"})
    return row,organs

def build(a,out,source):
    cp,cm=verify_source(source,"classification");rp,rm=verify_source(source,"rationale")
    rows=read_csv(source/"nite_labels.csv")
    if not rows or any(r["source_sha256"]!=cm["sha256"] for r in rows):
        raise ValueError("v0.5 labels do not match classification workbook")
    # Independently verify selected classification source cell, CAS, ID and year.
    layout=json.loads((source/"selected_layout.json").read_text(encoding="utf-8"))
    wb=load_workbook(cp,read_only=True,data_only=True)
    try:
        ws=wb[layout["sheet"]]; cols=layout["columns"]
        by_row=defaultdict(list)
        for r in rows:by_row[int(r["row"])].append(r)
        checked=0
        for i,cells in enumerate(ws.iter_rows(values_only=True),1):
            for r in by_row.get(i,[]):
                def cell(k):return norm(cells[cols[k]-1])
                if (cell("CAS")!=r["cas_raw"] or cell("substance_id")!=r["substance_id"] or
                    cell("year")!=r["year_raw"] or cell(r["endpoint"])!=r["classification_raw"]):
                    raise ValueError(f"Classification source mismatch at row {i}")
                checked+=1
        if checked!=len(rows):raise ValueError("Missing source rows")
    finally:wb.close()
    index=rationale_index(rp);enriched=[];organ_rows=[]
    for r in rows:
        item,organs=enrich(r,index,rm["sha256"]);enriched.append(item);organ_rows.extend(organs)
    fields=list(rows[0])+EXTRA
    write_csv(out/"nite_evidence_labels.csv",fields,enriched)
    write_csv(out/"stot_organ_candidates.csv",["CAS","substance_id","fiscal_year","category","organ_group","organ_clause",
          "classification_raw","classification_row","rationale_rows","review_status"],organ_rows)
    shutil.copy2(source/"inventory.csv",out/"inventory.csv")
    review=out/"evidence_review.csv"
    if not review.exists():
        write_csv(review,["CAS","endpoint","reviewed_label","review_status","evidence_source","notes"],
          [{"CAS":r["CAS"],"endpoint":r["endpoint"],"review_status":"pending"} for r in enriched])
    summary={"classification_sha256":cm["sha256"],"rationale_sha256":rm["sha256"],
        "source_labels_sha256":sha(source/"nite_labels.csv"),"endpoint_counts":{
        ep:dict(Counter(r["label_candidate"] for r in enriched if r["endpoint"]==ep)) for ep in KEYS},
        "rationale_match":dict(Counter(r["rationale_match"] for r in enriched)),
        "multi_category_positive_candidates":sum(r["status"]=="multi_category_positive_review" for r in enriched),
        "asterisk_holds":sum(r["status"]=="asterisk_unresolved_hold" for r in enriched),
        "organ_candidate_unique_cas":{g:len({r["CAS"] for r in organ_rows if r["organ_group"]==g})
             for g in sorted({r["organ_group"] for r in organ_rows})},
        "confirmed_negatives":0,"generated_utc":now()}
    atomic_json(out/"evidence_summary.json",summary);print(json.dumps(summary,ensure_ascii=False,indent=2))

def compare(a,out,domestic):
    inv={r["CAS"] for r in read_csv(domestic/"inventory.csv")}
    kr={(r["CAS"],r["endpoint"]):r for r in read_csv(domestic/"ghs_labels.csv")}
    rows=read_csv(out/"nite_evidence_labels.csv");result=[];hold=set();outside=set()
    for r in rows:
        if r["label_candidate"] not in ("P_candidate","N_candidate"):continue
        cas,ep=r["CAS"],r["endpoint"];d=kr.get((cas,ep),{})
        if cas not in inv:group="outside_domestic_snapshot";outside.add(cas)
        elif not d or d["status"] in ("not_collected","empty_or_schema_review"):group="domestic_collection_pending"
        elif r["label_candidate"]=="P_candidate":
            if d["label"]=="P":group="concordant_positive" if d["category"]==r["category_set"] else "category_difference_review"
            elif d["status"]=="endpoint_not_listed":group="domestic_endpoint_not_listed"
            elif d["status"]=="classification_data_missing":group="domestic_classification_data_missing"
            else:group="domestic_review_required"
        elif d["label"]=="P":group="domestic_positive_foreign_nonclassification_review"
        else:group="foreign_nonclassification_candidate"
        if group!="concordant_positive":hold.add(cas)
        result.append({k:r[k] for k in ("CAS","name","endpoint","category_set","label_candidate","rationale_match")}
            | {"domestic_label":d.get("label",""),"domestic_category":d.get("category",""),
               "domestic_status":d.get("status",""),"comparison_group":group})
    write_csv(out/"evidence_comparison.csv",["CAS","name","endpoint","category_set","label_candidate","rationale_match",
        "domestic_label","domestic_category","domestic_status","comparison_group"],result)
    write_csv(out/"outside_snapshot_cas.csv",["CAS"],[{"CAS":c} for c in sorted(outside)])
    write_csv(out/"candidate_holdout_cas.csv",["CAS"],[{"CAS":c} for c in sorted(hold)])
    atomic_json(out/"evidence_comparison_summary.json",{"domestic_labels_sha256":sha(domestic/"ghs_labels.csv"),
       "nite_labels_sha256":sha(out/"nite_evidence_labels.csv"),"groups":dict(Counter(r["comparison_group"] for r in result)),
       "outside_snapshot_unique_cas":len(outside),"candidate_holdout_unique_cas":len(hold)})
    print("Comparison rows:",len(result),"Outside snapshot:",len(outside))

def lookup(a,out):
    cases=[r["CAS"] for r in read_csv(out/"outside_snapshot_cas.csv")]
    raw=out/"raw/exact_cas";raw.mkdir(parents=True,exist_ok=True)
    client=Client(a,out);results=[];stop=""
    for i,cas in enumerate(cases,1):
        if not valid_cas(cas):raise ValueError("Invalid CAS in lookup list")
        done=raw/(cas+".json");rec=None
        if done.exists():
            rec=json.loads(done.read_text(encoding="utf-8"))
            if rec["CAS"]!=cas:raise ValueError("Lookup cache identity mismatch")
            for item in rec["pages"]:
                if sha(out/item["file"])!=item["sha256"]:raise ValueError("Lookup cache checksum mismatch")
        elif not stop and client.calls<client.limit:
            pages=[];hits=set();total=None;seen=set();count=0
            try:
                for page in range(1,a.max_pages+1):
                    rel=Path("raw/exact_cas")/cas/f"{page:04}.xml"
                    params={"searchWrd":cas,"searchCnd":1,"numOfRows":100,"pageNo":page}
                    rows,total=client.get("getChemList001",params,rel)
                    meta=json.loads((out/rel).with_suffix(".json").read_text(encoding="utf-8"))
                    if meta["sha256"]!=sha(out/rel) or meta["parameters"]!=params or meta["endpoint"]!="getChemList001":
                        raise ValueError("Lookup page provenance mismatch")
                    pages.append({"file":rel.as_posix(),"sha256":meta["sha256"]})
                    ids=tuple(val(r,"chemId","chemicalId") for r in rows)
                    if rows and (not all(ids) or ids in seen):raise ValueError("Invalid or repeated lookup page")
                    seen.add(ids);count+=len(rows)
                    hits.update(val(r,"chemId","chemicalId") for r in rows if val(r,"casNo","CAS","casNumber").strip()==cas)
                    if hits:break
                    if total is not None and page*100>=total:break
                    if not rows or len(rows)<100:break
                status="exact_cas_found" if hits else "zero_results_exact_query" if total==0 and count==0 else "no_exact_match_review"
                rec={"CAS":cas,"status":status,"chem_ids":"|".join(sorted(hits)),"total":total,"pages":pages,"retrieved_utc":now()}
                atomic_json(done,rec)
            except (RuntimeError,ValueError,OSError,KeyError) as e:
                # Never treat API errors, exhausted budgets or incomplete search as absence.
                stop=type(e).__name__+": lookup stopped; inspect cache/API quota"
        results.append({"CAS":cas,"status":rec["status"] if rec else "pending_or_error",
                       "chem_ids":rec["chem_ids"] if rec else "","total":rec["total"] if rec else ""})
        if i%25==0 or i==len(cases):
            print(f"Exact CAS {i}/{len(cases)} | new calls {client.calls} | {stop}",flush=True)
    write_csv(out/"exact_cas_lookup.csv",["CAS","status","chem_ids","total"],results)
    atomic_json(out/"exact_cas_summary.json",{"counts":dict(Counter(r["status"] for r in results)),
      "new_api_calls":client.calls,"stop":stop,"warning":"Zero results is a dated API observation, not absence from all Korean SDS."})

def reuse(out,source,domestic):
    dst=out/"raw/pubchem";dst.mkdir(parents=True,exist_ok=True);n=0
    for r in read_csv(out/"inventory.csv"):
        cas=r["CAS"]
        if not valid_cas(cas):continue
        target=dst/(cas+".json")
        for base in (source,domestic):
            p=base/"raw/pubchem"/(cas+".json")
            if target.exists() or not p.exists():continue
            if json.loads(p.read_text(encoding="utf-8")).get("CAS")==cas:
                shutil.copy2(p,target);n+=1
    print("Reused PubChem CAS caches:",n)

def structure_map(path):
    from rdkit import Chem
    groups=defaultdict(list)
    for r in read_csv(path):groups[r["CAS"]].append(r)
    result={}
    for cas,rs in groups.items():
        smiles=[r for r in rs if r.get("SMILES")]
        if len(smiles)!=1:continue
        r=smiles[0]
        if str(r.get("exact_cas_synonym","")).lower()!="true" or str(r.get("n_name_hits"))!="1":continue
        mol=Chem.MolFromSmiles(r["SMILES"])
        if mol is None or len(Chem.GetMolFrags(mol))!=1 or not any(x.GetAtomicNum()==6 for x in mol.GetAtoms()):continue
        result[cas]=(Chem.MolToSmiles(mol,isomericSmiles=True),Chem.MolToSmiles(mol,isomericSmiles=False))
    return result

def audit_structures(out,domestic):
    kr=structure_map(domestic/"structure_candidates.csv");jp=structure_map(out/"structure_candidates.csv")
    candidates={r["CAS"] for r in read_csv(out/"candidate_holdout_cas.csv")}
    test={c:jp[c] for c in candidates if c in jp};conn=defaultdict(set);exact=defaultdict(set)
    for c,(s,k) in test.items():conn[k].add(c);exact[s].add(c)
    result=[];exclusions=set()
    for c,(s,k) in sorted(kr.items()):
        matches=conn.get(k,set())
        if c in candidates or matches:
            exclusions.add(c)
            result.append({"domestic_CAS":c,"same_CAS_candidate":int(c in candidates),
              "same_stereo_structure_CAS":"|".join(sorted(exact.get(s,set()))),
              "same_connectivity_CAS":"|".join(sorted(matches))})
    # CAS exclusions include those without accepted provisional structure.
    exclusions.update(candidates)
    write_csv(out/"structure_overlap.csv",["domestic_CAS","same_CAS_candidate","same_stereo_structure_CAS","same_connectivity_CAS"],result)
    write_csv(out/"candidate_train_exclusion_cas.csv",["CAS"],[{"CAS":c} for c in sorted(exclusions)])
    atomic_json(out/"structure_audit_summary.json",{"domestic_provisional_structures":len(kr),"nite_provisional_structures":len(jp),
        "candidate_CAS":len(candidates),"candidate_structures":len(test),"domestic_overlap_rows":len(result),
        "warning":"Provisional exact-synonym single-hit single-fragment carbon structures. No salt/tautomer normalization or final identity review. Not a final leakage-free split."})
    print("Structure overlap audit complete; candidate structures:",len(test))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("command",choices=["build","compare","lookup","reuse-structures","audit-structures"])
    p.add_argument("--run",default="nite_evidence_v06")
    p.add_argument("--source-run",default="nite_ghs_v05")
    p.add_argument("--domestic-run",default="ghs_gap_v04")
    p.add_argument("--max-calls",type=int,default=1000)
    p.add_argument("--max-pages",type=int,default=10)
    p.add_argument("--delay",type=float,default=0.35)
    p.add_argument("--key-var")
    a=p.parse_args()
    names=(a.run,a.source_run,a.domestic_run)
    if len(set(names))!=3 or not all(re.fullmatch(r"[A-Za-z0-9_-]+",n) for n in names):p.error("Distinct safe run names required")
    if a.max_calls<1 or a.max_pages<1 or a.delay<0:p.error("Invalid limits")
    base=ROOT/"outputs/kosha_msds";out,source,domestic=(base/n for n in names);out.mkdir(parents=True,exist_ok=True)
    if a.command=="build":build(a,out,source)
    elif a.command=="compare":compare(a,out,domestic)
    elif a.command=="lookup":lookup(a,out)
    elif a.command=="reuse-structures":reuse(out,source,domestic)
    else:audit_structures(out,domestic)

if __name__=="__main__":
    try:main()
    except (ValueError,RuntimeError,OSError,KeyError) as e:raise SystemExit(str(e)) from None
