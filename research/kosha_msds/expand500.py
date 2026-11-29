"""Discover a frozen 500-CAS KOSHA cohort, then collect/resume six SDS sections."""
import argparse
import csv
import hashlib
import json
import re
import shutil
from collections import defaultdict, deque
from pathlib import Path

from collect import (ROOT, HERE, Client, ApiResultError, SECTIONS, valid_cas, val,
                     load_seeds, search, write_csv, parse_xml, validate_detail,
                     detail_endpoint, build, now)

# Name-based discovery only, not confirmed industrial uses or toxicity classes.
# Korean-name query condition 0 is documented by KOSHA.
KEYWORDS = (
    "알코올", "에탄올", "프로판올", "부탄올", "글리콜", "에테르",
    "케톤", "아세톤", "아세테이트", "아세트산", "에스테르",
    "벤젠", "톨루엔", "자일렌", "나프탈렌", "페놀",
    "헥산", "헵탄", "옥탄", "사이클로", "알데히드",
    "메탄", "에탄", "프로판", "부탄", "클로로", "브로모",
    "플루오로", "니트릴", "아민", "아미드", "피리딘",
    "아크릴", "카르보네이트", "실란", "설폰", "우레탄",
    "포스페이트", "니트로", "티올",
)
FIELDS = ["chem_id","CAS","name","list_update","query","list_json"]
DISC_FIELDS = FIELDS + ["selection_group","status"]
CORE = (11, 2, 15, 1, 3, 16)
SEED = "kmret-v03-20261129"
STOP_CODES = {"20","22","23","29","30","31"}

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))

def make_record(raw, query, group):
    return {"chem_id":val(raw,"chemId","chemicalId"),
            "CAS":val(raw,"casNo","CAS","casNumber").strip(),
            "name":val(raw,"chemNameKor","chemName","chemicalName","chemNameKr"),
            "list_update":val(raw,"lastDate","updateDate","lastUpdateDate"),
            "query":query,"list_json":json.dumps(raw,ensure_ascii=False),
            "selection_group":group}

def eligible(row):
    return valid_cas(row["CAS"]) and bool(re.fullmatch(r"[A-Za-z0-9_-]+", row["chem_id"]))

def rank(cas, group):
    return hashlib.sha256((SEED+"|"+group+"|"+cas).encode()).hexdigest()

def select_records(rows, target):
    """Prefer matched pilot, then round-robin name queries; one CAS, one ID.
    Retain competing IDs in discovery table; this is not a random population sample.
    """
    groups=defaultdict(dict)
    all_ids=defaultdict(set)
    id_cas=defaultdict(set)
    for row in rows:
        if eligible(row):
            id_cas[row["chem_id"]].add(row["CAS"])
    conflicts={cid for cid,cases in id_cas.items() if len(cases)>1}
    for row in rows:
        if not eligible(row) or row["chem_id"] in conflicts: continue
        cas=row["CAS"]; g=row["selection_group"]
        all_ids[cas].add(row["chem_id"])
        old=groups[g].get(cas)
        if old is None or row["chem_id"]<old["chem_id"]:
            groups[g][cas]=row
    selected={}
    def add(row):
        cas=row["CAS"]
        if cas not in selected and len(selected)<target:
            selected[cas]=dict(row, competing_ids=len(all_ids[cas]))
    for row in sorted(groups.pop("pilot",{}).values(), key=lambda r:r["CAS"]):
        add(row)
    queues=[deque(sorted(group.values(),key=lambda r:rank(r["CAS"],g)))
            for g,group in sorted(groups.items())]
    while len(selected)<target and any(queues):
        for q in queues:
            while q and q[0]["CAS"] in selected: q.popleft()
            if q: add(q.popleft())
            if len(selected)>=target: break
    return list(selected.values()), conflicts

def copy_verified_pilot(out, pilot, selected):
    """Copy only verified v0.2 XML+metadata with matching CAS and ID."""
    inventory=pilot/"inventory.csv"
    if not inventory.exists(): return 0
    known={(r["CAS"],r["chem_id"]) for r in read_csv(inventory)}
    copied=0
    for row in selected:
        cas,cid=row["CAS"],row["chem_id"]
        if (cas,cid) not in known: continue
        for sec in CORE:
            rel=Path("raw/detail_v02")/cid/f"{sec:02}.xml"
            src,dst=pilot/rel,out/rel
            meta=src.with_suffix(".json")
            if dst.exists() or not src.exists() or not meta.exists(): continue
            try:
                info=json.loads(meta.read_text(encoding="utf-8"))
                if (info.get("sha256")!=sha(src) or
                    info.get("endpoint")!=detail_endpoint(sec) or
                    str(info.get("parameters",{}).get("chemId"))!=cid):
                    continue
                items,_=parse_xml(src.read_bytes())
                validate_detail(items,sec)
                if not items: continue
            except (ValueError,OSError,KeyError): continue
            dst.parent.mkdir(parents=True,exist_ok=True)
            shutil.copy2(src,dst); shutil.copy2(meta,dst.with_suffix(".json"))
            copied+=1
        # PubChem results still require identity review. Reuse raw candidate data only.
        src=pilot/"raw/pubchem"/(cas+".json")
        dst=out/"raw/pubchem"/(cas+".json")
        if src.exists() and not dst.exists():
            try:
                if json.loads(src.read_text(encoding="utf-8")).get("CAS")==cas:
                    dst.parent.mkdir(parents=True,exist_ok=True); shutil.copy2(src,dst)
            except (ValueError,OSError): pass
    return copied

def keyword_rows(client, word, max_pages):
    """Bounded page window; do not claim all matches have been enumerated."""
    seen=set()
    digest=hashlib.sha256(("0:"+word).encode()).hexdigest()[:20]
    count=0
    for page in range(1,max_pages+1):
        rows,total=client.get("getChemList001",
            {"searchWrd":word,"searchCnd":0,"numOfRows":100,"pageNo":page},
            Path("raw/list")/digest/f"{page:04}.xml")
        if not rows: return
        ids=tuple(val(r,"chemId","chemicalId") for r in rows)
        if not all(ids) or ids in seen:
            raise ValueError("Invalid or repeated name-search page")
        seen.add(ids)
        yield from rows
        count+=len(rows)
        if total is not None and count>=total: return
        if total is None and len(rows)<100: return

def discover(args,out):
    freeze=out/"selection.json"
    if freeze.exists():
        verify_selection(out)
        print("Frozen cohort exists; use collect, or a new --run for a new cohort.")
        return
    client=Client(args,out)
    pilot=ROOT/"outputs/kosha_msds"/args.pilot_run
    rows=[]; audit=[]
    seeds=load_seeds(HERE/"pilot_cas.csv")
    pilot_by_cas=defaultdict(list)
    if (pilot/"inventory.csv").exists():
        for row in read_csv(pilot/"inventory.csv"):
            if row["CAS"] in seeds and eligible(row):
                pilot_by_cas[row["CAS"]].append(dict(row,selection_group="pilot"))
    words=list(dict.fromkeys([*KEYWORDS,*args.keyword]))
    queries=[(1,c,"pilot") for c in seeds]+[(0,w,w) for w in words]
    for cond,word,group in queries:
        try:
            if cond==1 and pilot_by_cas[word]:
                found=pilot_by_cas[word]
                status="reused_pilot_inventory"
            else:
                if cond==1:
                    raw=list(search(client,word,1,3))
                    raw=[r for r in raw if val(r,"casNo","CAS","casNumber")==word]
                else:
                    raw=list(keyword_rows(client,word,args.pages_per_keyword))
                found=[make_record(r,word,group) for r in raw]
                status="ok" if found else "no_match"
            rows.extend(found)
            audit.append({"query":word,"condition":cond,"status":status,
                          "records":len(found),"valid_cas":sum(eligible(r) for r in found)})
        except (ValueError,RuntimeError) as e:
            audit.append({"query":word,"condition":cond,"status":str(e),
                          "records":0,"valid_cas":0})
            # An incomplete search may bias selection; do not freeze.
            write_csv(out/"discovery_audit.csv",["query","condition","status","records","valid_cas"],audit)
            write_csv(out/"discovery_candidates.csv",DISC_FIELDS,rows)
            raise RuntimeError("Discovery incomplete; inspect audit and rerun same settings. No cohort frozen.") from None
    selected,conflicts=select_records(rows,args.target)
    selected_keys={(r["CAS"],r["chem_id"]) for r in selected}
    for r in rows:
        r["status"]=("invalid_cas_or_id" if not eligible(r) else
                     "conflicting_id" if r["chem_id"] in conflicts else
                     "selected_id" if (r["CAS"],r["chem_id"]) in selected_keys else "not_selected")
    write_csv(out/"discovery_candidates.csv",DISC_FIELDS,rows)
    write_csv(out/"discovery_audit.csv",["query","condition","status","records","valid_cas"],audit)
    if len(selected)<args.target and not args.allow_shortfall:
        raise RuntimeError(f"Only {len(selected)} eligible unique CAS for target {args.target}. Add --keyword or --pages-per-keyword before freezing.")
    if not selected: raise RuntimeError("No eligible CAS")
    write_csv(out/"inventory.csv",FIELDS+["selection_group","competing_ids"],selected)
    reused=copy_verified_pilot(out,pilot,selected)
    manifest={"version":"0.3","created_utc":now(),"target":args.target,
              "selected":len(selected),"pilot_selected":sum(r["selection_group"]=="pilot" for r in selected),
              "candidate_records":len(rows),"conflicting_ids":len(conflicts),
              "multiple_id_selected":sum(r["competing_ids"]>1 for r in selected),
              "keywords":words,"pages_per_keyword":args.pages_per_keyword,"pilot_run":args.pilot_run,
              "selection_seed":SEED,"inventory_sha256":sha(out/"inventory.csv"),
              "candidate_sha256":sha(out/"discovery_candidates.csv"),
              "reused_detail_files":reused,"new_api_attempts":client.calls,
              "limitation":"Purposive name-query page-window sample; not representative, confirmed-use, or single-constituent inventory. No toxicity-based filtering."}
    freeze.write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding="utf-8")
    print(json.dumps(manifest,ensure_ascii=False,indent=2))

def verify_selection(out):
    manifest=json.loads((out/"selection.json").read_text(encoding="utf-8"))
    if manifest["inventory_sha256"]!=sha(out/"inventory.csv"):
        raise ValueError("Frozen inventory was modified; use a new run")
    records=read_csv(out/"inventory.csv")
    if len(records)!=manifest["selected"] or len({r["CAS"] for r in records})!=len(records):
        raise ValueError("Frozen cohort count or uniqueness mismatch")
    return records

def collect_details(args,out):
    records=verify_selection(out)
    client=Client(args,out)
    states=[]; stopped=""; consecutive=0
    # Core toxicity for every chemical first, then legal/classification and context.
    for sec in CORE:
        for i,row in enumerate(records,1):
            cid=row["chem_id"]
            rel=Path("raw/detail_v02")/cid/f"{sec:02}.xml"
            cached=(out/rel).exists()
            if not cached and (stopped or client.calls>=client.limit):
                states.append({"chem_id":cid,"section":sec,"status":"pending_budget_or_stop","n_items":0})
                continue
            try:
                items,_=client.get(detail_endpoint(sec),{"chemId":cid},rel)
                states.append({"chem_id":cid,"section":sec,"status":"ok" if items else "empty","n_items":len(items)})
                if not cached: consecutive=0
            except (ValueError,RuntimeError) as e:
                states.append({"chem_id":cid,"section":sec,"status":str(e),"n_items":0})
                if cached:
                    # Build also validates caches. Stop rather than conceal corrupted data.
                    raise RuntimeError("Cached detail invalid; inspect and repair file "+str(rel)) from None
                consecutive+=1
                if isinstance(e,RuntimeError) or (isinstance(e,ApiResultError) and e.code in STOP_CODES) or consecutive>=5:
                    stopped=str(e)
            if not cached and (i%25==0 or stopped):
                print(f"Section {sec}: {i}/{len(records)}, attempts {client.calls}; {stopped}")
        write_csv(out/"collection_audit.csv",["chem_id","section","status","n_items"],states)
    build(out)
    ok=sum(r["status"]=="ok" for r in states)
    empty=sum(r["status"]=="empty" for r in states)
    pending=len(states)-ok-empty
    by_section={str(sec):{"ok":sum(r["section"]==sec and r["status"]=="ok" for r in states),
                          "empty":sum(r["section"]==sec and r["status"]=="empty" for r in states)} for sec in CORE}
    progress={"selected":len(records),"planned_section_requests":len(states),"ok":ok,"empty":empty,
              "pending_or_error":pending,"new_api_attempts":client.calls,"stop_reason":stopped or
              ("call_budget" if pending and client.calls>=client.limit else ""),
              "by_section":by_section,"updated_utc":now()}
    (out/"collection_progress.json").write_text(json.dumps(progress,ensure_ascii=False,indent=2),encoding="utf-8")
    print(json.dumps(progress,ensure_ascii=False,indent=2))
    if pending: print("Incomplete collection. Rerun collect after checking quota/errors; cached successes reused.")

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("command",choices=["discover","collect","build"])
    p.add_argument("--run",default="expanded_500_v03")
    p.add_argument("--pilot-run",default="pilot_v01")
    p.add_argument("--target",type=int,default=500)
    p.add_argument("--pages-per-keyword",type=int,default=3)
    p.add_argument("--keyword",action="append",default=[],help="Additional Korean-name query")
    p.add_argument("--allow-shortfall",action="store_true",help="Explicitly freeze a smaller cohort")
    p.add_argument("--max-calls",type=int,default=1500)
    p.add_argument("--delay",type=float,default=0.35)
    p.add_argument("--key-var",default=None)
    a=p.parse_args()
    if not all(re.fullmatch(r"[A-Za-z0-9_-]+",v) for v in (a.run,a.pilot_run)) or a.run==a.pilot_run:
        p.error("Use distinct safe run names")
    if min(a.target,a.pages_per_keyword,a.max_calls)<1 or a.delay<0: p.error("Invalid limit")
    out=ROOT/"outputs/kosha_msds"/a.run
    out.mkdir(parents=True,exist_ok=True)
    if a.command=="discover": discover(a,out)
    elif a.command=="collect": collect_details(a,out)
    else: verify_selection(out); build(out)
if __name__=="__main__":
    try: main()
    except (ValueError,RuntimeError,OSError) as exc:
        raise SystemExit(str(exc)) from None
