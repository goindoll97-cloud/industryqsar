"""KM-RET v0.1: collect KOSHA SDS XML; never infer human toxicity labels."""
import argparse
import csv
import hashlib
import json
import os
import re
import sys
import time
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import unquote, quote

import requests
from dotenv import load_dotenv

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent
DEFAULT_BASE = "https://apis.data.go.kr/B552468/msdschem1"
KEY_NAMES = ("KOSHA_MSDS_SERVICE_KEY", "KOSHA_MSDS_API_KEY", "KOSHA_API_KEY", "MSDS_API_KEY",
             "KOSHA_SERVICE_KEY", "MSDS_SERVICE_KEY", "DATA_GO_KR_API_KEY",
             "DATA_GO_KR_SERVICE_KEY", "PUBLIC_DATA_API_KEY", "SERVICE_KEY")
SECTIONS = (1, 2, 3, 11, 15, 16)
RE = re.compile(r"특정\s*표적\s*장기\s*독성.{0,25}반복|반복\s*노출|STOT[\s_-]*RE|H37[23]", re.I)
CAS = re.compile(r"^\d{2,7}-\d{2}-\d$")
ORGAN = ("blood", "nervous", "liver", "kidney", "respiratory", "other")
def now():
    return datetime.now(timezone.utc).isoformat()

def write_csv(path, fields, rows):
    with path.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

def local(tag):
    return tag.rsplit("}", 1)[-1]

def val(row, *keys):
    d = {k.lower(): v for k,v in row.items()}
    return next((d[k.lower()] for k in keys if d.get(k.lower())), "")

def detail_endpoint(sec):
    if sec not in range(1,17): raise ValueError("Invalid section")
    return f"getChemDetail{sec:02}1"

def validate_detail(rows, sec):
    if not rows: return
    expected=chr(ord("A")+sec-1)
    codes=[val(r,"msdsItemCode","itemCode","code") for r in rows]
    if not all(c and c.startswith(expected) for c in codes):
        raise ValueError("Section code mismatch: expected "+expected+" for section "+str(sec))

def valid_cas(cas):
    if not CAS.fullmatch(cas): return False
    digits = cas.replace("-", "")
    return sum((i+1)*int(d) for i,d in enumerate(reversed(digits[:-1])))%10 == int(digits[-1])

class ApiResultError(ValueError):
    def __init__(self, code):
        self.code = code if re.fullmatch(r"\d{1,4}", code or "") else "unknown"
        super().__init__("API result not successful (code "+self.code+"; check key, approval, quota or schema)")

def parse_xml(data):
    root = ET.fromstring(data)
    fields = {local(e.tag).lower(): (e.text or "").strip()
              for e in root.iter() if len(e)==0}
    result = fields.get("resultcode", fields.get("returnreasoncode", ""))
    if result not in ("0","00","0000"):
        # Never echo server text: it can contain the request URL or credential.
        raise ApiResultError(result)
    rows = [{local(x.tag): "".join(x.itertext()).strip() for x in e}
            for e in root.iter() if local(e.tag).lower()=="item"]
    total = fields.get("totalcount")
    return rows, int(total) if total and total.isdigit() else None

def credential(explicit):
    load_dotenv(ROOT / ".env", override=False)
    load_dotenv(HERE / ".env", override=False)
    for name in ((explicit,) if explicit else KEY_NAMES):
        if os.getenv(name, "").strip():
            return unquote(os.environ[name].strip())
    raise SystemExit("API key not found. Set KOSHA_MSDS_SERVICE_KEY in root .env or pass --key-var NAME. Do not paste the key into commands.")

class Client:
    def __init__(self, args, out):
        self.key = credential(args.key_var)
        self.base = os.getenv("KOSHA_MSDS_BASE_URL", DEFAULT_BASE).rstrip("/")
        if self.base not in (DEFAULT_BASE, "https://apis.data.go.kr/B552468/msdschem"):
            raise SystemExit("Unrecognized KOSHA base URL; refusing to transmit credential.")
        self.out, self.delay, self.limit = out, args.delay, args.max_calls
        self.calls=0
        self.session=requests.Session()
        self.session.trust_env=False
    def get(self, endpoint, params, relative):
        path = self.out / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        if path.exists():
            rows,total=parse_xml(path.read_bytes())
            if endpoint.startswith("getChemDetail"):
                validate_detail(rows,int(endpoint[-3:-1]))
            return rows,total
        if self.calls >= self.limit:
            raise RuntimeError("Call budget reached; rerun with same --run to resume")
        for attempt in range(3):
            if self.calls >= self.limit: break
            self.calls += 1
            try:
                time.sleep(self.delay)
                r=self.session.get(self.base+"/"+endpoint, params={**params,"serviceKey":self.key},
                                   timeout=(10,45),allow_redirects=False)
                if r.status_code in (429,500,502,503,504):
                    time.sleep(2**attempt); continue
                if r.status_code != 200:
                    raise ValueError("HTTP status "+str(r.status_code))
                data=r.content
                # Refuse to persist responses that echo the credential.
                if any(k and k.encode() in data for k in (self.key,quote(self.key,safe=""))):
                    raise ValueError("Credential echo detected; response discarded")
                rows,total=parse_xml(data)
                if endpoint.startswith("getChemDetail"):
                    validate_detail(rows,int(endpoint[-3:-1]))
                tmp=path.with_suffix(".tmp"); tmp.write_bytes(data); tmp.replace(path)
                path.with_suffix(".json").write_text(json.dumps({
                    "endpoint":endpoint,"parameters":params,"retrieved_utc":now(),
                    "sha256":hashlib.sha256(data).hexdigest()},ensure_ascii=False),encoding="utf-8")
                return rows,total
            except requests.RequestException:
                time.sleep(2**attempt)
            except ET.ParseError:
                time.sleep(2**attempt)
        raise RuntimeError("Request failed or budget exhausted; no credential logged")

def search(client, word, condition, max_pages):
    digest=hashlib.sha256((str(condition)+":"+word).encode()).hexdigest()[:20]
    seen=set()
    for page in range(1,max_pages+1):
        rows,total=client.get("getChemList001",
            {"searchWrd":word,"searchCnd":condition,"numOfRows":100,"pageNo":page},
            Path("raw/list")/digest/f"{page:04}.xml")
        if not rows: return
        ids=tuple(val(r,"chemId","chemicalId") for r in rows)
        if not all(ids): raise ValueError("List schema changed: chemical ID absent")
        if ids in seen: raise ValueError("Repeated list page; pagination not reliable")
        seen.add(ids)
        yield from rows
        if total is not None and page*100 >= total: return
        if total is None and len(rows)<100: return
    raise RuntimeError("List page cap reached; increase --max-pages or narrow query")

def load_seeds(path):
    with path.open(encoding="utf-8-sig",newline="") as f:
        return [r["CAS"].strip() for r in csv.DictReader(f)]

def collect(args,out):
    client=Client(args,out)
    queries=[(1,x) for x in load_seeds(Path(args.seed))]
    if args.search is not None:
        queries=[(args.condition,args.search)]
    if not queries: raise SystemExit("No search inputs")
    hits={}; events=[]
    for cond,word in queries:
        if cond==1 and not valid_cas(word): raise SystemExit("Invalid CAS in seed: "+word)
        try:
            matches=0
            for row in search(client,word,cond,args.max_pages):
                cas=val(row,"casNo","CAS","casNumber")
                cid=val(row,"chemId","chemicalId")
                if cond==1 and cas!=word: continue
                if not re.fullmatch(r"[A-Za-z0-9_-]+",cid): raise ValueError("Unsafe chemical ID")
                matches+=1
                if cid not in hits and len(hits)>=args.limit: break
                hits[cid]={"chem_id":cid,"CAS":cas,"name":val(row,"chemNameKor","chemName","chemicalName","chemNameKr"),
                           "list_update":val(row,"lastDate","updateDate","lastUpdateDate"),
                           "query":word,"list_json":json.dumps(row,ensure_ascii=False)}
            events.append({"query":word,"status":"matched" if matches else "no_exact_match","matches":matches})
        except (ValueError,RuntimeError) as e:
            events.append({"query":word,"status":str(e),"matches":""})
            if client.calls>=client.limit: break
        if len(hits)>=args.limit: break
    write_csv(out/"inventory.csv",["chem_id","CAS","name","list_update","query","list_json"],hits.values())
    write_csv(out/"search_audit.csv",["query","status","matches"],events)
    states=[]
    for i,(cid,row) in enumerate(hits.items(),1):
        print(f"[{i}/{len(hits)}] {row['CAS']} ID={cid}")
        for sec in args.sections:
            try:
                items,_=client.get(detail_endpoint(sec),{"chemId":cid},
                                      Path("raw/detail_v02")/cid/f"{sec:02}.xml")
                states.append({"chem_id":cid,"section":sec,"status":"ok" if items else "empty","n_items":len(items)})
            except (ValueError,RuntimeError) as e:
                states.append({"chem_id":cid,"section":sec,"status":str(e),"n_items":""})
            if client.calls>=client.limit: break
        if client.calls>=client.limit: break
    write_csv(out/"collection_audit.csv",["chem_id","section","status","n_items"],states)
    print(f"New API attempts: {client.calls}; matched records: {len(hits)}. Audit before scaling.")

def detail_fields(row):
    return (val(row,"msdsItemNameKor","itemName","msdsItemName","itemNm","name"),
            val(row,"itemDetail","itemValue","msdsItemValue","itemVal","value","detail"),
            val(row,"itemCode","msdsItemCode","code"),
            val(row,"upMsdsItemCode","upItemCode","upperItemCode","parentItemCode","upCode","upperCode"))

def build(out):
    with (out/"inventory.csv").open(encoding="utf-8-sig",newline="") as f:
        inventory=list(csv.DictReader(f))
    all_items=[]; candidates=[]; review=[]; coverage=[]
    for chem in inventory:
        cid=chem["chem_id"]
        if not re.fullmatch(r"[A-Za-z0-9_-]+",cid): raise ValueError("Unsafe chemical ID")
        identity={k:chem[k] for k in ("chem_id","CAS","name")}
        for sec in (1,2,3,8,9,11,15,16):
            path=out/"raw/detail_v02"/cid/f"{sec:02}.xml"
            if not path.exists():
                coverage.append({**identity,"section":sec,"status":"not_collected","items":0,"named_items":0})
                continue
            data=path.read_bytes(); rows,_=parse_xml(data)
            validate_detail(rows,sec)
            hash_=hashlib.sha256(data).hexdigest()
            mapped=[detail_fields(r) for r in rows]
            # Repeated-exposure heading and its explicit descendant codes only.
            target={c for n,v,c,p in mapped if c and RE.search(n)}
            while True:
                nxt=target|{c for n,v,c,p in mapped if c and p and p in target}
                if nxt==target: break
                target=nxt
            coverage.append({**identity,"section":sec,"status":"ok" if rows else "empty","items":len(rows),
                             "named_items":sum(bool(n) for n,v,c,p in mapped)})
            for idx,(r,(n,v,c,p)) in enumerate(zip(rows,mapped),1):
                item={**identity,"section":sec,"row_id":f"{cid}-{sec:02}-{idx:04}","item_name":n,
                      "item_value":v,"item_code":c,"parent_code":p,"raw_file":str(path.relative_to(out)),
                      "sha256":hash_,"item_json":json.dumps(r,ensure_ascii=False)}
                all_items.append(item)
                if sec in (2,11) and (RE.search(n+" "+v) or (c and c in target)):
                    candidates.append({**item,"status":"unreviewed_candidate"})
        for organ in ORGAN:
            review.append({**identity,"organ":organ,"human":"U","animal":"U","review_status":"pending",
                           "exposure_route":"","duration":"","source_row_id":"","evidence_quote":"","source_reference":"",
                           "reviewer":"","notes":""})
    base=["chem_id","CAS","name"]
    cols=base+["section","row_id","item_name","item_value","item_code","parent_code","raw_file","sha256","item_json"]
    write_csv(out/"msds_items.csv",cols,all_items)
    write_csv(out/"stot_re_candidates.csv",cols+["status"],candidates)
    write_csv(out/"section_coverage.csv",base+["section","status","items","named_items"],coverage)
    # Never overwrite manual review.
    if not (out/"evidence_review.csv").exists():
        write_csv(out/"evidence_review.csv",base+["organ","human","animal","review_status","exposure_route",
                 "duration","source_row_id","evidence_quote","source_reference","reviewer","notes"],review)
    summary={"inventory_records":len(inventory),"unique_valid_cas":len({r["CAS"] for r in inventory if valid_cas(r["CAS"])}),
             "detail_rows":len(all_items),"stot_re_candidate_rows":len(candidates),
             "section11_records":sum(r["section"]==11 and r["status"]=="ok" for r in coverage),
             "section11_named_records":sum(r["section"]==11 and r["named_items"]>0 for r in coverage),
             "section11_stot_heading_records":len({r["chem_id"] for r in candidates if r["section"]==11 and RE.search(r["item_name"])}),
             "collector_version":"0.2",
             "labels":"manual review only; H/A/N/U not inferred","created_utc":now()}
    (out/"summary.json").write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding="utf-8")
    print(json.dumps(summary,ensure_ascii=False,indent=2))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("command",choices=["collect","build"])
    p.add_argument("--run",default="pilot_v01")
    p.add_argument("--seed",default=str(HERE/"pilot_cas.csv"))
    p.add_argument("--search",default=None,help="Explicit keyword search instead of seed CAS list")
    p.add_argument("--condition",type=int,choices=range(5),default=0)
    p.add_argument("--limit",type=int,default=100)
    p.add_argument("--max-pages",type=int,default=20)
    p.add_argument("--max-calls",type=int,default=700)
    p.add_argument("--delay",type=float,default=0.35)
    p.add_argument("--sections",type=int,nargs="+",default=list(SECTIONS),choices=range(1,17))
    p.add_argument("--key-var",help="Name of existing .env variable, never the key value")
    a=p.parse_args()
    if not re.fullmatch(r"[A-Za-z0-9_-]+",a.run): p.error("Invalid run name")
    if min(a.limit,a.max_pages,a.max_calls)<1 or a.delay<0: p.error("Invalid limits")
    out=ROOT/"outputs"/"kosha_msds"/a.run; out.mkdir(parents=True,exist_ok=True)
    if a.command=="collect": collect(a,out)
    build(out)
if __name__=="__main__":
    try: main()
    except (ValueError,RuntimeError,OSError) as e:
        print("Stopped: "+str(e),file=sys.stderr); sys.exit(1)
