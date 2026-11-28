"""Audit archived full datasets and create endpoint review queues; never assign final labels."""
import argparse
import csv
import hashlib
import io
import json
import zipfile
from collections import Counter, defaultdict
from pathlib import Path
from datetime import datetime, timezone

ROOT = Path(__file__).resolve().parent
V27 = ROOT.parent / 'hematotoxicity_v27'
V28 = ROOT.parent / 'hematotoxicity_v28'
PILOT = ROOT.parent / 'hematotoxicity_v031'
TYPES = ('type1_hb_function', 'type2_rbc_anemia', 'type3_counts_marrow')
ARCHIVES = {
    'v27': ('52b329610a4e7448aefcd78f3e1f5ec282c01963fd6dc566539a9c172eb57d28',
            {'S04_Dataset_A_349.csv':349,'S07_Dataset_B_8110.csv':8110,'S08_screening_candidates_2519.csv':2519,
             'S06_endpoint_evidence_map_349.csv':None}),
    'v28': ('dbfdbc23e7342dd2620d26c163738adb321d727b768b83e77a62f15aff0001e6',
            {'S04_Dataset_A_349_v028.csv':349,'S06_hematotoxicity_endpoint_types.csv':566,
             'S04_NITE_classification_records_with_rationale.csv':749,'S05_evidence_units_species_route.csv':3634,
             'S07_source_citations_per_evidence_unit.csv':3007})
}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def read_bytes(data):
    return list(csv.DictReader(io.StringIO(data.decode('utf-8-sig'),newline='')))


def read(path):
    return read_bytes(path.read_bytes())


def write(path, rows):
    if not rows:
        raise ValueError(f'Empty table: {path.name}')
    with path.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def cas(r):
    return (r.get('CAS') or r.get('cas') or '').strip()


def name(r):
    return r.get('chemical') or r.get('substance_name') or r.get('chemical_name') or ''


def audit_archive(path, version):
    expected, tables = ARCHIVES[version]
    actual = sha(path.read_bytes())
    if actual != expected:
        raise ValueError(f'{version}: archive SHA-256 differs from recorded original. Do not substitute silently.')
    manifest=json.loads(((V27 if version=='v27' else V28)/'manifest.json').read_text(encoding='utf-8'))
    result, details, blobs = {}, [], {}
    with zipfile.ZipFile(path) as z:
        for filename, n in tables.items():
            matches=[x for x in z.namelist() if Path(x).name==filename]
            if len(matches)!=1:
                raise ValueError(f'{version}: expected one {filename}, found {len(matches)}')
            data=z.read(matches[0])
            digest=sha(data)
            if version=='v27':
                expected_table=manifest['local_file_sha256']['tables/'+filename]
                if digest!=expected_table:
                    raise ValueError(f'Table hash mismatch: {filename}')
            rows=read_bytes(data)
            if n is not None and len(rows)!=n:
                raise ValueError(f'{filename}: expected {n}, found {len(rows)}')
            result[filename]=rows
            blobs[filename]=data
            details.append({'archive':version,'table':filename,'rows':len(rows),'sha256':digest,'archive_sha256':actual})
    return result,details,blobs


def make_queue(refs, index, marrow):
    by_cas=defaultdict(list)
    for r in index:
        # Do not automatically allocate multi-CAS entries to individual substances.
        if cas(r) and ';' not in cas(r):
            by_cas[cas(r)].append(r)
    source_map=defaultdict(list)
    for r in marrow:
        if r['decision'] in ('existing_A_strengthen','existing_A_support','add_public_pilot_A'):
            source_map[cas(r)].append(r)
    result=[]
    for ref in refs:
        c=cas(ref)
        matches=by_cas[c]
        s=matches[0] if len(matches)==1 else {}
        papers=source_map[c]
        type3=s.get('type3_assignment_after_compensatory_review','')
        result.append({'CAS':c,'chemical':name(ref),'nite_match_n':len(matches),
            'nite_id':s.get('nite_substance_id',''),'nite_url':s.get('nite_detail_url',''),
            'nite_year':s.get('nite_classification_years',''),'official_category':s.get('blood_system_categories',''),
            'structural_scope':s.get('structural_scope',''),'coagulation_only':s.get('coagulation_only_target',''),
            **{k+'_auto_cue':s.get(k,'') for k in TYPES},
            'type3_auto_context':type3,'negation_cue':s.get('negation_in_endpoint_segments',''),
            'evidence_tier_auto':s.get('evidence_tier',''),
            'marrow_candidate_source_ids':';'.join(sorted({r['source_id'] for r in papers})),
            'marrow_candidate_titles':' | '.join(dict.fromkeys(r['title'] for r in papers)),
            'marrow_candidate_urls':' | '.join(dict.fromkeys(r['URL'] for r in papers)),
            'review_priority':'high' if papers or s.get('negation_in_endpoint_segments','0')!='0' or type3=='type3_marrow_signal_compensatory_only' or len(matches)!=1 else 'normal',
            'type1_reviewed':'','type2_reviewed':'','type3_direct_marrow_reviewed':'','type3_peripheral_counts_reviewed':'',
            'primary_reference_ids':'','primary_reference_titles':'','primary_reference_doi_pmid':'','primary_reference_urls':'',
            'reviewed_species_route':'','reviewed_endpoint_effect':'','reviewer':'','review_status':'pending_primary_review'})
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--v27',type=Path)
    p.add_argument('--v28',type=Path)
    p.add_argument('--out',type=Path)
    args=p.parse_args()
    if args.v28 and not args.v27:
        p.error('Supply v27 together with v28 for full A/B reconciliation')
    index=read(V28/'nite_evidence_public_index.csv')
    marrow=read(PILOT/'Marrow_Evidence.csv')
    pilot=read(PILOT/'Dataset_A_pilot_v031.csv')
    assert len(index)==566 and len(pilot)==33
    out=args.out or ROOT/'results'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')
    out.mkdir(parents=True,exist_ok=False)
    # Public queue preserves even multi-CAS entries as their original records; no allocation.
    public=[{**r,'review_status':'pending_primary_review','type1_reviewed':'','type2_reviewed':'',
             'type3_direct_marrow_reviewed':'','type3_peripheral_counts_reviewed':'','primary_reference_ids':'',
             'primary_reference_titles':'','primary_reference_doi_pmid':'','primary_reference_urls':'','reviewer':''} for r in index]
    write(out/'public_endpoint_review_566.csv',public)
    write(out/'pilot_A_endpoint_review_33.csv',make_queue(pilot,index,marrow))
    stats={'public_records':len(index),'public_cue_counts':{k:sum(r[k]=='1' for r in index) for k in TYPES},
           'type3_context_counts':dict(Counter(r['type3_assignment_after_compensatory_review'] for r in index)),
           'pilot_A_records':len(pilot),'archive_status':'not_supplied','final_labels_created':0,'model_started':False,
           'limitations':['Automatic cues are not verified endpoints or negative labels','Type 3 counts are distinct from direct marrow injury',
                          'Primary reference review and source-overlap audit required before mechanism-specific modeling']}
    if args.v27:
        t27,d27,b27=audit_archive(args.v27,'v27')
        a=t27['S04_Dataset_A_349.csv']; b=t27['S07_Dataset_B_8110.csv']; screen=t27['S08_screening_candidates_2519.csv']
        for label,rs in [('A',a),('B',b),('screen',screen)]:
            cs=[cas(r) for r in rs]
            stats[label+'_blank_cas']=sum(not c for c in cs)
            stats[label+'_duplicate_cas_rows']=len(cs)-len(set(cs))
        stats['A_screen_CAS_overlap']=len(({cas(r) for r in a}&{cas(r) for r in screen})-{''})
        stats['archive_status']='v27_hash_verified_pending_data_review'
        audit=d27
        blobs=b27
        if args.v28:
            t28,d28,b28=audit_archive(args.v28,'v28')
            a28=t28['S04_Dataset_A_349_v028.csv']
            if Counter(map(cas,a))!=Counter(map(cas,a28)):
                raise ValueError('A v27/v28 CAS population mismatch')
            audit+=d28
            blobs.update(b28)
            stats['archive_status']='v27_v28_hash_verified_pending_data_review'
        write(out/'archive_audit.csv',audit)
        write(out/'full_A_endpoint_review_349.csv',make_queue(a,index,marrow))
        # Private local copies only; preserve exact source bytes; no automatic Git commit.
        private=out/'private_original_tables'
        private.mkdir()
        for filename,data in blobs.items():
            (private/filename).write_bytes(data)
        stats['full_A_records']=len(a);stats['full_B_records']=len(b);stats['screen_records']=len(screen)
    (out/'review_manifest.json').write_text(json.dumps(stats,indent=2,ensure_ascii=False),encoding='utf-8')
    print(json.dumps(stats,indent=2,ensure_ascii=False))
    print('Review output:',out.resolve())


if __name__=='__main__':
    main()
