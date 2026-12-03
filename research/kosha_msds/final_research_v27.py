"""Frozen retrospective synthesis, no model fitting, no data collection."""
import argparse, csv, hashlib, io, json, statistics, zipfile
from pathlib import Path
from collections import Counter

FILES={12:'optimization_benchmark_v12(1).zip',13:'all_data_benchmark_v13.zip',15:'semiconductor_holdout_v15.zip',16:'semiconductor_harada_v16.zip',17:'semiconductor_echa_v17_fix.zip',18:'semiconductor_domain_v18.zip',19:'semiconductor_multitask_v19.zip',20:'semiconductor_blood_v20.zip',24:'semiconductor_reference_v24.zip',241:'semiconductor_reference_v24_fix1.zip',25:'semiconductor_features_v25.zip',26:'semiconductor_observations_v26_audit.zip'}
def digest(b):return hashlib.sha256(b).hexdigest()
def main(root,out):
    out.mkdir(parents=True,exist_ok=True)
    z={v:zipfile.ZipFile(root/n) for v,n in FILES.items()}
    def read(v,n):return z[v].read(n)
    def rows(v,n):return list(csv.DictReader(io.StringIO(read(v,n).decode('utf-8-sig'))))
    def obj(v,n):return json.loads(read(v,n))
    def write(n,rs):
        if not rs:raise ValueError('Empty table: '+n)
        keys=list(dict.fromkeys(k for r in rs for k in r))
        with (out/n).open('w',encoding='utf-8-sig',newline='') as f:
            w=csv.DictWriter(f,keys);w.writeheader();w.writerows(rs)
    audit=[]
    for v,a in z.items():
        if len(a.namelist())!=len(set(a.namelist())):raise ValueError('Duplicate member')
        for n in a.namelist():
            if not n.endswith('manifest.json'):continue
            d=obj(v,n)
            for key in ('hashes','output_sha256','outputs'):
                for name,h in d.get(key,{}).items():
                    if not isinstance(h,str) or len(h)!=64:continue
                    status='verified' if name in a.namelist() else 'not_in_submitted_archive'
                    if status=='verified' and digest(read(v,name))!=h:raise ValueError(f'{v} {name} hash mismatch')
                    audit.append(dict(version=v,manifest=n,member=name,status=status,expected_sha256=h))
    for n,h in obj(25,'selection_manifest.json')['source_hashes'].items():
        if digest(read(241,n))!=h:raise ValueError('v25 upstream mismatch '+n)
    if digest(read(24,'nist185_reference_v24.csv'))!=obj(241,'freeze_manifest.json')['reference_sha']:raise ValueError('Reference source mismatch')
    for v,child,parent,key in [(241,'run_manifest.json','freeze_manifest.json','freeze_sha'),(25,'evaluation_manifest.json','selection_manifest.json','selection_sha'),(20,'evaluation_manifest.json','training_manifest.json','training_sha'),(18,'evaluation_manifest.json','training_manifest.json','training_sha256'),(19,'evaluation_manifest.json','training_manifest.json','training_sha256')]:
        if obj(v,child)[key]!=digest(read(v,parent)):raise ValueError('Manifest link mismatch '+str(v))
    write('01_integrity.csv',audit)
    tables={12:['overall_validation_ranking.csv','development_overall.csv'],13:['overall_validation_ranking.csv','development_overall.csv'],16:['validation_ranking.csv','evaluation_overall.csv'],17:['validation_ranking.csv','evaluation_overall.csv'],18:['validation_overall.csv','evaluation_overall.csv'],19:['validation_overall.csv','evaluation_overall.csv']}
    write('02_four_endpoint_results.csv',[dict(version=v,source_file=n,**r) for v,ns in tables.items() for n in ns for r in rows(v,n)])
    counts=rows(17,'cohort_counts.csv');write('03_training_counts.csv',counts)
    write('04_unlabeled_patterns.csv',rows(19,'label_pattern_counts.csv'))
    write('05_blood_auxiliary_tasks.csv',rows(20,'task_counts.csv'))
    b=rows(20,'evaluation_metrics.csv');agg=[]
    for m,s in sorted({(r['method'],r['stage']) for r in b}):
        q=[r for r in b if r['method']==m and r['stage']==s]
        agg.append(dict(method=m,stage=s,P=q[0]['reference_P'],N=q[0]['reference_N'],seeds=len(q),mean_AUC=statistics.mean(float(r['ROC_AUC']) for r in q),mean_AP=statistics.mean(float(r['AP']) for r in q)))
    write('06_blood_multitask_results.csv',agg)
    write('07_mechanism_cv.csv',rows(25,'cv_summary.csv'))
    write('08_fixed_reference_results.csv',rows(25,'evaluation_metrics.csv'))
    write('09_retrieval.csv',rows(25,'retrieval_metrics.csv'))
    boot=[]
    for v in (18,19,20):
        d=obj(v,'paired_bootstrap.json')
        for r in d['results']:
            ci=r.get('CI95',r.get('ci95',[]))
            boot.append(dict(version=v,stage=r['stage'],proposed=r.get('proposed',d.get('primary')),control=r.get('control',d.get('control')),delta=r.get('delta',r.get('macro_delta')),lower=ci[0] if ci else '',upper=ci[1] if ci else '',valid_draws=r.get('valid_draws',''),status=r.get('status','ok'),warning='fixed fitted models; not training uncertainty'))
    write('10_paired_bootstrap.csv',boot)
    refs={r['CAS']:r for r in rows(24,'reference_only_v24.csv')}
    pr=rows(25,'evaluation_predictions.csv');panel=[r for r in pr if r['stage']=='reference'];cases=[];pairs=[]
    for m in sorted({r['method'] for r in panel}):
        q=sorted((r for r in panel if r['method']==m),key=lambda r:(-float(r['score']),r['CAS']))
        if len(q)!=14 or set(r['CAS'] for r in q)!=set(refs):raise ValueError('Panel mismatch')
        for i,r in enumerate(q,1):
            t=refs[r['CAS']]
            for k in ('test_A_NITE','test_B1_NTP','test_B2_AI_SHIPS'):
                if t[k]!=r[k]:raise ValueError('Reference mismatch')
            cases.append(dict(method=m,rank=i,CAS=r['CAS'],chemical=t['chemical'],NITE=r['test_A_NITE'] or 'U',NTP=r['test_B1_NTP'],AI_SHIPS=r['test_B2_AI_SHIPS'],score=r['score'],AD_similarity=r['AD_similarity'],decision=r['decision'],NTP_observation=t['NTP_observation'],AI_min_recorded_LOEL=t['AI_min_recorded_LOEL'],NTP_overlap=t['NTP_overlap'],AI_overlap=t['AI_overlap']))
        for stage,k,p,n in [('A_NITE','test_A_NITE','P','N'),('B1_NTP','test_B1_NTP','P_obs','N_study')]:
            pos=[float(r['score']) for r in q if r[k]==p];neg=[float(r['score']) for r in q if r[k]==n]
            wins=sum(a>b for a in pos for b in neg);ties=sum(a==b for a in pos for b in neg);tot=len(pos)*len(neg);auc=(wins+.5*ties)/tot
            reported=next(float(r['ROC_AUC']) for r in rows(25,'evaluation_metrics.csv') if r['method']==m and r['stage']==stage)
            if abs(auc-reported)>1e-12:raise ValueError('AUC mismatch')
            pairs.append(dict(method=m,stage=stage,P=len(pos),N=len(neg),ordered_pairs=tot,concordant=wins,tied=ties,discordant=tot-wins-ties,AUC=auc,note='Different reference endpoints and populations; not paired AUC comparison'))
    write('11_reference_cases.csv',cases);write('12_reference_auc_pairs.csv',pairs)
    (out/'13_candidate_audit.json').write_text(json.dumps(obj(26,'audit_summary.json'),ensure_ascii=False,indent=2),encoding='utf-8')
    manifest={'inputs':{n:digest((root/n).read_bytes()) for n in FILES.values()},'included_member_checks':dict(Counter(r['status'] for r in audit)),'outputs':{p.name:digest(p.read_bytes()) for p in out.iterdir() if p.is_file() and p.name[:2].isdigit() and p.name!='14_manifest.json'},'warning':'Retrospective synthesis. No refitting, no new labels, no model selection on evaluated panels. Missing submitted files not verified. Earlier panels differ from NIST 185 reference subset.'}
    (out/'14_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps(manifest['included_member_checks']), 'reference pairs', pairs)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--input',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();main(a.input,a.out)
