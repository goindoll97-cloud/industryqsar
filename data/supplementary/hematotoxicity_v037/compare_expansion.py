"""Matched evaluation of historical-reference expansion; not toxicity classification."""
import argparse
import hashlib
import json
import math
import platform
import sys
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
import sklearn
from rdkit import Chem, rdBase

ROOT = Path(__file__).resolve().parent
PILOT = ROOT.parent / 'hematotoxicity_v031'
# Existing, unchanged v0.32-v0.35 scoring implementations.
sys.path.insert(0, str(PILOT))
import run_pilot as rp
import generate_features as gf
import mechanism_bonus as mb
import continuous as cd
import algorithm_compare as ac

METHODS = ('resubstitution', 'leave_one_compound_out', 'leave_one_group_out')
COHORTS = ('A33', 'A323')
MODELS = tuple(rp.MODELS) + tuple(mb.NEW_MODELS) + tuple(m for m in cd.MODELS if m not in rp.MODELS + mb.NEW_MODELS)
METRICS = ('recall_credit_top5','recall_credit_top10','ef_top5','ef_top10','rank_fraction','tie_n')


def score_all(km, kh, x, alert, train, query):
    pred = rp.scores(km, kh, train, query, 0.1, 0.5)
    pred.update(mb.extra_scores(pred['max_tanimoto'], alert[query]))
    other, _, _ = cd.score(km, x, alert, train, query)
    for name, value in other.items():
        if name in pred:
            if not np.allclose(pred[name], value, rtol=0, atol=1e-12):
                raise ValueError(f'Existing baseline mismatch: {name}')
        else:
            pred[name] = value
    if tuple(pred) != MODELS or not all(np.isfinite(v).all() for v in pred.values()):
        raise ValueError('Unexpected or nonfinite model output')
    return pred


def compare(km, kh, h, x, ar, br, nested, groups, out):
    n, m = len(ar), len(br)
    full = np.arange(n); b = np.arange(n, n+m)
    nested = np.asarray(nested, dtype=int)
    alert = np.any(h != 0, axis=1).astype(int)
    if len(set(nested)) != len(nested) or not set(nested).issubset(set(full)):
        raise ValueError('Invalid nested reference indices')
    rows, folds = [], []
    for method in METHODS:
        # Groups are defined once on the expanded universe, then used for both training cohorts.
        held_sets = [full] if method == 'resubstitution' else ([np.array([i]) for i in nested] if method == 'leave_one_compound_out' else groups)
        for fold, excluded in enumerate(held_sets, 1):
            held = np.intersect1d(nested, excluded)
            if len(held) == 0:
                continue
            query = np.concatenate((held, b))
            for cohort, base_train in zip(COHORTS, (nested, full)):
                train = base_train if method == 'resubstitution' else np.setdiff1d(base_train, excluded)
                if len(train) < 2:
                    raise ValueError(f'{method} {cohort} fold {fold}: insufficient references; do not silently skip')
                if method != 'resubstitution' and np.intersect1d(train, held).size:
                    raise ValueError('Holdout leakage')
                if method == 'leave_one_group_out' and np.max(km[np.ix_(held, train)]) >= 0.5:
                    raise ValueError('Structural group leakage')
                pred = score_all(km, kh, x, alert, train, query)
                folds.append({'method':method,'fold':fold,'training_cohort':cohort,'train_n':len(train),
                    'excluded_expanded_group_n':0 if method=='resubstitution' else len(excluded),
                    'evaluated_reference_n':len(held),'evaluated_CAS':';'.join(rp.get_cas(ar[i]) for i in held)})
                for model, scores in pred.items():
                    for j,i in enumerate(held):
                        matched = np.concatenate(([scores[j]], scores[len(held):]))
                        rows.append({'method':method,'model':model,'training_cohort':cohort,'fold':fold,
                            'CAS':rp.get_cas(ar[i]),'chemical':ar[i].get('chemical',''),'train_n':len(train),
                            'HT_alert':int(alert[i]),'score':float(scores[j]),**rp.rank_stats(matched,0)})
    comparison = []
    for method in METHODS:
        for model in MODELS:
            sets = [[r for r in rows if r['method']==method and r['model']==model and r['training_cohort']==cohort] for cohort in COHORTS]
            if any(len(s)!=len(nested) or len({r['CAS'] for r in s})!=len(nested) for s in sets) or {r['CAS'] for r in sets[0]}!={r['CAS'] for r in sets[1]}:
                raise ValueError('Matched evaluation accounting error')
            result={'method':method,'model':model,'reference_n':len(nested),'background_n':m,'random_top10':math.ceil(0.10*(m+1))/(m+1)}
            for metric in METRICS:
                old,new=[float(np.mean([r[metric] for r in s])) for s in sets]
                result.update({'A33_'+metric:old,'A323_'+metric:new,'delta_'+metric:new-old})
            comparison.append(result)
    ranking=[]
    for cohort, train in zip(COHORTS,(nested,full)):
        for model,v in score_all(km,kh,x,alert,train,b).items():
            for j in np.argsort(-np.round(v,10),kind='stable'):
                ranking.append({'training_cohort':cohort,'model':model,'CAS':rp.get_cas(br[j]),'chemical':br[j].get('chemical',''),
                    'historical_scope':br[j].get('historical_scope',''),'HT_alert':int(alert[b[j]]),'score':float(v[j]),**rp.rank_stats(v,j)})
    for filename,data in [('expansion_comparison.csv',comparison),('expansion_predictions.csv',rows),('expansion_fold_audit.csv',folds),('expansion_candidate_ranking.csv',ranking)]:
        rp.write(out/filename,data)
    return comparison, rows


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--ht13',action='store_true',help='Include exploratory HT11-13; default HT01-10')
    p.add_argument('--background',choices=('fixed','expanded'),default='fixed',help='Fixed B101 is primary; B1004 has historical scope only')
    p.add_argument('--check-only',action='store_true',help='Run structure/source/feature checks only')
    p.add_argument('--algorithm-comparison',action='store_true',help='Evaluate all A323 with new positive-only algorithms')
    p.add_argument('--compound-out',action='store_true',help='Also run compound-out for algorithm comparison')
    p.add_argument('--out',type=Path)
    args=p.parse_args()
    if args.compound_out and not args.algorithm_comparison: p.error('--compound-out requires --algorithm-comparison')
    a=ROOT/'Dataset_A_expanded_v037.csv'
    b=ROOT/('Dataset_B_fixed_v037.csv' if args.background=='fixed' else 'Dataset_B_expanded_v037_provisional.csv')
    ae=ROOT/'A_evidence_expanded_v037.csv'; bp=ROOT/'B_provenance_expanded_v037.csv'
    pa=PILOT/'Dataset_A_pilot_v031.csv'
    ar,br=rp.audit(a,b,ae,bp,False); pilot=rp.read(pa)
    if (len(ar),len(br),len(pilot))!=(323,101 if args.background=='fixed' else 1004,33):
        raise ValueError('Unexpected v0.37 input counts')
    if any(r.get('final_label','').strip() for r in ar+br):
        raise ValueError('Unexpected confirmed toxicity label')
    index={rp.get_cas(r):i for i,r in enumerate(ar)}
    nested=np.array([index[rp.get_cas(r)] for r in pilot])
    if any(ar[i]['InChIKey']!=r['InChIKey'] or ar[i]['SMILES']!=r['SMILES'] for i,r in zip(nested,pilot)):
        raise ValueError('Original A33 is not exactly nested in expanded A')
    out=args.out or ROOT/'results'/datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')
    out.mkdir(parents=True,exist_ok=False)
    # Recompute keys and ensure no CAS/connectivity overlaps; do not silently repair mismatches.
    gf.run(a,b,out/'features')
    with np.load(out/'features'/'Morgan_HT_features.npz',allow_pickle=False) as z:
        x=z['Morgan'];h=z['HT'];feature_ids=z['feature_ids'].tolist()
    for r in rp.read(PILOT/'Descriptor_Validation.csv'):
        if gf.features(Chem.MolFromSmiles(r['SMILES']))[r['feature']]!=int(r['expected']):
            raise ValueError('HT10 structural unit test failed')
    for i,r in zip(nested,rp.read(PILOT/'Dataset_A_Features.csv')):
        if rp.get_cas(ar[i])!=rp.get_cas(r) or any(h[i,j]!=int(r[f]) for j,f in enumerate(feature_ids)):
            raise ValueError('Original pilot A features differ')
    if args.ht13:
        rules=rp.read(PILOT/'Marrow_Descriptor_candidates.csv')
        qs=[Chem.MolFromSmarts(r['smarts']) for r in rules]
        if any(q is None for q in qs): raise ValueError('Invalid candidate SMARTS')
        lookup=dict(zip([r['feature_id'] for r in rules],qs))
        for r in rp.read(PILOT/'Marrow_SMARTS_tests.csv'):
            if int(Chem.MolFromSmiles(r['SMILES']).HasSubstructMatch(lookup[r['feature_id']]))!=int(r['expected']):
                raise ValueError('HT13 structural unit test failed')
        h=np.column_stack((h,np.array([[int(Chem.MolFromSmiles(r['SMILES']).HasSubstructMatch(q)) for q in qs] for r in ar+br],dtype=np.uint8)))
        feature_ids+=list(lookup)
    n=len(ar);km=rp.tanimoto(x,x[:n]);hf=h.astype(float);ht=hf[:n]
    kh=np.exp(-(hf.sum(1)[:,None]+ht.sum(1)[None,:]-2*hf@ht.T))
    groups=rp.structure_groups(km[:n,:],0.5)
    if len(groups)<2: raise ValueError('Insufficient independent structural groups')
    coverage=[]
    for name,idx in [('A33',nested),('A323',np.arange(n)),('B',np.arange(n,n+len(br)))]:
        for j,f in enumerate(feature_ids):
            coverage.append({'dataset':name,'feature':f,'n':len(idx),'hits':int(h[idx,j].sum()),'fraction':float(h[idx,j].mean())})
        hit=np.any(h[idx]!=0,axis=1)
        coverage.append({'dataset':name,'feature':'any_alert','n':len(idx),'hits':int(hit.sum()),'fraction':float(hit.mean())})
    rp.write(out/'expansion_feature_coverage.csv',coverage)
    rp.write(out/'expansion_group_membership.csv',[{'CAS':rp.get_cas(ar[i]),'group':g,'group_size':len(group),'in_A33':int(i in nested)} for g,group in enumerate(groups,1) for i in group])
    manifest={'status':'structure_checks_passed_exploratory_not_final','dataset_version':'v0.37','A_small':33,'A_expanded':323,'B':len(br),
        'background':args.background,'features':feature_ids,'groups':len(groups),'largest_group':max(map(len,groups)),
        'models':list(MODELS),'methods':list(METHODS),'nu':0.1,'ht_weight':0.5,'group_threshold':0.5,
        'evaluation':'same 33 nested references, same B, common expanded-A grouping; no B fitting; not independent validation',
        'input_sha256':{str(f):rp.sha(f) for f in (a,b,ae,bp,pa)},'code_sha256':{str(f):rp.sha(f) for f in (Path(__file__),Path(rp.__file__),Path(gf.__file__),Path(mb.__file__),Path(cd.__file__))},
        'versions':{'python':platform.python_version(),'rdkit':rdBase.rdkitVersion,'numpy':np.__version__,'sklearn':sklearn.__version__},
        'limitations':['A323 is provisional official all-route hazard reference, not confirmed human inhalation or mechanism-specific positives','B is unlabeled; expanded B is a partial ordered historical index with incomplete per-CAS industrial-use provenance','No primary-study overlap audit; no independent test; resubstitution is optimistic','Group definitions differ from v0.33 pilot, so compare within this run only']}
    if args.algorithm_comparison:
        manifest['algorithm_version']='v0.38'
        manifest['evaluation']='all A323 references; same structural groups and B background; no B fitting'
        manifest['models']=list(MODELS)+list(ac.NEW)
        manifest['methods']=['resubstitution','leave_one_group_out'] if not args.compound_out else list(METHODS)
        manifest['code_sha256'][str(Path(ac.__file__))]=rp.sha(Path(ac.__file__))
        if not args.check_only:
            manifest['algorithm_comparison']=ac.run(x,km,kh,h,cd.descriptors(ar+br),ar,br,groups,out,score_all,MODELS,rp.rank_stats,rp.write,rp.get_cas,args.compound_out)
    elif not args.check_only:
        comparison, rows=compare(km,kh,h,cd.descriptors(ar+br),ar,br,nested,groups,out)
        manifest['prediction_rows']=len(rows)
        for r in comparison:
            if r['method']=='leave_one_group_out':
                print(f"{r['model']:24s} A33 R@10%={r['A33_recall_credit_top10']:.4f} A323 R@10%={r['A323_recall_credit_top10']:.4f}")
    manifest['check_only']=args.check_only
    (out/'expansion_manifest.json').write_text(json.dumps(manifest,indent=2,ensure_ascii=False),encoding='utf-8')
    print('Completed:',out.resolve())


if __name__=='__main__':
    main()
