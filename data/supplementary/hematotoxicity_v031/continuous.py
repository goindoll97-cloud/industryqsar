"""Exploratory literature-informed continuous descriptors; positive references only."""
import numpy as np
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors

GENERIC = ('MolWt', 'TPSA', 'HBD', 'HBA', 'RotB', 'FractionCSP3')
INFORMED = ('MolLogP', 'MinPartialCharge', 'MaxPartialCharge')
MODELS = ('max_tanimoto', 'ht_alert_only', 'tanimoto_bonus_010', 'generic_nn', 'informed_nn', 'morgan_informed_nn', 'morgan_informed_bonus')
METHODS = ('resubstitution', 'leave_one_compound_out', 'leave_one_group_out')
METRICS = ('recall_credit_top5', 'recall_credit_top10', 'ef_top5', 'ef_top10', 'rank_fraction', 'tie_n')
BONUS = 0.10


def descriptors(records):
    rows = []
    for r in records:
        m = Chem.MolFromSmiles(r.get('SMILES') or r.get('canonical_SMILES') or r.get('smiles'))
        if m is None:
            raise ValueError('Invalid molecule')
        rows.append([Descriptors.MolWt(m), rdMolDescriptors.CalcTPSA(m), rdMolDescriptors.CalcNumHBD(m),
                     rdMolDescriptors.CalcNumHBA(m), rdMolDescriptors.CalcNumRotatableBonds(m),
                     rdMolDescriptors.CalcFractionCSP3(m), Descriptors.MolLogP(m),
                     Descriptors.MinPartialCharge(m), Descriptors.MaxPartialCharge(m)])
    x = np.asarray(rows, dtype=float)
    if not np.isfinite(x).all():
        raise ValueError('Nonfinite descriptors; review structures; no silent imputation')
    return x


def kernel(x, train, query):
    # Fit preprocessing only on A training fold; constant columns excluded.
    mu, sd = x[train].mean(0), x[train].std(0)
    active = sd > 1e-12
    if not active.any():
        raise ValueError('No varying descriptor in training fold')
    z = (x[:, active] - mu[active]) / sd[active]
    q, t = z[query], z[train]
    d2 = np.maximum((q*q).sum(1)[:, None] + (t*t).sum(1)[None, :] - 2*q@t.T, 0)
    return np.exp(-d2/(2*active.sum())), active


def score(km, x, alert, train, query):
    m = km[np.ix_(query, train)]
    g, ga = kernel(x[:, :len(GENERIC)], train, query)
    p, pa = kernel(x[:, len(GENERIC):], train, query)
    base, joint = m.max(1), ((m+p)*0.5).max(1)
    h = alert[query]
    return dict(zip(MODELS, (base, h, base+BONUS*h, g.max(1), p.max(1), joint, joint+BONUS*h))), ga, pa


def run(km, h, ar, br, groups, out, rank_stats, write, get_cas):
    n = len(ar); a = np.arange(n); b = np.arange(n, n+len(br))
    x = descriptors(ar+br); alert = np.any(h != 0, axis=1).astype(int)
    write(out/'continuous_features.csv', [{'dataset': 'A' if i<n else 'B', 'CAS': get_cas(r), 'chemical': r.get('chemical',''),
          **dict(zip(GENERIC+INFORMED, map(float, x[i]))), 'HT_alert': int(alert[i])} for i,r in enumerate(ar+br)])
    rows, audits = [], []
    for method in METHODS:
        folds = [a] if method == 'resubstitution' else ([np.array([i]) for i in a] if method == 'leave_one_compound_out' else groups)
        for fold, held in enumerate(folds, 1):
            train = a if method == 'resubstitution' else np.setdiff1d(a, held)
            if method != 'resubstitution' and np.intersect1d(train,held).size:
                raise ValueError('Holdout leakage')
            query = np.concatenate((held,b))
            pred, ga, pa = score(km,x,alert,train,query)
            audits.append({'method':method,'fold':fold,'train_n':len(train),'generic_active':';'.join(np.array(GENERIC)[ga]),'informed_active':';'.join(np.array(INFORMED)[pa])})
            for model,v in pred.items():
                for j,i in enumerate(held):
                    matched = np.concatenate(([v[j]],v[len(held):]))
                    rows.append({'method':method,'model':model,'fold':fold,'CAS':get_cas(ar[i]),'chemical':ar[i].get('chemical',''),
                                 'train_n':len(train),'reference_in_train':int(i in train),'HT_alert':int(alert[i]),'score':float(v[j]),**rank_stats(matched,0)})
    def aggregate(sub):
        return {'reference_n':len(sub),**{k:float(np.mean([r[k] for r in sub])) for k in METRICS}}
    summary, strata = [], []
    for method in METHODS:
        for model in MODELS:
            sub = [r for r in rows if r['method']==method and r['model']==model]
            if len(sub)!=n or len({r['CAS'] for r in sub})!=n:
                raise ValueError('Reference accounting mismatch')
            summary.append({'method':method,'model':model,**aggregate(sub)})
            for label,flag in [('all_zero',0),('has_alert',1)]:
                block = [r for r in sub if r['HT_alert']==flag]
                if block:
                    strata.append({'method':method,'model':model,'HT_stratum':label,**aggregate(block)})
    pred, _, _ = score(km,x,alert,a,b)
    ranks = []
    for model,v in pred.items():
        for j in np.argsort(-np.round(v,10),kind='stable'):
            ranks.append({'model':model,'CAS':get_cas(br[j]),'chemical':br[j].get('chemical',''),'HT_alert':int(alert[b[j]]),
                          'score':float(v[j]),**rank_stats(v,j)})
    for filename,data in [('continuous_summary.csv',summary),('continuous_predictions.csv',rows),('continuous_by_ht.csv',strata),
                          ('continuous_candidate_ranking.csv',ranks),('continuous_fold_audit.csv',audits)]:
        write(out/filename,data)
    for r in summary:
        if r['method']!='resubstitution':
            print(f"{r['method']:24s} {r['model']:24s} R@10%={r['recall_credit_top10']:.4f} EF={r['ef_top10']:.3f}")
    return {'version':'v0.35','generic':list(GENERIC),'informed':list(INFORMED),'models':list(MODELS),'bonus':BONUS,
            'scaling':'training A mean/std only; drop constant columns; no B fitting','kernel':'exp(-mean squared standardized distance / 2)',
            'joint':'max over same reference of 0.5 Morgan Tanimoto + 0.5 informed RBF','pool':'one reference + all B',
            'limitations':['Nearest-reference heuristic, not learned toxicity probability','RDKit partial charges are proxies, not quantum descriptors',
                           'Literature evidence endpoint- and class-specific; no independent source overlap audit','Resubstitution self-match is trivial',
                           'Fixed exploratory parameters, no tuning; no confirmed negatives']}
