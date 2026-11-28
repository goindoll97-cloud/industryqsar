"""Unified positive-reference algorithm comparison, all A references evaluated."""
import warnings
import math
import numpy as np
from sklearn.decomposition import PCA
from sklearn.mixture import GaussianMixture
from sklearn.neural_network import MLPRegressor
from sklearn.svm import OneClassSVM
from sklearn.exceptions import ConvergenceWarning

NEW = ('knn5_morgan', 'pca_ocsvm', 'pca_gmm', 'pca_autoencoder')
METRICS = ('recall_credit_top5','recall_credit_top10','ef_top5','ef_top10','rank_fraction','tie_n')
SEED = 42


def extra_scores(fps, km, train, query):
    # Same positive-only training fold for every new method. B never fits anything.
    k = min(5, len(train))
    if k < 5:
        raise ValueError('Need at least five training references')
    sim = km[np.ix_(query, train)]
    knn = np.partition(sim, -k, axis=1)[:, -k:].mean(1)
    train_x = fps[train].astype(float)
    ncomp = min(16, len(train)-1, train_x.shape[1])
    pca = PCA(n_components=ncomp, svd_solver='randomized', random_state=SEED)
    pca.fit(train_x)
    scale = np.sqrt(pca.explained_variance_)
    active = scale > 1e-8
    if not active.any():
        raise ValueError('No varying PCA dimensions')
    def project(idx):
        return pca.transform(fps[idx].astype(float))[:, active] / scale[active]
    t, q = project(train), project(query)
    svm = OneClassSVM(kernel='rbf', gamma='scale', nu=.1, tol=1e-5).fit(t)
    if svm.fit_status_ != 0:
        raise ValueError('PCA OCSVM did not converge')
    gmm = GaussianMixture(n_components=3, covariance_type='diag', reg_covar=.01,
                          n_init=3, max_iter=200, random_state=SEED).fit(t)
    ae = MLPRegressor(hidden_layer_sizes=(32,8,32), activation='relu', solver='adam',
                      alpha=.001, batch_size=min(64,len(t)), max_iter=200,
                      learning_rate_init=.001, tol=0., n_iter_no_change=201,
                      random_state=SEED, early_stopping=False)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always', ConvergenceWarning)
        ae.fit(t,t)
    recon = ae.predict(q)
    values = dict(zip(NEW,(knn, svm.decision_function(q).ravel(), gmm.score_samples(q),
                            -np.mean((q-recon)**2,axis=1))))
    if not all(np.isfinite(v).all() for v in values.values()):
        raise ValueError('Nonfinite new model score')
    audit = {'pca_dims':int(active.sum()),'pca_explained_variance':float(pca.explained_variance_ratio_[active].sum()),
             'gmm_converged':int(gmm.converged_),'gmm_iterations':int(gmm.n_iter_),
             'ae_iterations':int(ae.n_iter_),'ae_training_loss':float(ae.loss_),
             'ae_iteration_warning':int(any(issubclass(w.category,ConvergenceWarning) for w in caught))}
    return values, audit


def run(fps, km, kh, h, x, ar, br, groups, out, old_scores, old_models, rank_stats, write, get_cas, compound_out=False):
    n=len(ar); a=np.arange(n); b=np.arange(n,n+len(br)); alert=np.any(h!=0,axis=1).astype(int)
    models=tuple(old_models)+NEW
    methods=['resubstitution','leave_one_group_out']
    if compound_out: methods.insert(1,'leave_one_compound_out')
    membership={int(i):g for g,hold in enumerate(groups,1) for i in hold}
    if len(membership)!=n or sum(map(len,groups))!=n: raise ValueError('Invalid group partition')
    rows=[]; audits=[]
    def score(train, query):
        result=old_scores(km,kh,x,alert,train,query)
        extra, audit=extra_scores(fps,km,train,query)
        result.update(extra)
        if tuple(result)!=models: raise ValueError('Unexpected models')
        return result,audit
    for method in methods:
        folds=[a] if method=='resubstitution' else ([np.array([i]) for i in a] if method=='leave_one_compound_out' else groups)
        for fold,held in enumerate(folds,1):
            train=a if method=='resubstitution' else np.setdiff1d(a,held)
            if method!='resubstitution' and np.intersect1d(train,held).size: raise ValueError('Holdout leakage')
            maxsim=float(km[np.ix_(held,train)].max())
            if method=='leave_one_group_out' and maxsim>=.5: raise ValueError('Structural group leakage')
            query=np.concatenate((held,b)); pred,audit=score(train,query)
            audits.append({'method':method,'fold':fold,'train_n':len(train),'held_n':len(held),'max_held_train_tanimoto':maxsim,**audit})
            for model,v in pred.items():
                for j,i in enumerate(held):
                    matched=np.concatenate(([v[j]],v[len(held):]))
                    rows.append({'method':method,'model':model,'fold':fold,'group':membership[int(i)],
                                 'CAS':get_cas(ar[i]),'chemical':ar[i].get('chemical',''),'train_n':len(train),
                                 'HT_alert':int(alert[i]),'in_original_A33':int(ar[i].get('cohort')=='nested_v031_pilot'),
                                 'score':float(v[j]),**rank_stats(matched,0)})
        print('Completed',method,flush=True)
    def aggregate(s):
        by_group={g:[r['recall_credit_top10'] for r in s if r['group']==g] for g in {r['group'] for r in s}}
        return {'reference_n':len(s),'group_n':len(by_group),**{k:float(np.mean([r[k] for r in s])) for k in METRICS},
                'group_macro_recall_top10':float(np.mean([np.mean(v) for v in by_group.values()]))}
    summary=[]; strata=[]
    for method in methods:
        for model in models:
            sub=[r for r in rows if r['method']==method and r['model']==model]
            if len(sub)!=n or len({r['CAS'] for r in sub})!=n: raise ValueError('Reference accounting mismatch')
            summary.append({'method':method,'model':model,'background_n':len(b),'random_top10':math.ceil(.1*(len(b)+1))/(len(b)+1),**aggregate(sub)})
            for label,ss in [('HT_detected',[r for r in sub if r['HT_alert']]),('HT_not_detected',[r for r in sub if not r['HT_alert']]),('original_A33',[r for r in sub if r['in_original_A33']]),('added_A',[r for r in sub if not r['in_original_A33']])]:
                if ss: strata.append({'method':method,'model':model,'stratum':label,**aggregate(ss)})
    pred,full_audit=score(a,b)
    ranking=[]
    for model,v in pred.items():
        for j in np.argsort(-np.round(v,10),kind='stable'):
            ranking.append({'model':model,'CAS':get_cas(br[j]),'chemical':br[j].get('chemical',''),
                            'historical_scope':br[j].get('historical_scope',''),'HT_alert':int(alert[b[j]]),
                            'score':float(v[j]),**rank_stats(v,j)})
    for filename,data in [('algorithm_summary.csv',summary),('algorithm_predictions.csv',rows),('algorithm_by_stratum.csv',strata),
                          ('algorithm_fold_audit.csv',audits),('algorithm_candidate_ranking.csv',ranking)]: write(out/filename,data)
    for r in summary:
        if r['method']=='leave_one_group_out': print(f"{r['model']:24s} R@10%={r['recall_credit_top10']:.4f} EF={r['ef_top10']:.3f} GroupMacro={r['group_macro_recall_top10']:.4f}")
    return {'version':'v0.38','models':list(models),'methods':methods,'reference_n':n,'background_n':len(b),'rows':len(rows),
            'full_fit_audit':full_audit,'gmm_nonconverged_folds':sum(not r['gmm_converged'] for r in audits),
            'ae_iteration_warning_folds':sum(r['ae_iteration_warning'] for r in audits),
            'new_model_input':'Morgan only; kNN raw Tanimoto; PCA whitened scores (training A only) for PCA-OCSVM, GMM, AE',
            'parameters':{'knn_k':5,'pca_max_dims':16,'seed':SEED,'gmm_components':3,'gmm_covariance':'diag','gmm_reg_covar':.01,'ae_hidden':[32,8,32],'ae_iterations':200,'nu':.1},
            'limitations':['Fixed exploratory settings, no tuning or independent test','PCA drops information; AE reconstructs PCA scores, not molecular structures','AE uses fixed iteration budget; warning is not evidence of convergence','GMM nonconverged folds recorded; inspect before interpretation','B unlabeled; no toxicity probability or specificity','Reference grouping is structural, not independent primary-study grouping','All-route official hazard, not human inhalation or disease prediction']}
