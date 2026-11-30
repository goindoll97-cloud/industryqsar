import unittest
import numpy as np
import torch
from types import SimpleNamespace
from optimization_benchmark import strict_sets,plan_folds,subcohort,fit_classical,predict_classical,baseline_params,transform,train_gcn
from qsar_dataset import EPS
from overall_benchmark import SOURCES,predict_nn
from screening_model import P,N,fp_for
from graph_benchmark import graph_cache
from importlib.util import find_spec

def fixture():
    x={};tokens={};sets={}
    for source in SOURCES:
        for ep in EPS:
            parts=[]
            for j,n in enumerate((36,4,4)):
                rows=[]
                for i in range(n):
                    s=f"{j}_{i}"
                    rows.append({"SMILES":s,"component":s,"CAS":s,"scaffold":f"ring_{i//2}" if j==0 else "",
                         "learning_label":P if i%2 else N,"label_candidate":P if i%2 else N})
                    x[s]=np.array([j,i],dtype=np.float32);tokens[s]={"token_sha256":s}
                parts.append(rows)
            sets[source,ep]=tuple(parts)
    return sets,x,tokens

class OptimizationTests(unittest.TestCase):
    def test_priority_and_common_folds(self):
        sets,x,tokens=fixture()
        tokens["0_0"]["token_sha256"]=tokens["1_0"]["token_sha256"]=tokens["2_0"]["token_sha256"]
        strict,audit=strict_sets(sets,x,tokens)
        self.assertEqual(sum(not r["kept"] for r in audit),16)
        self.assertTrue(all(len(v[2])==4 for v in strict.values()))
        mapping,info=plan_folds(strict)
        self.assertEqual(info["folds"],3)
        for source in SOURCES:
            for f in range(3):
                tr,held=subcohort(strict,source,f,mapping)
                for ep in EPS:
                    self.assertFalse({r["scaffold"] for r in tr[ep]}&{r["scaffold"] for r in held[ep]})
                    self.assertTrue(all(sum(r["learning_label"]==lab for r in held[ep])>=2 for lab in (P,N)))
    def test_feature_heads(self):
        rows=[{"SMILES":"C"*i+tail,"learning_label":lab} for i in range(1,11) for tail,lab in (("O",P),("N",N))]
        fp={r["SMILES"]:fp_for(r["SMILES"]) for r in rows}
        x={r["SMILES"]:np.array([i,i%3,2*i+1],dtype=np.float32) for i,r in enumerate(rows)}
        for method in ("morgan_rf","morgan_svm","chemberta_rf","chemberta_svm","hybrid_rf","hybrid_svm"):
            p=baseline_params(method)
            if method.endswith("_rf"):p["n_estimators"]=5
            model=fit_classical(method,rows,fp,x,p,42,1)
            z=predict_classical(model,rows[:3],fp,x)
            self.assertEqual(z.shape,(3,))
            self.assertTrue(np.isfinite(z).all())
        z,prep=transform(rows,fp,x,"hybrid","svm")
        mean=prep["scaler"].mean_.copy()
        q,_=transform(rows[:2],fp,x,"hybrid","svm",prep)
        np.testing.assert_allclose(z[:2],q)
        np.testing.assert_array_equal(mean,prep["scaler"].mean_)
    @unittest.skipUnless(find_spec("torch_geometric"),"PyG not installed")
    def test_multitask_gcn(self):
        torch.set_num_threads(1)
        rows=[{"SMILES":"C"*i+tail,"learning_label":lab} for i in range(1,11) for tail,lab in (("O",P),("N",N))]
        fp={r["SMILES"]:fp_for(r["SMILES"]) for r in rows}
        graphs=graph_cache(fp)
        a=SimpleNamespace(device="cpu",batch_size=8)
        p=baseline_params("mt_gcn");p.update(hidden=16,layers=2,epochs=1)
        model,loss=train_gcn({ep:rows for ep in EPS},fp,graphs,p,a,42)
        self.assertEqual(len(loss),1)
        z=predict_nn(model,"gcn",list(EPS),rows[:2],fp,graphs,a)
        self.assertEqual(z.shape,(2,4))
        self.assertTrue(np.isfinite(z).all())

if __name__=="__main__":unittest.main()
