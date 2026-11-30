import unittest
from types import SimpleNamespace
import numpy as np
import torch
from foundation_benchmark import masked_mean,train_head,predict,collision_audit,cohort_keys
from qsar_dataset import EPS
from screening_model import P,N

class FoundationBenchmarkTest(unittest.TestCase):
    def test_masked_pooling(self):
        h=torch.tensor([[[100.,100.],[2.,4.],[4.,6.],[900.,900.]]])
        a=torch.tensor([[1,1,1,0]]);s=torch.tensor([[1,0,0,0]])
        self.assertTrue(torch.allclose(masked_mean(h,a,s),torch.tensor([[3.,5.]])))
        with self.assertRaises(ValueError):masked_mean(h,a,torch.ones_like(a))
    def test_head_smoke(self):
        torch.set_num_threads(1)
        rng=np.random.default_rng(42);x={};tasks={}
        for j,ep in enumerate(EPS):
            rows=[]
            for i in range(20):
                s=str(i+j*5);x.setdefault(s,rng.normal(size=8).astype(np.float32))
                rows.append({"SMILES":s,"learning_label":P if i%2 else N})
            tasks[ep]=rows
        a=SimpleNamespace(device="cpu",hidden=16,batch_size=8,epochs=1,threads=1)
        for head in ("rf","svm","mlp","mt_mlp"):
            eps=list(EPS) if head=="mt_mlp" else [EPS[0]]
            model,scaler,loss=train_head(head,eps,tasks,x,a,42)
            pred=predict(head,model,scaler,tasks[EPS[0]][:3],x,a)
            self.assertEqual(pred.shape,(3,len(eps)))
            self.assertTrue(np.isfinite(pred).all())
    def test_representation_collision(self):
        sets={("B_NITE",EPS[0]):([{"SMILES":"A"}],[{"SMILES":"B"}],[{"SMILES":"C"}])}
        x={"A":np.array([1.,2.]),"B":np.array([1.,2.]),"C":np.array([2.,3.])}
        audit={s:{"token_sha256":"same" if s!="C" else "other","unknown_tokens":0} for s in x}
        rows=collision_audit("test",sets,x,audit)
        self.assertEqual(len(rows),4)
        self.assertEqual({r["SMILES"] for r in rows},{"A","B"})

if __name__=="__main__":unittest.main()
