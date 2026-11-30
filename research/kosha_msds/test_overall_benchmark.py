import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from importlib.util import find_spec
import numpy as np
import torch
from overall_benchmark import task_matrix,masked_loss,ranking,train_nn,predict_nn
from graph_benchmark import graph_cache
from qsar_dataset import EPS
from screening_model import P,N,fp_for

def fixture():
    tasks={}
    for j,ep in enumerate(EPS):
        rs=[]
        for i in range(1,11):
            for tail,label in (("O",P),("N",N)):
                s="C"*(i+j)+tail
                rs.append({"SMILES":s,"CAS":s,"component":s,"learning_label":label})
        tasks[ep]=rs
    return tasks

class OverallBenchmarkTest(unittest.TestCase):
    def test_mask_and_task_balance(self):
        tasks=fixture();s,y,m,w=task_matrix(tasks,EPS)
        self.assertTrue((m.sum(axis=0)==20).all())
        self.assertTrue((m==0).any())
        self.assertTrue(np.allclose((w*m).sum(axis=0),len(s)))
        z=torch.zeros(y.shape,requires_grad=True)
        yt,mt,wt=map(torch.from_numpy,(y,m,w))
        masked_loss(z,yt,mt,wt).backward()
        self.assertTrue((z.grad[mt==0]==0).all())
    def test_overall_ranking(self):
        metrics=[]
        for method,value in (("a",.7),("b",.8),("incomplete",.99)):
            for seed in (42,43):
                for ep in EPS:
                    if method=="incomplete" and ep==EPS[-1]:continue
                    metrics.append({"source":"B_NITE","algorithm":method,"seed":seed,"endpoint":ep,
                      "ROC_AUC":value,"AP":.5,"precision_top_10pct":.5,"P_recall_all":.5,"coverage":.5})
        ranked,excluded=ranking(metrics,[42,43])
        self.assertEqual(ranked[0]["algorithm"],"b")
        self.assertEqual(len(excluded),1)
    def test_mlp_single_and_multitask_smoke(self):
        self.smoke(("mlp",))
    @unittest.skipUnless(find_spec("torch_geometric"),"PyG not installed")
    def test_graph_single_and_multitask_smoke(self):
        self.smoke(("gcn","gine","attentivefp"))
    def smoke(self,methods):
        torch.set_num_threads(1)
        tr=fixture();smiles={r["SMILES"] for rs in tr.values() for r in rs}
        fps={s:fp_for(s) for s in smiles}
        graphs=graph_cache(sorted(smiles)) if methods!=("mlp",) else {}
        a=SimpleNamespace(hidden=16,device="cpu",epochs=1,batch_size=8)
        with tempfile.TemporaryDirectory() as d:
            for method in methods:
                for tasks in ([EPS[0]],list(EPS)):
                    path=Path(d)/"model.pt"
                    model=train_nn(method,tr,tasks,fps,graphs,a,42,path)
                    z=predict_nn(model,method,tasks,tr[EPS[0]][:3],fps,graphs,a)
                    self.assertEqual(z.shape,(3,len(tasks)))
                    self.assertTrue(np.isfinite(z).all())
                    self.assertTrue(path.exists())
                    checkpoint=torch.load(path,map_location="cpu",weights_only=True)
                    self.assertEqual(checkpoint["tasks"],list(tasks))

if __name__=="__main__":unittest.main()
