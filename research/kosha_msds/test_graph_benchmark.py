import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from importlib.util import find_spec
import numpy as np
from graph_benchmark import target, weights, cohort, torch_model, graph_cache, chemprop_model
from screening_model import P,N,fp_for

def fixture():
    rows=[]
    for i in range(1,11):
        for tail,label in (("O",P),("N",N)):
            s="C"*i+tail
            rows.append({"SMILES":s,"CAS":s,"component":s,"learning_label":label,"label_candidate":label})
    return rows

class GraphBenchmarkTest(unittest.TestCase):
    def test_balanced_weights(self):
        y=np.array([0]*10+[1]*20)
        w=weights(y)
        self.assertAlmostEqual(float(w[y==0].sum()),float(w[y==1].sum()))
        with self.assertRaises(ValueError):weights(np.array([0,1]))
    def test_mlp_smoke(self):
        rows=fixture();fps={r["SMILES"]:fp_for(r["SMILES"]) for r in rows}
        a=SimpleNamespace(device="cpu",hidden=16,batch_size=8,epochs=1)
        with tempfile.TemporaryDirectory() as d:
            path=Path(d)/"model.pt"
            v,e=torch_model("mlp",rows,rows[:2],rows[2:4],fps,{},a,42,path)
            self.assertEqual((len(v),len(e)),(2,2));self.assertTrue(path.exists())
            self.assertTrue(np.isfinite(e).all())
    @unittest.skipUnless(find_spec("torch_geometric"),"PyG not installed")
    def test_gnn_smoke(self):
        rows=fixture();graphs=graph_cache([r["SMILES"] for r in rows]+["[C]"])
        self.assertEqual(tuple(graphs["[C]"].edge_index.shape),(2,0))
        a=SimpleNamespace(device="cpu",hidden=16,batch_size=8,epochs=1)
        with tempfile.TemporaryDirectory() as d:
            for method in ("gcn","attentivefp"):
                v,e=torch_model(method,rows,rows[:2],rows[2:4],{},graphs,a,42,Path(d)/(method+".pt"))
                self.assertEqual(len(e),2);self.assertTrue(np.isfinite(e).all())
    @unittest.skipUnless(find_spec("chemprop") and find_spec("lightning"),"Chemprop v2/Lightning not installed")
    def test_chemprop_smoke(self):
        rows=fixture();a=SimpleNamespace(device="cpu",hidden=16,batch_size=8,epochs=3)
        with tempfile.TemporaryDirectory() as d:
            path=Path(d)/"chemprop.ckpt"
            v,e=chemprop_model(rows,rows[:2],rows[2:4],a,42,path)
            self.assertEqual((len(v),len(e)),(2,2));self.assertTrue(path.exists())
            self.assertTrue(np.isfinite(e).all())

if __name__=="__main__":unittest.main()
