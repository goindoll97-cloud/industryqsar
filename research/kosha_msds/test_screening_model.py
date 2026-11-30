import unittest
import numpy as np
from screening_model import (P,N,fp_for,assign_groups,split_pool,select_representatives,
                             reviewed_labels,thresholds,decision,metric,fit_model,scores)

class ScreeningTest(unittest.TestCase):
    def row(self,cas,s,lab=P,group=None,source="KOSHA"):
        return {"CAS":cas,"SMILES":s,"connectivity":s,"group":group or s,"source":source,
                "endpoint":"carcinogenicity","label_candidate":lab,"partition":"train_candidate",
                "evaluation_status":"candidate"}
    def test_fingerprint_leakage_and_conflict(self):
        a=self.row("a","CCO");b=self.row("b","OCC")
        e=self.row("e","CCO",N)
        rows,test=assign_groups([a,b],[e],{s:fp_for(s) for s in ("CCO","OCC")})
        self.assertEqual(a["component"],b["component"])
        self.assertTrue(all(r["v08_partition"]=="evaluation_component_hold" for r in rows))
        x=self.row("x","CCN");y=self.row("y","NCC",N)
        assign_groups([x,y],[],{s:fp_for(s) for s in ("CCN","NCC")})
        self.assertEqual(x["v08_partition"],"feature_label_conflict_hold")
    def test_invalid_group_as_identity_token(self):
        r=self.row("a","CCO",group="not a SMILES")
        assign_groups([r],[],{"CCO":fp_for("CCO")})
        self.assertEqual(r["scaffold"],"")
    def test_scaffold_and_component_split(self):
        rows=[self.row("a","Cc1ccccc1"),self.row("b","Oc1ccccc1"),self.row("c","CCO")]
        assign_groups(rows,[],{r["SMILES"]:fp_for(r["SMILES"]) for r in rows})
        fit,val=split_pool(rows,42)
        self.assertEqual(rows[0]["split_group"],rows[1]["split_group"])
        self.assertFalse({r["component"] for r in fit}&{r["component"] for r in val})
    def test_no_auto_negative(self):
        r=self.row("a","CCO",N,source="NITE")
        reviewed_labels([r],[],"reviewed")
        self.assertEqual(r["learning_label"],"hold")
        reviewed_labels([r],[],"candidate")
        self.assertEqual(r["learning_label"],N)
        reviewed_labels([r],[{"source":"NITE","CAS":"a","endpoint":"carcinogenicity",
            "review_status":"approved","candidate_label":N,"reviewed_label":"N","notes":"Evidence reviewed"}],"reviewed")
        self.assertEqual(r["learning_label"],N)
    def test_threshold_and_abstention(self):
        y=np.array([0]*10+[1]*10);s=np.array([.1]*10+[.9]*10);ad=np.ones(20)
        t=thresholds(y,s,ad,.4,.8,10,True)
        self.assertEqual(decision(.9,.8,t,.4)[0],"P")
        self.assertEqual(decision(.1,.8,t,.4)[0],"N_candidate")
        self.assertEqual(decision(.9,.2,t,.4)[0],"U")
        t=thresholds(y,s,ad,.4,.8,10,False)
        self.assertIsNone(t["n"])
        self.assertEqual(decision(.1,.8,t,.4)[0],"U")
        self.assertEqual(thresholds(np.ones(20),s,ad,.4,.8,10,True)["p"],None)
    def test_model_smoke(self):
        rows=[]
        for i in range(1,11):
            for suffix,lab in (("O",P),("N",N),("Cl","U")):
                s="C"*i+suffix;r=self.row(s,s,lab);r["learning_label"]=lab;r["component"]=s;rows.append(r)
        fps={r["SMILES"]:fp_for(r["SMILES"]) for r in rows}
        for method in ("tanimoto","rf","svm","oneclass","pu"):
            b=fit_model(method,rows,fps,42,1,2)
            s,ad=scores(b,["CCO","CCN"],fps)
            self.assertEqual(len(s),2)
            self.assertTrue(np.isfinite(s).all())
            self.assertTrue(((ad>=0)&(ad<=1)).all())
        self.assertEqual(metric(np.array([0,1]),np.array([.1,.9]),["U","P"])["coverage"],.5)

if __name__=="__main__":unittest.main()
