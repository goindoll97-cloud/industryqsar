import unittest
from qsar_dataset import choose_eval, partition, evidence_flags, index_unique

class DatasetTest(unittest.TestCase):
    def test_eval_selection(self):
        k={("a","stot_re"):{"status":"endpoint_not_listed"},
           ("b","stot_re"):{"status":"not_collected"}}
        j={(c,"stot_re"):{"rationale_match":"matched","label_candidate":"P_candidate","category_set":"1"} for c in ("a","b")}
        s={c:{"CAS":c,"connectivity":"C","group":"C"} for c in ("a","b")}
        self.assertEqual([r["CAS"] for r in choose_eval(k,j,s,s)],["a"])
    def test_group_and_cas_isolation(self):
        def r(c,g,ep="stot_re",lab="P_candidate"):
            return {"CAS":c,"group":g,"endpoint":ep,"label_candidate":lab}
        rows=[r("a","A"),r("b","A","carcinogenicity"),r("b","B"),r("c","B"),
              r("d","D"),r("e","E"),r("f","E",lab="N_candidate")]
        rows=partition(rows,[r("a","A")])
        self.assertTrue(all(x["partition"]=="evaluation_isolated" for x in rows[:4]))
        self.assertEqual(rows[4]["partition"],"train_candidate")
        self.assertTrue(all(x["partition"]=="cross_source_label_conflict_hold" for x in rows[5:]))
    def test_mentions_not_labels(self):
        v=evidence_flags("OECD TG 471. Tested negative. Insufficient data; read-across.")
        self.assertTrue(v["test_guideline"] and v["negative_result"] and v["insufficient"] and v["read_across"])
    def test_duplicate_keys(self):
        with self.assertRaises(ValueError):index_unique([{"CAS":"a"},{"CAS":"a"}],("CAS",))

if __name__=="__main__":unittest.main()
