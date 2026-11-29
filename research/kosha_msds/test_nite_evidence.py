import unittest
from nite_evidence import stot_parts, enrich, source_key, match_evidence

class EvidenceTest(unittest.TestCase):
    def row(self,raw="Category 1 (blood system), Category 2 (kidney)"):
        return {"CAS":"71-43-2","substance_id":"H29-B-039","fiscal_year":"2017",
                "endpoint":"stot_re","classification_raw":raw,"category":"","label_candidate":"U",
                "status":"complex_or_unparsed_review","row":"5"}
    def test_organ_segments(self):
        self.assertEqual(stot_parts("Category 1 (blood system)_x000D_ Category 2 (genetic organs (men))"),
                         [("1","blood system"),("2","genetic organs (men)")])
        self.assertEqual(stot_parts("Category 1 (blood system) extra"),[])
        self.assertEqual(stot_parts("Category 1 (blood system"),[])
        self.assertEqual(stot_parts("*"),[])
    def test_exact_source_multi(self):
        r=self.row()
        idx={source_key(r):[{"classification":r["classification_raw"],"rationale":"Human workers and rats were studied.","row":10}]}
        enriched,organs=enrich(r,idx,"fixture")
        self.assertEqual(enriched["label_candidate"],"P_candidate")
        self.assertEqual(enriched["category_set"],"1|2")
        self.assertEqual(enriched["human_mention"],1)
        self.assertEqual(enriched["animal_mention"],1)
        self.assertEqual({(o["category"],o["organ_group"]) for o in organs},{("1","blood_hematopoietic"),("2","kidney")})
    def test_no_fuzzy_or_mismatch(self):
        r=self.row()
        evidence={"classification":"Category 1 (liver), Category 2 (kidney)","rationale":"rats","row":12}
        self.assertEqual(match_evidence(r,{}),("missing_exact_key",[]))
        x,organs=enrich(r,{source_key(r):[evidence]},"fixture")
        self.assertEqual(x["rationale_match"],"classification_mismatch_or_key_collision")
        self.assertEqual(x["label_candidate"],"U")
        self.assertEqual(organs,[])
    def test_asterisk(self):
        r=self.row("*")
        x,_=enrich(r,{},"fixture")
        self.assertEqual(x["status"],"asterisk_unresolved_hold")
if __name__=="__main__":unittest.main()
