import unittest
from ghs_gap import classify,choose_inventory

class TestGhsGap(unittest.TestCase):
    def test_actual_style(self):
        x=classify("발암성 : 구분1B|생식세포 변이원성 : 구분2|생식독성 : 구분1B|특정표적장기 독성(반복 노출) : 구분2",
                   "H350 : 암|H341 : 유전|H360Df : 생식|H373 : 장기")
        self.assertTrue(all(v["label"]=="P" for v in x.values()))
        self.assertEqual(x["reproductive"]["hazard_codes"],"H360DF")
    def test_unknown_not_negative(self):
        for b in ("자료없음","인화성 액체 : 구분2","발암성 : 분류되지 않음"):
            self.assertEqual(classify(b,"")["carcinogenicity"]["label"],"U")
    def test_disagreement(self):
        self.assertEqual(classify("발암성 : 구분2","H350 : 암")["carcinogenicity"]["status"],"category_code_conflict")
        self.assertEqual(classify("발암성 : 구분2","")["carcinogenicity"]["status"],"category_only_review")
        self.assertEqual(classify("","H350 : 암")["carcinogenicity"]["status"],"hazard_code_only_review")
    def test_no_cross_endpoint(self):
        x=classify("특정표적장기 독성(1회 노출) : 구분1|생식독성 : 수유독성","H370 : 장기|H362 : 수유")
        self.assertEqual(x["stot_re"]["label"],"U")
        self.assertEqual(x["reproductive"]["label"],"U")
    def test_code_only_at_start(self):
        self.assertEqual(classify("발암성 : 구분2","H225 : text H351")["carcinogenicity"]["label"],"U")
    def test_missing_and_identity(self):
        self.assertEqual(classify("","",False)["carcinogenicity"]["status"],"not_collected")
        self.assertEqual(classify("발암성 : 구분2","H351 : 암",True,True)["carcinogenicity"]["status"],"identity_hold")
    def test_inventory(self):
        def r(c,i):return {"CAS":c,"chem_id":i}
        rows,audit=choose_inventory([r("71-43-2","001"),r("67-56-1","003"),r("71-43-3","004")],[r("71-43-2","002")])
        self.assertEqual(len(rows),2)
        self.assertEqual(next(x for x in rows if x["CAS"]=="71-43-2")["chem_id"],"002")
        self.assertEqual(next(x for x in rows if x["CAS"]=="71-43-2")["competing_ids"],2)
    def test_conflicting_id(self):
        rows,_=choose_inventory([{"CAS":"71-43-2","chem_id":"001"},{"CAS":"67-56-1","chem_id":"001"}],[])
        self.assertEqual(rows,[])
if __name__=="__main__":unittest.main()
