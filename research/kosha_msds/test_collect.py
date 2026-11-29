import unittest
import tempfile
import os
from unittest.mock import patch
from pathlib import Path
from collect import parse_xml, detail_fields, valid_cas, build, write_csv, detail_endpoint, validate_detail, credential
OK=b"<response><header><resultCode>00</resultCode></header><body><items><item><chemId>001008</chemId><casNo>71-43-2</casNo></item></items><totalCount>1</totalCount></body></response>"
class TestCollector(unittest.TestCase):
    def test_preferred_service_key(self):
        with patch("collect.load_dotenv"), patch.dict(os.environ, {
            "KOSHA_MSDS_SERVICE_KEY": "test-primary",
            "KOSHA_MSDS_API_KEY": "test-legacy"}, clear=True):
            self.assertEqual(credential(None), "test-primary")
            self.assertEqual(credential("KOSHA_MSDS_API_KEY"), "test-legacy")
    def test_ok(self):
        rows,n=parse_xml(OK)
        self.assertEqual(n,1)
        self.assertEqual(rows[0]["chemId"],"001008")
    def test_error(self):
        with self.assertRaises(ValueError):
            parse_xml(b"<response><header><resultCode>30</resultCode></header></response>")
    def test_no_status(self):
        with self.assertRaises(ValueError):
            parse_xml(b"<html/>")
    def test_cas(self):
        self.assertTrue(valid_cas("71-43-2"))
        self.assertFalse(valid_cas("71-43-3"))
    def test_detail(self):
        self.assertEqual(detail_fields({"itemName":"반복 노출","itemValue":"자료없음"}),("반복 노출","자료없음","",""))
    def test_endpoints(self):
        self.assertEqual(detail_endpoint(1),"getChemDetail011")
        self.assertEqual(detail_endpoint(11),"getChemDetail111")
        self.assertEqual(detail_endpoint(15),"getChemDetail151")
    def test_actual_xml_fields(self):
        row={"msdsItemNameKor":"제품명","itemDetail":"벤젠","msdsItemCode":"A02","upMsdsItemCode":"A"}
        self.assertEqual(detail_fields(row),("제품명","벤젠","A02","A"))
        validate_detail([row],1)
        with self.assertRaises(ValueError):
            validate_detail([row],11)
    def test_stot_fields(self):
        # Synthetic K-section fixture, not a real chemical's toxicology record.
        row={"msdsItemNameKor":"특정 표적장기 독성(반복 노출)","itemDetail":"자료없음","msdsItemCode":"K01","upMsdsItemCode":"K"}
        validate_detail([row],11)
        self.assertEqual(detail_fields(row)[1],"자료없음")
    def test_review_not_overwritten(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)
            write_csv(p/"inventory.csv",["chem_id","CAS","name"],[{"chem_id":"1","CAS":"71-43-2","name":"sample"}])
            (p/"evidence_review.csv").write_text("manual",encoding="utf-8")
            build(p)
            self.assertEqual((p/"evidence_review.csv").read_text(encoding="utf-8"),"manual")
if __name__=="__main__": unittest.main()
