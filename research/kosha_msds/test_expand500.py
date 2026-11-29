import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import Mock, patch
from expand500 import select_records, verify_selection, keyword_rows, copy_verified_pilot, collect_details, sha, FIELDS, CORE
from collect import write_csv, ApiResultError, parse_xml

def record(cas,cid,group):
    return {"CAS":cas,"chem_id":cid,"name":"fixture","selection_group":group,
            "list_update":"","query":group,"list_json":"{}"}

class TestExpansion(unittest.TestCase):
    def test_pilot_priority_and_unique_cas(self):
        rows=[record("71-43-2","001","pilot"),record("71-43-2","002","벤젠"),
              record("67-56-1","003","알코올"),record("67-64-1","004","케톤"),
              record("71-43-3","005","벤젠")]
        selected,conflicts=select_records(rows,3)
        self.assertEqual(selected[0]["chem_id"],"001")
        self.assertEqual(selected[0]["competing_ids"],2)
        self.assertEqual(len({r["CAS"] for r in selected}),3)
        self.assertFalse(conflicts)
        self.assertEqual(selected,select_records(list(reversed(rows)),3)[0])

    def test_conflicting_id_excluded(self):
        rows=[record("71-43-2","001","pilot"),record("67-56-1","001","알코올")]
        self.assertEqual(select_records(rows,2),([],{"001"}))

    def test_frozen_inventory(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)
            write_csv(p/"inventory.csv",FIELDS,[record("71-43-2","001","pilot")])
            (p/"selection.json").write_text(json.dumps({"inventory_sha256":sha(p/"inventory.csv"),"selected":1}),encoding="utf-8")
            self.assertEqual(len(verify_selection(p)),1)
            (p/"inventory.csv").write_text("changed",encoding="utf-8")
            with self.assertRaises(ValueError): verify_selection(p)

    def test_page_window(self):
        client=Mock()
        client.get.side_effect=[([{"chemId":"001"}],5),([{"chemId":"002"}],5)]
        self.assertEqual(len(list(keyword_rows(client,"벤젠",2))),2)
        self.assertEqual(client.get.call_count,2)

    def test_quota_error(self):
        with self.assertRaises(ApiResultError) as e:
            parse_xml(b"<response><header><resultCode>22</resultCode></header></response>")
        self.assertEqual(e.exception.code,"22")

    def test_collect_budget_and_toxicity_first(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)
            rows=[record("71-43-2","001","pilot"),record("67-56-1","002","알코올")]
            write_csv(p/"inventory.csv",FIELDS,rows)
            (p/"selection.json").write_text(json.dumps({"inventory_sha256":sha(p/"inventory.csv"),"selected":2}),encoding="utf-8")
            client=Mock()
            client.calls=0
            client.limit=2
            def get(endpoint,params,relative):
                client.calls+=1
                return [{"msdsItemCode":"K01"}],None
            client.get.side_effect=get
            with patch("expand500.Client",return_value=client), patch("expand500.build"):
                collect_details(Mock(),p)
            self.assertEqual([x.args[0] for x in client.get.call_args_list],["getChemDetail111"]*2)
            progress=json.loads((p/"collection_progress.json").read_text(encoding="utf-8"))
            self.assertEqual(progress["pending_or_error"],2*len(CORE)-2)

if __name__=="__main__": unittest.main()
