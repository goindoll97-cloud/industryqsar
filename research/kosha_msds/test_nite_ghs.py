import tempfile
import unittest
from pathlib import Path
from openpyxl import Workbook
from nite_ghs import category, fiscal_year, cas_list, inspect_workbook, detect_layout, extract, collapse

class TestNite(unittest.TestCase):
    def test_category(self):
        self.assertEqual(category("Category 1B","carcinogenicity")[:2],("1B","P_candidate"))
        self.assertEqual(category("区分２","stot_re")[:2],("2","P_candidate"))
        self.assertEqual(category("Not classified","mutagenicity")[1],"N_candidate")
        for text in ("Classification not possible","Not applicable","-","", "分類できない"):
            self.assertEqual(category(text,"reproductive")[1],"U")
        self.assertEqual(category("Category 1 (liver); Category 2 (kidney)","stot_re")[1],"U")
        self.assertEqual(category("Additional category for effects on or via lactation","reproductive")[1],"U")
    def test_year_and_cas(self):
        self.assertEqual(fiscal_year("FY 2025"),2025)
        self.assertEqual(fiscal_year("令和7年度"),2025)
        self.assertEqual(cas_list("71-43-2, 71-43-3"),["71-43-2"])
    def test_workbook_history(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d);f=p/"fixture.xlsx";wb=Workbook();ws=wb.active
            ws.append(["CAS RN","Substance name","Substance ID","FY","Carcinogenicity","Germ cell mutagenicity","Reproductive toxicity","Specific target organ toxicity (Repeated exposure)"])
            ws.append(["71-43-2","fixture","a",2018,"Category 1A","Category 1B","Not classified","Category 1"])
            ws.append(["71-43-2","fixture","b",2025,"","Category 2","Classification not possible","Category 2"])
            ws.append(["67-56-1, 67-64-1","group","c",2025,"Category 2","","",""])
            wb.save(f);wb.close()
            layout=detect_layout(inspect_workbook(f,p))
            rows,_=extract(f,{"source_url":"fixture","sha256":"fixture","source_version":"fixture"},layout)
            data={(r["CAS"],r["endpoint"]):r for r in collapse(rows)}
            self.assertEqual(data[("71-43-2","carcinogenicity")]["category"],"1A")
            self.assertEqual(data[("71-43-2","mutagenicity")]["category"],"2")
            self.assertEqual(data[("71-43-2","reproductive")]["label_candidate"],"U")
            self.assertEqual(data[("67-56-1","carcinogenicity")]["label_candidate"],"U")
    def test_ambiguous_layout(self):
        with self.assertRaises(ValueError):detect_layout([{"sheet":"x","first_rows":[]}])

if __name__=="__main__":unittest.main()
