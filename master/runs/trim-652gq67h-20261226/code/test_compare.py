"""Regression fixtures contain no project records or accessions."""
import io
import sys
import tempfile
import unittest
from pathlib import Path
import xml.etree.ElementTree as ET
from zipfile import ZipFile
sys.path.insert(0,str(Path(__file__).resolve().parent))
import compare as c

IDS=frozenset("X%d.1"%i for i in range(1,7))
TREE="((X1.1:1,X2.1:1)80/95:0.1,(X3.1:1,X4.1:1):0,(X5.1:1,X6.1:1)70/100:0.2);"


class Test(unittest.TestCase):
    def setUp(self):
        self.tree,self.edges=c.readtree(TREE,"raw",IDS)

    def test_legacy(self):
        _,e=c.readtree(TREE.replace(".1:",".1_orf23:"),"old",IDS)
        self.assertEqual(e.keys(),self.edges.keys())
        for side,(edge,pair,length) in e.items():
            self.assertEqual(("U"+edge[1:],pair,length),self.edges[side])
            self.assertTrue(edge.startswith("H"))
        self.assertEqual(c.accession("Toy_X.1_orf100",True),"Toy_X.1")
        with self.assertRaises(ValueError):
            c.accession("Toy_X.1_orf100",False)

    def test_support(self):
        r=c.summarize(self.edges)
        self.assertEqual((r["internal"],r["labelled"],r["missing"]),(3,2,1))
        self.assertEqual((r["sh80"],r["uf95"],r["both"]),(1,2,1))
        self.assertEqual((r["sh_median"],r["uf_mean"],r["both_pct"]),(75,97.5,50))
        self.assertEqual(c.flags(c.support("80/95")),(1,1,1))
        self.assertEqual(c.flags(c.support("79.99/95")),(0,1,0))
        self.assertEqual(c.flags(c.support("80/94.9")),(1,0,0))
        self.assertEqual(c.flags(c.support("0/0")),(0,0,0))

    def test_malformed(self):
        for s in ("101/94","80/101","0","1/","-1/100","nan/99"):
            with self.subTest(s=s),self.assertRaises(ValueError):
                c.support(s)
        for t in (TREE.replace("X6","X3"), TREE.replace("X6","Y6"),TREE[:-1],
                  TREE.replace("80/95","78"),TREE.replace("X2.1:1","X2.1:-1")):
            with self.subTest(t=t),self.assertRaises(ValueError):
                c.readtree(t,"raw",IDS)
        with self.assertRaises(ValueError):
            c.summarize({"e":("mock",None,0)})

    def test_canonical(self):
        half={"X2.1","X3.1","X4.1"}
        self.assertEqual(c.canon(half,IDS),c.canon(IDS-half,IDS))

    def test_project(self):
        keep=IDS-{"X3.1","X4.1"}
        projected=c.project(self.edges,keep)
        self.assertEqual(len(projected),1)
        hits=next(iter(projected.values()))
        self.assertEqual(c.status(hits),"collapsed")
        self.assertIsNone(c.pair(hits))
        self.assertEqual(c.comparison(hits,hits[:1]),"NA")

    def test_direction(self):
        a=[("a",(80,85),0)]
        for p,answer in (((81,90),"both up"),((90,85),"mixed or tied"),((70,80),"both down"),
                         ((80,85),"same"),(None,"NA")):
            self.assertEqual(c.comparison(a,[("b",p,0)]),answer)
        self.assertEqual(c.comparison(a,[]),"NA")

    def test_labels(self):
        view=c.project(self.edges,IDS)
        for group,expected in [({"X1.1","X2.1"},("intact",2)),
                               (IDS-{"X1.1","X2.1"},("intact",4)),
                               ({"X1.1","X2.1","X4.1"},("split",2)),
                               ({"X1.1"},("untestable",1)),(set(),("absent",0))]:
            self.assertEqual(c.group_result(group,IDS,view)[:2],expected)

    def test_matches(self):
        labels={k:("one","not tested") for k in IDS}
        view=c.project(self.edges,IDS)
        views={key:(IDS,view) for key in ("projected","raw","trim")}
        rows=c.matched_rows(views,labels)
        self.assertEqual(len(rows),3)
        self.assertEqual(sorted(x["raw_to_trim"] for x in rows),["NA","same","same"])
        self.assertEqual([r["topology"] for r in c.group_rows(views,labels)],["untestable"]*6)

    def test_columns(self):
        before={"X1.1":"A-BC","X2.1":"B-DD"}
        after={"X1.1":"AC","X2.1":"BD"}
        self.assertEqual(c.map_columns(before,after,"#ColumnsMap\t0, 3"),[0,3])
        for cols in ("0, 0","-1, 3","3, 0","0, 4","0, 2"):
            with self.subTest(cols=cols), self.assertRaises(ValueError):
                c.map_columns(before,after,"#ColumnsMap\t"+cols)
        with self.assertRaises(ValueError):
            c.map_columns(before,dict(reversed(list(after.items()))),"#ColumnsMap\t0, 3")

    def test_fasta(self):
        for source in (">X1.1\nAB\n>X2.1\nC\n",">X1.1\n--\n",">X1.1\nA\n>X1.1\nA\n"):
            with self.assertRaises(ValueError):
                c.alignment(source)

    def test_unaligned_fasta(self):
        source=">X1.1\nABC\n>X2.1\nAB\n"
        self.assertEqual(c.alignment(source,aligned=False),{"X1.1":"ABC","X2.1":"AB"})
        with self.assertRaises(ValueError):
            c.alignment(source)
        for bad in ("",">X1.1\nA-C\n",">X1.1\nCD\n>X1.1\nAB\n"):
            with self.assertRaises(ValueError):
                c.alignment(bad,aligned=False)

    def test_projection_is_not_a_new_support(self):
        labels={k:(("a" if k in {"X1.1","X2.1"} else "b"),"not tested") for k in IDS}
        views={k:(IDS,c.project(self.edges,IDS)) for k in ("raw","projected")}
        results=c.group_rows(views,labels)
        self.assertEqual([row["dual"] for row in results if row["label"]=="a"],[1,""])

    def test_workbook(self):
        b=io.BytesIO()
        with ZipFile(b,"w") as z:
            def row(i,values):
                return "<row>"+"".join(f'<c r="{k}{i}" t="inlineStr"><is><t>{s}</t></is></c>'
                                         for k,s in zip("AKOQ",values))+"</row>"
            header=row(1,["Accession ID",*c.FIELDS,"RBP_sequence_primary"])
            rows="".join(row(i+1,[f"X{i}.1","label","not tested","ABC" if i<=633 else ""]) for i in range(1,888))
            z.writestr("xl/worksheets/sheet1.xml","<worksheet><sheetData>"+header+rows+"</sheetData></worksheet>")
        labels,seqs=c.workbook(b.getvalue())
        self.assertEqual(labels["X3.1"],("label","not tested"))
        self.assertEqual(len(seqs),633)

    def test_diagnostics(self):
        log=("Alignment has 6 sequences with 42 columns\nSeed: 20261226\nTotal wall-clock time\n"
             "1000 samples for ultrafast bootstrap\nSH-like aLRT with 1000 replicates\n"
             "WARNING: 2 sequences contain more than 50% gaps/ambiguity\nTOTAL 12.34% 1 sequences failed composition\n"
             "NOTE: UFBoot does not converge, continue at least 100 more iterations\n")
        report=("SH-aLRT support (%) / ultrafast bootstrap support (%)\nUNROOTED\nTotal wall-clock time\n"
                "Best-fit model according to BIC: Test\n")
        self.assertEqual(c.diagnostics(log,report,6,42)["nonconvergence_warning"],0)
        self.assertEqual(c.diagnostics(log+"WARNING: bootstrap analysis did not converge",report,6,42)["nonconvergence_warning"],1)
        with self.assertRaises(ValueError):
            c.diagnostics(log,report.replace("SH-aLRT","UF"),6,42)

    def test_svg_and_no_overwrite(self):
        from figures import draw_tree
        with tempfile.TemporaryDirectory() as d:
            path=Path(d)/"tree.svg"
            labels={k:("a & b","not tested") for k in IDS}
            draw_tree(path,self.tree,"demo",labels)
            ET.parse(path)
            before=path.read_bytes()
            with self.assertRaises(FileExistsError):
                draw_tree(path,self.tree,"demo",labels)
            self.assertEqual(before,path.read_bytes())


if __name__=="__main__":
    unittest.main(verbosity=2)
