import tempfile
import unittest
from pathlib import Path
import tskit
from diagnose import prepare, score


class TestDiagnostics(unittest.TestCase):
    seqs = ["A--A", "A--C", "GAAG", "GGAN"]

    def test_vcf(self):
        with tempfile.TemporaryDirectory() as folder:
            prefix = folder + "/panel"
            prepare(list("ABCD"), self.seqs, prefix)
            rows = [r.split() for r in Path(prefix+".vcf").read_text().splitlines()
                    if not r.startswith("#")]
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0][1], "1")
            self.assertEqual(rows[0][-2:], ["0|0", "1|1"])

    def test_switch(self):
        tables = tskit.TableCollection(4)
        for i in range(7):
            tables.nodes.add_row(flags=int(i < 4), time=[0,0,0,0,1,1,2][i])
        for a,b,children in [(0,2,[0,1,2,3]), (2,4,[0,2,1,3])]:
            for i,c in enumerate(children):
                tables.edges.add_row(a,b,4+i//2,c)
        for c in [4,5]:
            tables.edges.add_row(0,4,6,c)
        tables.sort()
        rows = list(score(tables.tree_sequence(), self.seqs, 0))
        self.assertEqual([(r[2],r[3],r[4],r[5],r[-1]) for r in rows], [
            ("base","??AG",1,2,0), ("presence","0011",1,2,0),
            ("presence","0011",2,3,1), ("base","ACG?",3,4,0)])


if __name__ == "__main__":
    unittest.main()
