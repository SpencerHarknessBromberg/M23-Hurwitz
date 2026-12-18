# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
from itertools import combinations
import json
import os
import re
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

from sympy.combinatorics import Permutation, PermutationGroup

ROOT = Path(__file__).resolve().parent
CORE = ROOT / 'core'
PULL = CORE / 'M23_RECURSIVE_PULLBACK_CERTIFICATE.json'
LOG = CORE / 'geometry_certificates/m23_five_branch_clutching.out'


class RevisionTests(unittest.TestCase):
    def test_incidence_actions(self):
        rows = {line.split()[0]: line.split()[1:] for line in LOG.read_text().splitlines()}
        a,b,k = [Permutation(list(map(int, rows[name]))) for name in
                 ('MIXED_Q1_LOCAL','MIXED_Q2_LOCAL','MIXED_CENTRAL_INVOLUTION')]
        gap = (ROOT/'gap/m23_incidence.g').read_text()
        for key, perm in zip(('a','b'),(a,b)):
            vector = re.search(r'^'+key+r':=PermList\((\[.*?\])\)',gap,re.M)
            self.assertIsNotNone(vector)
            self.assertEqual(json.loads(vector.group(1)),[perm(i)+1 for i in range(18)])
        blocks = [(i,k(i)) for i in range(18) if i < k(i)]
        self.assertEqual(len(blocks), 9)
        subsets = [tuple(sorted(sum(s,()))) for s in combinations(blocks,5)]
        self.assertEqual(len(set(subsets)), 126)
        doc = json.loads(PULL.read_text())
        covers = doc['compactified_covers_over_mixed_boundary_base']
        for name, points, expected, ordered in [
            (None, [((),i) for i in range(18)], 0, 1),
            ('set_stabilizer_base', [(s,-1) for s in subsets], 4, 46),
            ('ten_sheet_pullback_component', [(s,i) for s in subsets for i in s], 59, 481),
            ('five_sheet_kappa_quotient', [(s,i) for s in subsets for i in s if i<k(i)], 27, 241)
        ]:
            index = {v:i for i,v in enumerate(points)}
            def action(p):
                images = []
                for s,i in points:
                    j = -1 if i<0 else p(i)
                    if name == 'five_sheet_kappa_quotient':
                        j = min(j,k(j))
                    images.append(index[tuple(sorted(p(t) for t in s)),j])
                return Permutation(images)
            x,y = action(a),action(b)
            row = covers[name] if name else doc['mixed_boundary']
            for u,v,g in [(x*y,x*y*x,expected),(x**2,y**2,ordered)]:
                self.assertTrue(PermutationGroup([u,v]).is_transitive())
                triple = [u,v,(u*v)**-1]
                self.assertEqual(2*g-2, len(points)-sum(p.cycles for p in triple))
                if g == expected:
                    self.assertEqual(g,row['genus'])
                    self.assertEqual(json.loads(json.dumps([p.cycle_structure for p in triple])),
                                     row['branch_cycle_histograms'])

    def test_comparator(self):
        with TemporaryDirectory() as folder:
            a,b = [Path(folder)/x for x in ('a','b')]
            a.write_text('{"pass":true,"n":980}')
            for data,ok in [('{"n":980,"pass":true}',True),
                            ('{"pass":1,"n":980}',False),
                            ('{"pass":true,"n":981}',False),
                            ('{"pass":false,"pass":true,"n":980}',False),
                            ('{"n":NaN,"pass":true}',False),('{',False)]:
                b.write_text(data)
                r = subprocess.run([sys.executable,ROOT/'compare_recorded_json.py',a,b],capture_output=True)
                self.assertEqual(r.returncode==0,ok,data)

    def test_reject_wrong_genus(self):
        with TemporaryDirectory() as folder:
            path = Path(folder)/'pull.json'
            cmd = [sys.executable,CORE/'m23_comparison_morphism_certificate.py',
                   '--pullback-json',path,'--json',Path(folder)/'comparison.json']
            doc = json.loads(PULL.read_text())
            path.write_text(json.dumps(doc))
            subprocess.run(cmd,check=True,capture_output=True)
            doc['compactified_covers_over_mixed_boundary_base']['five_sheet_kappa_quotient']['genus']=161
            path.write_text(json.dumps(doc))
            self.assertNotEqual(subprocess.run(cmd,capture_output=True).returncode,0)

    def test_no_optimized_replay(self):
        result = subprocess.run(['bash',ROOT.parent/'RUN_ALL_CERTIFICATES.sh'],
            env=dict(os.environ,PYTHON=sys.executable,PYTHONOPTIMIZE='1'),capture_output=True,timeout=10)
        self.assertNotEqual(result.returncode,0)
        self.assertIn(b'requires Python assertions', result.stderr)


if __name__ == '__main__':
    unittest.main(verbosity=2)
