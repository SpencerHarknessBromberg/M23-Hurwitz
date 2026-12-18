# (c) 2026 Spencer Harkness Bromberg and Alexander Xavier Bromberg. Licensed under PolyForm Noncommercial 1.0.0.
# Provided as is, without warranty of any kind; the authors accept no liability for any use.
import unittest
from unittest.mock import patch
from flint import acb,acb_poly,arb,ctx
import certified_monodromy as cm

class Continuation(unittest.TestCase):
    def setUp(self):
        ctx.prec=320
        x=acb_poly([0,1])
        self.f=cm.Family(x*x,acb_poly([1]))

    def test_touching_discs(self):
        self.assertFalse(cm.disjoint([(acb(0),arb(1)),(acb(2),arb(1))]))
        self.assertTrue(cm.disjoint([(acb(0),arb(1)),(acb(3),arb(1))]))

    def test_branch_value_in_segment(self):
        self.assertFalse(self.f.unique_root(acb(1),arb(2),acb(1),acb(-1)))

    def test_corrupted_model(self):
        import json
        from fractions import Fraction
        import verify_m23_order15_boundary_cover as model
        for name in ('P','Q','t0'):
            d=json.loads(model.DATA.read_text())
            coeff=d[name] if name=='t0' else d[name][-1]
            coeff[-1]=str(Fraction(coeff[-1])+1)
            with self.subTest(changed=name), self.assertRaises(AssertionError):
                model.exact_checks(d)

    def test_common_labels(self):
        with patch.object(self.f,'start',wraps=self.f.start) as start:
            self.assertEqual(cm.branch_pair(self.f),[[1,0],[0,1]])
            self.assertEqual(start.call_count,1)

    def test_wrong_second_pair(self):
        with patch('certified_loops.loops',return_value=([0,1],[1,0])):
            with self.assertRaises(AssertionError):
                cm.branch_pair(self.f)

if __name__=='__main__': unittest.main()
