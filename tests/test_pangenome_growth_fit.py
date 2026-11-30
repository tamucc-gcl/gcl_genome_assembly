import math
import sys
import tempfile
import unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'py_scripts'))
from pangenome_growth_fit import fit,union_points


class GrowthFitTests(unittest.TestCase):
    def test_known_power_law(self):
        result,points=fit([(m,100*m**.2) for m in range(1,6)],5,5,.1)
        self.assertEqual(result['status'],'fitted')
        self.assertAlmostEqual(result['k'],100)
        self.assertAlmostEqual(result['gamma'],.2)
        self.assertAlmostEqual(result['log_r_squared'],1)
        self.assertEqual(result['classification'],'open')
        self.assertTrue(all(abs(r['log_residual'])<1e-12 for r in points))

    def test_flat_curve_is_legitimate(self):
        result,_=fit([(m,100) for m in range(1,6)],5,5,.1)
        self.assertEqual(result['status'],'fitted')
        self.assertAlmostEqual(result['gamma'],0)
        self.assertEqual(result['classification'],'closed')
        self.assertEqual(result['log_r_squared'],'')

    def test_small_cohort_is_not_classified(self):
        result,points=fit([(m,100*m**.2) for m in range(1,5)],4,5,.1)
        self.assertEqual(result['status'],'not fitted')
        self.assertEqual(result['classification'],'')
        self.assertEqual(points,[])

    def test_invalid_values_are_not_fitted(self):
        result,_=fit([(m,float('nan') if m==2 else 1) for m in range(1,6)],5,5,.1)
        self.assertEqual(result['status'],'not fitted')

    def test_unrequested_union_does_not_fail_other_analyses(self):
        result,points=fit([],5,5,.1)
        self.assertEqual(result['status'],'not fitted')
        self.assertIn('not requested',result['reason'])

    def test_decreasing_union_is_not_classified(self):
        result,_=fit([(m,100/m) for m in range(1,6)],5,5,.1)
        self.assertEqual(result['status'],'not fitted')

    def test_only_union_curve_is_selected(self):
        with tempfile.TemporaryDirectory() as temp:
            p=Path(temp)/'growth.tsv'
            p.write_text('count\tbp\tbp\ncoverage\t1\t1\nquorum\t1\t0\n0\t0\t0\n1\t99\t10\n2\t90\t15\n')
            self.assertEqual(union_points(p),[(1,10),(2,15)])
            p.write_text('count\tbp\ncoverage\t1\nquorum\t1\n1\t99\n')
            self.assertEqual(union_points(p),[])


if __name__=='__main__':unittest.main()
