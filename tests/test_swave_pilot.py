"""Boundary tests for genotype projection; never invent absent phase evidence."""
import sys,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts/comparisons'))
from swave_pilot import project_gt

class GenotypeChecks(unittest.TestCase):
    def test_phase_and_format_projection(self):
        self.assertEqual(project_gt('44:0|1','PS:GT',[1,2])[0],'0|1')
        self.assertEqual(project_gt('.|1:9','GT:PS',[2])[0],'1')
        self.assertEqual(project_gt('1:9','GT:PS',[2])[0],'1')
        self.assertEqual(project_gt('0/0','GT',[1,2])[0],'0|0')
        self.assertEqual(project_gt('0','GT',[0])[0],'0')
    def test_unknown_or_unphased_never_becomes_reference(self):
        for value in ('0/1','0/.','./1','.'):
            self.assertEqual(project_gt(value,'GT',[1,2])[0],'.|.')
        self.assertEqual(project_gt('.','PS:GT',[2])[0],'.')
        with self.assertRaises(ValueError):project_gt('0|1','GT',[2])
        with self.assertRaises(ValueError):project_gt('1','GT',[1,2])
        with self.assertRaises(ValueError):project_gt('12','PS:GT',[1])

if __name__=='__main__':unittest.main()
