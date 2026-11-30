import json
import math
from pathlib import Path
import sys
import tempfile
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'py_scripts'))
from pangenome_variability import carriers,distribution,fold_individuals,hist,run,walk_nodes


class VariabilityTests(unittest.TestCase):
    def fixture(self,root):
        (root/'g.gfa').write_text('S\t10\tAAAA\nS\t30\tCC\nS\t99\tGGG\nS\t200\tTTTTTTT\n'
            'W\tA\t1\tchr1\t0\t10\t>10>30>10\nW\tA\t1\tchr1\t10\t14\t>10\n'
            'P\tA#2#chr1\t10+,99+\t*\nP\tB#1#chr1\t99+\t*\n')
        (root/'haplotype.groups.tsv').write_text('A#1#chr1\tA1\nA#2#chr1\tA2\nB#1#chr1\tB1\n')
        (root/'individual.groups.tsv').write_text('A#1#chr1\tA\nA#2#chr1\tA\nB#1#chr1\tB\n')
        (root/'denominators.json').write_text(json.dumps(dict(haplotype=3,individual=2)))
        (root/'haplotype.hist.tsv').write_text('count\tbp\n0\t7\n1\t2\n2\t7\n3\t0\n')
        (root/'individual.hist.tsv').write_text('count\tbp\n0\t7\n1\t6\n2\t3\n')
        (root/'haplotype.growth.tsv').write_text('count\tbp\ncoverage\t1\nquorum\t0\n1\t5.333333333333\n2\t8.333333333333\n3\t9\n')
        (root/'individual.growth.tsv').write_text('count\tbp\ncoverage\t1\nquorum\t0\n1\t6\n2\t9\n')

    def test_linked_megabase_has_correct_conditional_variance(self):
        rows,scope=distribution({1:1000000},2)
        self.assertEqual(rows[0]['subset_sd_bp'],500000)
        self.assertEqual((rows[0]['lower_bp'],rows[0]['upper_bp']),(0,1000000))
        self.assertEqual(rows[-1]['subset_sd_bp'],0)
        self.assertEqual(rows[-1]['lower_bp'],rows[-1]['upper_bp'])

    def test_enumeration_matches_hypergeometric_probability(self):
        rows,_=distribution({3:1000000},4)
        self.assertEqual(rows[1]['subsets'],6)
        self.assertAlmostEqual(rows[1]['expected_bp'],1000000*5/6)
        self.assertAlmostEqual(rows[1]['subset_sd_bp'],1000000*math.sqrt(5/36))

    def test_repeats_fragments_and_individual_grouping(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);self.fixture(root)
            weights,h,i,owners=carriers(root/'g.gfa',root/'haplotype.groups.tsv',root/'individual.groups.tsv')
            self.assertEqual(weights,{0:7,1:2,3:4,6:3})
            self.assertEqual(hist(fold_individuals(weights,h,i,owners),2),{0:7,1:6,2:3})
            result=run(root/'g.gfa',root,root/'out')
            self.assertEqual(result['groupings']['individual']['histogram_reconciliation'],'PASS')
            self.assertTrue((root/'out/haplotype_availability.tsv').is_file())

    def test_changed_panacus_scope_is_rejected(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);self.fixture(root)
            p=root/'individual.hist.tsv';p.write_text(p.read_text().replace('1\t6','1\t7'))
            with self.assertRaisesRegex(ValueError,'accepted Panacus'):run(root/'g.gfa',root,root/'out')

    def test_sampling_is_reproducible_and_not_population_inference(self):
        a,scope=distribution({1:1000,2:200,4:300},12,maximum_exact=1,replicates=100,seed=17)
        b,_=distribution({1:1000,2:200,4:300},12,maximum_exact=1,replicates=100,seed=17)
        self.assertEqual(a,b);self.assertIn('not a population',scope['interpretation'])

    def test_resource_guard_is_explicit(self):
        rows,scope=distribution({1:1},20,maximum_exact=1,work_budget=10)
        self.assertEqual(rows,[]);self.assertEqual(scope['status'],'not estimated')

    def test_unknown_nodes_and_paths_fail(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);self.fixture(root)
            p=root/'g.gfa';p.write_text(p.read_text().replace('>10>30>10','>10>333>10'))
            with self.assertRaisesRegex(ValueError,'Unknown node'):carriers(p,root/'haplotype.groups.tsv',root/'individual.groups.tsv')

    def test_walk_parser_preserves_orientation_independent_presence(self):
        self.assertEqual(list(walk_nodes('W','>10<30>10')),[10,30,10])
        with self.assertRaises(ValueError):list(walk_nodes('W','>10junk'))
        with self.assertRaises(ValueError):list(walk_nodes('P','10+,'))


if __name__=='__main__':unittest.main()
