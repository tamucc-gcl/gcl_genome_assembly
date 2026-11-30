"""Known-answer pilot checks, including the special reference identity."""
import csv
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

REPO=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('gretl_pilot',REPO/'scripts/comparisons/gretl_pilot.py')
pilot=importlib.util.module_from_spec(spec);spec.loader.exec_module(pilot)


def fixture(root):
    gfa=root/'fixture.gfa'
    gfa.write_text(''.join(f'S\t{i}\t'+('A'*i)+'\n' for i in range(1,25))+
        'L\t1\t+\t2\t+\t0M\nL\t2\t+\t1\t+\t0M\nL\t1\t+\t3\t+\t0M\n'+
        ''.join(f'L\t{i}\t+\t{i+1}\t+\t0M\n' for i in range(3,24))+
        'P\tREF_A1#0#chr1_1\t1+,2+,1+\t*\nP\tREF_A1#0#fragment\t2+\t*\n'
        'P\tIND_A#2#chr1_1\t1+,3+\t*\nP\tIND_B#1#chr1_1\t3+,4+\t*\n')
    identities=root/'identities.tsv'
    identities.write_text('id\tsample\tgraph_name\tis_reference\nA1\tA\tREF_A1\tTrue\nA2\tA\tIND_A.2\tFalse\nB1\tB\tIND_B.1\tFalse\n')
    groups=root/'groups.tsv';groups.write_text('REF_A1#0#chr1_1\tA1\nIND_A#2#chr1_1\tA2\nIND_B#1#chr1_1\tB1\n')
    return gfa,identities,groups


class GretlPilotTests(unittest.TestCase):
    def test_audited_reference_and_repeated_traversals(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);gfa,identities,groups=fixture(root)
            pilot.select(identities,groups,root/'selection.json',0,4)
            self.assertEqual(json.loads((root/'selection.json').read_text())['path_range'],'REF_A1#0#chr1_1:0-4')
            result=pilot.prepare(gfa,identities,root/'prepared')
            self.assertEqual((result['nodes'],result['edges'],result['graph_bp']),(24,24,300))
            self.assertEqual(result['mean_degree'],2)
            self.assertEqual(result['groupings']['haplotype']['A1']['traversed_bp'],6)
            self.assertEqual(result['groupings']['haplotype']['A1']['distinct_bp'],3)
            self.assertEqual(result['groupings']['individual']['A']['traversed_bp'],10)
            self.assertEqual(result['groupings']['individual']['A']['distinct_bp'],6)
            text=(root/'prepared/individual.gfa').read_text()
            self.assertNotIn('REF_A1',text);self.assertEqual(text.count('P\tA#0#'),3)

    def test_unknown_identity_is_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);gfa,identities,_=fixture(root)
            gfa.write_text(gfa.read_text().replace('IND_B#1','UNKNOWN#1'))
            with self.assertRaisesRegex(ValueError,'Unknown extracted path'):pilot.prepare(gfa,identities,root/'prepared')

    @unittest.skipUnless(os.environ.get('GRETL_TEST_BIN'),'Requires pinned native GRETL_TEST_BIN')
    def test_native_checked_metrics_and_retained_mean_degree_issue(self):
        binary=os.environ['GRETL_TEST_BIN']
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);gfa,identities,_=fixture(root)
            pilot.prepare(gfa,identities,root/'prepared');raw=root/'raw';raw.mkdir()
            for unit in ['haplotype','individual']:
                for level,flags in [('graph',[]),('paths',['-p'])]:
                    subprocess.run([binary,'stats','-g',str(root/f'prepared/{unit}.gfa'),'--pansn','#','-t','2',
                        '-o',str(raw/f'{unit}.{level}.tsv'),*flags],check=True,capture_output=True)
            pilot.report(root/'prepared',raw,root/'report')
            checks=pilot.rows(root/'report/validation.tsv')
            self.assertEqual(sum(r['status']=='PASS' for r in checks),2)
            self.assertEqual(sum('DISCREPANCY' in r['status'] for r in checks),2)
            self.assertEqual(len(pilot.rows(raw/'haplotype.paths.tsv')),3)
            self.assertEqual(len(pilot.rows(raw/'individual.paths.tsv')),2)
            self.assertTrue(all(float(r['native'])==1.92 for r in checks if r['native']))
            # Reproduce the released flag issue without correcting vendor code.
            target=root/'flag.tsv';flag_source=root/'flag_source.gfa'
            flag_source.write_text(gfa.read_text().replace('REF_A1#0','IND_A#1'))
            subprocess.run([binary,'stats','-g',str(flag_source),'--pansn','#','--haplo','-p','-o',str(target)],
                check=True,capture_output=True)
            self.assertEqual(len(pilot.rows(target)),2)  # Actual individuals; expected haplotypes would be three.


if __name__=='__main__':unittest.main()
