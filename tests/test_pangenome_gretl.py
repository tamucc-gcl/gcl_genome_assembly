import csv
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'py_scripts'))
from pangenome_gretl import prepare
from pangenome_gretl_report import report
from test_gretl_pilot import fixture


class GretlGraphTests(unittest.TestCase):
    def test_whole_graph_masks_reference_and_reverse_traversals(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);gfa,identities,_=fixture(root)
            gfa.write_text(gfa.read_text().replace('3+,4+','3-,4+'))
            result=prepare(gfa,identities,root/'prepared','a'*64)
            self.assertEqual((result['nodes'],result['graph_bp'],result['paths']),(24,300,4))
            a=result['groupings']['individual']['A']
            self.assertEqual((a['traversed_bp'],a['distinct_bp']),(10,6))
            self.assertEqual(result['groupings']['haplotype']['B1']['reverse_bp'],3)
            self.assertEqual(result['source_og_sha256'],'a'*64)
            self.assertIn('whole CLIP',result['scope'])

    def test_more_than_64_haplotypes(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);gfa=root/'g.gfa';identity=root/'identity.tsv'
            gfa.write_text('S\t1\tAA\n'+''.join(f'P\tS{j}#0#chr1\t1+\t*\n' for j in range(65)))
            identity.write_text('id\tsample\tgraph_name\n'+''.join(f'H{j}\tI{j//2}\tS{j}\n' for j in range(65)))
            data=prepare(gfa,identity,root/'out')
            self.assertEqual(data['groupings']['haplotype']['H64']['distinct_bp'],2)
            self.assertEqual(data['groupings']['individual']['I0']['distinct_bp'],2)
            self.assertEqual(data['groupings']['individual']['I0']['traversed_bp'],4)

    def test_unknown_identity_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);gfa,identities,_=fixture(root)
            gfa.write_text(gfa.read_text().replace('IND_B#1','UNKNOWN#1'))
            with self.assertRaisesRegex(ValueError,'Unknown graph path'):prepare(gfa,identities,root/'out')

    @unittest.skipUnless(os.environ.get('GRETL_TEST_BIN'),'Requires pinned native Gretl')
    def test_native_whole_graph_validation_and_curated_heatmap_values(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);gfa,identities,_=fixture(root)
            gfa.write_text(gfa.read_text().replace('3+,4+','3-,4+'))
            prepare(gfa,identities,root/'prepared');raw=root/'raw';raw.mkdir()
            for unit in ['haplotype','individual']:
                for mode,flags in [('graph',[]),('paths',['-p'])]:
                    subprocess.run([os.environ['GRETL_TEST_BIN'],'stats','-g',str(root/f'prepared/{unit}.gfa'),
                        '--pansn','#','-o',str(raw/f'{unit}.{mode}.tsv'),*flags],check=True,capture_output=True)
                (raw/f'{unit}.runtime.json').write_text(json.dumps(dict(version='gretl 0.1.1')))
            report(root/'prepared',raw,root/'report')
            with (root/'report/heatmap_values.tsv').open() as handle:values=list(csv.DictReader(handle,delimiter='\t'))
            self.assertEqual(len(values),25)
            self.assertTrue(all(0<=float(v['heatmap_value'])<=1 for v in values))
            self.assertFalse(any('Depth' in v['metric'] or 'Jump' in v['metric'] for v in values))
            reverse=next(v for v in values if v['unit']=='B1' and v['metric']=='Reverse-oriented bp fraction')
            self.assertAlmostEqual(float(reverse['value']),3/7)


if __name__=='__main__':unittest.main()
