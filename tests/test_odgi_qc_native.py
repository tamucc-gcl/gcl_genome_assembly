"""Run the production producer script against ODGI 0.9.4 on tiny known graphs.

ODGI_TEST_BIN points to an isolated odgi binary. No installation happens here.
"""
import csv
import hashlib
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

REPO=Path(__file__).resolve().parents[1]


def producer_script(graph):
    text=(REPO/'modules/pangenome_qc_reporting.nf').read_text()
    script=text.split('    script:\n    """',1)[1].split('    """',1)[0]
    for key,value in {'og':str(graph),'taxid':'1','task.cpus':'1','task.container':'native-test'}.items():
        script=script.replace('${'+key+'}',value)
    return script.replace('\\\\','\\').replace('\\$','$')


@unittest.skipUnless(os.environ.get('ODGI_TEST_BIN'),'Set ODGI_TEST_BIN for the native regression')
class NativeODGITests(unittest.TestCase):
    def exercise(self,compact):
        binary=Path(os.environ['ODGI_TEST_BIN']).resolve()
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);gfa=root/'input.gfa';graph=root/'input.og'
            gfa.write_text('H\tVN:Z:1.0\nS\t1\tAC\nS\t5\tGT\nS\t9\tAA\n'
                           'L\t1\t+\t5\t+\t0M\nL\t5\t+\t9\t+\t0M\n'
                           'P\tsample#1#chr1\t1+,5+,9+\t*\n')
            cmd=[str(binary),'build','-g',str(gfa),'-o',str(graph)]
            if compact:cmd.append('-O')
            subprocess.run(cmd,check=True,capture_output=True)
            digest=hashlib.sha256(graph.read_bytes()).hexdigest()
            # Demonstrate the released -m behavior that caused the CREST failure.
            old=subprocess.check_output([str(binary),'stats','-i',str(graph),'-m'],text=True)
            self.assertNotIn('mean_links_length:',old)
            self.assertNotIn('sum_of_path_node_distances:',old)
            env=os.environ.copy();env['PATH']=str(binary.parent)+os.pathsep+env['PATH']
            result=subprocess.run(['bash','-c',producer_script(graph)],cwd=root,env=env,capture_output=True,text=True)
            self.assertEqual(result.returncode,0,result.stdout+result.stderr)
            text=(root/'qc/1.clip.odgi.stats.yaml').read_text()
            for key in ['length: 6','nodes: 3','edges: 2','paths: 1','mean_links_length:',
                        'sum_of_path_node_distances:']:
                self.assertIn(key,text)
            self.assertEqual(hashlib.sha256(graph.read_bytes()).hexdigest(),digest)
            with (root/'qc/graph_qc_provenance.tsv').open() as f:
                row=next(csv.DictReader(f,delimiter='\t'))
            self.assertEqual(row['sha256'],digest)
            self.assertEqual((root/'qc_optimized.og').exists(),not compact)
            self.assertEqual('compaction' in row['ordering'],not compact)
            return text

    def test_dense_ids_need_no_copy(self):self.exercise(True)

    def test_sparse_ids_use_disposable_compaction_without_changing_source(self):self.exercise(False)


if __name__=='__main__':unittest.main()
