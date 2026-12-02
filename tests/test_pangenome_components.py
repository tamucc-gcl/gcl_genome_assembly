"""Known-answer membership, overlap, disconnected walks and pathless-node tests."""
import csv
import gzip
import json
import io
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'py_scripts'))
from pangenome_components import summarize,rows
from pangenome_component_inputs import split


def fixture(root):
    root.mkdir(parents=True,exist_ok=True)
    gfa=root/'source.gfa'
    gfa.write_text('S\t10\tAAA\nS\t20\tCCCC\nS\t30\tGG\nS\t40\tTTTTT\nL\t10\t+\t20\t+\t0M\n'
        'P\tREF_A1#0#chr1_1\t10+,20+,10-\t*\n'
        'P\tIND_A#2#chr1_2[0-2]\t30+\t*\n'
        'P\tIND_B#1#chr2_1\t20+\t*\n'
        'P\tREF_A1#0#chr1_1+chr2_1\t10+,30+,10+\t*\n'
        'P\tIND_B#1#unplaced_1\t30-\t*\n')
    ledger=root/'identities.tsv'
    ledger.write_text('id\tsample\tgraph_name\nA1\tA\tREF_A1\nA2\tA\tIND_A.2\nB1\tB\tIND_B.1\n')
    native=root/'native';native.mkdir(exist_ok=True)
    (native/'part.0.gfa').write_text('S\t20\tCCCC\nS\t10\tAAA\nL\t10\t+\t20\t+\t0M\n')
    (native/'part.1.gfa').write_text('S\t30\tGG\n');(native/'part.2.gfa').write_text('S\t40\tTTTTT\n')
    with gzip.open(native/'original_paths.gfa.gz','wt') as f:f.writelines(line for line in gfa.read_text().splitlines(True) if line.startswith('P\t'))
    (native/'export_scope.json').write_text(json.dumps(dict(nodes=4,edges=1,paths=5,steps=9,length=14,component_node_counts=[1,1,2])))
    (native/'accepted_identity.tsv').write_text('taxid\tgraph_role\tsha256\n1\tCLIP\t'+'a'*64+'\n')
    return gfa,ledger,native


def verify(out):
    scope=json.loads((out/'component_scope.json').read_text())
    assert scope['components']==3 and scope['graph_nodes']==4 and scope['graph_bp']==14
    assert scope['path_steps']==9 and scope['path_traversal_bp']==26
    assert scope['paths_spanning_components']==1 and scope['components_with_multiple_regular_labels']==1
    c=rows(out/'component_summary.tsv')
    assert [int(r['graph_bp']) for r in c]==[7,2,5]
    assert int(c[2]['unvisited_graph_bp'])==5 and int(c[2]['paths'])==0
    matrix={(r['component'],r['chromosome_label']):r for r in rows(out/'component_chromosome.tsv')}
    assert int(matrix['C001','chr1']['distinct_graph_bp'])==7
    assert int(matrix['C002','chr1']['distinct_graph_bp'])==2
    assert abs(float(matrix['C001','chr1']['fraction_of_label_bp'])-7/9)<1e-12
    assert int(matrix['C001','composite:chr1_1+chr2_1']['distinct_graph_bp'])==3
    assert int(matrix['C002','unplaced']['distinct_graph_bp'])==2
    segments=[r for r in rows(out/'path_component_segments.tsv') if '+' in r['source_sequence']]
    assert [(r['component'],int(r['path_start_0based']),int(r['path_end_exclusive'])) for r in segments]==[('C001',0,3),('C002',3,5),('C001',5,8)]
    with gzip.open(out/'node_component_ranges.tsv.gz','rt') as f:ranges=list(csv.DictReader(f,delimiter='\t'))
    assert sum(int(r['last_original_node_id'])-int(r['first_original_node_id'])+1 for r in ranges)==4


class ComponentTests(unittest.TestCase):
    def test_native_export_count_mismatch_is_rejected(self):
        import yaml
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);gfa,_,_=fixture(root)
            expected=dict(nodes=5,edges=1,paths=5,steps=9,length=14)
            (root/'bad.yaml').write_text(yaml.safe_dump(expected))
            with patch('sys.stdin',io.StringIO(gfa.read_text())):
                with self.assertRaisesRegex(ValueError,'accepted ODGI nodes'):split(root/'bad.yaml',root/'split')

    def test_duplicate_original_node_across_components_is_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);_,ledger,native=fixture(root)
            (native/'part.2.gfa').write_text('S\t10\tTTTTT\n')
            with self.assertRaisesRegex(ValueError,'Duplicate/invalid original node'):summarize(native,ledger,root/'out')

    def test_dense_node_lookup(self):
        import re
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);_,ledger,native=fixture(root)
            for p in native.glob('part.*.gfa'):
                text=p.read_text()
                for before,after in [(10,1),(20,2),(30,3),(40,4)]:text=text.replace(f'\t{before}\t',f'\t{after}\t')
                p.write_text(text)
            with gzip.open(native/'original_paths.gfa.gz','rt') as f:text=f.read()
            with gzip.open(native/'original_paths.gfa.gz','wt') as f:f.write(re.sub(r'(10|20|30|40)(?=[+-])',lambda m:str(int(m[1])//10),text))
            summarize(native,ledger,root/'out');verify(root/'out')

    def test_repeats_cross_component_path_shared_labels_and_pathless_component(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);_,ledger,native=fixture(root)
            summarize(native,ledger,root/'out');verify(root/'out')

    def test_unknown_path_node_is_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);_,ledger,native=fixture(root)
            with gzip.open(native/'original_paths.gfa.gz','rt') as f:text=f.read()
            with gzip.open(native/'original_paths.gfa.gz','wt') as f:f.write(text.replace('30+','999+'))
            with self.assertRaisesRegex(ValueError,'unknown node'):summarize(native,ledger,root/'out')

    def test_more_than_64_labels(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);_,ledger,native=fixture(root)
            ledger.write_text('id\tsample\tgraph_name\nA1\tA\tREF_A1\n')
            for f in native.glob('part.*.gfa'):f.unlink()
            (native/'part.0.gfa').write_text('S\t10\tAAA\n')
            with gzip.open(native/'original_paths.gfa.gz','wt') as f:
                f.write(''.join(f'P\tREF_A1#0#chr1_1+chr{j+2}_1\t10+\t*\n' for j in range(65)))
            (native/'export_scope.json').write_text(json.dumps(dict(nodes=1,edges=0,paths=65,steps=65,length=3,component_node_counts=[1])))
            summarize(native,ledger,root/'out')
            data=rows(root/'out/component_chromosome.tsv')
            self.assertEqual(len(data),65);self.assertTrue(all(int(r['distinct_graph_bp'])==3 for r in data))

    def test_sparse_node_ids_use_bounded_lookup(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);_,ledger,native=fixture(root)
            # ID text replacement at step/segment boundaries, preserving sequence strings.
            for path in native.glob('part.*.gfa'):path.write_text(path.read_text().replace('\t40\t','\t1000000000000\t'))
            summarize(native,ledger,root/'out');verify(root/'out')


if __name__=='__main__':unittest.main()
