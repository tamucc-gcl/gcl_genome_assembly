import argparse
import csv
import importlib.util
import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'py_scripts'))
import pangenome_read_alignments as a
import pangenome_read_qc as q


class Evidence(unittest.TestCase):
    def test_edit_operations(self):
        left=a.edit_intervals({'cs':':5+AAA:2*AC-CC:3'},0,14,'+')
        self.assertEqual(left,([(0,5),(8,14)],[(0,5),(8,10),(11,14)],13))
        self.assertEqual(left,a.edit_intervals({'cg':'5=3I2=1X2D3='},0,14,'+'))
        self.assertEqual(a.edit_intervals({'cg':'5=3I2=1X2D3='},0,14,'-')[0],[(0,6),(9,14)])
        self.assertEqual(a.size([(0,10),(3,15),(0,10)]),15)
        for tags in ({'cg':'10M'},{'cs':':10bogus'},{}):
            with self.assertRaises(ValueError):a.edit_intervals(tags,0,10,'+')

    def test_exact_gbz_reference_space_sparse_shared_and_unknown(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp)
            (root/'g.gfa').write_text('S\t1000000000\tAA\nS\t5\tCC\nS\t7\tGG\nS\t9\tTT\n'
                'W\tref\t0\tchr1_1\t0\t4\t>1000000000>5\n'
                'W\tref\t0\tchr2_1\t0\t4\t>1000000000>7\n')
            (root/'ledger.tsv').write_text('id\tgraph_name\tis_reference\nR\tref\tTrue\n')
            a.annotate(root/'g.gfa',root/'ledger.tsv',root/'reference','fingerprint')
            fp=a.Footprint(root/'reference')
            self.assertEqual(fp.label(fp.codes('>5',2,0,2)),'chr1')
            self.assertEqual(fp.label(fp.codes('<7',2,0,2)),'chr2')
            self.assertEqual(fp.label(fp.codes('>1000000000',2,0,2)),'ambiguous_reference_nodes')
            self.assertEqual(fp.label(fp.codes('>5>7',4,0,4)),'multiple_reference_labels')
            self.assertEqual(fp.label(fp.codes('>9',2,0,2)),'no_reference_nodes')
            self.assertEqual(fp.label(fp.codes('>9>5',4,2,4)),'chr1')
            self.assertEqual(a.chromosome('chrA'),'reference_unplaced')
            with self.assertRaises(ValueError):fp.codes('>1000000001',2,0,2)
            with self.assertRaises(ValueError):fp.codes('>5',3,0,2)

    def test_partial_unmapped_and_mapq_accounting(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp)
            (root/'g.gfa').write_text('S\t1\tAACCGGTTAA\nW\tref\t0\tchr1_1\t0\t10\t>1\n')
            (root/'ledger.tsv').write_text('id\tgraph_name\tis_reference\nR\tref\tTrue\n')
            a.annotate(root/'g.gfa',root/'ledger.tsv',root/'reference','hash')
            (root/'reads.tsv').write_text('read\tlength\na\t13\nb\t10\n')
            (root/'hits.gaf').write_text('@HD\tVN:Z:1.0\na\t13\t0\t13\t+\t>1\t10\t0\t10\t9\t13\t255\tcs:Z::5+AAA:4*AC\n')
            summary=a.summarize(root/'hits.gaf',root/'reads.tsv','s','giraffe',root/'out',root/'reference')
            self.assertAlmostEqual(summary['paired_query_fraction'],10/23)
            self.assertAlmostEqual(summary['matching_query_fraction'],9/23)
            self.assertEqual(summary['mapped_reads'],1)
            self.assertEqual(summary['reads_without_mapq'],1)

    def test_reuse_refuses_changed_source(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);source=root/'source.fastq';source.write_text('@r\nAC\n+\nII\n')
            args=argparse.Namespace(reads=source,out=root/'prior',sample='s',count=1,seed='fixed',reuse=None)
            q.sample_reads(args)
            source.write_text('@r\nCC\n+\nII\n')
            args.reuse=root/'prior';args.out=root/'new'
            with self.assertRaises(ValueError):q.sample_reads(args)

    def test_complete_reuse_plan_and_no_implicit_new_search(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp)
            (root/'graph.gbz').write_bytes(b'graph-identity')
            (root/'reads.fastq').write_text('@r\nAC\n+\nII\n')
            (root/'ledger.tsv').write_text('taxid\tid\tsample\tgraph_name\tis_reference\n1\tR\ts\tref\tTrue\n')
            (root/'sources.json').write_text(json.dumps([dict(sample='s',reads=str(root/'reads.fastq'))]))
            reuse=dict(cohorts={'1':dict(gbz_sha256=q.sha(root/'graph.gbz'),bundle='/retained/bundle',count=1,seed='fixed',
                samples={'s':dict(sampled='/retained/sampled',giraffe={'gaf':'retained'})})})
            (root/'reuse.json').write_text(json.dumps(reuse))
            args=argparse.Namespace(taxid='1',mapper='giraffe',seed='fixed',count=1,gbz=root/'graph.gbz',
                ledger=root/'ledger.tsv',sources=root/'sources.json',reuse=root/'reuse.json',out=root/'plan')
            q.plan(args)
            self.assertEqual(json.loads((root/'plan/read_qc_scope.json').read_text())['status'],'completed')
            reuse['cohorts']['1']['samples']['s'].pop('giraffe')
            (root/'reuse.json').write_text(json.dumps(reuse))
            with self.assertRaises(ValueError):q.plan(args)


if __name__=='__main__':unittest.main()
