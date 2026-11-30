import csv
import io
from pathlib import Path
import sys
import tarfile
import tempfile
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'py_scripts'))
from pangenome_qc_evidence import gaf_summary,degree_summary,partition_stats


class EvidenceTests(unittest.TestCase):
    def test_overlaps_secondary_and_missing_tags_remain_explicit(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);ledger=root/'identity.tsv'
            ledger.write_text('id\tgraph_name\nA1\tA.1\nB1\tB.1\n')
            gaf=root/'x.gaf';gaf.write_text(
                'id=A.1|chr1\t100\t0\t60\t+\t>1\t100\t0\t60\t50\t60\t60\ttp:A:P\tNM:i:10\n'
                'id=A.1|chr1\t100\t40\t100\t+\t>1\t100\t40\t100\t55\t60\t20\ttp:A:S\tNM:i:5\n'
                'id=A.1|chr2\t50\t0\t50\t+\t>1\t100\t0\t50\t*\t*\t255\n')
            scope=gaf_summary(gaf,ledger,root)
            with (root/'construction_gaf_summary.tsv').open() as f:a,b=list(csv.DictReader(f,delimiter='\t'))
            self.assertEqual(int(a['unique_query_covered_bp']),150)
            self.assertEqual(int(a['summed_query_span_bp']),170)
            self.assertEqual(int(a['overlapping_query_span_bp']),20)
            self.assertEqual(int(a['secondary_records']),1)
            self.assertEqual(int(a['unspecified_type_records']),1)
            self.assertAlmostEqual(float(a['match_fraction']),.875)
            self.assertAlmostEqual(float(a['nm_edit_rate']),.125)
            self.assertEqual(b['status'],'no biological query records')
            self.assertIn('not certified',scope['graph_role'])

    def test_missing_nm_is_unavailable_and_query_lengths_are_checked(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);ledger=root/'i.tsv';ledger.write_text('id\tgraph_name\nA1\tA.1\n')
            line='A#1#chr1\t100\t0\t50\t+\t>1\t100\t0\t50\t50\t50\t60\n'
            gaf=root/'g.gaf';gaf.write_text(line);gaf_summary(gaf,ledger,root)
            with (root/'construction_gaf_summary.tsv').open() as f:r=next(csv.DictReader(f,delimiter='\t'))
            self.assertEqual(r['nm_edit_rate'],'')
            gaf.write_text(line+line.replace('\t100\t0\t50','\t101\t0\t50',1))
            with self.assertRaisesRegex(ValueError,'length changes'):gaf_summary(gaf,ledger,root)

    def test_degree_zero_and_high_tail(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);p=root/'degree.tsv';p.write_text('#node.id\tdegree\n1\t0\n2\t2\n3\t10\n')
            r=degree_summary(p,root)
            self.assertEqual(r['node_weighted_mean_degree'],4)
            self.assertEqual(r['min_degree'],0);self.assertEqual(r['max_degree'],10)

    def test_partition_counts_keep_construction_scope(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);p=root/'stats.tgz';data=b'chr1_1\tnodes\t3\nchr1_1\tedges\t2\nchr1_1\tlength\t10\n'
            with tarfile.open(p,'w:gz') as t:
                m=tarfile.TarInfo('nested/graph-stats.tsv');m.size=len(data);t.addfile(m,io.BytesIO(data))
            self.assertEqual(partition_stats(p,root),1)
            self.assertIn('before final joined export',(root/'construction_partition_stats.tsv').read_text())


if __name__=='__main__':unittest.main()
