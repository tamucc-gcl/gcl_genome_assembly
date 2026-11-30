import copy
import json
import sys
import tempfile
import unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'py_scripts'))
import yaml
from pangenome_qc_report import build


class GraphQCTests(unittest.TestCase):
    def fixture(self,root):
        source=root/'test.clip.odgi.stats.yaml'
        data=dict(length=8,nodes=2,edges=2,paths=1,num_weakly_connected_components=1,
                  weakly_connected_components=[dict(component=dict(id=0,nodes=2,is_acyclic='no'))],
                  num_nodes_self_loops=dict(total=1,unique=1),mean_links_length=[],sum_of_path_node_distances=[])
        source.write_text(yaml.safe_dump(data))
        provenance=root/'graph_qc_provenance.tsv'
        provenance.write_text('taxid\tgraph_role\tsha256\tordering\n1\tCLIP\tchecksum\toriginal 1D order\n')
        (root/'multiqc_report_data').mkdir()
        for name in ('multiqc_odgi_stats.txt','multiqc_bcftools_stats.txt'):
            (root/'multiqc_report_data'/name).write_text('Sample\tlength\tnodes\tedges\tpaths\n1.clip\t8\t2\t2\t1\n')
        (root/'multiqc_report.html').write_text('<html>fixture</html>')
        return source,provenance,data

    def test_cycle_is_measured_not_rejected(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);source,provenance,_=self.fixture(root)
            self.assertEqual(build(source,provenance,root)['status'],'completed')
            self.assertIn('cyclic_components\t1',(root/'graph_qc_summary.tsv').read_text())

    def test_missing_parser_module_fails(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);source,provenance,_=self.fixture(root)
            (root/'multiqc_report_data/multiqc_odgi_stats.txt').unlink()
            with self.assertRaisesRegex(ValueError,'did not parse'):build(source,provenance,root)

    def test_incomplete_native_schema_fails(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);source,provenance,data=self.fixture(root)
            del data['weakly_connected_components'];source.write_text(yaml.safe_dump(data))
            with self.assertRaisesRegex(ValueError,'Incomplete ODGI'):build(source,provenance,root)

    def test_component_accounting_fails(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);source,provenance,data=self.fixture(root)
            data['nodes']=3;source.write_text(yaml.safe_dump(data))
            with self.assertRaisesRegex(ValueError,'account for all'):build(source,provenance,root)

    def test_misparsed_native_counts_fail(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);source,provenance,data=self.fixture(root)
            path=root/'multiqc_report_data/multiqc_odgi_stats.txt'
            path.write_text(path.read_text().replace('8\t2','9\t2'))
            with self.assertRaisesRegex(ValueError,'changed native'):build(source,provenance,root)


if __name__=='__main__':unittest.main()
