"""Production handoff preserves recorded settings and explicitly enables accepted scopes."""
import argparse,csv,importlib.util,json,sys,tempfile,unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
repo=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(repo/'py_scripts'))
spec=importlib.util.spec_from_file_location('integration',repo/'scripts/comparisons/prepare_pangenome_integration.py')
integration=importlib.util.module_from_spec(spec);spec.loader.exec_module(integration)

class IntegrationParams(unittest.TestCase):
    def test_recorded_inputs_and_scopes(self):
        with tempfile.TemporaryDirectory() as tmp:
            project=Path(tmp);source=project/'genome_assembly';out=project/'check/inputs'
            (source/'provenance').mkdir(parents=True);graph=source/'pangenome/1';graph.mkdir(parents=True)
            with (graph/'pangenome_identity.tsv').open('w') as f:
                w=csv.DictWriter(f,['sample'],delimiter='\t');w.writeheader();w.writerows([dict(sample='A'),dict(sample='B')])
            data=project/'data';data.mkdir()
            for filename in ['samples.csv','hic.csv','review.tsv']:(data/filename).write_text('fixture')
            params=dict(sample_sheet='data/samples.csv',hic_readsets='data/hic.csv',chimera_break='data/review.tsv',
                psmc_bootstraps=100,pangenome_gretl=False,obsolete_option=True)
            (source/'provenance/run_provenance.json').write_text(json.dumps(dict(context=dict(parameters=params))))
            handoff=project/'comparisons/read-qc-integration-01/inputs';handoff.mkdir(parents=True)
            (handoff/'read_qc_params.json').write_text(json.dumps(dict(pangenome_read_qc_reuse='verified.json',pangenome_read_qc_count=73,pangenome_read_qc_seed='original')))
            def private(a):integration.write(a.out/'private_inputs.json',dict(focal=a.focal,targets=[],reads=[]))
            def swave(a):integration.write(a.out/'params.json',dict(swave_inputs='scope.json',swave_source='pinned-source'))
            original=integration.load
            def load(path,name):
                if name=='private_config':return SimpleNamespace(prepare=private)
                if name=='swave_config':return SimpleNamespace(configure=swave)
                return original(path,name)
            with patch.object(integration,'load',side_effect=load):
                integration.prepare(argparse.Namespace(project=project,source=source,out=out,taxid='1',chromosome='chr1',start=0,end=1000,limit=24))
            result=json.loads((out/'params.json').read_text())
            self.assertEqual(result['psmc_bootstraps'],100)
            self.assertEqual(result['sample_sheet'],str((data/'samples.csv').resolve()))
            self.assertEqual(result['chimera_break'],str((data/'review.tsv').resolve()))
            self.assertNotIn('obsolete_option',result)
            self.assertEqual(result['pangenome_read_qc_count'],73)
            self.assertEqual(result['pangenome_read_qc_seed'],'original')
            self.assertEqual(result['outdir'],str(source.resolve()))
            self.assertEqual(result['pangenome_pangrowth_ks'],'21')
            for name in ['private_evidence','swave','pangrowth','gretl','growth','popstruct','read_qc']:self.assertTrue(result['pangenome_'+name])
            optional=json.loads((out/'optional_inputs.json').read_text())
            self.assertEqual([json.loads(Path(r['manifest']).read_text())['focal'] for r in optional['private']],['A','B'])

if __name__=='__main__':unittest.main()
