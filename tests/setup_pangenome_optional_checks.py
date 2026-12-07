"""Prepare native component fixtures and a real production-collector fixture."""
import csv,json,os,runpy,subprocess,sys
from pathlib import Path
repo=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(repo/'tests'),str(repo/'py_scripts')]
from swave_pilot import sha
from setup_private_evidence_checks import setup,manifest

root=Path(sys.argv[1]);root.mkdir(parents=True,exist_ok=True)
setup(root/'private')
for sample in 'AB':
    subprocess.run(['meryl','count','k=21','threads=1','memory=1',str(root/'private'/(sample+'.reads.fa')),'output',str(root/'private'/(sample+'.meryl'))],check=True)
manifest(root/'private')
pm=json.loads((root/'private/inputs.json').read_text())
for focal in 'AB':(root/f'private/{focal}.json').write_text(json.dumps(dict(pm,focal=focal)))
upstream=os.environ['SWAVE_TEST_SOURCE']
sys.argv=['setup_swave_pilot_checks.py',str(root/'swave'),upstream]
runpy.run_path(str(repo/'tests/setup_swave_pilot_checks.py'),run_name='__main__')
path=root/'swave/inputs.json';sm=json.loads(path.read_text());sm['taxid']='1';sm['scope']='whole_graph'
with (root/'swave/ledger.tsv').open('w') as handle:
    writer=csv.DictWriter(handle,list(sm['members'][0]),delimiter='\t',lineterminator='\n');writer.writeheader();writer.writerows(sm['members'])
sm['ledger_sha256']=sha(root/'swave/ledger.tsv');path.write_text(json.dumps(sm))
sys.argv=['setup_pangrowth_pilot_checks.py',str(root/'pangrowth')]
runpy.run_path(str(repo/'tests/setup_pangrowth_pilot_checks.py'),run_name='__main__')
sys.argv=['setup_main_report_checks.py',str(root/'report'),'disabled']
(root/'report').mkdir(exist_ok=True)
runpy.run_path(str(repo/'tests/setup_main_report_checks.py'),run_name='__main__')
for tool,name in [('gretl','gretl_versions.tsv'),('R','plot_versions.tsv'),('odgi','prepare_versions.tsv')]:
    (root/'report/main-report-fixtures'/name).write_text('process\ttool\tversion\nGRETL_FIXTURE\t'+tool+'\tfixture\n')
(root/'check.config').write_text(f'''conda.enabled=false
singularity.enabled=false
docker.enabled=false
params.integration_test_root='{root}'
params.integration_test_swave_source='{root}/swave/source'
params.pangenome_pangrowth_archive='{os.environ['PANGROWTH_TEST_ARCHIVE']}'
params.pangenome_pangrowth_ks='21'
params.pangenome_private_evidence=true
params.pangenome_swave=true
params.pangenome_pangrowth=true
params.publish_dir_mode='copy'
params.outdir='{root}/results'
params.run_report=true
params.run_psmc=false
params.report_chromosome_painting=false
params.report_top_scaffolds=20
params.qc_mode='none'
params.run_post_assembly=false
params.run_pairwise_alignments=false
params.run_pangenome=true
params.chimera_detect=false
params.run_final_contact_maps=false
process {{ executor='local'; withName:'.*' {{ cpus=1; memory='2 GB';scratch=false;errorStrategy='terminate';beforeScript='export PATH={os.environ['PATH']}' }}
withName:'.*PANGENOME_SWAVE_NATIVE' {{ beforeScript='export PATH={os.environ['SWAVE_TEST_NATIVE_BIN']}:/usr/bin:/bin' }} }}
''')
for name in ['py_scripts','r_scripts','assets','modules','workflows','functions','environments','nextflow.config']:
    link=root/name
    if not link.exists():link.symlink_to(repo/name,target_is_directory=(repo/name).is_dir())
entry=(repo/'tests/pangenome_optional_checks.nf').read_text()
for folder in ['modules','workflows']:
    entry=entry.replace("'../"+folder+'/',"'"+str(repo/folder)+'/')
entry=entry.replace('${projectDir}/../assets/','${projectDir}/assets/')
(root/'main.nf').write_text(entry)
