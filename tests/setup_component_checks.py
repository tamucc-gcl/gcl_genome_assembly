"""Build a real sparse-ID OG and accepted native statistics for the component consumer."""
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
from test_pangenome_components import fixture,verify

root=Path(sys.argv[1]);root.mkdir(parents=True,exist_ok=True)
if len(sys.argv)>2:
    import json,re
    out=root/'results/pangenome/1/qc/components';verify(out)
    report=out/'component_report.md'
    for target in re.findall(r'!?\[[^\]]*\]\(([^)]+)\)',report.read_text()):assert (out/target).is_file(),target
    assert (out/'component_chromosome.png').stat().st_size>1000
    assert hashlib.sha256((root/'source/pangenome/1/1.og').read_bytes()).hexdigest() in (out/'accepted_identity.tsv').read_text()
    print('PASS: original identity, all nodes/components including pathless, disconnected/repeated paths, exact label unions, R report links and resume')
    sys.exit()

gfa,ledger,_=fixture(root)
graph=root/'source/pangenome/1';graph.mkdir(parents=True,exist_ok=True)
qc=root/'baseline/pangenome/1/qc';qc.mkdir(parents=True,exist_ok=True)
shutil.copyfile(ledger,graph/'pangenome_identity.tsv')
binary=os.environ['ODGI_TEST_BIN']
subprocess.run([binary,'build','-g',str(gfa),'-o',str(graph/'1.og')],check=True)
with (qc/'1.clip.odgi.stats.yaml').open('w') as f:subprocess.run([binary,'stats','-i',str(graph/'1.og'),'-S','-W','-y'],stdout=f,check=True)
digest=hashlib.sha256((graph/'1.og').read_bytes()).hexdigest()
(qc/'graph_qc_provenance.tsv').write_text('taxid\tgraph_role\tgraph_file\tsha256\n1\tCLIP\t1.og\t'+digest+'\n')
(root/'check.config').write_text(f'''
conda.enabled=false
singularity.enabled=false
docker.enabled=false
params.source='{root}/source'
params.baseline_qc='{root}/baseline'
params.taxid='1'
params.outdir='{root}/results'
params.publish_dir_mode='copy'
process {{ executor='local'; withName: '.*' {{ cpus=1;memory='2 GB';scratch=false;container=null;errorStrategy='terminate' }} }}
''')
