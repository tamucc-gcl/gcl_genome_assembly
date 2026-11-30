"""Prepare known-answer inputs for the actual bounded pilot workflow."""
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
from test_gretl_pilot import fixture

root=Path(sys.argv[1]);root.mkdir(parents=True,exist_ok=True)
gfa,identities,groups=fixture(root)
graph=root/'source/pangenome/1';(graph/'sharing').mkdir(parents=True,exist_ok=True)
shutil.copyfile(identities,graph/'pangenome_identity.tsv')
shutil.copyfile(groups,graph/'sharing/haplotype.groups.tsv')
subprocess.run([os.environ['ODGI_TEST_BIN'],'build','-g',str(gfa),'-o',str(graph/'1.og')],check=True)
baseline=root/'baseline/pangenome/1/qc';baseline.mkdir(parents=True,exist_ok=True)
digest=hashlib.sha256((graph/'1.og').read_bytes()).hexdigest()
(baseline/'graph_qc_provenance.tsv').write_text('taxid\tgraph_role\tgraph_file\tsha256\n1\tCLIP\t1.og\t'+digest+'\n')
(root/'check.config').write_text(f'''
conda.enabled=false
singularity.enabled=false
docker.enabled=false
params.source='{root}/source'
params.baseline_qc='{root}/baseline'
params.taxid='1'
params.outdir='{root}/results'
params.pilot_start=0
params.pilot_span=4
params.publish_dir_mode='copy'
process {{ executor='local'; withName: '.*' {{ cpus=1;memory='2 GB';scratch=false;container=null;errorStrategy='terminate' }} }}
''')
