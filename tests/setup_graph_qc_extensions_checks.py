"""Prepare a small real-tool QC workflow fixture, without downloading dependencies."""
import hashlib
import io
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile
sys.path.insert(0,str(Path(__file__).resolve().parent))
from test_pangenome_variability import VariabilityTests

repo=Path(__file__).resolve().parents[1];root=Path(sys.argv[1]);root.mkdir(parents=True,exist_ok=True)
fixture=root/'fixture';fixture.mkdir(exist_ok=True)
sharing=fixture/'sharing';sharing.mkdir(exist_ok=True)
VariabilityTests().fixture(sharing)
gfa=fixture/'g.gfa';gfa.write_bytes((sharing/'g.gfa').read_bytes())
gfa.write_text(gfa.read_text().replace('W\tA\t1\tchr1','L\t10\t+\t30\t+\t0M\nL\t30\t+\t10\t+\t0M\nL\t10\t+\t99\t+\t0M\nW\tA\t1\tchr1',1))
binary=Path(os.environ['ODGI_TEST_BIN']).resolve()
subprocess.run([str(binary),'build','-g',str(gfa),'-o',str(fixture/'input.og')],check=True)
digest=hashlib.sha256((fixture/'input.og').read_bytes()).hexdigest()
(fixture/'provenance.tsv').write_text('taxid\tgraph_role\tgraph_file\tsha256\tordering\n1\tCLIP\tinput.og\t'+digest+'\toriginal order\n')
(fixture/'full_clip_graph.tsv').write_text('graph\tnodes\tsequence_bp\nFULL_support\t5\t20\nCLIP_biological\t4\t16\n')
(fixture/'regional_coverage.tsv').write_text('scope\thaplotype\tchromosome\tdenominator\tcoverage\tbp\nchromosome\t\tchr1\t3\t1\t2\nchromosome\t\tchr1\t3\t2\t7\n')
(fixture/'identities.tsv').write_text('id\tgraph_name\nA1\tA.1\nA2\tA.2\nB1\tB.1\n')
(fixture/'input.gaf').write_text('id=A.1|chr1\t100\t0\t60\t+\t>10\t100\t0\t60\t50\t60\t60\ttp:A:P\tNM:i:10\n'
                               'id=A.1|chr1\t100\t40\t100\t+\t>10\t100\t40\t100\t55\t60\t20\ttp:A:S\tNM:i:5\n')
with tarfile.open(fixture/'stats.tgz','w:gz') as t:
    data=b'chr1_1\tnodes\t4\nchr1_1\tedges\t3\nchr1_1\tlength\t16\n'
    item=tarfile.TarInfo('graph-stats.tsv');item.size=len(data);t.addfile(item,io.BytesIO(data))
source=(repo/'tests/graph_qc_extensions_checks.nf').read_text().replace('__REPO__',str(repo))
(root/'check.nf').write_text(source)
(root/'check.config').write_text(f'''
conda.enabled=false
singularity.enabled=false
docker.enabled=false
params.fixture='{fixture}'
params.outdir='{root}/results'
params.publish_dir_mode='copy'
params.pangenome_variability_max_exact=65536
params.pangenome_variability_replicates=1000
params.pangenome_variability_seed=42
params.pangenome_variability_work_budget=100000000
process {{ executor='local'; withName: '.*' {{ cpus=1;memory='2 GB';scratch=false;errorStrategy='terminate' }} }}
''')
