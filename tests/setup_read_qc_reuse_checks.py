"""Build an old-pilot handoff fixture backed by actual successful native task products."""
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

root=Path(sys.argv[1]);repo=Path(__file__).resolve().parents[1]
pilot=root/'prior-pilot';pilot.mkdir(exist_ok=True)
for name in ('inputs','results/mapper_pilot'):(pilot/name).mkdir(parents=True,exist_ok=True)
if not (pilot/'work').exists():(pilot/'work').symlink_to(root/'work',target_is_directory=True)
digest=hashlib.sha256((root/'source/pangenome/1/1.gbz').read_bytes()).hexdigest()
bundles=[p for p in (root/'work').glob('*/*/bundle') if (p/'source.gbz').is_file() and not (p/'reuse.json').exists()]
bundle=next(p for p in bundles if hashlib.sha256((p/'source.gbz').read_bytes()).hexdigest()==digest)
scope=dict(taxid='1',gbz_sha256=digest,reads_per_sample=13,seed='fixture',selected_samples=['individual1','individual2'])
(pilot/'inputs/scope.json').write_text(json.dumps(scope)+'\n')
trace=[dict(name='MAPPER_INDEX (shared CLIP indexes and graph export)',status='COMPLETED',exit='0',hash=str(bundle.parent.relative_to(root/'work')))]
rows=[]
cohort=list(csv.DictReader(open(root/'results/pangenome/1/qc/reads/read_qc_cohort.tsv'),delimiter='\t'))
for r in cohort:
    sample=r['sample'];destination=pilot/'results/mapper_pilot'/sample;destination.mkdir(exist_ok=True)
    source=root/'results/pangenome/1/qc/reads'/r['evidence']
    for name in ('alignments.gaf.gz','mapping.json'):shutil.copyfile(source/name,destination/name)
    (destination/'vg_version.txt').write_text((source/'mapper_version.txt').read_text())
    sampling=json.loads((source/'sampling.json').read_text())
    sampled=next(p for p in (root/'work').glob('*/*/sampled') if (p/'sampling.json').is_file()
        and json.loads((p/'sampling.json').read_text())['sample']==sample
        and json.loads((p/'sampling.json').read_text())['source_sha256']==sampling['source_sha256'])
    trace.append(dict(name='MAPPER_SAMPLE ('+sample+')',status='COMPLETED',exit='0',hash=str(sampled.parent.relative_to(root/'work'))))
    rows.append(dict(sample=sample,mapper='giraffe',case_directory=sample,reads_sha256=sampling['reads_sha256']))
for path,data in [(pilot/'trace-fixture.tsv',trace),(pilot/'results/mapper_pilot/comparison.tsv',rows)]:
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,list(data[0]),delimiter='\t');w.writeheader();w.writerows(data)
subprocess.run([sys.executable,str(repo/'scripts/comparisons/prepare_read_qc_reuse.py'),'--pilot',str(pilot),'--out',str(root/'reuse-inputs')],check=True)
tools=root/'reuse-tools';tools.mkdir(exist_ok=True)
vg=os.environ['VG_TEST_BIN']
wrapper=tools/'vg';wrapper.write_text('#!/usr/bin/env bash\nif [[ "$1" == version ]]; then exec "'+vg+'" "$@"; fi\necho "Unexpected expensive VG command during reuse: $*" >&2\nexit 93\n');wrapper.chmod(0o755)
(root/'reuse.config').write_text("process { withName: '.*' { beforeScript='export PATH="+str(tools)+":$PATH' } }\n")
