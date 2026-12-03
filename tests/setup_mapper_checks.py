"""Build a small real GBZ, two individual FASTQs, then validate the native pilot."""
import csv
import gzip
import json
import os
from pathlib import Path
import random
import re
import subprocess
import sys

root=Path(sys.argv[1]);root.mkdir(exist_ok=True,parents=True)
repo=Path(__file__).resolve().parents[1]
if len(sys.argv)>2:
    report=root/'results/mapper_pilot'
    with open(report/'comparison.tsv') as handle:rows=list(csv.DictReader(handle,delimiter='\t'))
    assert len(rows)==4
    assert {r['mapper'] for r in rows}=={'giraffe','graphaligner'}
    for row in rows:
        assert int(row['reads'])==3 and int(row['mapped_reads'])>=2,row
        assert (report/row['case_directory']/'alignments.gaf.gz').is_file()
        assert float(row['aligned_query_fraction'])>0
    for link in re.findall(r'!?\[[^\]]*\]\(([^)]+)\)',(report/'mapper_report.md').read_text()):
        assert (report/link).is_file(),link
    assert (report/'mapping_summary.png').stat().st_size>1000
    assert (report/'mapping_resources.png').stat().st_size>1000
    assert 'reads_sha256' in rows[0]
    print('PASS: native VG/GraphAligner, identical reads, mapping denominators, rendered R figures, report links')
    sys.exit()
graph=root/'source/pangenome/1';graph.mkdir(parents=True,exist_ok=True)
reads=root/'source/fastq/hifi';reads.mkdir(parents=True,exist_ok=True)
randomizer=random.Random(149)
sequence=''.join(randomizer.choices('ACGT',k=20000))
gfa=graph/'fixture.gfa'
with open(gfa,'w') as handle:
    handle.write('H\tVN:Z:1.1\tRS:Z:ref\n')
    for i in range(40):handle.write(f'S\t{i+1}\t{sequence[i*500:(i+1)*500]}\n')
    alternate=sequence[9500:10000];alternate=alternate[:250]+('A' if alternate[250]!='A' else 'C')+alternate[251:]
    handle.write(f'S\t41\t{alternate}\n')
    for i in range(1,40):handle.write(f'L\t{i}\t+\t{i+1}\t+\t0M\n')
    handle.write('L\t19\t+\t41\t+\t0M\nL\t41\t+\t21\t+\t0M\n')
    for sample,haplotype in [('ref',0),('sample',1)]:
        walk=''.join(f'>{41 if i==20 and sample=="sample" else i}' for i in range(1,41))
        handle.write(f'W\t{sample}\t{haplotype}\tchr1\t0\t20000\t{walk}\n')
subprocess.run([os.environ['VG_TEST_BIN'],'autoindex','-g',str(gfa),'-w','lr-giraffe','-p',str(graph/'fixture'),'-t','2','-M','2G'],check=True)
(graph/'pangenome_manifest.tsv').write_text('role\tgraph\tfile\nbiological_gbz\tclip\tfixture.giraffe.gbz\n')
(graph/'pangenome_identity.tsv').write_text('taxid\tsample\n1\tindividual1\n1\tindividual2\n')
for sample in ['individual1','individual2']:
    with gzip.open(reads/f'{sample}.fastq.gz','wt') as handle:
        for name,seq in [('exact',sequence[1000:9000]),('alternate',sequence[5000:9500]+alternate+sequence[10000:13000]),('unmapped','C'*8000)]:
            handle.write(f'@{name}\n{seq}\n+\n'+ 'I'*len(seq)+'\n')
subprocess.run([sys.executable,str(repo/'scripts/comparisons/read_mapper_pilot.py'),'configure','--source',str(root/'source'),'--taxid','1','--out',str(root/'inputs'),'--count','3'],check=True)
(root/'check.config').write_text(f'''
conda.enabled=false
singularity.enabled=false
docker.enabled=false
params.inputs='{root}/inputs'
params.outdir='{root}/results'
params.mapping_cpus=4
process {{ executor='local'; withName: '.*' {{ cpus=4;memory='2 GB';scratch=false;container=null;errorStrategy='terminate' }} }}
''')
