"""Native production-consumer fixture: mixed eligibility, species separation, resume."""
import csv
import gzip
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from mapper_selection_checks import fixture

root=Path(sys.argv[1]);root.mkdir(parents=True,exist_ok=True)
repo=Path(__file__).resolve().parents[1]
if len(sys.argv)>2:
    base=root/'results/pangenome'
    for taxid,status in [('1','partial'),('2','skipped')]:
        out=base/taxid/'qc/reads';scope=json.loads((out/'read_qc_scope.json').read_text())
        assert scope['status']==status
        report=(out/'read_qc_report.md').read_text()
        for target in re.findall(r'!?\[[^\]]*\]\(([^)]+)\)',report):assert (out/target).is_file(),target
        if taxid=='2':assert not (out/'read_qc_bases.png').exists();continue
        rows=list(csv.DictReader(open(out/'read_qc_cohort.tsv'),delimiter='\t'))
        assert {r['sample'] for r in rows}=={'individual1','individual2'}
        for row in rows:
            assert int(row['reads'])==13
            assert 0<float(row['matching_query_fraction'])<=float(row['paired_query_fraction'])<=1
            per={r['read']:r for r in csv.DictReader(open(out/row['evidence']/'read_qc_per_read.tsv'),delimiter='\t')}
            assert per['exact_A']['reference_chromosome_footprint']=='chr1'
            assert per['reverse_B']['reference_chromosome_footprint']=='chr2'
            if row['mapper']=='giraffe':assert per['absent']['reference_chromosome_footprint']=='unmapped'
            else:assert int(per['absent']['matching_query_bp'])==9
            assert int(per['mutated_A']['matching_query_bp'])==(7960 if row['mapper']=='giraffe' else 7957)
            assert int(per['absent_tail']['paired_query_bp'])==6001
        assert (out/'read_qc_bases.png').stat().st_size>1000
        assert (out/'read_qc_chromosomes.png').stat().st_size>1000
    print('PASS: production native read QC, operation accounting, unsupported/species isolation, figures, links')
    sys.exit()

source=root/'source';graph=source/'pangenome/1';graph.mkdir(parents=True,exist_ok=True)
truth=fixture(graph)
with (graph/'truth.gfa').open('a') as handle:
    # Add the no-HiFi contributor to the graph, so annotation checks all ledger members.
    line=next(x for x in (graph/'truth.gfa').read_text().splitlines() if x.startswith('W\tref\t0\tchrA\t'))
    handle.write(line.replace('W\tref\t0\t','W\tshortonly\t1\t',1)+'\n')
(graph/'truth.gfa').write_text((graph/'truth.gfa').read_text().replace('\tchrA\t','\tchr1_1\t').replace('\tchrB\t','\tchr2_1\t'))
subprocess.run([os.environ['VG_TEST_BIN'],'autoindex','-g',str(graph/'truth.gfa'),'-w','lr-giraffe','-p',str(graph/'fixture'),'-t','2','-M','2G','-n'],check=True)
shutil.copyfile(graph/'fixture.giraffe.gbz',graph/'1.gbz')
(graph/'pangenome_identity.tsv').write_text('taxid\tid\tsample\tgraph_name\tis_reference\n1\tR\tindividual1\tref\tTrue\n1\tA\tindividual2\tsample.1\tFalse\n1\tB\tshortonly\tshortonly.1\tFalse\n')
reads=source/'fastq/hifi';reads.mkdir(parents=True,exist_ok=True)
for name in ['individual1','individual2']:
    with open(graph/'reads.fastq','rb') as f,gzip.open(reads/f'{name}.fastq.gz','wb') as g:shutil.copyfileobj(f,g)
other=source/'pangenome/2';other.mkdir(parents=True,exist_ok=True)
shutil.copyfile(graph/'1.gbz',other/'2.gbz')
(other/'pangenome_identity.tsv').write_text('taxid\tid\tsample\tgraph_name\tis_reference\n2\tR2\tother1\tref\tTrue\n2\tA2\tother2\tsample.1\tFalse\n')
(root/'entry.nf').write_text(f'''
nextflow.enable.dsl=2
include {{ PANGENOME_READ_QC }} from '{repo}/modules/pangenome_read_qc.nf'
workflow {{
    graphs=Channel.of(tuple('1',file('{graph}/1.gbz'),file('{graph}/pangenome_identity.tsv')),
        tuple('2',file('{other}/2.gbz'),file('{other}/pangenome_identity.tsv')))
    reads=Channel.of(tuple([sample:'individual1'],file('{reads}/individual1.fastq.gz')),
        tuple([sample:'individual2'],file('{reads}/individual2.fastq.gz')))
    PANGENOME_READ_QC(graphs,reads,file(params.pangenome_read_qc_reuse ?: '{repo}/assets/NO_READ_QC_REUSE'),
        ['pangenome_read_qc.py','pangenome_read_alignments.py'].collect {{ file('{repo}/py_scripts/'+it) }},
        file('{repo}/r_scripts/pangenome_read_qc.R'))
}}
''')
(root/'check.config').write_text(f'''
conda.enabled=false
singularity.enabled=false
docker.enabled=false
params {{
 outdir='{root}/results'
 publish_dir_mode='copy'
 pangenome_read_qc_mapper='giraffe'
 pangenome_read_qc_reuse=''
 pangenome_read_qc_count=13
 pangenome_read_qc_seed='fixture'
 pangenome_read_qc_cpus=4
 pangenome_read_qc_memory='2 GB'
 pangenome_read_qc_graphaligner_memory='2 GB'
 pangenome_read_qc_index_cpus=2
 pangenome_read_qc_index_memory='2 GB'
 pangenome_read_qc_max_forks=2
}}
process {{ executor='local'; withName: '.*' {{ scratch=false;container=null;errorStrategy='terminate' }};
 withName: '.*PANGENOME_READ_REFERENCE' {{ memory='2 GB' }} }}
''')
