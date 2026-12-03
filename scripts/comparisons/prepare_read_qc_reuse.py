#!/usr/bin/env python3
"""Create an explicit, validated hand-off from the completed native mapper pilot."""
import argparse
import csv
import hashlib
import json
from pathlib import Path


def sha(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for block in iter(lambda:f.read(8*1024*1024),b''):h.update(block)
    return h.hexdigest()


def write_json(path,data):
    text=json.dumps(data,indent=2)+'\n'
    if not path.exists() or path.read_text()!=text:path.write_text(text)


def prepare(pilot,out):
    pilot=pilot.resolve(strict=True);scope=json.loads((pilot/'inputs/scope.json').read_text())
    traces=list(pilot.glob('trace-*.tsv'))
    if len(traces)!=1:raise ValueError('Supply pilot with exactly one trace file')
    with open(traces[0]) as f:trace=list(csv.DictReader(f,delimiter='\t'))
    def task(name):
        rows=[r for r in trace if r['name']==name and r['status'] in ('COMPLETED','CACHED') and r['exit']=='0']
        if len(rows)!=1:raise ValueError('Expected one successful retained task: '+name)
        matches=list((pilot/'work').glob(rows[0]['hash']+'*'))
        if len(matches)!=1:raise ValueError('Retained task directory missing/ambiguous: '+name)
        return matches[0].resolve(strict=True)
    bundle=task('MAPPER_INDEX (shared CLIP indexes and graph export)')/'bundle'
    if not (bundle/'source.gbz').is_file():raise ValueError('Retain the original pilot index bundle')
    samples={}
    for sample in scope['selected_samples']:
        sampled=task('MAPPER_SAMPLE ('+sample+')')/'sampled'
        if not (sampled/'reads.fastq').is_file():raise ValueError('Retain original sampled FASTQ: '+sample)
        samples[sample]=dict(sampled=str(sampled))
    with open(pilot/'results/mapper_pilot/comparison.tsv') as f:rows=list(csv.DictReader(f,delimiter='\t'))
    for row in rows:
        sample,mapper=row['sample'],row['mapper'];directory=pilot/'results/mapper_pilot'/row['case_directory']
        version=(directory/('vg_version.txt' if mapper=='giraffe' else 'graphaligner_version.txt')).read_text()
        if ('1.76.1' if mapper=='giraffe' else '1.0.20') not in version:raise ValueError('Unexpected pilot mapper version')
        timing=json.loads((directory/'mapping.json').read_text());command=timing['command']
        if timing['exit_code']!=0:raise ValueError('Failed pilot mapping')
        if mapper=='giraffe' and command[command.index('-b')+1]!='hifi':raise ValueError('Unexpected Giraffe preset')
        if mapper=='graphaligner' and (command[command.index('-x')+1]!='vg' or command[command.index('--precise-clipping')+1]!='0.9'):raise ValueError('Unexpected GraphAligner settings')
        if mapper in samples[sample]:raise ValueError('Duplicate pilot sample/mapper case')
        source=directory/'alignments.gaf.gz'
        samples[sample][mapper]=dict(gaf=str(source.resolve(strict=True)),sha256=sha(source),
            timing=str((directory/'mapping.json').resolve(strict=True)),reads_sha256=row['reads_sha256'],gbz_sha256=scope['gbz_sha256'])
    if any('giraffe' not in r for r in samples.values()):raise ValueError('Missing Giraffe alignment case')
    out.mkdir(parents=True,exist_ok=True)
    manifest=out/'read_qc_reuse.json'
    write_json(manifest,dict(cohorts={scope['taxid']:dict(gbz_sha256=scope['gbz_sha256'],bundle=str(bundle),
        count=scope['reads_per_sample'],seed=scope['seed'],samples=samples)}))
    params=dict(pangenome_read_qc=True,pangenome_read_qc_mapper='giraffe',pangenome_read_qc_count=scope['reads_per_sample'],
        pangenome_read_qc_seed=scope['seed'],pangenome_read_qc_reuse=str(manifest.resolve()))
    write_json(out/'read_qc_params.json',params)
    print('Parameters:',out/'read_qc_params.json')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--pilot',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
    a=p.parse_args();prepare(a.pilot,a.out)
