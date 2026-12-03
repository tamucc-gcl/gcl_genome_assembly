#!/usr/bin/env python3
"""Resolve audited graph/assembly inputs and optional retained full-HiFi meryl DBs."""
import argparse,csv,hashlib,json,re,shlex
from pathlib import Path


def rows(path):
    with open(path) as f:return list(csv.DictReader(f,delimiter='\t'))


def sha(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
    return h.hexdigest()


def write(path,data):
    text=json.dumps(data,indent=2)+'\n'
    if not path.exists() or path.read_text()!=text:path.write_text(text)


def prepare(a):
    if not 1<=a.k<=31 or a.window<a.k or a.quota<1:raise ValueError('Require 1<=k<=31, window>=k and positive quota')
    project=a.project.resolve(strict=True);source=a.source.resolve(strict=True)
    graph=source/'pangenome'/a.taxid;ledger=graph/'pangenome_identity.tsv'
    entry=[r for r in rows(graph/'pangenome_manifest.tsv') if r['role']=='biological_gfa' and r['graph']=='clip']
    if len(entry)!=1:raise ValueError('Expected exactly one biological CLIP GFA manifest entry')
    gfa=(graph/entry[0]['file']).resolve(strict=True)
    sharing=graph/'sharing'
    for unit in ('haplotype','individual'):
        if not (sharing/(unit+'.hist.tsv')).is_file():raise ValueError('Missing accepted Panacus histogram: '+str(sharing))
    members=rows(ledger)
    if a.focal not in {r['sample'] for r in members}:raise ValueError('Focal individual absent from audited graph cohort')
    targets=[]
    for r in members:
        options=[Path(r['fasta']),source/'assembly/final'/(r['id']+'.fasta')]
        fasta=next((p.resolve() for p in options if p.is_file()),None)
        if fasta is None or sha(fasta)!=r['sha256']:raise ValueError('Missing or changed audited assembly FASTA: '+r['id'])
        targets.append(dict(id=r['id'],sample=r['sample'],fasta=str(fasta),sha256=r['sha256'],bases=int(r['bases'])))
    trace=a.trace or source/'pipeline/pipeline_trace.txt';tasks=rows(trace) if trace.is_file() else []
    reads=[]
    for sample in sorted({r['sample'] for r in members}):
        record=dict(individual=sample,status='not_assessed',reason='No unique compatible retained full-HiFi meryl task',k=a.k)
        matching=[r for r in tasks if re.search(r'(?:^|:)BUILD_MERYL_DB \('+re.escape(sample)+r'\)$',r.get('name','')) and r['status'] in ('COMPLETED','CACHED') and r.get('exit','0')=='0']
        try:
            if len(matching)!=1:raise ValueError('Successful retained meryl task missing or ambiguous')
            directories=list((project/'work').glob(matching[0]['hash']+'*'))
            if len(directories)!=1:raise ValueError('Meryl work directory missing or ambiguous')
            task=directories[0];db=task/(sample+'.meryl');index=db/'merylIndex'
            # Shell comments are not executable text: e.g. "sample's QC reads"
            # must not make a valid retained count task look like a broken quote.
            command=(task/'.command.sh').read_text();tokens=shlex.split(command,comments=True)
            if not re.search(r'\bmeryl\s+count\b',command) or 'k='+str(a.k) not in tokens:raise ValueError('Unexpected count mode or k')
            if any(t in tokens for t in ('forward','reverse','greater-than','less-than','equal-to')):raise ValueError('Filtered/noncanonical read database')
            inputs=list(task.glob('*.fastq.gz'));full=source/'fastq/hifi'/(sample+'.fastq.gz')
            if len(inputs)!=1 or not full.is_file():raise ValueError('Cannot verify full current individual HiFi read source')
            full_sha=sha(full)
            if inputs[0].resolve()!=full.resolve() and sha(inputs[0])!=full_sha:raise ValueError('Full individual read source differs from database input')
            if not index.is_file() or not index.stat().st_size:raise ValueError('Incomplete meryl database')
            inventory=[dict(file=p.name,bytes=p.stat().st_size) for p in sorted(db.iterdir()) if p.is_file()]
            record.update(status='available',reason='',database=str(db.resolve()),index_sha256=sha(index),
                command_sha256=hashlib.sha256(command.encode()).hexdigest(),full_hifi_sha256=full_sha,inventory=inventory)
        except (ValueError,OSError) as e:record['reason']=str(e)
        reads.append(record)
    a.out.mkdir(parents=True,exist_ok=True)
    manifest=dict(gfa=str(gfa),gfa_file_sha256=sha(gfa),ledger=str(ledger.resolve()),ledger_sha256=sha(ledger),
        sharing=str(sharing.resolve()),focal=a.focal,taxid=a.taxid,window=a.window,quota=a.quota,seed=a.seed,k=a.k,targets=targets,reads=reads)
    write(a.out/'private_inputs.json',manifest)
    write(a.out/'private_params.json',dict(private_inputs=str((a.out/'private_inputs.json').resolve())))
    print('Verified assembly targets:',len(targets),'Available full-read databases:',sum(r['status']=='available' for r in reads))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('project','source','out'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--trace',type=Path);p.add_argument('--taxid',required=True);p.add_argument('--focal',required=True)
    p.add_argument('--window',type=int,default=1000);p.add_argument('--quota',type=int,default=50)
    p.add_argument('--seed',default='private-evidence-01');p.add_argument('--k',type=int,default=21)
    prepare(p.parse_args())
