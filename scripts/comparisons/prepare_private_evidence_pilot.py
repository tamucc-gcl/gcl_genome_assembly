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


def count_input(command,k):
    """Read the one canonical count command, without executing the shell script."""
    counts=[]
    for number,line in enumerate(command.replace('\\\n',' ').splitlines(),1):
        # Other valid shell commands can contain literal quoted newlines, e.g.
        # Groovy-rendered printf version records. This is a count-command reader,
        # not a shell parser: never tokenize unrelated physical lines.
        if not re.match(r'^\s*meryl\s+count(?:\s|$)',line):continue
        try:tokens=shlex.split(line,comments=True)
        except ValueError as e:raise ValueError(f'Malformed meryl count command in .command.sh at joined line {number}: {e}') from e
        counts.append(tokens[2:])
    if len(counts)!=1:raise ValueError('Expected one executable meryl count command')
    tokens=counts[0]
    if 'k='+str(k) not in tokens:raise ValueError('Unexpected read-database k')
    if len(tokens)<3 or tokens.count('output')!=1 or tokens[-2]!='output':raise ValueError('Unexpected count output command')
    operands=[t for t in tokens[:-2] if not re.fullmatch(r'(?:k|threads|memory)=\S+',t)]
    if len(operands)!=1 or not operands[0].endswith('.fastq.gz'):raise ValueError('Expected one unfiltered canonical full-HiFi count input')
    return operands[0]


def staged_read_source(task,operand):
    """Resolve Nextflow's retained staging declaration, including scratch copy mode.

    Scratch inputs are deliberately not required to survive task completion.
    Restrict recognition to Nextflow's native cp/ln commands; never eval shell.
    """
    runner=task/'.command.run'
    if runner.is_file():
        text=runner.read_text();match=re.search(r'^nxf_stage\(\) \{\s*\n(.*?)^\}',text,re.M|re.S)
        if not match:raise ValueError('Retained Nextflow staging function is missing')
        matches=[]
        for number,line in enumerate(match[1].replace('\\\n',' ').splitlines(),1):
            if not re.match(r'^\s*(?:cp|ln)\s',line):continue
            try:tokens=shlex.split(line,comments=True)
            except ValueError as e:raise ValueError(f'Malformed input staging in .command.run at staging line {number}: {e}') from e
            if len(tokens)!=4 or tokens[1] not in ('-fRL','-s'):continue
            original,dest=Path(tokens[2]),Path(tokens[3])
            if original.is_absolute() and dest==Path(operand):matches.append(original)
        if len(matches)!=1:raise ValueError('Full-HiFi input staging source missing or ambiguous: '+operand)
        return matches[0],dict(verification_method='retained_nextflow_staging',staging_record_sha256=sha(runner))
    retained=task/operand
    if not retained.is_file():raise ValueError('No retained staging record or readable full-HiFi task input: '+str(retained))
    return retained,dict(verification_method='retained_task_input')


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
            command=(task/'.command.sh').read_text();operand=count_input(command,a.k)
            original,provenance=staged_read_source(task,operand)
            full=source/'fastq/hifi'/(sample+'.fastq.gz')
            record.update(task_directory=str(task),count_input=operand,staged_source=str(original),published_hifi=str(full))
            if not original.is_file():raise ValueError('Staged original HiFi source missing: '+str(original))
            if not full.is_file():raise ValueError('Published full individual HiFi source missing: '+str(full))
            if not index.is_file() or not index.stat().st_size:raise ValueError('Incomplete meryl database')
            full_sha=sha(full)
            if original.resolve()!=full.resolve() and sha(original)!=full_sha:raise ValueError('Full individual read source differs from database input')
            inventory=[dict(file=p.name,bytes=p.stat().st_size) for p in sorted(db.iterdir()) if p.is_file()]
            record.update(status='available',reason='',database=str(db.resolve()),index_sha256=sha(index),
                command_sha256=hashlib.sha256(command.encode()).hexdigest(),full_hifi_sha256=full_sha,inventory=inventory,**provenance)
        except (ValueError,OSError) as e:record['reason']=str(e)
        reads.append(record)
    a.out.mkdir(parents=True,exist_ok=True)
    manifest=dict(gfa=str(gfa),gfa_file_sha256=sha(gfa),ledger=str(ledger.resolve()),ledger_sha256=sha(ledger),
        sharing=str(sharing.resolve()),focal=a.focal,taxid=a.taxid,window=a.window,quota=a.quota,seed=a.seed,k=a.k,targets=targets,reads=reads)
    write(a.out/'private_inputs.json',manifest)
    write(a.out/'private_params.json',dict(private_inputs=str((a.out/'private_inputs.json').resolve())))
    print('Verified assembly targets:',len(targets),'Available full-read databases:',sum(r['status']=='available' for r in reads))
    if getattr(a,'require_read_evidence',False) and any(r['status']!='available' for r in reads):
        raise ValueError('Read-evidence acceptance requires every cohort database; preparation stopped before Nextflow. '+
            '; '.join(r['individual']+': '+r['reason'] for r in reads if r['status']!='available'))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('project','source','out'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--trace',type=Path);p.add_argument('--taxid',required=True);p.add_argument('--focal',required=True)
    p.add_argument('--window',type=int,default=1000);p.add_argument('--quota',type=int,default=50)
    p.add_argument('--seed',default='private-evidence-01');p.add_argument('--k',type=int,default=21)
    p.add_argument('--require-read-evidence',action='store_true',help='Stop before native work if any cohort read database cannot be verified')
    prepare(p.parse_args())
