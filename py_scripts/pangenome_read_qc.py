#!/usr/bin/env python3
"""Production sampled HiFi read-to-graph QC preparation and native execution."""
import argparse
import csv
import gzip
import hashlib
import heapq
import json
import os
from pathlib import Path
import re
import sqlite3
import subprocess
import shutil
import time
from types import SimpleNamespace
from pangenome_read_alignments import annotate, summarize


def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def write_json(path, data):
    Path(path).write_text(json.dumps(data, indent=2) + '\n')


def table(path, rows, fields):
    with open(path, 'w', newline='') as handle:
        writer = csv.DictWriter(handle, fields, delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)


def fastq(path):
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rt') as handle:
        while True:
            header = handle.readline()
            if not header:
                break
            seq, plus, qual = (handle.readline().rstrip('\r\n') for _ in range(3))
            if not header.startswith('@') or not plus.startswith('+') or not seq or len(seq) != len(qual):
                raise ValueError('Invalid four-line FASTQ record')
            name = header[1:].split()[0]
            if not name or any(c.isspace() for c in seq + qual):
                raise ValueError('Invalid FASTQ name, sequence or quality')
            yield name, seq, qual


def sample_reads(args):
    if args.count < 1:
        raise ValueError('Read count must be positive')
    args.out.mkdir(parents=True, exist_ok=True)
    database = args.out / 'seen.sqlite'
    connection = sqlite3.connect(database)
    connection.execute('create table names (name text primary key)')
    selected, count, bases = [], 0, 0
    try:
        for name, seq, qual in fastq(args.reads):
            connection.execute('insert into names values (?)', (name,))
            rank = int.from_bytes(hashlib.sha256(f'{args.seed}\0{name}'.encode()).digest(), 'big')
            item = (-rank, name, seq, qual)
            if len(selected) < args.count:
                heapq.heappush(selected, item)
            elif item > selected[0]:
                heapq.heapreplace(selected, item)
            count += 1
            bases += len(seq)
        connection.commit()
    finally:
        connection.close()
        database.unlink()
    if count < args.count:
        raise ValueError(f'Only {count} reads available; requested {args.count}')
    selected.sort(key=lambda x: (-x[0], x[1]))
    with open(args.out / 'reads.fastq', 'w') as handle:
        for _, name, seq, qual in selected:
            handle.write(f'@{name}\n{seq}\n+\n{qual}\n')
    table(args.out / 'reads.tsv', [dict(read=name, length=len(seq)) for _, name, seq, _ in selected], ['read', 'length'])
    write_json(args.out / 'sampling.json', dict(sample=args.sample, read_type='HiFi', seed=args.seed,
        method='smallest SHA256(seed NUL read_id), whole-file scan, without replacement',
        source=str(args.reads.resolve()), source_sha256=sha(args.reads), available_reads=count,
        available_bp=bases, sampled_reads=len(selected), sampled_bp=sum(len(x[2]) for x in selected),
        reads_sha256=sha(args.out / 'reads.fastq')))


def measure(args):
    """Linux wait4 measures the command and descendants, with no other active children."""
    command = args.argv[1:] if args.argv[:1] == ['--'] else args.argv
    if not command:
        raise ValueError('No command to measure')
    start = time.monotonic()
    with open(args.stdout, 'wb') as output, open(args.stderr, 'wb') as error:
        child = subprocess.Popen(command, stdout=output, stderr=error)
        _, status, usage = os.wait4(child.pid, 0)
        code = os.waitstatus_to_exitcode(status)
        child.returncode = code
    write_json(args.out, dict(command=command, wall_seconds=time.monotonic() - start,
        cpu_seconds=usage.ru_utime + usage.ru_stime, peak_rss_kib=usage.ru_maxrss,
        exit_code=code, hostname=os.uname().nodename))
    if code:
        raise SystemExit(code if code > 0 else 128 - code)


def measured(command,folder,stem,stdout=None):
    measure(SimpleNamespace(argv=command,stdout=str(stdout or folder/(stem+'.stdout')),
        stderr=str(folder/(stem+'.stderr')),out=folder/(stem+'.json')))


def plan(args):
    with open(args.ledger) as handle:members=list(csv.DictReader(handle,delimiter='\t'))
    if not members or any(r['taxid']!=str(args.taxid) for r in members):raise ValueError('Invalid graph cohort ledger')
    sources=json.loads(Path(args.sources).read_text());by_sample={}
    for row in sources:
        if row['sample'] in by_sample:raise ValueError('Duplicate individual HiFi inputs')
        by_sample[row['sample']]=row['reads']
    if args.count<1 or not re.fullmatch(r'[A-Za-z0-9_.-]+',args.seed):raise ValueError('Invalid read count/seed')
    digest=sha(args.gbz)
    samples=sorted({r['sample'] for r in members});cases=[];status=[]
    for sample in samples:
        if not re.fullmatch(r'[A-Za-z0-9_.-]+',sample):raise ValueError('Unsafe sample name')
        source=by_sample.get(sample)
        status.append(dict(sample=sample,status='ready' if source else 'skipped',reason='' if source else 'No full-individual HiFi FASTQ; no Hi-C/shotgun substitution'))
        if source:
            cases.append(dict(sample=sample,reads=str(source)))
    args.out.mkdir(parents=True,exist_ok=True)
    table(args.out/'read_qc_status.tsv',status,['sample','status','reason'])
    write_json(args.out/'read_qc_scope.json',dict(taxid=str(args.taxid),graph_role='biological_clip',gbz_sha256=digest,
        mapper=args.mapper,count=args.count,seed=args.seed,cases=cases,
        contributors=samples,status='completed' if len(cases)==len(samples) else 'partial' if cases else 'skipped'))


def index(args):
    scope=json.loads(args.scope.read_text());args.out.mkdir(parents=True,exist_ok=True)
    if sha(args.gbz)!=scope['gbz_sha256']:raise ValueError('Graph changed after read-QC plan')
    shutil.copyfile(args.gbz,args.out/'source.gbz')
    if scope['mapper']=='giraffe':
        tmp=args.out/'tmp';tmp.mkdir()
        measured(['vg','autoindex','-G',str(args.out/'source.gbz'),'-w','lr-giraffe','-p',str(args.out/'graph'),
            '-t',str(args.threads),'-M',args.target_mem,'-T',str(tmp)],args.out,'index')
        if list(args.out.glob('graph*.gbz')):raise ValueError('Indexing substituted the supplied GBZ')
        shutil.rmtree(tmp)
    else:write_json(args.out/'index.json',dict(status='not_required',reason='GraphAligner minimizer preparation occurs per mapping task'))
    measured(['vg','convert','-f','--no-translation','-t',str(args.threads),str(args.out/'source.gbz')],args.out,'export',args.out/'graph.gfa')
    (args.out/'vg_version.txt').write_text(subprocess.check_output(['vg','version'],text=True))
    if sha(args.out/'source.gbz')!=scope['gbz_sha256']:raise ValueError('Prepared GBZ hash mismatch')
    names=['source.gbz','graph.gfa']
    if scope['mapper']=='giraffe':names+=['graph.dist','graph.longread.withzip.min','graph.longread.zipcodes']
    (args.out/'sha256.tsv').write_text(''.join(sha(args.out/name)+'  '+name+'\n' for name in names))
    if (args.out/'graph.dist').exists():(args.out/'graph.dist').chmod(0o444)


def align(args):
    args.out.mkdir(parents=True,exist_ok=True);scope=json.loads(args.scope.read_text())
    if args.sample not in {row['sample'] for row in scope['cases']}:
        raise ValueError('Read sample is outside the graph cohort')
    reads=json.loads((args.reads/'sampling.json').read_text())
    if reads['sample'] != args.sample or sha(args.reads/'reads.fastq') != reads['reads_sha256']:
        raise ValueError('Sampled read identity mismatch')
    threads=args.threads-2
    if threads<1:raise ValueError('Allocate at least three CPUs (including two IO threads)')
    gaf=args.out/'alignments.gaf'
    if scope['mapper']=='giraffe':
        cmd=['vg','giraffe','-Z',str(args.bundle/'source.gbz'),'-d',str(args.bundle/'graph.dist'),'-m',str(args.bundle/'graph.longread.withzip.min'),
            '-z',str(args.bundle/'graph.longread.zipcodes'),'-f',str(args.reads/'reads.fastq'),'-b','hifi','-t',str(threads),'-o','GAF']
        stdout=gaf
    else:
        cmd=['GraphAligner','-g',str(args.bundle/'graph.gfa'),'-f',str(args.reads/'reads.fastq'),'-a',str(gaf),'-x','vg','--precise-clipping','0.9','-t',str(threads)]
        stdout=None
    measured(cmd,args.out,'mapping',stdout)
    with open(gaf,'rb') as source,gzip.open(args.out/'alignments.gaf.gz','wb') as dest:shutil.copyfileobj(source,dest)
    gaf.unlink()
    (args.out/'mapper_version.txt').write_text(subprocess.check_output(['vg','version'] if scope['mapper']=='giraffe' else ['GraphAligner','--version'],text=True))
    shutil.copyfile(args.reads/'sampling.json',args.out/'sampling.json')
    shutil.copyfile(args.reads/'reads.tsv',args.out/'reads.tsv')


def main():
    parser=argparse.ArgumentParser(description=__doc__);sub=parser.add_subparsers(dest='command',required=True)
    p=sub.add_parser('plan')
    for name in ('taxid','mapper','seed'):p.add_argument('--'+name,required=True)
    for name in ('ledger','sources','gbz','out'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--count',type=int,required=True)
    p=sub.add_parser('index')
    for name in ('scope','gbz','out'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--threads',type=int,required=True);p.add_argument('--target-mem',required=True)
    p=sub.add_parser('sample')
    for name in ('reads','out'):p.add_argument('--'+name,type=Path,required=True)
    for name in ('sample','seed'):p.add_argument('--'+name,required=True)
    p.add_argument('--count',type=int,required=True)
    p=sub.add_parser('align')
    for name in ('scope','reads','bundle','out'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--sample',required=True);p.add_argument('--threads',type=int,required=True)
    p=sub.add_parser('annotate')
    for name in ('gfa','ledger','out'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--gbz-sha256',required=True)
    p=sub.add_parser('summarize')
    for name in ('gaf','reads','out','annotation'):p.add_argument('--'+name,type=Path,required=True)
    for name in ('sample','mapper'):p.add_argument('--'+name,required=True)
    args=parser.parse_args()
    if args.command=='annotate':annotate(args.gfa,args.ledger,args.out,args.gbz_sha256)
    elif args.command=='summarize':summarize(args.gaf,args.reads,args.sample,args.mapper,args.out,args.annotation)
    else:dict(plan=plan,index=index,sample=sample_reads,align=align)[args.command](args)


if __name__=='__main__':main()


