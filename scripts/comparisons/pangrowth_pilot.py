"""Whole-CLIP k-mer pilot: native path spelling, explicit biological groups and native curves."""
import argparse
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
import sys
import time

COMMIT='ed36fa75b873d280a937280ec2421ae724b36424'
SOURCE_SHA='64b43670016ddec8d3510cace053db407d0028e1299ac54d7fe3bc2cb3285ee7'


def rows(path):
    with Path(path).open() as handle:return list(csv.DictReader(handle,delimiter='\t'))


def table(path,data,columns):
    with Path(path).open('w',newline='') as handle:
        w=csv.DictWriter(handle,columns,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(data)


def prepare(identities,expected,out):
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    ledger=rows(identities);known=json.loads(Path(expected).read_text());aliases={}
    for r in ledger:
        for field in ['id','sample']:
            if not re.fullmatch(r'[A-Za-z0-9_.-]+',r[field]):raise ValueError('Unsafe biological ID')
        base,dot,hap=r['graph_name'].rpartition('.')
        alias=base+'#'+hap if dot and hap.isdigit() else r['graph_name']+'#0'
        if alias in aliases:raise ValueError('Ambiguous graph identity')
        aliases[alias]=r
    members={'haplotype':sorted(r['id'] for r in ledger),'individual':sorted(set(r['sample'] for r in ledger))}
    handles={};counts={};seen=set();path=None;member=None;record_bp=0
    try:
        for unit,names in members.items():
            (out/unit).mkdir(exist_ok=True)
            for j,name in enumerate(names):
                key=(unit,name);filename=f'{unit}/{j:04d}.fasta.gz'
                handles[key]=gzip.open(out/filename,'wt',compresslevel=1)
                counts[key]=dict(grouping=unit,unit=name,fasta=filename,records=0,bp=0,non_acgt_bp=0)
        for line in sys.stdin:
            if line.startswith('>'):
                if path is not None and not record_bp:raise ValueError('Empty exported path record')
                path=line[1:].strip()
                if path in seen:raise ValueError('Duplicate exported path')
                seen.add(path);member=aliases.get('#'.join(path.split('#')[:2]));record_bp=0
                if member is None:raise ValueError('Unknown native path identity: '+path)
                for unit,column in [('haplotype','id'),('individual','sample')]:
                    key=(unit,member[column]);counts[key]['records']+=1;handles[key].write('>'+path+'\n')
            else:
                if member is None:raise ValueError('Sequence before FASTA header')
                seq=line.strip().upper()
                if not seq:continue
                if re.search(r'[^A-Z]',seq):raise ValueError('Invalid sequence characters')
                record_bp+=len(seq);ambiguous=len(seq)-sum(seq.count(b) for b in 'ACGT')
                for unit,column in [('haplotype','id'),('individual','sample')]:
                    key=(unit,member[column]);counts[key]['bp']+=len(seq);counts[key]['non_acgt_bp']+=ambiguous
                    handles[key].write(seq+'\n')
        if path is None or not record_bp:raise ValueError('Missing or empty native FASTA export')
    finally:
        for handle in handles.values():handle.close()
    if len(seen)!=known['paths']:raise ValueError('Native path count differs from accepted whole-graph Gretl evidence')
    for (unit,name),row in counts.items():
        if not row['records'] or row['bp']!=known['groupings'][unit][name]['traversed_bp']:
            raise ValueError('FASTA scope/length mismatch: '+name)
    table(out/'units.tsv',list(counts.values()),['grouping','unit','fasta','records','bp','non_acgt_bp'])
    scope=dict(scope='all accepted CLIP paths, native odgi paths -f; no regional sampling',members=members,graph_bp=known['graph_bp'],
        path_records=len(seen),source_og_sha256=known['source_og_sha256'],
        canonicalization='minimum of each ACGT k-mer and its reverse complement',
        presence='at least one occurrence within a biological group; individual FASTA contains both haplotypes as separate records',
        ambiguous_bases='non-ACGT characters break k-mers',boundaries='FASTA records remain separate; no artificial chromosome, path or haplotype joins',
        interpretation='distinct canonical k-mer counts are not distinct graph bp, read coverage or copy number')
    (out/'scope.json').write_text(json.dumps(scope,indent=2)+'\n')
    return scope


def native(binary,directory,unit,k,out,threads):
    import resource
    if not 1<=k<=31:raise ValueError('This pilot supports k=1..31')
    directory=Path(directory);out=Path(out);out.mkdir(parents=True,exist_ok=True)
    selected=[r for r in rows(directory/'units.tsv') if r['grouping']==unit]
    if not selected:raise ValueError('Empty native cohort')
    paths=[str((directory/r['fasta']).resolve(strict=True)) for r in selected]
    prefix=f'{unit}.k{k}';commands=[]
    for kind,command in [('hist',[str(binary),'hist','-k',str(k),'-t',str(threads),'-c','1',*paths])]:
        begin=time.perf_counter()
        with (out/f'{prefix}.{kind}.txt').open('w') as stdout,(out/f'{prefix}.{kind}.stderr.txt').open('w') as stderr:
            subprocess.run(command,stdout=stdout,stderr=stderr,check=True)
        commands.append(dict(mode=kind,seconds=time.perf_counter()-begin,command=command))
    hist=[int(line) for line in (out/f'{prefix}.hist.txt').read_text().splitlines()]
    if len(hist)!=len(selected) or any(n<0 for n in hist):raise ValueError('Invalid native histogram or cohort size')
    for mode in ['growth','core']:
        command=[str(binary),mode,'-h',str(out/f'{prefix}.hist.txt')];begin=time.perf_counter()
        with (out/f'{prefix}.{mode}.txt').open('w') as stdout,(out/f'{prefix}.{mode}.stderr.txt').open('w') as stderr:
            subprocess.run(command,stdout=stdout,stderr=stderr,check=True)
        commands.append(dict(mode=mode,seconds=time.perf_counter()-begin,command=command))
    (out/f'{prefix}.runtime.json').write_text(json.dumps(dict(commit=COMMIT,executable_sha256=hashlib.sha256(Path(binary).read_bytes()).hexdigest(),
        canonical=True,min_within_group_count=1,k=k,grouping=unit,groups=len(selected),
        peak_children_rss_kib=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,commands=commands),indent=2)+'\n')


def panacus_curves(path):
    lines=[line.split('\t') for line in Path(path).read_text().splitlines() if line and not line.startswith('#')]
    coverage=next(r for r in lines if r[0]=='coverage');quorum=next(r for r in lines if r[0]=='quorum')
    columns={kind:next(i for i in range(1,len(quorum)) if float(coverage[i])==1 and float(quorum[i])==q)
        for kind,q in [('growth',0),('core',1)]}
    return {kind:{int(r[0]):float(r[i]) for r in lines if r[0].isdigit() and int(r[0])>0} for kind,i in columns.items()}


def report(directory,raw,panacus,out,ks='21,31'):
    directory=Path(directory);raw=Path(raw);panacus=Path(panacus);out=Path(out);out.mkdir(parents=True,exist_ok=True)
    scope=json.loads((directory/'scope.json').read_text());denoms=json.loads((panacus/'denominators.json').read_text())
    points=[];validation=[];expected_ks={int(k) for k in ks.split(',')}
    for unit,names in scope['members'].items():
        n=len(names)
        if n!=denoms[unit]:raise ValueError('Pangrowth and Panacus biological cohorts differ')
        groups={line.split('\t')[1] for line in (panacus/f'{unit}.groups.tsv').read_text().splitlines() if line}
        if groups!=set(names):raise ValueError('Pangrowth and Panacus biological memberships differ')
        baseline=panacus_curves(panacus/f'{unit}.growth.tsv');union=baseline['growth'][n]
        if abs(union-scope['graph_bp'])>1:raise ValueError('Panacus full union differs from accepted CLIP graph; investigate unrepresented sequence/scope')
        for kind,curve in baseline.items():
            for m,value in curve.items():points.append(dict(grouping=unit,kind=kind,measurement='Panacus graph bp',cohort_size=m,value=value,
                relative_to_full_union=value/union if union else '',full_union=union))
        hist_files=sorted(raw.glob(f'{unit}.k*.hist.txt'))
        if {int(re.search(r'\.k(\d+)\.',p.name)[1]) for p in hist_files}!=expected_ks:
            raise ValueError('Missing or unexpected native k values for '+unit)
        for hist_file in hist_files:
            k=int(re.search(r'\.k(\d+)\.',hist_file.name)[1]);prefix=f'{unit}.k{k}'
            bins=[int(x) for x in hist_file.read_text().splitlines()]
            if len(bins)!=n or any(x<0 for x in bins):raise ValueError('Invalid retained native histogram')
            total=sum(bins)
            for kind in ['growth','core']:
                values={int(a):float(b) for a,b in (line.split() for line in (raw/f'{prefix}.{kind}.txt').read_text().splitlines())}
                if set(values)!=set(range(1,n+1)):raise ValueError('Missing native accumulation points')
                for m,value in values.items():
                    if kind=='growth':expected=sum(bp*(1-(math.comb(n-i,m) if n-i>=m else 0)/math.comb(n,m)) for i,bp in enumerate(bins,1))
                    else:expected=sum(bp*math.comb(i,m)/math.comb(n,m) for i,bp in enumerate(bins,1) if i>=m)
                    if abs(value-expected)>.011:raise ValueError('Native curve disagrees with histogram expectation')
                    points.append(dict(grouping=unit,kind=kind,measurement=f'Pangrowth canonical {k}-mers',cohort_size=m,value=value,
                        relative_to_full_union=value/total if total else '',full_union=total))
            validation.append(dict(grouping=unit,k=k,groups=n,union_kmers=total,status='PASS; native curves reconcile with retained histogram'))
    if not validation:raise ValueError('No native k-mer results')
    table(out/'growth_comparison.tsv',points,['grouping','kind','measurement','cohort_size','value','relative_to_full_union','full_union'])
    table(out/'validation.tsv',validation,['grouping','k','groups','union_kmers','status'])
    (out/'pilot_report.md').write_text('# K-mer Pangrowth versus Panacus pilot\n\n![Matched-scope accumulation](growth_comparison.png)\n\n'
        '[PDF](growth_comparison.pdf) · [All raw and normalized values](growth_comparison.tsv) · [Validation](validation.tsv) · '
        '[Scope and counting policy](../inputs/scope.json) · [Sequence/record ledger](../inputs/units.tsv) · [Tool build](../build/build.json)\n\n'
        'Both methods use the full accepted CLIP graph and the same audited haplotype/individual cohort. Pangrowth counts distinct canonical ACGT k-mers '
        'from native graph-path FASTA, with non-ACGT characters breaking k-mers. FASTA boundaries are preserved; individuals combine their haplotypes as separate records. '
        'Panacus counts distinct graph bp. A k-mer can span graph-node boundaries and identical sequence can collapse across graph positions, so the measurements need not agree. '
        'Counts are not converted by multiplying k-mers by k. Relative curves divide each method by its own full-cohort union; exact counts remain in the TSV. '
        'Strict core means presence in every included biological unit. Lower core in a larger group can reflect differences in the represented sequences.\n\n'
        'This pilot assesses sensitivity to k and runtime. It does not add a new production default, extrapolate to unsampled genomes, or introduce a population confidence interval. '
        'Graph clipping, missing input sequence and path fragmentation can affect both measurements; record boundaries also limit observable k-mers. '
        'Native histograms, curves, stderr, exact commands, binary identity and resource observations are retained under ../native/.\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest='command',required=True)
    s=sub.add_parser('prepare');s.add_argument('--identities',required=True);s.add_argument('--expected',required=True);s.add_argument('--out',required=True)
    s=sub.add_parser('native');s.add_argument('--binary',required=True);s.add_argument('--directory',required=True);s.add_argument('--unit',required=True);s.add_argument('--k',type=int,required=True);s.add_argument('--out',required=True);s.add_argument('--threads',type=int,default=8)
    s=sub.add_parser('report');s.add_argument('--directory',required=True);s.add_argument('--raw',required=True);s.add_argument('--panacus',required=True);s.add_argument('--out',required=True);s.add_argument('--ks',default='21,31')
    args=vars(p.parse_args());command=args.pop('command');globals()[command](**args)
