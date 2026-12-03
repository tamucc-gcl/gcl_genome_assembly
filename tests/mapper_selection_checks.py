#!/usr/bin/env python3
"""Bounded native placement controls for choosing a routine HiFi QC mapper.

No truth-set accuracy extrapolation: test a deterministic small graph, preserve
all native alignments, and verify edit scripts against actual graph/read bases.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import random
import re
import subprocess
import time


def rc(s):
    return s.translate(str.maketrans('ACGTNacgtn','TGCANtgcan'))[::-1]


def walk(text):
    pieces=re.findall(r'([><])(\d+)',text)
    assert ''.join(a+b for a,b in pieces)==text,text[:100]
    return [(int(b),a=='>') for a,b in pieces]


def merge(intervals):
    result=[]
    for a,b in sorted(intervals):
        if result and a<=result[-1][1]:result[-1]=(result[-1][0],max(b,result[-1][1]))
        else:result.append((a,b))
    return result


def size(intervals):
    return sum(b-a for a,b in merge(intervals))


def table(path,rows):
    with path.open('w',newline='') as f:
        writer=csv.DictWriter(f,list(rows[0]),delimiter='\t');writer.writeheader();writer.writerows(rows)


def command(args,out,stem):
    start=time.monotonic()
    with (out/f'{stem}.stdout').open('w') as stdout,(out/f'{stem}.stderr').open('w') as stderr:
        subprocess.run([str(x) for x in args],stdout=stdout,stderr=stderr,cwd=out,check=True)
    (out/f'{stem}.command.json').write_text(json.dumps(dict(command=[str(x) for x in args],wall_seconds=time.monotonic()-start),indent=2)+'\n')


def fixture(out):
    rng=random.Random(373251)
    seq=lambda n: ''.join(rng.choices('ACGT',k=n))
    a=seq(60000);b=seq(60000)
    a=a[:40000]+a[15000:21000]+a[46000:]
    nodes={};paths={};number=0
    for chrom,dna in [('chrA',a),('chrB',b)]:
        ids=[]
        for offset in range(0,len(dna),500):
            number+=1;nodes[number]=dna[offset:offset+500];ids.append(number)
        paths[('ref','0',chrom)]=ids
        paths[('sample','1',chrom)]=ids[:]
    altered=nodes[paths[('ref','0','chrA')][50]]
    altered=altered[:250]+next(c for c in 'ACGT' if c!=altered[250])+altered[251:]
    number+=1;nodes[number]=altered
    variant=paths[('sample','1','chrA')];variant[50]=number
    for j in range(2):number+=1;nodes[number]=seq(500)
    variant[60:60]=[number-1,number]
    edges=set()
    for ids in paths.values():edges.update(zip(ids,ids[1:]))
    with (out/'truth.gfa').open('w') as f:
        f.write('H\tVN:Z:1.1\tRS:Z:ref\n')
        for node,dna in nodes.items():f.write(f'S\t{node}\t{dna}\n')
        for left,right in sorted(edges):f.write(f'L\t{left}\t+\t{right}\t+\t0M\n')
        for (sample,hap,chrom),ids in paths.items():
            dna=''.join(nodes[n] for n in ids)
            f.write(f'W\t{sample}\t{hap}\t{chrom}\t0\t{len(dna)}\t'+''.join(f'>{n}' for n in ids)+'\n')
    alt=''.join(nodes[n] for n in variant)
    truth=[]
    def add(name,dna,windows,kind='unique'):
        truth.append(dict(read=name,sequence=dna,windows=windows,kind=kind))
    def region(chrom,start,end,alt_start=None,alt_end=None):
        return [['ref','0',chrom,start,end],['sample','1',chrom,alt_start if alt_start is not None else start,alt_end if alt_end is not None else end]]
    add('exact_A',a[2000:10000],region('chrA',2000,10000))
    add('exact_B',b[3000:11000],region('chrB',3000,11000))
    add('reverse_B',rc(b[3000:11000]),region('chrB',3000,11000))
    add('alternate_SNV',alt[22000:30000],region('chrA',22000,30000))
    add('alternate_insertion',alt[27000:35000],region('chrA',27000,34000,27000,35000))
    add('repeat1_anchored',a[14000:22000],region('chrA',14000,22000))
    add('repeat2_anchored',a[39000:47000],region('chrA',39000,47000,40000,48000))
    add('repeat_ambiguous',a[15300:20300],region('chrA',15300,20300)+region('chrA',40300,45300,41300,46300),'ambiguous')
    def mutate(dna):
        chars=list(dna)
        for i in range(101,len(chars),200):chars[i]=next(c for c in 'ACGT' if c!=chars[i])
        return ''.join(chars)
    add('mutated_A',mutate(a[2000:10000]),region('chrA',2000,10000))
    add('mutated_insertion',mutate(alt[27000:35000]),region('chrA',27000,34000,27000,35000))
    add('absent',seq(8000),[],'negative')
    add('disconnected_chimera',a[2000:6000]+b[2000:6000],region('chrA',2000,6000)+region('chrB',2000,6000),'split_control')
    add('absent_tail',a[2000:8000]+seq(2000),region('chrA',2000,8000),'partial_control')
    with (out/'reads.fastq').open('w') as f:
        for r in truth:f.write('@'+r['read']+'\n'+r['sequence']+'\n+\n'+'I'*len(r['sequence'])+'\n')
    (out/'truth.json').write_text(json.dumps(truth,indent=2)+'\n')
    return truth


def graph(out):
    nodes={};paths={}
    for line in (out/'graph.gfa').read_text().splitlines():
        f=line.split('\t')
        if f[0]=='S':nodes[int(f[1])]=f[2]
        elif f[0]=='W':paths[tuple(f[1:4])]=walk(f[6])
        elif f[0]=='P':
            sample,hap,chrom=f[1].split('#')
            paths[(sample,hap,chrom)]=[(int(x[:-1]),x[-1]=='+') for x in f[2].split(',')]
    assert len(paths)==4
    return nodes,paths


def verify_record(fields,read,nodes):
    query=read['sequence'][int(fields[2]):int(fields[3])]
    if fields[4]=='-':query=rc(query)
    target=''.join(nodes[n] if forward else rc(nodes[n]) for n,forward in walk(fields[5]))
    assert len(target)==int(fields[6])
    target=target[int(fields[7]):int(fields[8])]
    tags={x.split(':',2)[0]:x.split(':',2)[-1] for x in fields[12:]}
    if 'cs' in tags:
        text=tags['cs'];tokens=re.findall(r':\d+|\*[ACGTNacgtn]{2}|[+-][ACGTNacgtn]+',text)
        assert ''.join(tokens)==text
        ops=[(t[0],int(t[1:]) if t[0]==':' else 1 if t[0]=='*' else len(t)-1,t[1:].upper()) for t in tokens]
    else:
        text=tags['cg'];tokens=re.findall(r'(\d+)([=XID])',text)
        assert ''.join(n+op for n,op in tokens)==text
        ops=[(op,int(n),'') for n,op in tokens]
    q=t=matches=0;paired=[];matching=[]
    for op,n,literal in ops:
        if op in (':','=','*','X'):
            if op in (':','='):
                assert query[q:q+n].upper()==target[t:t+n].upper()
                matching.append((q,q+n));matches+=n
            else:
                assert all(a!=b for a,b in zip(query[q:q+n].upper(),target[t:t+n].upper()))
                if op=='*':assert literal==target[t].upper()+query[q].upper()
            paired.append((q,q+n));q+=n;t+=n
        elif op in ('+','I'):
            if op=='+':assert literal==query[q:q+n].upper()
            q+=n
        else:
            if op=='-':assert literal==target[t:t+n].upper()
            t+=n
    assert q==len(query) and t==len(target) and matches==int(fields[9]),read['read']
    offset=int(fields[2]);end=int(fields[3])
    def absolute(intervals):
        return [(offset+a,offset+b) if fields[4]=='+' else (end-b,end-a) for a,b in intervals]
    return absolute(paired),absolute(matching)


def evaluate(out,truth):
    nodes,paths=graph(out);allowed={}
    for read in truth:
        ids=set()
        for sample,hap,chrom,start,end in read['windows']:
            pos=0
            for node,_ in paths[(sample,hap,chrom)]:
                stop=pos+len(nodes[node])
                if pos<end and stop>start:ids.add(node)
                pos=stop
        allowed[read['read']]=ids
    results=[]
    for mapper in ['giraffe','graphaligner']:
        reads={r['read']:dict(truth=r,paired=[],matching=[],n=0,wrong=0) for r in truth}
        with (out/f'{mapper}.gaf').open() as handle:
            for line in handle:
                fields=line.rstrip().split('\t')
                if len(fields)<12:
                    assert fields[0] in ('@HD','@RN');continue
                read=reads[fields[0]]
                if fields[5]=='*':continue
                paired,matching=verify_record(fields,read['truth'],nodes)
                read['n']+=1;read['paired'].extend(paired);read['matching'].extend(matching)
                # Every matched graph base must be in a known allowed locus.
                if any(n not in allowed[fields[0]] for n,_ in walk(fields[5])):read['wrong']+=1
        for name,r in reads.items():
            kind=r['truth']['kind'];length=len(r['truth']['sequence'])
            if kind in ('unique','ambiguous'):assert r['n']>0 and r['wrong']==0,(mapper,name,r['n'],r['wrong'])
            # Random off-graph long reads can share short incidental substrings.
            # Report those rather than declaring every emitted record a true mapping.
            results.append(dict(mapper=mapper,read=name,kind=kind,length=length,records=r['n'],
                outside_allowed_locus_records=r['wrong'],paired_bp=size(r['paired']),matching_bp=size(r['matching'])))
    table(out/'controls.tsv',results)
    (out/'acceptance.json').write_text(json.dumps(dict(status='PASS',reads_per_mapper=len(truth),
        checks=['all unique and anchored-variant/repeat controls map to allowed known loci',
                'unanchored repeat accepts either genuine repeated locus',
                'every native alignment edit script agrees with the actual read and graph bases',
                'random negative, split and absent-tail controls are reported descriptively, without a pass threshold'],
        limitations='Small deterministic implementation controls, not an independent population-level mapper accuracy benchmark.'),indent=2)+'\n')
    print((out/'acceptance.json').read_text())


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--vg',required=True)
    parser.add_argument('--graphaligner',required=True)
    args=parser.parse_args();out=args.out.resolve();out.mkdir(parents=True,exist_ok=True)
    truth=fixture(out)
    command([args.vg,'version'],out,'vg_version')
    command([args.graphaligner,'--version'],out,'graphaligner_version')
    command([args.vg,'autoindex','-g','truth.gfa','-w','lr-giraffe','-p','graph','-t','2','-M','2G','-n'],out,'index')
    command([args.vg,'convert','-f','--no-translation','graph.giraffe.gbz'],out,'export')
    (out/'graph.gfa').write_bytes((out/'export.stdout').read_bytes())
    command([args.vg,'giraffe','-Z','graph.giraffe.gbz','-d','graph.dist','-m','graph.longread.withzip.min',
             '-z','graph.longread.zipcodes','-f','reads.fastq','-b','hifi','-t','2','-o','GAF'],out,'giraffe')
    (out/'giraffe.gaf').write_bytes((out/'giraffe.stdout').read_bytes())
    command([args.graphaligner,'-g','graph.gfa','-f','reads.fastq','-a','graphaligner.gaf',
             '-x','vg','--precise-clipping','0.9','-t','2'],out,'graphaligner')
    evaluate(out,truth)
    table(out/'source_sha256.tsv',[dict(file=str(Path(__file__).name),sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())])


if __name__=='__main__':main()
