"""Bounded CLIP private/shared windows from audited biological carrier sets.

Window coordinates are path-traversal offsets within an exact GFA record,
not inferred source-FASTA coordinates. Distinct graph bp and sampled occurrences
are separate measurements. No alignment/k-mer evidence is generated here.
"""
import argparse
from array import array
from collections import Counter,defaultdict
import csv
import gzip
import hashlib
import heapq
import itertools
import json
from pathlib import Path
import re
import shutil

import numpy as np
from pangenome_sharing import read_hist


def rows(path):
    with open(path) as f:return list(csv.DictReader(f,delimiter='\t'))


def table(path,data,columns):
    with open(path,'w',newline='') as f:
        w=csv.DictWriter(f,columns,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(data)


def rc(seq):
    return seq.translate(str.maketrans('ACGTRYKMSWBDHVNacgtrykmswbdhvn','TGCAYRMKSWVHDBNtgcayrmkswvhdbn'))[::-1]


def batches(text,kind):
    regex=r'([><])(\d+)' if kind=='W' else r'(\d+)([+-])(?:,|$)'
    it=re.finditer(regex,text);end=0
    while True:
        part=list(itertools.islice(it,100000))
        if not part:break
        if part[0].start()!=end or any(a.end()!=b.start() for a,b in zip(part,part[1:])):raise ValueError('Malformed path walk')
        end=part[-1].end()
        yield [(int(m[2]),m[1]=='>') if kind=='W' else (int(m[1]),m[2]=='+') for m in part]
    if not end or end!=len(text):raise ValueError('Empty/malformed walk')


def path_record(line,aliases):
    f=line.rstrip('\r\n').split('\t');kind=f[0]
    if kind=='W':alias=tuple(f[1:3]);name=f[3];walk=f[6]
    else:
        fields=f[1].split('#',2)
        if len(fields)!=3:raise ValueError('Expected audited PanSN path')
        alias=tuple(fields[:2]);name=fields[2];walk=f[2]
    if alias not in aliases:raise ValueError('Path alias absent from identity ledger')
    return aliases[alias],name,walk,kind,hashlib.sha256(line.encode()).hexdigest()


def prepare(gfa,ledger,sharing,focal,out,window=1000,quota=50,seed='private-evidence-01'):
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    if window<1 or quota<1:raise ValueError('Window and quota must be positive')
    members=rows(ledger);members.sort(key=lambda r:r['id'])
    if not members or len({r['id'] for r in members})!=len(members):raise ValueError('Empty/duplicate assembly ledger')
    if len(members)>64:raise ValueError('Private evidence supports at most 64 observed haplotypes')
    samples=sorted({r['sample'] for r in members})
    if focal not in samples:raise ValueError('Focal individual is not a graph contributor')
    if len(samples)<2:raise ValueError('Cross-individual controls require at least two individuals')
    aliases={};by_id={r['id']:r for r in members};bits={r['id']:np.uint64(1<<n) for n,r in enumerate(members)}
    for r in members:
        base,dot,hap=r['graph_name'].rpartition('.')
        key=(base,hap) if dot and hap.isdigit() else (r['graph_name'],'0')
        if key in aliases:raise ValueError('Duplicate graph alias')
        aliases[key]=r['id']
    material=out/'graph.tmp.gfa'
    opener=gzip.open if str(gfa).endswith('.gz') else open
    with opener(gfa,'rb') as source,open(material,'wb') as dest:shutil.copyfileobj(source,dest)
    digest=hashlib.sha256()
    with open(material,'rb') as source:
        for block in iter(lambda:source.read(8*1024*1024),b''):digest.update(block)
    graph_sha=digest.hexdigest()
    ids=array('Q');lengths=array('I');offsets=array('Q')
    with open(material,'rb') as source,open(out/'walks.tmp','w') as walks:
        while True:
            offset=source.tell();line=source.readline()
            if not line:break
            if line.startswith(b'S\t'):
                f=line.rstrip(b'\r\n').split(b'\t');node=int(f[1]);seq=f[2]
                if node<=0 or not seq or seq==b'*':raise ValueError('Need numeric sequenced graph nodes')
                ids.append(node);lengths.append(len(seq));offsets.append(offset+2+len(f[1])+1)
            elif line.startswith((b'W\t',b'P\t')):walks.write(line.decode())
    ids=np.asarray(ids,dtype=np.uint64);lengths=np.asarray(lengths,dtype=np.uint32);offsets=np.asarray(offsets,dtype=np.uint64)
    if not len(ids):raise ValueError('Empty graph')
    if np.any(ids[1:]<=ids[:-1]):
        order=np.argsort(ids);ids=ids[order];lengths=lengths[order];offsets=offsets[order]
    if np.any(ids[1:]==ids[:-1]):raise ValueError('Duplicate graph node')
    def indices(values):
        ix=np.searchsorted(ids,values)
        if np.any(ix>=len(ids)) or np.any(ids[ix]!=values):raise ValueError('Unknown graph node in walk')
        return ix
    masks=np.zeros(len(ids),dtype=np.uint64);seen=set();records=set()
    with open(out/'walks.tmp') as walks:
        for line in walks:
            owner,name,text,kind,uid=path_record(line,aliases)
            if uid in records:raise ValueError('Duplicate exact path record')
            records.add(uid);seen.add(owner)
            for part in batches(text,kind):
                ix=indices(np.asarray([n for n,_ in part],dtype=np.uint64));masks[ix]=masks[ix]|bits[owner]
    if seen!=set(by_id):raise ValueError('Audited assembly missing from graph')
    hc=np.zeros(len(ids),dtype=np.uint8);ic=np.zeros(len(ids),dtype=np.uint8)
    pop=np.array([n.bit_count() for n in range(256)],dtype=np.uint8)
    hist_h=Counter();hist_i=Counter()
    sample_masks={s:np.uint64(sum(int(bits[r['id']]) for r in members if r['sample']==s)) for s in samples}
    for start in range(0,len(ids),1000000):
        stop=min(start+1000000,len(ids));chunk=masks[start:stop]
        h=pop[chunk.view(np.uint8).reshape(-1,8)].sum(axis=1).astype(np.uint8)
        i=np.zeros(len(chunk),dtype=np.uint8)
        for mask in sample_masks.values():i+=(chunk&mask)!=0
        hc[start:stop]=h;ic[start:stop]=i
        for label,counts,target in [('haplotype',h,hist_h),('individual',i,hist_i)]:
            for n in np.unique(counts):target[int(n)]+=int(lengths[start:stop][counts==n].sum())
    for unit,expected_n,hist in [('haplotype',len(members),hist_h),('individual',len(samples),hist_i)]:
        expected=read_hist(Path(sharing)/(unit+'.hist.tsv'),expected_n)
        if {k:hist.get(k,0) for k in range(expected_n+1)}!=expected:raise ValueError('Private carriers disagree with accepted Panacus bp histogram: '+unit)
    # Pools are bounded in memory. No interval is selected for biological priority.
    candidate=defaultdict(list);controls=defaultdict(list);eligible=Counter();run_bp=Counter()
    def offer(pool,key,row,limit):
        rank=int(hashlib.sha256((seed+'\0'+row['region_id']).encode()).hexdigest(),16)
        item=(-rank,row['region_id'],row)
        if len(pool[key])<limit:heapq.heappush(pool[key],item)
        elif item[:2]>pool[key][0][:2]:heapq.heapreplace(pool[key],item)
    def emit_run(owner,name,uid,kind,start,end,category):
        if not category:return
        run_bp[(owner,category)]+=end-start
        sequence=re.sub(r'\[\d+-\d+\]$','',name)
        for left in range(start,end-window+1,window):
            key=(owner,category);eligible[key]+=1
            region_id='Q'+hashlib.sha256((graph_sha+'\0'+owner+'\0'+uid+'\0'+str(left)+'\0'+str(left+window)+'\0'+category).encode()).hexdigest()[:24]
            row=dict(region_id=region_id,assembly=owner,individual=focal,category=category,sequence=sequence,path_name=name,
                path_record=uid,walk_start=left,walk_end=left+window,query_bp=window,control_for='')
            if category=='shared_control':offer(controls,(owner,sequence),row,3*quota)
            else:offer(candidate,key,row,quota)
    with open(out/'walks.tmp') as walks:
        for line in walks:
            owner,name,text,kind,uid=path_record(line,aliases)
            if by_id[owner]['sample']!=focal:continue
            pos=0;run_start=0;previous=None
            for part in batches(text,kind):
                ix=indices(np.asarray([n for n,_ in part],dtype=np.uint64))
                for length,h,i in zip(lengths[ix],hc[ix],ic[ix]):
                    category='haplotype_private' if h==1 else 'individual_private_multi_haplotype' if i==1 else 'shared_accessory' if 1<i<len(samples) else 'shared_control' if i==len(samples) else None
                    if category!=previous:
                        emit_run(owner,name,uid,kind,run_start,pos,previous);run_start=pos;previous=category
                    pos+=int(length)
            emit_run(owner,name,uid,kind,run_start,pos,previous)
    selected=[item[2] for key in sorted(candidate) for item in sorted(candidate[key],key=lambda x:(-x[0],x[1]))]
    matched=[];missing=[]
    strata=defaultdict(list)
    for r in selected:strata[(r['assembly'],r['sequence'])].append(r)
    for key,values in sorted(strata.items()):
        pool=[item[2] for item in sorted(controls[key],key=lambda x:(-x[0],x[1]))]
        for index,r in enumerate(values):
            if index<len(pool):
                control=dict(pool[index]);control['control_for']=r['region_id'];matched.append(control)
            else:missing.append(dict(region_id=r['region_id'],reason='No unused same-assembly/source-sequence/length shared control'))
    selected+=matched
    wanted=defaultdict(list)
    for r in selected:wanted[(r['assembly'],r['path_record'])].append(r)
    sequences={};node_covered=defaultdict(list)
    with open(material,'rb') as source,open(out/'walks.tmp') as walks:
        for line in walks:
            owner,name,text,kind,uid=path_record(line,aliases);targets=wanted.get((owner,uid))
            if not targets:continue
            targets=sorted(targets,key=lambda r:r['walk_start']);parts={r['region_id']:[] for r in targets};pos=0;cursor=0
            if any(a['walk_end']>b['walk_start'] for a,b in zip(targets,targets[1:])):raise ValueError('Selected windows unexpectedly overlap within one path record')
            for batch in batches(text,kind):
                ix=indices(np.asarray([n for n,_ in batch],dtype=np.uint64))
                for (node,forward),idx in zip(batch,ix):
                    length=int(lengths[idx]);end=pos+length
                    while cursor<len(targets) and targets[cursor]['walk_end']<=pos:cursor+=1
                    right=cursor
                    while right<len(targets) and targets[right]['walk_start']<end:right+=1
                    overlapping=targets[cursor:right]
                    if overlapping:
                        source.seek(int(offsets[idx]));seq=source.read(length).decode()
                        if not forward:seq=rc(seq)
                        for r in overlapping:
                            a=max(pos,r['walk_start'])-pos;b=min(end,r['walk_end'])-pos
                            parts[r['region_id']].append(seq[a:b])
                            # Distinct selected graph bp are independent of path orientation/copy count.
                            node_covered[node].append((a,b) if forward else (length-b,length-a))
                    pos=end
            for r in targets:
                seq=''.join(parts[r['region_id']])
                if len(seq)!=window:raise ValueError('Extracted sequence/coordinate length mismatch')
                sequences[r['region_id']]=seq
    with open(out/'queries.fasta','w') as f:
        for r in selected:
            seq=sequences[r['region_id']];r['sequence_sha256']=hashlib.sha256(seq.encode()).hexdigest()
            r['gc_fraction']=(seq.upper().count('G')+seq.upper().count('C'))/len(seq)
            f.write('>'+r['region_id']+'\n'+seq+'\n')
    table(out/'regions.tsv',selected,['region_id','assembly','individual','category','sequence','path_name','path_record','walk_start','walk_end','query_bp','control_for','sequence_sha256','gc_fraction'])
    table(out/'missing_controls.tsv',missing,['region_id','reason'])
    for member in members:
        if member['sample']==focal:
            for category in ('haplotype_private','individual_private_multi_haplotype','shared_accessory','shared_control'):
                eligible[(member['id'],category)]+=0
    table(out/'sampling_scope.tsv',[dict(assembly=key[0],category=key[1],eligible_windows=n,
        eligible_run_traversal_bp=run_bp[key],selected_windows=sum(r['assembly']==key[0] and r['category']==key[1] for r in selected)) for key,n in sorted(eligible.items())],
        ['assembly','category','eligible_windows','eligible_run_traversal_bp','selected_windows'])
    distinct=0
    for intervals in node_covered.values():
        end=-1
        for a,b in sorted(intervals):distinct+=max(0,b-max(a,end));end=max(end,b)
    scope=dict(status='completed' if selected else 'no_eligible_windows',graph_role='biological_clip',graph_gfa_sha256=graph_sha,individuals=len(samples),haplotypes=len(members),
        focal=focal,window_bp=window,quota_per_assembly_class=quota,seed=seed,
        membership_definition='H=1: haplotype-private; I=1,H>=2: individual-private across multiple haplotypes; 1<I<N: shared accessory; I=N: observed-individual core control',
        graph_distinct_bp=int(lengths.sum()),graph_haplotype_private_bp=hist_h.get(1,0),graph_individual_private_bp=hist_i.get(1,0),
        graph_individual_private_multi_haplotype_bp=hist_i.get(1,0)-hist_h.get(1,0),
        graph_shared_accessory_bp=sum(hist_i.get(i,0) for i in range(2,len(samples))),
        sampled_windows=len(selected),sampled_occurrence_bp=len(selected)*window,sampled_distinct_graph_bp=distinct,
        missing_controls=len(missing),panacus_histograms='PASS',coordinate_system='0-based half-open traversal offsets within exact GFA path record; not source FASTA coordinates',
        limitations='Bounded hash-selected windows; short runs/remainders and FULL-only/clipped-out sequence not assessed. K-mer evidence is unphased constituent-sequence support, not locus/adjacency validation.')
    (out/'private_scope.json').write_text(json.dumps(scope,indent=2)+'\n')
    table(out/'haplotype_availability.tsv',[dict(individual=s,observed_haplotypes=sum(r['sample']==s for r in members)) for s in samples],['individual','observed_haplotypes'])
    (out/'walks.tmp').unlink();material.unlink()
    return scope


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('gfa','ledger','sharing','out'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--focal',required=True);p.add_argument('--window',type=int,default=1000);p.add_argument('--quota',type=int,default=50);p.add_argument('--seed',default='private-evidence-01')
    a=p.parse_args();prepare(a.gfa,a.ledger,a.sharing,a.focal,a.out,a.window,a.quota,a.seed)
