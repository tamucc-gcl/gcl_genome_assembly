"""Operation-aware read QC and same-GBZ reference-chromosome footprints."""
from array import array
from collections import Counter
import csv
import gzip
import hashlib
import itertools
import json
from pathlib import Path
import re
import platform


def merge(intervals):
    result=[]
    for start,end in sorted(intervals):
        if result and start<=result[-1][1]:result[-1]=(result[-1][0],max(end,result[-1][1]))
        else:result.append((start,end))
    return result


def size(intervals):
    return sum(b-a for a,b in merge(intervals))


def edit_intervals(tags,start,end,strand):
    if 'cs' in tags:
        text=tags['cs'];tokens=re.findall(r':\d+|\*[ACGTNacgtn]{2}|[+-][ACGTNacgtn]+',text)
        if ''.join(tokens)!=text:raise ValueError('Unsupported/malformed cs edit script')
        ops=[(t[0],int(t[1:]) if t[0]==':' else 1 if t[0]=='*' else len(t)-1) for t in tokens]
    elif 'cg' in tags:
        text=tags['cg'];tokens=re.findall(r'(\d+)([=XID])',text)
        if ''.join(n+op for n,op in tokens)!=text:raise ValueError('Need explicit =/X/I/D CIGAR for base matching')
        ops=[(op,int(n)) for n,op in tokens]
    else:raise ValueError('Mapped GAF lacks cs or explicit cg edit script')
    paired=[];matching=[];q=start;reference=0
    for op,n in ops:
        if n<=0:raise ValueError('Nonpositive edit operation')
        query=op not in ('D','-');target=op not in ('I','+')
        if query and target:
            paired.append((q,q+n))
            if op in (':','='):matching.append((q,q+n))
        if query:q+=n
        if target:reference+=n
    if q!=end:raise ValueError('Edit-script query consumption differs from GAF interval')
    if strand=='-':
        paired=[(start+end-b,start+end-a) for a,b in paired]
        matching=[(start+end-b,start+end-a) for a,b in matching]
    elif strand!='+':raise ValueError('Invalid mapped query strand')
    return merge(paired),merge(matching),reference


def table(path,rows,fields=None):
    with open(path,'w',newline='') as handle:
        w=csv.DictWriter(handle,fields or list(rows[0]),delimiter='\t',lineterminator='\n')
        w.writeheader();w.writerows(rows)


def walk_batches(text,kind='W'):
    pattern=r'([><])(\d+)' if kind=='W' else r'(\d+)([+-])(?:,|$)'
    iterator=re.finditer(pattern,text);end=0
    while True:
        batch=list(itertools.islice(iterator,100000))
        if not batch:break
        if batch[0].start()!=end or any(a.end()!=b.start() for a,b in zip(batch,batch[1:])):raise ValueError('Malformed graph walk')
        end=batch[-1].end()
        yield [int(m[2] if kind=='W' else m[1]) for m in batch]
    if not end or end!=len(text):raise ValueError('Empty/malformed graph walk')


def chromosome(name):
    name=re.sub(r'\[\d+-\d+\]$','',name)
    m=re.fullmatch(r'chr(\d+|X|Y|W|Z)(?:_\d+)?',name)
    if m:return 'chr'+m[1]
    if '+' in name:return 'reference_composite'
    return 'reference_unplaced'


def annotate(gfa,ledger,out,gbz_sha256):
    """Build sorted internal-node arrays from this GBZ export, never from OG IDs."""
    import numpy as np
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    with open(ledger) as handle:members=list(csv.DictReader(handle,delimiter='\t'))
    aliases={}
    for r in members:
        base,sep,hap=r['graph_name'].rpartition('.')
        alias=(base,hap) if sep and hap.isdigit() else (r['graph_name'],'0')
        if alias in aliases:raise ValueError('Duplicate graph alias')
        aliases[alias]=r
    references=[key for key,r in aliases.items() if r['is_reference'].lower()=='true']
    if len(references)!=1:raise ValueError('Expected exactly one audited graph reference assembly')
    ids=array('Q');lengths=array('I');labels=['no_reference_nodes'];seen=set();paths=0
    # Separate walks while streaming S records; no giant Python node dictionary.
    with open(out/'walks.tmp','w') as walks,open(gfa) as source:
        for line in source:
            if line.startswith('S\t'):
                f=line.rstrip().split('\t');n=int(f[1]);length=len(f[2])
                if n<=0 or f[2]=='*' or length<=0:raise ValueError('Expected numeric sequenced GBZ nodes')
                ids.append(n);lengths.append(length)
            elif line.startswith(('W\t','P\t')):walks.write(line)
    ids=np.asarray(ids,dtype=np.uint64);lengths=np.asarray(lengths,dtype=np.uint32)
    if not len(ids):raise ValueError('Empty graph')
    if np.any(ids[1:]<=ids[:-1]):
        order=np.argsort(ids);ids=ids[order];lengths=lengths[order]
        if np.any(ids[1:]==ids[:-1]):raise ValueError('Duplicate node IDs')
    assignments=np.zeros(len(ids),dtype=np.uint32);ambiguous=np.iinfo(np.uint32).max
    with open(out/'walks.tmp') as walks:
        for line in walks:
            f=line.rstrip().split('\t')
            if f[0]=='W':alias=tuple(f[1:3]);name=f[3];text=f[6];kind='W'
            else:
                parts=f[1].split('#',2)
                if len(parts)!=3:raise ValueError('Expected audited PanSN path')
                alias=tuple(parts[:2]);name=parts[2];text=f[2];kind='P'
            if alias not in aliases:raise ValueError('GBZ path absent from identity ledger')
            seen.add(aliases[alias]['id'])
            if alias!=references[0]:continue
            label=chromosome(name)
            if label not in labels:labels.append(label)
            code=labels.index(label);total=0
            for batch in walk_batches(text,kind):
                values=np.asarray(batch,dtype=np.uint64);ix=np.searchsorted(ids,values)
                if np.any(ix>=len(ids)) or np.any(ids[ix]!=values):raise ValueError('Reference walk uses unknown internal node')
                old=assignments[ix];assignments[ix]=np.where((old==0)|(old==code),code,ambiguous)
                total+=int(lengths[ix].sum())
            if kind=='W' and f[4]!='*' and f[5]!='*' and total!=int(f[5])-int(f[4]):raise ValueError('Reference W coordinate span mismatch')
            paths+=1
    if seen!={r['id'] for r in members} or not paths:raise ValueError('Audited members/reference paths missing from GBZ')
    np.save(out/'ids.npy',ids);np.save(out/'lengths.npy',lengths);np.save(out/'labels.npy',assignments)
    (out/'walks.tmp').unlink()
    provenance=dict(gbz_sha256=gbz_sha256,reference_assembly=aliases[references[0]]['id'],reference_paths=paths,
        nodes=len(ids),labels=labels,ambiguous_code=int(ambiguous),scope='internal IDs from exact GBZ export; reference-path chromosome labels only',
        no_reference_nodes=int(np.count_nonzero(assignments==0)),ambiguous_reference_nodes=int(np.count_nonzero(assignments==ambiguous)))
    (out/'chromosome_scope.json').write_text(json.dumps(provenance,indent=2)+'\n')
    table(out/'reference_versions.tsv',[
        dict(process='PANGENOME_READ_REFERENCE',tool='python',version=platform.python_version()),
        dict(process='PANGENOME_READ_REFERENCE',tool='numpy',version=np.__version__)])


class Footprint:
    def __init__(self,path):
        import numpy as np
        self.np=np;path=Path(path)
        self.ids=np.load(path/'ids.npy',mmap_mode='r');self.lengths=np.load(path/'lengths.npy',mmap_mode='r')
        self.labels=np.load(path/'labels.npy',mmap_mode='r');self.scope=json.loads((path/'chromosome_scope.json').read_text())

    def codes(self,text,total,start,end):
        if not 0<=start<end<=total:raise ValueError('Invalid GAF target interval')
        np=self.np;codes=set();pos=0
        for batch in walk_batches(text):
            values=np.asarray(batch,dtype=np.uint64);ix=np.searchsorted(self.ids,values)
            if np.any(ix>=len(self.ids)) or np.any(self.ids[ix]!=values):raise ValueError('GAF path contains unknown GBZ node')
            lengths=self.lengths[ix].astype(np.uint64);stops=np.cumsum(lengths)+pos
            included=(stops>start)&((stops-lengths)<end)
            codes.update(int(x) for x in self.labels[ix[included]])
            pos=int(stops[-1])
        if pos!=total:raise ValueError('GAF target length differs from exact GBZ walk')
        return codes

    def label(self,codes):
        if self.scope['ambiguous_code'] in codes:return 'ambiguous_reference_nodes'
        known=codes-{0}
        if len(known)>1:return 'multiple_reference_labels'
        return self.scope['labels'][next(iter(known))] if known else 'no_reference_nodes'


def summarize(gaf,reads_file,sample,mapper,out,annotation):
    out=Path(out);out.mkdir(parents=True,exist_ok=True);fp=Footprint(annotation)
    with open(reads_file) as handle:ledger=list(csv.DictReader(handle,delimiter='\t'))
    reads={r['read']:dict(length=int(r['length']),span=[],paired=[],matching=[],codes=set(),records=0,primary=0,secondary=0,untyped=0,mapqs=[]) for r in ledger}
    if not reads or len(reads)!=len(ledger):raise ValueError('Empty/duplicate sampled read ledger')
    opener=gzip.open if str(gaf).endswith('.gz') else open
    with opener(gaf,'rt') as handle:
        for line in handle:
            f=line.rstrip('\n').split('\t')
            if len(f)<12 and f[0] in ('@HD','@RN','@SG','@TL'):continue
            if len(f)<12 or f[0] not in reads:raise ValueError('Unknown read or malformed GAF')
            r=reads[f[0]]
            if int(f[1])!=r['length']:raise ValueError('GAF read length mismatch')
            if f[5]=='*':continue
            start,end=int(f[2]),int(f[3]);tags={x.split(':',2)[0]:x.split(':',2)[-1] for x in f[12:]}
            if not 0<=start<end<=r['length']:raise ValueError('Invalid query interval')
            paired,matching,reference=edit_intervals(tags,start,end,f[4])
            if reference!=int(f[8])-int(f[7]) or size(matching)!=int(f[9]):raise ValueError('Edit-script reference span/matches mismatch')
            r['codes'].update(fp.codes(f[5],int(f[6]),int(f[7]),int(f[8])))
            r['span'].append((start,end));r['paired'].extend(paired);r['matching'].extend(matching);r['records']+=1
            r[{'P':'primary','S':'secondary'}.get(tags.get('tp'),'untyped')]+=1
            mapq=int(f[11])
            if not 0<=mapq<=255:raise ValueError('Invalid MAPQ')
            if mapq!=255:r['mapqs'].append(mapq)
    details=[];counts=Counter()
    for name,r in reads.items():
        paired=size(r['paired']);matching=size(r['matching']);span=size(r['span'])
        label=fp.label(r['codes']) if r['records'] else 'unmapped';counts[label]+=1
        details.append(dict(read=name,length=r['length'],native_records=r['records'],native_query_span_bp=span,
            paired_query_bp=paired,matching_query_bp=matching,query_bp_not_paired=r['length']-paired,
            paired_query_fraction=paired/r['length'],matching_query_fraction=matching/r['length'],
            primary_records=r['primary'],secondary_records=r['secondary'],untyped_records=r['untyped'],
            max_available_mapq=max(r['mapqs']) if r['mapqs'] else '',reference_chromosome_footprint=label,
            has_no_reference_nodes=int(0 in r['codes'])))
    table(out/'read_qc_per_read.tsv',details)
    total=sum(r['length'] for r in reads.values())
    summary=dict(sample=sample,mapper=mapper,reads=len(reads),sampled_bp=total,mapped_reads=sum(bool(r['records']) for r in reads.values()),
        paired_query_fraction=sum(r['paired_query_bp'] for r in details)/total,
        matching_query_fraction=sum(r['matching_query_bp'] for r in details)/total,
        multi_record_reads=sum(r['records']>1 for r in reads.values()),
        reads_without_mapq=sum(bool(r['records']) and not r['mapqs'] for r in reads.values()),gbz_sha256=fp.scope['gbz_sha256'])
    for name,path in [('gaf_sha256',gaf),('read_ledger_sha256',reads_file)]:
        digest=hashlib.sha256()
        with open(path,'rb') as handle:
            for block in iter(lambda:handle.read(8*1024*1024),b''):digest.update(block)
        summary[name]=digest.hexdigest()
    table(out/'read_qc_summary.tsv',[summary])
    labels=set(fp.scope['labels'])|{'ambiguous_reference_nodes','multiple_reference_labels','unmapped'}
    table(out/'read_qc_chromosomes.tsv',[dict(sample=sample,label=label,reads=counts[label],fraction=counts[label]/len(reads)) for label in sorted(labels)])
    return summary
