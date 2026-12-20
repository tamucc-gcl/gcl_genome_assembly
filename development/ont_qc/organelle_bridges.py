"""Describe ONT paths in two GetOrganelle selected graphs. No sequence edits."""
import csv
import gzip
import json
import re
import sys
from collections import defaultdict, Counter
from pathlib import Path

TARGETS = {'pt':'Plastid', 'mt':'Mitochondrion'}
SIZES = (3,5,7,9)
FLANK = 250
K = 31
OUT = Path('support')
COMP = str.maketrans('ACGTN', 'TGCAN')

def rc(s):
    return s.translate(COMP)[::-1]

def flip(p):
    return tuple(s[:-1]+('+' if s[-1]=='-' else '-') for s in reversed(p))

def canonical(p):
    return min(p,flip(p))

def windows(path,n,circular):
    if circular:
        path = (path * (2+n//len(path)))[:len(path)+n-1]
    for i in range(len(path)-n+1):
        yield canonical(path[i:i+n])

def table(name,header,rows):
    with (OUT/name).open('w',newline='') as h:
        w=csv.writer(h,delimiter='\t',lineterminator='\n')
        w.writerow(header.split())
        w.writerows(rows)

def read_graph(folder,tag):
    graph, = folder.glob('*.selected_graph.gfa')
    seq,overlaps={},{}
    with graph.open() as f:
        for line in f:
            r=line.rstrip().split('\t')
            if r[0]=='S':
                if r[1]+'+' in seq or not re.fullmatch('[ACGTN]+',r[2].upper()):
                    raise ValueError('Invalid GFA segment '+r[1])
                seq[r[1]+'+']=r[2].upper()
                seq[r[1]+'-']=rc(r[2].upper())
            if r[0]=='L':
                if not re.fullmatch(r'\d+M',r[5]):
                    raise ValueError('Expected exact GFA overlaps')
                edge=(r[1]+r[2],r[3]+r[4])
                n=int(r[5][:-1])
                for key in (edge,flip(edge)):
                    if overlaps.setdefault(key,n)!=n:
                        raise ValueError('Conflicting overlap')
    for (u,v),n in overlaps.items():
        if n>=min(len(seq[u]),len(seq[v])) or (n and seq[u][-n:]!=seq[v][:n]):
            raise ValueError(f'Incorrect overlap {u} {v}')
    if not seq or not overlaps:
        raise ValueError('Expected a nonempty linked graph for '+tag)
    return seq,overlaps

def write_graph(graphs):
    with open('combined.gfa','w') as h:
        for tag,(seq,ov) in graphs.items():
            for u,s in seq.items():
                if u.endswith('+'):
                    print('S',tag+'_'+u[:-1],s,sep='\t',file=h)
            for (u,v),n in ov.items():
                if (u,v)==canonical((u,v)):
                    print('L',tag+'_'+u[:-1],u[-1],tag+'_'+v[:-1],v[-1],str(n)+'M',sep='\t',file=h)

def spell(p,seq,ov):
    return seq[p[0]]+''.join(seq[b][ov[a,b]:] for a,b in zip(p,p[1:]))

def candidates(folder,seq,ov):
    result={}
    for f in sorted(folder.glob('*.path_sequence.fasta')):
        records=[]
        for record in f.read_text().split('>')[1:]:
            header,*lines=record.splitlines()
            dna=''.join(lines).upper()
            circular=header.endswith('(circular)')
            p=tuple(header.split('--')[-1].replace('(circular)','').split(','))
            expected=spell(p,seq,ov)
            if circular:
                expected=expected[:len(expected)-ov[p[-1],p[0]]]
            if len(dna)!=len(expected) or (dna!=expected and not (circular and dna in expected*2)):
                raise ValueError('Candidate sequence does not match graph walk '+f.name)
            records.append((p,circular))
        if not records:
            raise ValueError('Empty candidate '+f.name)
        result[f.name]=records
    if not result:
        raise ValueError('No path files in '+str(folder))
    return result

def signatures(paths,n):
    return {name:frozenset(w for p,c in records for w in windows(p,n,c))
            for name,records in paths.items()}

def unique_kmers(graphs):
    seen=set()
    repeats=set()
    for seq,ov in graphs.values():
        for name,s in seq.items():
            if name.endswith('-'):
                continue
            for i in range(len(s)-K+1):
                key=s[i:i+K]
                if 'N' in key:
                    continue
                key=min(key,rc(key))
                if key in seen:
                    repeats.add(key)
                seen.add(key)
    return seen-repeats

def exact_anchor(s,lo,hi,runs,unique):
    for x,y in runs:
        if x>=hi:break
        for i in range(max(lo,x),min(hi,y)-K+1):
            word=s[i:i+K]
            if min(word,rc(word)) in unique:
                return True
    return False

def score(graphs,unique,*,edges=False,gaf='reads.gaf'):
    observed={k:defaultdict(set) for k in graphs}
    qc=Counter()
    sizes=(2,)+SIZES if edges else SIZES
    with (gzip.open(gaf,'rt') if gaf.endswith('.gz') else open(gaf)) as f:
        for row in f:
            r=row.rstrip().split('\t')
            qc['alignments']+=1
            if not 20<=int(r[11])<255:
                qc['low_or_unknown_mapq']+=1
                continue
            if r[5].count('<')+r[5].count('>')<sizes[0]:
                if edges:
                    qc['single_segment']+=1
                    continue
                qc['under_three_segments']+=1
                continue
            raw=re.findall(r'([<>])([^<>]+)',r[5])
            tag, = {part.split('_',1)[0] for _,part in raw}
            p=tuple(part.split('_',1)[1]+('+' if sense=='>' else '-') for sense,part in raw)
            seq,ov=graphs[tag]
            # GAF path coordinates count each k-mer overlap once.
            starts=[0]
            for a,b in zip(p,p[1:]):
                starts.append(starts[-1]+len(seq[a])-ov[a,b])
            if starts[-1]+len(seq[p[-1]])!=int(r[6]):
                raise ValueError('GAF length differs from spelled walk')
            first,last=int(r[7]),int(r[8])
            cig=next(x[5:] for x in r[12:] if x.startswith('cg:Z:'))
            runs=[]
            gaps=[]
            x=first
            for size,op in re.findall(r'(\d+)([=XID])',cig):
                n=int(size)
                if op=='=' and n>=K:runs.append((x,x+n))
                if op in 'ID' and n>=50:gaps.append((x,x+n if op=='D' else x))
                if op!='I':x+=n
            if x!=last:
                raise ValueError('Unexpected GraphAligner CIGAR or coordinates')
            s=spell(p,seq,ov)
            evidence=set()
            for i in range(len(p)-sizes[0]+1):
                # For k=2 the interval is the overlap. For k>=3 it is the internal walk.
                lo=starts[i+1]
                if first>lo-FLANK:continue
                if not exact_anchor(s,lo-FLANK,lo,runs,unique):continue
                for k in sizes:
                    j=i+k-1
                    if j>=len(p):break
                    hi=starts[j-1]+len(seq[p[j-1]])
                    if last<hi+FLANK:break
                    if any(a<hi+FLANK and b>=lo-FLANK for a,b in gaps):break
                    if exact_anchor(s,hi,hi+FLANK,runs,unique):
                        evidence.add(canonical(p[i:j+1]))
            if evidence:
                if any(len(w)>2 for w in evidence):
                    qc[tag+'_spanning_alignments']+=1
                if edges and any(len(w)==2 for w in evidence):
                    qc[tag+'_link_alignments']+=1
                for w in evidence:observed[tag][w].add(r[0])
    return observed,qc

def report(graphs,observed,qc):
    OUT.mkdir(exist_ok=True)
    lines=['# ONT support for organelle paths','',
           'Reads were aligned to the two organelle graphs together. '
           'Evidence requires both sides of a repeat in the same alignment. '
           'Zero reads can reflect inadequate spanning depth or ambiguous sequence.','',
           '| Target | Candidate files | Distinct edge sets | Variable three-segment routes with support | Reads spanning a variable route |',
           '|---|---:|---:|---:|---:|']
    details=[]
    routes=[]
    groups=[]
    shared=[]
    levels=[]
    walks_by_id=[]
    for tag,(seq,ov) in graphs.items():
        label=TARGETS[tag]
        files=candidates(Path('go_embplant_'+tag),seq,ov)
        edges=len(set(signatures(files,2).values()))
        seen=observed[tag]
        details+=['',f'## {label}','','| Flank → repeat → flank | Central segment (bp) | Files containing route | Spanning reads |',
                  '|---|---:|---:|---:|']
        for k in SIZES:
            sets=signatures(files,k)
            allsets=set(sets.values())
            freq=Counter(w for sig in sets.values() for w in sig)
            variable={w for w,f in freq.items() if f<len(files)}
            supported={w for w in variable if seen.get(w)}
            ids=sorted(set().union(*(seen[w] for w in supported)))
            levels.append([tag,k,len(allsets),len(variable),len(supported),len(ids),
                           len({s & supported for s in allsets})])
            if k==3:
                lines.append(f'| {label} | {len(files)} | {edges} | {len(supported)} / {len(variable)} | {len(ids)} |')
            assign={w:f'{tag}.{k}.{i:03}' for i,w in enumerate(sorted(set(freq)|{w for w in seen if len(w)==k}),1)}
            for w,idx in assign.items():
                n=len(seen.get(w,()))
                state='outside_candidates' if w not in freq else 'shared' if freq[w]==len(files) else 'variable'
                routes.append([tag,k,idx,','.join(w),state,freq[w],n])
                if k==3 and state!='shared':
                    details.append(f"| {' → '.join(w)} | {len(seq[w[1]]):,} | {freq[w]} | {n} |")
                for read in seen.get(w,()):
                    walks_by_id.append((read,idx))
                if tag=='mt' and k==3 and w in freq:
                    s=spell(w,seq,ov)
                    for u,other in graphs['pt'][0].items():
                        if s==other:
                            shared.append([idx,','.join(w),u,len(other),freq[w]])
            for name,sig in sets.items():
                groups.append([tag,name,k,','.join(sorted(assign[w] for w in sig & variable)),
                               ','.join(sorted(assign[w] for w in sig & supported))])
    table('routes.tsv','target segments route_id walk type candidate_files spanning_reads',routes)
    table('candidates.tsv','target candidate segments variable_routes observed_variable_routes',groups)
    table('resolution.tsv','target segments distinct_sets variable_routes observed_variable_routes distinct_reads observed_sets',levels)
    table('shared.tsv','mt_route_id mt_walk pt_segment exact_bp mt_files',shared)
    # Stay in the task work directory, no read identifiers in the review package.
    with gzip.open('supporting_reads.tsv.gz','wt') as f:
        f.write('read\troute_id\n')
        for read,idx in sorted(walks_by_id):
            f.write(f'{read}\t{idx}\n')
    (OUT/'qc.json').write_text(json.dumps(qc,indent=2)+'\n')
    if shared:
        lines+=['','**Shared sequence.** The graphs share exact sequence across organelles. '
                'Read matches confined to such sequence cannot determine its origin. See [shared walks](shared.tsv).']
    lines+=details+['','## Evidence and interpretation','',
        'A walk and its reverse complement are counted together. Each read counts once per walk. '
        'Reads may support multiple overlapping walks, so counts across rows cannot be added. '
        'Multiple routes may coexist. A locally supported route does not validate an entire molecule.',
        '', 'GraphAligner in de Bruijn graph mode. Exploratory filters require MAPQ ≥20, at least 250 bp '
        'on both sides of the full internal walk, one exactly matched graph-unique 31-mer in each flank, '
        'and no insertion or deletion of 50 bp or more across the interval. Uniqueness is relative to '
        'the two selected graphs only. Nuclear copies have not been excluded.',
        '', '[All routes](routes.tsv) · [Candidate membership](candidates.tsv) · [Longer contexts](resolution.tsv) · [Alignment counts](qc.json)',
        '', 'Longer contexts use 5, 7 and 9 consecutive segments. Observed sets count distinct candidate '
        'signatures after restricting to routes with at least one spanning read. These are descriptive counts, '
        'not abundance estimates or automatic assembly choices.']
    (OUT/'report.md').write_text('\n'.join(lines)+'\n')

if __name__=='__main__':
    graphs={tag:read_graph(Path('go_embplant_'+tag),tag) for tag in TARGETS}
    if sys.argv[1]=='prepare':
        write_graph(graphs)
    elif sys.argv[1]=='summarize':
        report(graphs,*score(graphs,unique_kmers(graphs)))
    else:
        sys.exit('Expected prepare or summarize')
