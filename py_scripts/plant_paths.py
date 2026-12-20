"""Compare both PMAT2 strand conventions with independently partitioned ONT reads."""
from pathlib import Path
import argparse
import collections
import csv
import gzip
import json
import re
import subprocess

TAGS = ('pt','mt')



def rc(s):
    return s.translate(str.maketrans('ACGTN','TGCAN'))[::-1]


def one_fasta(path):
    lines = path.read_text().splitlines()
    header = lines.pop(0) if lines else ''
    seq = ''.join(lines).upper()
    if not header.startswith('>') or not re.fullmatch('[ACGTN]+',seq):
        raise ValueError(f'Expected one nucleotide FASTA record in {path}')
    return header[1:], seq


def write_tsv(path, columns, rows):
    with path.open('w',newline='') as handle:
        writer = csv.writer(handle,delimiter='\t',lineterminator='\n')
        writer.writerow(columns.split())
        writer.writerows(rows)


def reconstruct(root, tag):
    segments,links = {},set()
    for line in (root/f'PMAT_{tag}_main.gfa').read_text().splitlines():
        r = line.split('\t')
        if r[0]=='S':
            if r[1] in segments or not re.fullmatch('[ACGTN]+',r[2].upper()):
                raise ValueError('Invalid segment '+r[1])
            segments[r[1]] = r[2].upper()
        if r[0]=='L':
            if r[5]!='0M':
                raise ValueError('Only PMAT zero-overlap links are supported')
            links.add((r[1]+r[2],r[3]+r[4]))
            links.add((r[3]+('+' if r[4]=='-' else '-'),r[1]+('+' if r[2]=='-' else '-')))
    header,original = one_fasta(root/f'PMAT_{tag}.fa')
    walk = re.findall(r'\d+[+-]',header)
    if len(walk)<3 or header!='C_'+''.join(walk) or walk[0]!=walk[-1]:
        raise ValueError('Expected one closed PMAT path with repeated terminal ID')
    ids = [s[:-1] for s in walk[:-1]]
    if set(ids)!=set(segments):
        raise ValueError('Path does not account for all main graph segments')
    named = [segments[s[:-1]] if s[-1]=='+' else rc(segments[s[:-1]]) for s in walk[:-1]]
    inverted = [rc(s) for s in named]
    header_seq, opposite_seq = ''.join(named), ''.join(inverted)
    if original not in (header_seq,opposite_seq) or header_seq==opposite_seq:
        raise ValueError('Unrecognized or indistinguishable PMAT export orientation')
    opposite = [s[:-1]+('+' if s[-1]=='-' else '-') for s in walk]
    if not any(all(p in links for p in zip(order,order[1:])) for order in (walk,opposite)):
        raise ValueError('Neither candidate follows all main graph links')
    walk_info = [(s,len(segments[s[:-1]])) for s in walk[:-1]]
    return original, header_seq, opposite_seq, walk_info


def prepare(root):
    out=Path('paths')
    out.mkdir()
    details={}
    for tag in TAGS:
        try:
            original,header,opposite,walk=reconstruct(root,tag)
            # Validate the entire set of windows before accepting a candidate.
            size=len(header)
            for _,_,_,a,b in intervals(walk):
                if all((a-turn*(size//2))%size+b-a>size for turn in (0,1)):
                    raise ValueError('Repeat span exceeds the available circular validation windows')
        except FileNotFoundError as exc:
            details[tag]={'error':f'PMAT2 did not provide {Path(exc.filename).name}'}
            continue
        except ValueError as exc:
            details[tag]={'error':str(exc)}
            continue
        for mode,s in [('header',header),('opposite',opposite),('exported',original)]:
            (out/f'{mode}_{tag}.fa').write_text(f'>{tag}\n{s}\n')
        details[tag]={'walk':walk,'export':'header' if original==header else 'opposite'}
    (out/'paths.json').write_text(json.dumps(details,indent=2)+'\n')


def intervals(walk):
    # For each join span all adjacent repeated segments to reach a nonrepeated
    # neighbour on both sides. Repeated occurrences may share the same interval.
    count=collections.Counter(s[:-1] for s,n in walk)
    n=len(walk)
    offsets=[0]
    for s,size in walk:
        offsets.append(offsets[-1]+size)
    if min(count.values())>1:
        raise ValueError('Path has no single-copy flanking segment')
    for i in range(n):
        left=right=offsets[i+1]
        a,b=i,(i+1)%n
        while count[walk[a][0][:-1]]>1:
            left-=walk[a][1]
            a=(a-1)%n
        while count[walk[b][0][:-1]]>1:
            right+=walk[b][1]
            b=(b+1)%n
        if min(walk[a][1],walk[b][1])<500:
            raise ValueError('Nonrepeated neighbour shorter than the validation flank')
        yield i+1,walk[i][0],walk[(i+1)%n][0],left-500,right+500


def word(s):
    return min(s,rc(s))


def repeated_words(refs):
    seen,repeat=set(),set()
    for s in refs.values():
        circle=s+s[:30]
        for i in range(len(s)):
            k=word(circle[i:i+31])
            if k in seen or 'N' in k:
                repeat.add(k)
            seen.add(k)
    return repeat


def check_flanks(seq, window, runs, repeated):
    for x,y in runs:
        a=max(x,window[0])
        b=min(y,window[1])
        if any(word(seq[i:i+31]) not in repeated for i in range(a,b-30)):
            return True
    return False


def score_alignment(seq,r,targets,repeat):
    if not 20<=int(r[11])<255:
        return
    start,end=int(r[7]),int(r[8])
    hits=[(a,b) for a,b in targets if start<=a and end>=b]
    if not hits:
        return
    x=start
    runs,gaps=[],[]
    cigar=next(f[5:] for f in r[12:] if f.startswith('cg:Z:'))
    for length,op in re.findall(r'(\d+)([=XID])',cigar):
        size=int(length)
        if op=='=' and size>=31:
            runs.append((x,x+size))
        if op in 'ID' and size>=50:
            gaps.append((x,x+size if op=='D' else x))
        if op!='I':
            x+=size
    if x!=end:
        raise ValueError('Unexpected minimap2 CIGAR')
    for a,b in hits:
        if any(u<b and v>=a for u,v in gaps):
            continue
        if (check_flanks(seq,(a,a+500),runs,repeat)
                and check_flanks(seq,(b-500,b),runs,repeat)):
            targets[a,b].add(r[0])


def validate(reads,sampling,threads):
    out=Path('validation')
    out.mkdir()
    expected=json.loads(sampling.read_text())['validation']
    n=bp=0
    with gzip.open(reads,'rb') as handle:
        for h in handle:
            seq=handle.readline().strip()
            if not h.startswith(b'@') or not handle.readline().startswith(b'+') or len(handle.readline().strip())!=len(seq):
                raise ValueError('Malformed validation FASTQ')
            n+=1
            bp+=len(seq)
    if (n,bp)!=(expected['reads'],expected['bp']) or n==0:
        raise ValueError('Wrong reserved read partition')
    info=json.loads(Path('paths/paths.json').read_text())
    walks={t:x['walk'] for t,x in info.items() if 'walk' in x}
    counts=collections.defaultdict(set)
    windows={t:list(intervals(walks[t])) for t in walks}
    for mode in ('opposite','header') if walks else ():
        refs={t:one_fasta(Path(f'paths/{mode}_{t}.fa'))[1] for t in walks}
        repeat=repeated_words(refs)
        for turn in (0,1):
            rotated={}
            lookup={}
            for tag,s in refs.items():
                shift=turn*(len(s)//2)
                rotated[tag]=s[shift:]+s[:shift]
                lookup[tag]={}
                for i,left,right,a,b in windows[tag]:
                    start=(a-shift)%len(s)
                    stop=start+b-a
                    if stop<=len(s):
                        lookup[tag][start,stop]=counts[mode,tag,i]
                        # Joins either side of a duplicated segment test the same window.
            Path('references.fa').write_text(''.join(f'>{k}\n{v}\n' for k,v in rotated.items()))
            cmd=['minimap2','-cx','map-ont','--eqx','--secondary=no','-t',str(threads),'references.fa',str(reads)]
            with subprocess.Popen(cmd,stdout=subprocess.PIPE,text=True) as proc:
                for line in proc.stdout:
                    r=line.rstrip().split('\t')
                    score_alignment(rotated[r[5]],r,lookup[r[5]],repeat)
                if proc.wait():
                    raise RuntimeError('ONT validation failed')
            for tag,s in refs.items():
                shift=turn*(len(s)//2)
                for i,_,_,a,b in windows[tag]:
                    x=(a-shift)%len(s)
                    if (x,x+b-a) in lookup[tag]:
                        counts[mode,tag,i].update(lookup[tag][x,x+b-a])
    result=[]
    for tag in TAGS:
        info[tag]['choice']='unresolved'
    for t,windows_t in windows.items():
        size=sum(x[1] for x in walks[t])
        for i,left,right,a,b in windows_t:
            if all((a-turn*(size//2))%size+b-a>size for turn in (0,1)):
                raise ValueError('Uncovered circular window')
            native,header=[len(counts[m,t,i]) for m in ('opposite','header')]
            status='header only' if header and not native else 'opposite only' if native and not header else 'both' if header else 'neither'
            result.append([t,i,left,right,int(i==len(windows_t)),a%size,b-a,native,header,status])
        # Require exclusive evidence at every window, including closure. A tie
        # or an unspanned repeat cannot authorize downstream nuclear filtering.
        outcomes={r[-1] for r in result if r[0]==t}
        for mode in ('header','opposite'):
            if outcomes=={mode+' only'}:
                info[t]['choice']=mode
                _,seq=one_fasta(Path(f'paths/{mode}_{t}.fa'))
                (out/f'{t}.fa').write_text(f'>{t}\n{seq}\n')
    (out/'decision.json').write_text(json.dumps(info,indent=2)+'\n')
    write_tsv(out/'junctions.tsv','target join left_id right_id closing start0 span_bp opposite_reads header_reads evidence',result)
    (out/'validation.json').write_text(json.dumps(dict(reads=n,bp=bp),indent=2)+'\n')

def compare(threads):
    """Report alignment events against Illumina-derived segments, retaining repeats."""
    out=Path('comparison')
    out.mkdir()
    summary=[]
    for tag in TAGS:
        ref=Path(f'validation/{tag}.fa')
        graphs=list(Path('graphs').glob(f'*.embplant_{tag}.gfa'))
        if not ref.exists() or not graphs:
            continue
        graph,=graphs
        seq=one_fasta(ref)[1]
        queries={}
        for line in graph.read_text().splitlines():
            r=line.split('\t')
            if r[0]=='S' and r[2]!='*':
                queries[r[1]]=r[2].upper()
        if not queries:
            continue
        Path('segments.fa').write_text(''.join(f'>{k}\n{v}\n' for k,v in queries.items()))
        cmd=['minimap2','-cx','asm10','--eqx','-t',str(threads),str(ref),'segments.fa']
        alignments=subprocess.check_output(cmd,text=True)
        covered=bytearray(len(seq))
        exact=bytearray(len(seq))
        events=collections.defaultdict(set)
        for line in alignments.splitlines():
            r=line.split('\t')
            x=int(r[7])
            query=queries[r[0]]
            y=int(r[2])
            if r[4]=='-':
                query=rc(query)
                y=len(query)-int(r[3])
            cigar=next(f[5:] for f in r[12:] if f.startswith('cg:Z:'))
            for length,op in re.findall(r'(\d+)([=XID])',cigar):
                n=int(length)
                xx=x+(n if op!='I' else 0)
                yy=y+(n if op!='D' else 0)
                if op=='=':
                    if seq[x:xx]!=query[y:yy]:
                        raise ValueError('Alignment coordinates disagree with sequence')
                    exact[x:xx]=b'\1'*n
                else:
                    events[x,xx,op,seq[x:xx] or '-',query[y:yy] or '-'].add(r[0]+r[4])
                if op!='I':
                    covered[x:xx]=b'\1'*(xx-x)
                x,y=xx,yy
            if x!=int(r[8]):
                raise ValueError('Incomplete alignment parsing')
        if not any(covered):
            continue
        write_tsv(out/f'{tag}.differences.tsv','start0 end0 op candidate illumina segments',
                  ([*key,','.join(sorted(names))] for key,names in sorted(events.items())))
        write_tsv(out/f'{tag}.unaligned.tsv','start0 end0 bp',
                  ([m.start(),m.end(),len(m[0])] for m in re.finditer(b'\0+',covered)))
        summary.append([tag,len(seq),sum(covered),sum(exact),len(seq)-sum(covered),len(events)])
    write_tsv(out/'alignment.tsv','target length aligned_bp exact_bp unaligned_bp events',summary)


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('step',choices=['prepare','validate','compare'])
    p.add_argument('--threads',type=int,default=4)
    args=p.parse_args()
    if args.step=='prepare':
        prepare(Path('gfa_result'))
    elif args.step=='validate':
        validate(Path('validation.fq.gz'),Path('sampling.json'),args.threads)
    else:
        compare(args.threads)
