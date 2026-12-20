"""Check candidate sequence representation, independently of graph topology."""
import sys
import subprocess
from pathlib import Path
from collections import defaultdict
from evaluate_organelles import fasta, paf, span, table

def check(threads):
    out=Path('comparison')
    out.mkdir(exist_ok=True)
    pm=Path('pmat/gfa_result')
    rows=[]
    report=['# PMAT2 with hifiasm-corrected ONT reads','',
            '| Target | PMAT2 records | Bases | PMAT2 span aligned by GetOrganelle segments | GetOrganelle segment span aligned | Span aligned by reserved ONT reads |',
            '|---|---:|---:|---:|---:|---:|']
    for tag,label in [('pt','Plastid'), ('mt','Mitochondrion')]:
        graph,=Path('go_embplant_'+tag).glob('*.selected_graph.gfa')
        ref=pm/f'PMAT_{tag}.fa'
        queries=Path(tag+'.fa')
        seg_bp=0
        with queries.open('w') as fh, graph.open() as g:
            for line in g:
                r=line.rstrip().split('\t')
                if r[0]=='S' and r[2]!='*':
                    fh.write(f'>{r[1]}\n{r[2]}\n')
                    seg_bp+=len(r[2])
        if not seg_bp:
            raise ValueError(f'No graph segment sequences for {tag}')
        if not ref.exists() or not ref.stat().st_size:
            state='graph_only' if any(p.stat().st_size for p in pm.glob(f'PMAT_{tag}_*.gfa')) else 'no_path'
            rows.append([tag,state,0,0,seg_bp,'NA','NA','NA','NA'])
            report.append(f'| {label} | {state} | 0 | NA | NA | NA |')
            continue
        records=fasta(ref)
        bp=sum(map(len,records.values()))
        reads=defaultdict(list)
        names=set()
        for read,target,a,b,_,_ in paf(ref,'validation.fq.gz','map-ont',threads):
            reads[target].append((a,b))
            names.add(read)
        # Align each segment once in one batch. Keep secondary matches to repeated PMAT2 regions.
        cmd=['minimap2','-t',str(threads),'-x','asm10','-c',str(ref),str(queries)]
        result=subprocess.run(cmd,stdout=subprocess.PIPE,text=True,check=True)
        on_pm=defaultdict(list)
        on_go=defaultdict(list)
        for line in result.stdout.splitlines():
            r=line.split('\t')
            on_pm[r[5]].append((int(r[7]),int(r[8])))
            on_go[r[0]].append((int(r[2]),int(r[3])))
        x,y,z=(sum(span(w) for w in group.values()) for group in (on_pm,on_go,reads))
        rows.append([tag,'candidate',len(records),bp,seg_bp,x,y,z,len(names)])
        report.append(f'| {label} | {len(records)} | {bp:,} | {100*x/bp:.2f}% | {100*y/seg_bp:.2f}% | {100*z/bp:.2f}% |')
    table(out/'comparison.tsv','target status records candidate_bp graph_segment_bp candidate_aligned_bp graph_aligned_bp validation_aligned_bp validation_reads',rows)
    report+=['','[Counts](comparison.tsv)','',
             'The ONT test uses a subset for correction and a separate partition for read support. '
             'Segment totals count each GetOrganelle segment once, including overlapping ends. '
             'The percentages count positions in alignment intervals, including internal gaps. '
             'Repeats can map to several positions. Read mappings are separate for each organelle. '
             'These summaries do not establish identity, copy number, genome completeness or circularity.']
    (out/'report.md').write_text('\n'.join(report)+'\n')

if __name__=='__main__':
    check(int(sys.argv[1]))
