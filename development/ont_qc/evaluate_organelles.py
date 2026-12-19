"""Describe candidate sequences, graph links and independent read support. No editing."""
import csv
import json
import re
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

def fasta(path):
    records = {}
    with path.open() as f:
        for line in f:
            if line.startswith(">"):
                name = line[1:].split()[0]
                if name in records:
                    raise ValueError(f"Duplicate ID in {path}: {name}")
                records[name] = []
            elif line.strip():
                records[name].append(line.strip())
    if not records or not all(records.values()):
        raise ValueError(f"Empty sequence in {path}")
    return {name: "".join(seq).upper() for name,seq in records.items()}

def table(path, columns, rows):
    with path.open("w",newline="") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n")
        w.writerow(columns.split())
        w.writerows(rows)

def span(intervals):
    total=end=0
    for a,b in sorted(intervals):
        total+=max(0,b-max(end,a))
        end=max(b,end)
    return total

def paf(target,query,preset,threads):
    args=["minimap2","-t",str(threads),"-cx",preset,"--secondary=no",str(target),str(query)]
    with subprocess.Popen(args, stdout=subprocess.PIPE, text=True) as proc:
        for line in proc.stdout:
            fields=line.rstrip().split("\t")
            yield fields[0],fields[5],int(fields[7]),int(fields[8]),int(fields[11]),fields[12:]
        if proc.wait():
            raise RuntimeError(f"Alignment failed against {target}")

def read_evidence(path,threads):
    intervals=defaultdict(list)
    reads=set()
    for read,key,a,b,_,_ in paf(path,'validation.fq.gz','map-ont',threads):
        intervals[key].append((a,b))
        reads.add(read)
    return len(reads),sum(span(x) for x in intervals.values())

def junctions(graph):
    segments={}
    links=[]
    with graph.open() as f:
        for line in f:
            row=line.rstrip().split("\t")
            if row[0]=='S' and row[2]!='*':
                segments[row[1]]=row[2].upper()
            elif row[0]=='L':
                links.append(row[1:6])
    def strand(key,orientation):
        s=segments.get(key,"")
        return s if orientation=="+" else s.translate(str.maketrans("ACGT","TGCA"))[::-1]
    seen=set()
    for u,x,v,y,overlap in links:
        direction=(u,x,v,y)
        reverse=(v,'-' if y=='+' else '+',u,'-' if x=='+' else '+')
        key=(min(direction,reverse),overlap)
        if key in seen:
            continue
        seen.add(key)
        label=f"{u}{x} -> {v}{y}"
        if not re.fullmatch(r'\d+M',overlap):
            yield label,overlap,None,0
            continue
        n=int(overlap[:-1])
        left,right=strand(u,x),strand(v,y)
        if min(len(left),len(right))<n+250 or (n and left[-n:]!=right[:n]):
            yield label,overlap,None,0
            continue
        # Test non-overlapping anchors on both sides of the shared sequence.
        yield label,overlap,left[-n-1000:]+right[n:n+1000],min(1000,len(left)-n)

def links_table(graph,threads):
    refs={}
    links=list(junctions(graph))
    counts=defaultdict(set)
    with open('bridges.fa','w') as f:
        for i,(_,overlap,sequence,left) in enumerate(links):
            if sequence:
                refs[str(i)]=(left-250,left+int(overlap[:-1])+250)
                f.write(f">{i}\n{sequence}\n")
    if refs:
        for read,key,a,b,mq,tags in paf('bridges.fa','validation.fq.gz','map-ont',threads):
            lo,hi=refs[key]
            if mq<20 or mq==255 or a>lo or b<hi:
                continue
            cigar=next(x[5:] for x in tags if x.startswith("cg:Z:"))
            if any(int(n)>=50 for n in re.findall(r'(\d+)[IDN]',cigar)):
                continue
            counts[key].add(read)
    return [[str(graph),label,overlap,len(counts[str(i)]) if seq else "NA"]
            for i,(label,overlap,seq,_) in enumerate(links)]

def main(sample,threads):
    out=Path("review")
    out.mkdir(exist_ok=True)
    stats=json.loads(Path("sampling.json").read_text())
    version=subprocess.check_output(["minimap2","--version"],text=True).strip()
    candidates=[]
    edges=[]
    summaries=[]
    labels={'pt':'Plastid','mt':'Mitochondrion'}
    report=[f"# Plant organelle recovery · {sample}", "",
        f"ONT bases for correction · {stats['correction']['bp']:,}  ",
        f"Reserved ONT bases for evaluation · {stats['validation']['bp']:,}", "",
        "| Target | Method | Candidate files | Graph evidence | Links with support / tested |",
        "|---|---|---:|---:|---:|"]
    for target,label in labels.items():
        go=Path("go_embplant_"+target)
        pmat=Path("pmat/gfa_result")
        for tool,paths,graphs in [
          ("GetOrganelle",sorted(go.glob("*.path_sequence.fasta")),sorted(go.glob("*.selected_graph.gfa"))),
          ("PMAT2",list(pmat.glob("PMAT_"+target+".fa")),list(pmat.glob("PMAT_"+target+"_main.gfa")))]:
            graph_type="selected" if tool=="GetOrganelle" else "main"
            graphs=[p for p in graphs if p.stat().st_size]
            if not graphs and tool=="PMAT2":
                graphs=[p for p in pmat.glob("PMAT_"+target+"_raw.gfa") if p.stat().st_size]
                graph_type="raw"
            graph_status=f"{len(graphs)} {graph_type}" if graphs else "None"
            if not graphs and tool=="GetOrganelle" and any(go.glob('*.fastg')):
                graph_status="Intermediate FASTG only"
            local=[]
            for graph in graphs:
                local.extend(links_table(graph,threads))
            edges.extend(local)
            tested=[x for x in local if x[-1]!="NA"]
            support=f"{sum(x[-1]>0 for x in tested)} / {len(tested)}" if tested else 'NA'
            paths=[p for p in paths if p.stat().st_size]
            status=len(paths) if paths else "No path FASTA"
            summaries.append([label,tool,len(paths),graph_status,len(local),len(tested),sum(x[-1]>0 for x in tested)])
            report.append(f"| {label} | {tool} | {status} | {graph_status} | {support} |")
            for path in paths:
                records=fasta(path)
                length=sum(map(len,records.values()))
                reads,bp=read_evidence(path,threads)
                candidates.append([label,tool,str(path),len(records),length,reads,bp,round(100*bp/length,3)])
    table(out/'summary.tsv','target tool candidate_files graph_status links tested_links supported_links',summaries)
    table(out/'paths.tsv','target tool file records bp mapped_reads aligned_span_bp aligned_span_pct',candidates)
    table(out/'links.tsv','graph oriented_link overlap spanning_reads',edges)
    cross=[]
    for label,tool,path,_,length,*_ in candidates:
        for other,method,query,*_ in candidates:
            if other!=label or method==tool:
                continue
            spans=defaultdict(list)
            for _,key,a,b,_,_ in paf(path,query,'asm10',threads):
                spans[key].append((a,b))
            bp=sum(span(v) for v in spans.values())
            cross.append([label,path,query,length,bp,round(100*bp/length,3)])
    table(out/'agreement.tsv','target reference query reference_bp aligned_span_bp aligned_span_pct',cross)
    report+=["", "## Candidate paths", "",
        "| Target | Method | File | Records | Bases | Reserved reads mapped | Span aligned |",
        "|---|---|---|---:|---:|---:|---:|"]
    for label,tool,path,n,length,reads,_,pct in candidates:
        report.append(f"| {label} | {tool} | [{Path(path).name}](../{path}) | {n} | {length:,} | {reads:,} | {pct:.2f}% |")
    report+=["","[All candidates](paths.tsv) · [Graph links](links.tsv) · [Between-method alignments](agreement.tsv)","",
        f"Each candidate was mapped separately with minimap2 {version} (map-ont). Reads can support multiple alternatives. "
        "Aligned span counts reference positions inside alignment intervals once, including internal gaps. "
        "The agreement table uses asm10 in both directions. Neither percentage measures base accuracy.",
        "", "Graphs counted here are GetOrganelle selected graphs and PMAT2 main graphs, falling back to raw PMAT2 graphs when available. Other intermediate graphs are retained separately. "
        "Within each graph, reserved reads compete across oriented links with up to 1 kb of flanking sequence on either side. "
        "Counts require 250 bp of reference span beyond each side of the overlap, MAPQ ≥20 and no alignment gap ≥50 bp. "
        "These are pilot settings. Duplicated and reversed links are counted once within each graph. NA indicates no evaluable link. Zero support may reflect limited sampling or repeats.",
        "", "Candidate paths and link counts alone do not establish completeness, circularity or exclusion of nuclear insertions. "
        "The methods use different read technologies. Differences cannot be attributed to software alone."]
    (out/'report.md').write_text('\n'.join(report)+'\n')

if __name__=="__main__":
    main(sys.argv[1],int(sys.argv[2]))
