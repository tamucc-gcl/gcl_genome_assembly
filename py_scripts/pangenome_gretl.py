"""Audited whole-CLIP Gretl inputs, native invocation and presentation tables.

Native statistics are retained unchanged. Heatmap selection excludes known
Gretl 0.1.1 label/denominator issues and node-ID-dependent measurements.
"""
import argparse
from array import array
from collections import defaultdict
import csv
import hashlib
import itertools
import json
import math
from pathlib import Path
import re
import shutil
import subprocess
import sys
import time


def rows(path):
    with Path(path).open() as handle:return list(csv.DictReader(handle,delimiter='\t'))


def table(path,data,columns):
    with Path(path).open('w',newline='') as handle:
        w=csv.DictWriter(handle,columns,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(data)


def prepare(gfa,identities,out,source_sha=''):
    import numpy as np
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    ledger=rows(identities);by_alias={};units=sorted(r['id'] for r in ledger)
    if not units or len(set(units))!=len(units):raise ValueError('Empty/duplicate audited assembly ledger')
    by_id={r['id']:r for r in ledger}
    for r in ledger:
        if any(not r[c] or '#' in r[c] or '\t' in r[c] for c in ['id','sample']):raise ValueError('Invalid Gretl group identity')
        base,dot,hap=r['graph_name'].rpartition('.')
        key=base+'#'+hap if dot and hap.isdigit() else r['graph_name']+'#0'
        if key in by_alias:raise ValueError('Ambiguous graph identity')
        by_alias[key]=r
    bits={u:(j//64,np.uint64(1<<(j%64))) for j,u in enumerate(units)}
    lengths=array('Q',[0]);nlinks=0;npaths=0;masks=None;node_lengths=None
    totals={u:dict(traversed_bp=0,traversed_nodes=0,reverse_bp=0) for u in units}
    source=sys.stdin if str(gfa)=='-' else Path(gfa).open()
    try:
        with (out/'haplotype.gfa').open('w') as hap_out,(out/'individual.gfa').open('w') as ind_out, \
                (out/'path_identity.tsv').open('w',newline='') as identity:
            writer=csv.writer(identity,delimiter='\t',lineterminator='\n')
            writer.writerow(['original_path','assembly','individual','haplotype_path','individual_path'])
            for line in source:
                f=line.rstrip('\n').split('\t')
                if f[0]=='S':
                    if masks is not None or int(f[1])!=len(lengths) or f[2]=='*':raise ValueError('Expected compact sequential segments before paths')
                    lengths.append(len(f[2]))
                elif f[0]=='L':nlinks+=1
                elif f[0]=='W':raise ValueError('Use native ODGI P-path GFA export')
                elif f[0]=='P':
                    if masks is None:
                        node_lengths=np.frombuffer(lengths,dtype=np.uint64)
                        masks=np.zeros(((len(units)+63)//64,len(lengths)),dtype=np.uint64)
                    parts=f[1].split('#',2);member=by_alias.get('#'.join(parts[:2]))
                    if len(parts)!=3 or member is None:raise ValueError('Unknown graph path: '+f[1])
                    npaths+=1;aid=member['id'];block,bit=bits[aid]
                    matches=re.finditer(r'(\d+)([+-])(?:,|$)',f[2]);end=0
                    while True:
                        batch=list(itertools.islice(matches,100000))
                        if not batch:break
                        if batch[0].start()!=end or any(a.end()!=b.start() for a,b in zip(batch,batch[1:])):raise ValueError('Malformed path steps')
                        end=batch[-1].end();index=np.fromiter((int(m[1]) for m in batch),dtype=np.uint64)
                        if np.any(index==0) or np.any(index>=len(lengths)):raise ValueError('Unknown graph node in path')
                        bp=node_lengths[index];reverse=np.fromiter((m[2]=='-' for m in batch),dtype=bool)
                        totals[aid]['traversed_nodes']+=len(index)
                        totals[aid]['traversed_bp']+=int(bp.sum());totals[aid]['reverse_bp']+=int(bp[reverse].sum())
                        masks[block,index]=masks[block,index] | bit
                    if end!=len(f[2]) or not end:raise ValueError('Malformed/empty path')
                    suffix=f'p{npaths:08d}';hp=aid+'#0#'+suffix;ip=member['sample']+'#0#'+suffix
                    hap_out.write('\t'.join(['P',hp,*f[2:]])+'\n');ind_out.write('\t'.join(['P',ip,*f[2:]])+'\n')
                    writer.writerow([f[1],aid,member['sample'],hp,ip]);continue
                hap_out.write(line);ind_out.write(line)
    finally:
        if source is not sys.stdin:source.close()
    if masks is None or len(lengths)<2:raise ValueError('Empty graph or missing paths')
    groupings={}
    for kind,column in [('haplotype','id'),('individual','sample')]:
        grouped=defaultdict(list)
        for r in ledger:grouped[r[column]].append(r['id'])
        data={}
        for name,members in sorted(grouped.items()):
            counts={k:sum(totals[u][k] for u in members) for k in ['traversed_bp','traversed_nodes','reverse_bp']}
            counts.update(distinct_bp=0,distinct_nodes=0)
            for start in range(1,len(lengths),1000000):
                stop=min(start+1000000,len(lengths));selected=np.zeros(stop-start,dtype=bool)
                for u in members:
                    block,bit=bits[u];selected |= (masks[block,start:stop] & bit)!=0
                counts['distinct_bp']+=int(node_lengths[start:stop][selected].sum())
                counts['distinct_nodes']+=int(selected.sum())
            if counts['traversed_nodes']==0:raise ValueError('Audited assembly/group absent from full CLIP: '+name)
            data[name]=counts
        groupings[kind]=data
    expected=dict(scope='whole CLIP graph; no regional extraction',nodes=len(lengths)-1,edges=nlinks,
        graph_bp=sum(lengths),paths=npaths,groupings=groupings,source_og_sha256=source_sha,
        path_grouping='audited IDs as PanSN first field; --haplo not used',
        weighting='distinct node sequence vs repeated path traversal; not reads or inferred copy number')
    if expected['graph_bp']>2**32-1:raise ValueError('Pinned Gretl 0.1.1 graph-length sum is u32; graph exceeds supported 4,294,967,295 bp')
    (out/'expected.json').write_text(json.dumps(expected,indent=2)+'\n')
    return expected


def native(gfa,unit,out,threads):
    import resource
    out=Path(out);out.mkdir(parents=True,exist_ok=True);timings=[]
    for mode,flags in [('graph',[]),('paths',['-p'])]:
        command=['gretl','stats','-g',str(gfa),'--pansn','#','-t',str(threads),'-o',str(out/f'{unit}.{mode}.tsv'),*flags]
        begin=time.perf_counter()
        with (out/f'{unit}.{mode}.stderr.txt').open('w') as log:subprocess.run(command,stderr=log,check=True)
        timings.append(dict(mode=mode,seconds=time.perf_counter()-begin,command=command))
    binary=Path(shutil.which('gretl'));version=subprocess.check_output([str(binary),'--version'],text=True).strip()
    (out/f'{unit}.runtime.json').write_text(json.dumps(dict(version=version,executable_sha256=hashlib.sha256(binary.read_bytes()).hexdigest(),
        peak_children_rss_kib=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,commands=timings),indent=2)+'\n')


def report(prepared,raw,out):
    prepared=Path(prepared);raw=Path(raw);out=Path(out);out.mkdir(parents=True,exist_ok=True)
    expected=json.loads((prepared/'expected.json').read_text());points=[];checks=[];versions=[]
    for unit,members in expected['groupings'].items():
        graph=rows(raw/f'{unit}.graph.tsv')
        if len(graph)!=1:raise ValueError('Unexpected Gretl graph schema')
        graph=graph[0]
        for field,key in [('Nodes','nodes'),('Edges','edges'),('Paths','paths'),('Graph size [bp]','graph_bp')]:
            if float(graph[field])!=expected[key]:raise ValueError('Native graph count mismatch: '+field)
        native_rows=rows(raw/f'{unit}.paths.tsv')
        if len(native_rows)!=len(members) or {r['Path'] for r in native_rows}!=members.keys():raise ValueError('Gretl grouping mismatch')
        for row in native_rows:
            k=members[row['Path']]
            for field,key in [('Sequence [bp]','traversed_bp'),('Nodes','traversed_nodes'),('Unique nodes [bp]','distinct_bp'),
                ('Unique nodes','distinct_nodes'),('Inverted nodes [bp]','reverse_bp')]:
                if float(row[field])!=k[key]:raise ValueError('Native grouped count mismatch: '+row['Path']+' '+field)
            for field,value in [('Unique nodes [bp] (normalized)',k['distinct_bp']/k['traversed_bp']),
                ('Inverted nodes [bp] (normalized)',k['reverse_bp']/k['traversed_bp'])]:
                if not math.isclose(float(row[field]),value,abs_tol=1e-10):raise ValueError('Native normalized value mismatch: '+field)
            for field,label,scale in [('Sequence [bp]','Traversed sequence (Mb)',1e6),('Unique nodes [bp]','Distinct sequence (Mb)',1e6),
                ('Nodes','Node traversals',1),('Unique nodes [bp] (normalized)','Distinct/traversed fraction',1),
                ('Inverted nodes [bp] (normalized)','Reverse-oriented bp fraction',1)]:
                points.append(dict(grouping=unit,unit=row['Path'],metric=label,value=float(row[field])/scale,
                    display_scale='native fraction' if 'fraction' in label else 'divided by grouping maximum'))
        checks.append(dict(grouping=unit,measurement='Graph/group displayed counts and ratios',status='PASS',native='',reference=''))
        actual=float(graph['Node degree (total)']);correct=2*expected['edges']/expected['nodes']
        checks.append(dict(grouping=unit,measurement='Graph mean degree (raw only)',status='PASS' if math.isclose(actual,correct,abs_tol=1e-12) else 'Known denominator discrepancy; excluded',native=actual,reference=correct))
        runtime=json.loads((raw/f'{unit}.runtime.json').read_text())
        versions.append(dict(process='PANGENOME_GRETL_STATS',tool='gretl',version=runtime['version'].removeprefix('gretl ')))
    for p in points:
        maximum=max(r['value'] for r in points if (r['grouping'],r['metric'])==(p['grouping'],p['metric']))
        p['heatmap_value']=p['value'] if p['display_scale']=='native fraction' else p['value']/maximum if maximum else 0
    table(out/'heatmap_values.tsv',points,['grouping','unit','metric','value','display_scale','heatmap_value'])
    table(out/'validation.tsv',checks,['grouping','measurement','status','native','reference'])
    table(out/'gretl_versions.tsv',versions,['process','tool','version'])
    (out/'gretl_report.md').write_text('# Gretl graph QC\n\n![Curated Gretl heatmap](gretl_heatmap.png)\n\n'
        '[PDF](gretl_heatmap.pdf) · [Values and display scaling](heatmap_values.tsv) · [Validation](validation.tsv) · '
        '[Whole-graph scope and expected counts](expected.json) · [Audited path identities](path_identity.tsv)\n\n'
        'Full accepted CLIP graph, separately grouped by haplotype and individual. The graph reference follows the same biological identity ledger. '
        'Gretl computes the measurements; the renderer selects nonduplicate validated fields. No clustering or pass/fail quality score is implied. '
        'Count/length columns are divided by their maximum within each grouping; fractions retain their native 0–1 scale. Exact unscaled values remain in the table.\n\n'
        'Distinct sequence is deduplicated within a group, not private sequence. Individual groups combine both included haplotypes, '
        'so shared homologous sequence lowers their distinct/traversed ratio without implying an assembly error. '
        'Reverse orientation follows graph strand conventions and is not a validated inversion call. '
        'Node-ID jumps, duplicate normalized depth columns, and the known graph mean-degree denominator issue are excluded from the heatmap; native raw values are retained.\n\n'
        'Raw outputs: [haplotype graph](haplotype.graph.tsv), [haplotype groups](haplotype.paths.tsv), '
        '[individual graph](individual.graph.tsv), [individual groups](individual.paths.tsv). '
        'Runtime and binary identity: [haplotype](haplotype.runtime.json), [individual](individual.runtime.json).\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest='command',required=True)
    s=sub.add_parser('prepare');s.add_argument('--gfa',required=True);s.add_argument('--identities',required=True);s.add_argument('--out',required=True);s.add_argument('--source-sha',default='')
    s=sub.add_parser('native');s.add_argument('--gfa',required=True);s.add_argument('--unit',required=True);s.add_argument('--out',required=True);s.add_argument('--threads',type=int,default=4)
    s=sub.add_parser('report');s.add_argument('--prepared',required=True);s.add_argument('--raw',required=True);s.add_argument('--out',required=True)
    a=vars(p.parse_args());command=a.pop('command');globals()[command](**a)
