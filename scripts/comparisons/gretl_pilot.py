"""Bounded Gretl evaluation: audited grouping, native evidence and presentation checks."""
import argparse
from collections import Counter,defaultdict
import csv
import hashlib
import json
from pathlib import Path
import re
import subprocess
import time


def rows(path):
    with Path(path).open() as handle:return list(csv.DictReader(handle,delimiter='\t'))


def table(path,data,columns):
    with Path(path).open('w',newline='') as handle:
        writer=csv.DictWriter(handle,columns,delimiter='\t',lineterminator='\n');writer.writeheader();writer.writerows(data)


def select(identities,groups,out,start,span):
    refs=[r for r in rows(identities) if r['is_reference'].lower()=='true']
    if len(refs)!=1:raise ValueError('Expected one audited graph reference')
    candidates=[]
    for line in Path(groups).read_text().splitlines():
        path,assembly=line.split('\t')
        if assembly==refs[0]['id'] and re.fullmatch(r'chr\d+_1',path.split('#',2)[-1]):candidates.append(path)
    if not candidates or start<0 or span<1:raise ValueError('No reference chromosome path or invalid pilot range')
    path=min(candidates,key=lambda p:int(re.search(r'chr(\d+)_1$',p)[1]))
    result=dict(reference_assembly=refs[0]['id'],reference_path=path,start=start,end=start+span,
        path_range=f'{path}:{start}-{start+span}',context_steps=1,
        scope='one reference-path interval plus one graph-step context; not whole-graph QC',
        extraction='native odgi extract -c 1 -d 0 -O; no path-fragment merging; disposable ID compaction')
    Path(out).write_text(json.dumps(result,indent=2)+'\n')


def prepare(gfa,identities,out):
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    ledger=rows(identities);aliases={}
    for row in ledger:
        base,sep,hap=row['graph_name'].rpartition('.')
        key=base+'#'+hap if sep and hap.isdigit() else row['graph_name']+'#0'
        if key in aliases:raise ValueError('Duplicate audited identity')
        if any('#' in row[k] or '\t' in row[k] for k in ('id','sample')):raise ValueError('Unsupported grouping name')
        aliases[key]=row
    lengths={};links=[];paths=[];rewrites=[];outputs={}
    try:
        outputs={unit:(out/f'{unit}.gfa').open('w') for unit in ('haplotype','individual')}
        with Path(gfa).open() as source:
            for line in source:
                fields=line.rstrip('\n').split('\t')
                if fields[0]=='S':
                    node=int(fields[1]);length=len(fields[2])
                    if node in lengths or fields[2]=='*':raise ValueError('Duplicate or sequence-less regional node')
                    lengths[node]=length
                    if len(lengths)>1000000:raise ValueError('Pilot exceeds one million nodes; reduce the region')
                elif fields[0]=='L':links.append((int(fields[1]),int(fields[3])))
                elif fields[0]=='W':raise ValueError('Pilot requires native ODGI GFA export with P paths')
                elif fields[0]=='P':
                    parts=fields[1].split('#',2)
                    key='#'.join(parts[:2])
                    if len(parts)!=3 or key not in aliases:raise ValueError('Unknown extracted path identity: '+fields[1])
                    member=aliases[key]
                    visits=[int(x[:-1]) for x in fields[2].split(',') if re.fullmatch(r'\d+[+-]',x)]
                    if len(visits)!=len(fields[2].split(',')):raise ValueError('Unsupported path steps')
                    paths.append((member,visits));suffix=f'p{len(paths):07d}'
                    for unit,column in [('haplotype','id'),('individual','sample')]:
                        renamed=member[column]+'#0#'+suffix
                        outputs[unit].write('\t'.join([fields[0],renamed,*fields[2:]])+'\n')
                    rewrites.append(dict(original_path=fields[1],assembly=member['id'],individual=member['sample'],
                        haplotype_path=member['id']+'#0#'+suffix,individual_path=member['sample']+'#0#'+suffix))
                    continue
                for handle in outputs.values():handle.write(line)
    finally:
        for handle in outputs.values():handle.close()
    if set(lengths)!=set(range(1,len(lengths)+1)) or not paths:raise ValueError('Expected compact nonempty regional graph with paths')
    if any(a not in lengths or b not in lengths for a,b in links):raise ValueError('Unknown link endpoint')
    degree=Counter()
    for a,b in links:degree[a]+=1;degree[b]+=1
    expected={}
    for unit,column in [('haplotype','id'),('individual','sample')]:
        grouped=defaultdict(list)
        for member,visits in paths:grouped[member[column]].extend(visits)
        expected[unit]={name:dict(traversed_bp=sum(lengths[x] for x in visits),
            distinct_bp=sum(lengths[x] for x in set(visits)),traversed_nodes=len(visits),distinct_nodes=len(set(visits)))
            for name,visits in sorted(grouped.items())}
    result=dict(nodes=len(lengths),edges=len(links),graph_bp=sum(lengths.values()),paths=len(paths),
        mean_degree=sum(degree.values())/len(lengths),groupings=expected,
        grouping_method='Explicit PanSN first field is audited assembly ID or individual ID; --haplo is not used',
        limitations=['regional extraction truncates paths and changes boundary degrees',
            'distinct sequence within a group is not private sequence',
            'node-ID jumps are layout-dependent and are not interpreted'])
    (out/'expected.json').write_text(json.dumps(result,indent=2)+'\n')
    table(out/'path_identity.tsv',rewrites,list(rewrites[0]))
    return result


def native(gfa,unit,out,threads):
    import resource
    out=Path(out);out.mkdir(parents=True,exist_ok=True);timings=[]
    for level,flags in [('graph',[]),('paths',['-p'])]:
        command=['gretl','stats','-g',str(gfa),'--pansn','#','-t',str(threads),'-o',str(out/f'{unit}.{level}.tsv'),*flags]
        begin=time.perf_counter()
        with (out/f'{unit}.{level}.stderr.txt').open('w') as log:
            subprocess.run(command,stderr=log,check=True)
        timings.append(dict(grouping=unit,mode=level,seconds=time.perf_counter()-begin,command=command))
    version=subprocess.check_output(['gretl','--version'],text=True).strip()
    executable=Path(subprocess.check_output(['which','gretl'],text=True).strip())
    (out/f'{unit}.runtime.json').write_text(json.dumps(dict(version=version,executable_sha256=hashlib.sha256(executable.read_bytes()).hexdigest(),
        peak_children_rss_kib=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,commands=timings),indent=2)+'\n')


def report(prepared,raw,out):
    prepared=Path(prepared);raw=Path(raw);out=Path(out);out.mkdir(parents=True,exist_ok=True)
    expected=json.loads((prepared/'expected.json').read_text());checks=[];points=[]
    for unit,members in expected['groupings'].items():
        graph=rows(raw/f'{unit}.graph.tsv')
        if len(graph)!=1:raise ValueError('Unexpected Gretl graph schema')
        graph=graph[0]
        for field,key in [('Nodes','nodes'),('Edges','edges'),('Paths','paths'),('Graph size [bp]','graph_bp')]:
            if float(graph[field])!=expected[key]:raise ValueError('Native Gretl count disagrees: '+field)
        native_rows=rows(raw/f'{unit}.paths.tsv')
        if len(native_rows)!=len(members) or {r['Path'] for r in native_rows}!=members.keys():raise ValueError('Native grouping mismatch')
        for row in native_rows:
            name=row['Path'];known=members[name]
            for field,key in [('Sequence [bp]','traversed_bp'),('Unique nodes [bp]','distinct_bp'),('Nodes','traversed_nodes'),('Unique nodes','distinct_nodes')]:
                if float(row[field])!=known[key]:raise ValueError('Native grouped value disagrees: '+name+' '+field)
            fraction=known['distinct_bp']/known['traversed_bp']
            if abs(float(row['Unique nodes [bp] (normalized)'])-fraction)>1e-10:raise ValueError('Distinct fraction mismatch')
            points.extend([dict(grouping=unit,unit=name,metric='Traversed sequence (Mb)',value=float(row['Sequence [bp]'])/1e6),
                dict(grouping=unit,unit=name,metric='Distinct / traversed sequence',value=float(row['Unique nodes [bp] (normalized)']))])
        checks.append(dict(grouping=unit,measurement='Graph and displayed group counts',status='PASS',native='',reference=''))
        observed=float(graph['Node degree (total)']);correct=expected['mean_degree']
        checks.append(dict(grouping=unit,measurement='Native graph mean degree',status='PASS' if abs(observed-correct)<1e-10 else 'DISCREPANCY — excluded from plots',native=observed,reference=correct))
    table(out/'presentation.tsv',points,['grouping','unit','metric','value'])
    table(out/'validation.tsv',checks,['grouping','measurement','status','native','reference'])
    (out/'pilot_report.md').write_text('# Gretl bounded pilot\n\n![Checked grouped metrics](gretl_groups.png)\n\n'
        '[PDF](gretl_groups.pdf) · [Displayed values](presentation.tsv) · [Validation](validation.tsv) · [Region selection](../prepared/selection.json) · '
        '[Identity rewrites](../prepared/path_identity.tsv) · [Expected counts](../prepared/expected.json) · '
        '[Extraction preparation](../prepared/extraction_preparation.tsv)\n\n'
        'One extracted reference interval with graph context, not a whole-genome result. Native ODGI extraction truncates paths and changes boundary degrees. '
        'All displayed values come from Gretl and reconcile with the regional GFA. Distinct means deduplicated within each displayed group, not private to that group. '
        'A lower distinct/traversed fraction reflects repeated graph-node traversal, not an automatic assembly error. Missing regional groups are not evidence of whole-genome absence.\n\n'
        'Grouping uses explicit audited PanSN names: assembly ID for haplotypes, individual ID for individuals. The special graph reference is grouped through the same ledger. '
        'The released 0.1.1 --haplo flag failed a known-answer grouping test; it is not used. '
        'Graph-wide mean degree has an extra zero-slot denominator in the known-answer test; discrepancies are retained and excluded from presentation. '
        'The tool labels both Depth average and Depth average (normalized) with the normalized value; these columns are not promoted. '
        'Similarity and depth use node/traversal weighting and differ from Panacus bp-weighted carrier depth. Node-ID jumps are not genomic distances.\n\n'
        'Raw native outputs: [haplotype graph](../raw/haplotype.graph.tsv), [haplotype groups](../raw/haplotype.paths.tsv), '
        '[individual graph](../raw/individual.graph.tsv), [individual groups](../raw/individual.paths.tsv). '
        'Resource measurements: [haplotype](../raw/haplotype.runtime.json), [individual](../raw/individual.runtime.json). '
        'Integration remains a decision after assessing readability, reliability and cost.\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest='command',required=True)
    s=sub.add_parser('select');s.add_argument('--identities',required=True);s.add_argument('--groups',required=True);s.add_argument('--out',required=True)
    s.add_argument('--start',type=int,default=1000000);s.add_argument('--span',type=int,default=1000000)
    s=sub.add_parser('prepare');s.add_argument('--gfa',required=True);s.add_argument('--identities',required=True);s.add_argument('--out',required=True)
    s=sub.add_parser('native');s.add_argument('--gfa',required=True);s.add_argument('--unit',required=True);s.add_argument('--out',required=True);s.add_argument('--threads',type=int,default=4)
    s=sub.add_parser('report');s.add_argument('--prepared',required=True);s.add_argument('--raw',required=True);s.add_argument('--out',required=True)
    a=vars(p.parse_args());command=a.pop('command');globals()[command](**a)
