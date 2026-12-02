"""Attribute original graph nodes and path segments to native weak components."""
import argparse
from array import array
from collections import Counter,defaultdict
import csv
import gzip
import itertools
import json
from pathlib import Path
import re
import numpy as np
from pangenome_regional import chromosome_label
from pangenome_build_qc import source_sequence


def rows(path):
    with Path(path).open() as f:return list(csv.DictReader(f,delimiter='\t'))


def table(path,data,columns):
    with Path(path).open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,columns,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(data)


def identities(path):
    ledger=rows(path);aliases={}
    if not ledger or len({r['id'] for r in ledger})!=len(ledger):raise ValueError('Empty/duplicate assembly ledger')
    for row in ledger:
        base,dot,hap=row['graph_name'].rpartition('.')
        key=base+'#'+hap if dot and hap.isdigit() else row['graph_name']+'#0'
        if key in aliases:raise ValueError('Ambiguous graph identity')
        aliases[key]=row
    return ledger,aliases


def path_identity(name,aliases):
    parts=name.split('#',2)
    if len(parts)!=3 or '#'.join(parts[:2]) not in aliases:raise ValueError('Unknown original graph path: '+name)
    member=aliases['#'.join(parts[:2])];sequence=source_sequence(parts[2])
    return member,sequence,chromosome_label(sequence)


def summarize(directory,ledger,out):
    directory=Path(directory);out=Path(out);out.mkdir(parents=True,exist_ok=True)
    expected=json.loads((directory/'export_scope.json').read_text());members,aliases=identities(ledger)
    provenance=rows(directory/'accepted_identity.tsv')
    if len(provenance)!=1 or provenance[0]['graph_role']!='CLIP' or not re.fullmatch('[a-f0-9]{64}',provenance[0]['sha256']):
        raise ValueError('Expected one source-bound CLIP identity')
    # Inspect path identities once, without retaining large walk strings.
    labels=set();seen=set();present=set()
    with gzip.open(directory/'original_paths.gfa.gz','rt') as f:
        for line in f:
            name=line.split('\t',2)[1];member,_,label=path_identity(name,aliases)
            if name in seen:raise ValueError('Duplicate original path')
            seen.add(name);present.add(member['id']);labels.add(label)
    if len(seen)!=expected['paths'] or present!={r['id'] for r in members}:raise ValueError('Original path/assembly inventory mismatch')
    labels=sorted(labels);label_index={label:j for j,label in enumerate(labels)}
    node_ids=array('Q');lengths=array('Q');component_ids=array('I');components=[];edge_count=0
    for path in directory.glob('part.*.gfa'):
        ids=array('Q');lens=array('Q');edges=0
        with path.open() as f:
            for line in f:
                fields=line.rstrip().split('\t')
                if fields[0]=='S':ids.append(int(fields[1]));lens.append(len(fields[2]))
                elif fields[0]=='L':edges+=1
                elif fields[0]=='P':raise ValueError('Native component decomposition must use topology without paths')
        if not ids:raise ValueError('Empty native component')
        components.append(dict(native_file=path.name,min_original_node_id=min(ids),nodes=len(ids),edges=edges,graph_bp=sum(lens)))
        node_ids.extend(ids);lengths.extend(lens);component_ids.extend(array('I',[len(components)-1])*len(ids));edge_count+=edges
    if sorted(c['nodes'] for c in components)!=expected['component_node_counts']:raise ValueError('Native component sizes differ from accepted ODGI components')
    if len(node_ids)!=expected['nodes'] or sum(lengths)!=expected['length'] or edge_count!=expected['edges']:
        raise ValueError('Components do not account for all original nodes, edges and bp')
    # Stable public IDs follow the minimum original node ID; native files are retained.
    order_components=sorted(range(len(components)),key=lambda j:components[j]['min_original_node_id'])
    remap=np.zeros(len(components),dtype=np.uint32)
    for j,old in enumerate(order_components):remap[old]=j
    components=[components[j] for j in order_components]
    for j,c in enumerate(components):c['component']=f'C{j+1:03d}'
    ids=np.frombuffer(node_ids,dtype=np.uint64);bp=np.frombuffer(lengths,dtype=np.uint64)
    comp=remap[np.frombuffer(component_ids,dtype=np.uint32)]
    order=np.argsort(ids);ids=ids[order];bp=bp[order];comp=comp[order]
    del node_ids,lengths,component_ids,order
    if not len(ids) or ids[0]==0 or np.any(ids[1:]<=ids[:-1]):raise ValueError('Duplicate/invalid original node IDs')
    # A bounded dense lookup is faster on ordinary OG IDs; sparse IDs remain supported.
    dense=None
    if int(ids[-1])+1<=4*len(ids) and (int(ids[-1])+1)*8<=2_000_000_000:
        dense=np.full(int(ids[-1])+1,-1,dtype=np.int64);dense[ids]=np.arange(len(ids),dtype=np.int64)
    def lookup(nodes):
        if dense is not None:
            if np.any(nodes>=len(dense)):raise ValueError('Original path visits unknown node')
            index=dense[nodes]
            if np.any(index<0):raise ValueError('Original path visits unknown node')
        else:
            index=np.searchsorted(ids,nodes)
            if np.any(index>=len(ids)) or np.any(ids[index]!=nodes):raise ValueError('Original path visits unknown node')
        return index
    with gzip.open(out/'node_component_ranges.tsv.gz','wt',compresslevel=1) as handle:
        w=csv.writer(handle,delimiter='\t',lineterminator='\n');w.writerow(['component','first_original_node_id','last_original_node_id'])
        for j,c in enumerate(components):
            selected=ids[comp==j];cuts=np.flatnonzero(np.diff(selected)!=1)+1
            for lo,hi in zip(np.r_[0,cuts],np.r_[cuts,len(selected)]):w.writerow([c['component'],int(selected[lo]),int(selected[hi-1])])
    masks=np.zeros(((len(labels)+63)//64,len(ids)),dtype=np.uint64)
    path_rows=[];all_steps=0;all_bp=0;path_component_counts=Counter()
    segment_columns=['original_path','assembly','individual','source_sequence','chromosome_label','component','path_start_0based','path_end_exclusive','steps']
    with (out/'path_component_segments.tsv').open('w',newline='',encoding='utf-8') as output,gzip.open(directory/'original_paths.gfa.gz','rt') as source:
        writer=csv.DictWriter(output,segment_columns,delimiter='\t',lineterminator='\n');writer.writeheader()
        for line in source:
            f=line.rstrip().split('\t');name=f[1];member,sequence,label=path_identity(name,aliases)
            block,bit=divmod(label_index[label],64);bit=np.uint64(1<<bit)
            totals=Counter();position=0;steps=0;pending=None;end=0
            matches=re.finditer(r'(\d+)([+-])(?:,|$)',f[2])
            if f[2]=='*':matches=iter(())
            for batch in iter(lambda:list(itertools.islice(matches,100000)),[]):
                if batch[0].start()!=end or any(a.end()!=b.start() for a,b in zip(batch,batch[1:])):raise ValueError('Malformed original path steps')
                end=batch[-1].end();index=lookup(np.fromiter((int(m[1]) for m in batch),dtype=np.uint64))
                masks[block,index]=masks[block,index] | bit
                groups=comp[index];sizes=bp[index];cuts=np.flatnonzero(groups[1:]!=groups[:-1])+1
                for lo,hi in zip(np.r_[0,cuts],np.r_[cuts,len(index)]):
                    j=int(groups[lo]);count=int(hi-lo);length=int(sizes[lo:hi].sum());totals[j]+=length
                    if pending is not None and pending['component']!=components[j]['component']:writer.writerow(pending);pending=None
                    if pending is None:pending=dict(original_path=name,assembly=member['id'],individual=member['sample'],source_sequence=sequence,
                        chromosome_label=label,component=components[j]['component'],path_start_0based=position,path_end_exclusive=position,steps=0)
                    position+=length;pending['path_end_exclusive']=position;pending['steps']+=count;steps+=count
            if f[2]!='*' and end!=len(f[2]):raise ValueError('Malformed original path steps')
            if pending is not None:writer.writerow(pending)
            for j,length in totals.items():
                path_component_counts[j]+=1
                path_rows.append(dict(original_path=name,assembly=member['id'],individual=member['sample'],source_sequence=sequence,
                    chromosome_label=label,component=components[j]['component'],path_traversal_bp=length,path_total_bp=position,components_visited=len(totals)))
            if not totals:path_rows.append(dict(original_path=name,assembly=member['id'],individual=member['sample'],source_sequence=sequence,
                chromosome_label=label,component='none',path_traversal_bp=0,path_total_bp=0,components_visited=0))
            all_steps+=steps;all_bp+=position
    if all_steps!=expected['steps']:raise ValueError('Original path steps were lost or duplicated')
    matrix=[];unvisited=np.zeros(len(components),dtype=np.uint64)
    for start in range(0,len(ids),1000000):
        stop=min(start+1000000,len(ids));visited=np.any(masks[:,start:stop]!=0,axis=0)
        np.add.at(unvisited,comp[start:stop][~visited],bp[start:stop][~visited])
    for label,j in label_index.items():
        block,bit=divmod(j,64);bit=np.uint64(1<<bit);counts=np.zeros(len(components),dtype=np.uint64)
        for start in range(0,len(ids),1000000):
            stop=min(start+1000000,len(ids));selected=(masks[block,start:stop]&bit)!=0
            np.add.at(counts,comp[start:stop][selected],bp[start:stop][selected])
        denominator=int(counts.sum())
        for k,c in enumerate(components):matrix.append(dict(component=c['component'],chromosome_label=label,distinct_graph_bp=int(counts[k]),
            label_total_distinct_bp=denominator,fraction_of_label_bp=int(counts[k])/denominator if denominator else 0))
    for j,c in enumerate(components):
        regular=[r['chromosome_label'] for r in matrix if r['component']==c['component'] and r['distinct_graph_bp'] and re.fullmatch(r'chr\d+',r['chromosome_label'])]
        c.update(unvisited_graph_bp=int(unvisited[j]),paths=path_component_counts[j],regular_chromosome_labels=','.join(regular),regular_label_count=len(regular))
    path_columns=['original_path','assembly','individual','source_sequence','chromosome_label','component','path_traversal_bp','path_total_bp','components_visited']
    table(out/'path_component_membership.tsv',path_rows,path_columns)
    table(out/'component_summary.tsv',components,['component','native_file','min_original_node_id','nodes','edges','graph_bp','unvisited_graph_bp','paths','regular_chromosome_labels','regular_label_count'])
    table(out/'component_chromosome.tsv',matrix,['component','chromosome_label','distinct_graph_bp','label_total_distinct_bp','fraction_of_label_bp'])
    scope=dict(status='completed',graph_role='CLIP',source_og_sha256=provenance[0]['sha256'],taxid=provenance[0]['taxid'],
        method='native ODGI weak components of unchanged topology; original paths assigned by node membership',
        graph_nodes=len(ids),graph_bp=int(bp.sum()),graph_edges=edge_count,components=len(components),original_paths=len(seen),path_steps=all_steps,path_traversal_bp=all_bp,
        paths_spanning_components=len({r['original_path'] for r in path_rows if r['components_visited']>1}),
        empty_paths=len({r['original_path'] for r in path_rows if r['components_visited']==0}),
        components_with_multiple_regular_labels=sum(c['regular_label_count']>1 for c in components),
        label_policy='chrN_part -> chrN; composites kept as composite:...; all other source labels -> unplaced',
        matrix='distinct graph bp visited by paths carrying a label; nonexclusive across labels; each column normalized by its own bp total',
        coordinates='0-based half-open positions along the original CLIP path, not original assembly coordinates',
        node_membership='inclusive ranges of original node IDs; no node renumbering',
        component_ids='ordered by minimum original node ID; IDs have no chromosome meaning',
        classification='descriptive observations only; no automatic graph or assembly error calls')
    (out/'component_scope.json').write_text(json.dumps(scope,indent=2)+'\n')
    return scope


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--directory',required=True);p.add_argument('--ledger',required=True);p.add_argument('--out',required=True)
    summarize(**vars(p.parse_args()))
