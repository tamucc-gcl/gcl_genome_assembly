"""Summarize retained graph/coverage evidence and optional construction GAF alignments."""
import argparse
from collections import Counter,defaultdict
from contextlib import closing
import csv
import gzip
import json
from pathlib import Path,PurePosixPath
import sqlite3
import tarfile
import tempfile
from pangenome_source_audit import query_identity
from pangenome_sharing import read_hist


def rows(path):
    with Path(path).open() as f:return list(csv.DictReader(f,delimiter='\t'))


def write(path,data,columns):
    with Path(path).open('w',newline='') as f:
        w=csv.DictWriter(f,columns,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(data)


def partition_stats(bundle,out):
    found=[];records=[];keys=set()
    with tarfile.open(bundle) as archive:
        for item in archive:
            if item.isfile() and PurePosixPath(item.name).name=='graph-stats.tsv':found.append(item)
        if len(found)!=1:raise ValueError('Expected one retained Cactus graph-stats.tsv')
        for raw in archive.extractfile(found[0]):
            fields=raw.decode().strip().split('\t')
            if len(fields)!=3 or fields[1] not in ('nodes','edges','length'):
                raise ValueError('Unknown Cactus partition-statistics schema')
            partition,metric,value=fields;value=int(value)
            if value<0 or (partition,metric) in keys:raise ValueError('Duplicate/negative partition statistic')
            keys.add((partition,metric))
            records.append(dict(graph_role='CLIP construction partitions',scope=partition,metric=metric,value=value,
                                source='Cactus graph-stats.tsv; before final joined export'))
        for partition in {x['scope'] for x in records}:
            if {metric for p,metric in keys if p==partition}!={'nodes','edges','length'}:
                raise ValueError('Incomplete partition statistics')
    write(Path(out)/'construction_partition_stats.tsv',records,['graph_role','scope','metric','value','source'])
    return len({x['scope'] for x in records})


def aliases(identities):
    result={}
    for row in rows(identities):
        name=row['graph_name'];base,dot,hap=name.rpartition('.')
        for alias in (name,base+'#'+hap if dot and hap.isdigit() else name+'#0'):
            if alias in result and result[alias]!=row['id']:raise ValueError('Ambiguous assembly identity')
            result[alias]=row['id']
    return result


def gaf_summary(path,identities,out):
    """Streaming score totals; SQLite sorts query intervals to avoid retaining all alignments in RAM."""
    mapping=aliases(identities);counts=defaultdict(Counter);inventory=Counter()
    opener=gzip.open if str(path).endswith('.gz') else open
    with tempfile.TemporaryDirectory(prefix='gaf-qc-',dir=Path(out).parent) as temp, \
            closing(sqlite3.connect(str(Path(temp)/'intervals.sqlite'))) as db:
        db.execute('CREATE TABLE intervals (assembly TEXT, query TEXT, qlen INTEGER, lo INTEGER, hi INTEGER)')
        batch=[]
        with opener(path,'rt') as f:
            for line in f:
                if not line.strip() or line.startswith('#'):continue
                v=line.rstrip('\n').split('\t');inventory['records']+=1
                if len(v)<12:raise ValueError('Malformed GAF record')
                if v[0].startswith(('id=_MINIGRAPH_|','_MINIGRAPH_#')):
                    inventory['synthetic_query_records']+=1;continue
                assembly,query=query_identity(v[0],mapping)
                if assembly is None:
                    inventory['unmapped_identity_records']+=1;continue
                qlen,lo,hi,match,block,mapq=[int(v[x]) if v[x]!='*' else None for x in (1,2,3,9,10,11)]
                if qlen is None or lo is None or hi is None or not 0<=lo<=hi<=qlen:
                    raise ValueError('Invalid GAF query coordinates')
                if mapq is not None and not 0<=mapq<=255:raise ValueError('Invalid GAF mapping quality')
                if (match is None)!=(block is None) or (block is not None and not 0<=match<=block):
                    raise ValueError('Invalid GAF match/block counts')
                tags={}
                for raw in v[12:]:
                    parts=raw.split(':',2)
                    if len(parts)==3:
                        if parts[0] in tags:raise ValueError('Duplicate GAF tag')
                        tags[parts[0]]=(parts[1],parts[2])
                c=counts[assembly];c['alignment_records']+=1;c['summed_query_span_bp']+=hi-lo
                tp=tags.get('tp',('',''))
                c['secondary_records' if tp==('A','S') else 'primary_records' if tp==('A','P') else 'unspecified_type_records']+=1
                c['mapq_unavailable_records']+=mapq in (None,255)
                if block is not None and block>0:
                    c['scoreable_records']+=1;c['matches']+=match;c['alignment_block_bp']+=block
                    if 'NM' in tags:
                        if tags['NM'][0]!='i' or int(tags['NM'][1])<0:raise ValueError('Invalid NM tag')
                        c['nm_records']+=1;c['nm_edits']+=int(tags['NM'][1]);c['nm_block_bp']+=block
                else:c['unscoreable_records']+=1
                batch.append((assembly,query,qlen,lo,hi))
                if len(batch)==10000:
                    db.executemany('INSERT INTO intervals VALUES (?,?,?,?,?)',batch);batch=[]
        db.executemany('INSERT INTO intervals VALUES (?,?,?,?,?)',batch);db.commit()
        db.execute('CREATE INDEX ordered_intervals ON intervals(assembly,query,lo,hi)')
        previous=None;end=0;length=None
        for assembly,query,qlen,lo,hi in db.execute('SELECT assembly,query,qlen,lo,hi FROM intervals ORDER BY assembly,query,lo,hi'):
            key=(assembly,query)
            if key!=previous:
                previous=key;end=0;length=qlen;counts[assembly]['queries']+=1
                counts[assembly]['query_dictionary_bp']+=qlen
            if qlen!=length:raise ValueError('GAF query length changes between alignments')
            counts[assembly]['unique_query_covered_bp']+=max(0,hi-max(lo,end));end=max(end,hi)
    result=[]
    for assembly in sorted(set(mapping.values())):
        c=counts[assembly]
        result.append(dict(assembly=assembly,status='measured' if c['alignment_records'] else 'no biological query records',
            **{key:c[key] for key in ['alignment_records','queries','primary_records','secondary_records','unspecified_type_records',
                'mapq_unavailable_records','summed_query_span_bp','unique_query_covered_bp','query_dictionary_bp',
                'scoreable_records','unscoreable_records','matches','alignment_block_bp','nm_records','nm_edits','nm_block_bp']},
            overlapping_query_span_bp=c['summed_query_span_bp']-c['unique_query_covered_bp'],
            match_fraction=c['matches']/c['alignment_block_bp'] if c['alignment_block_bp'] else '',
            nonmatch_fraction=1-c['matches']/c['alignment_block_bp'] if c['alignment_block_bp'] else '',
            nm_edit_rate=c['nm_edits']/c['nm_block_bp'] if c['nm_block_bp'] else ''))
    write(Path(out)/'construction_gaf_summary.tsv',result,list(result[0]))
    return dict(status='measured',file=Path(path).name,graph_role='construction alignment target; not certified as finalized CLIP',**inventory)


def degree_summary(source,out):
    opener=gzip.open if str(source).endswith('.gz') else open
    counts=Counter();nodes=0;total=0
    with opener(source,'rt') as f:
        for line in f:
            if not line.strip() or line.startswith('#'):continue
            v=line.split()
            if v[0] in ('node.id','node_id'):continue
            if len(v)!=2:raise ValueError('Unsupported ODGI degree table')
            node,degree=map(int,v)
            if node<0 or degree<0:raise ValueError('Negative ODGI degree')
            nodes+=1;total+=degree;counts[degree]+=1
    if not nodes:raise ValueError('Empty ODGI degree output')
    write(Path(out)/'node_degree_histogram.tsv',[dict(degree=k,nodes=v) for k,v in sorted(counts.items())],['degree','nodes'])
    result=dict(nodes=nodes,node_weighted_mean_degree=total/nodes,min_degree=min(counts),max_degree=max(counts))
    (Path(out)/'node_degree_summary.json').write_text(json.dumps(result,indent=2)+'\n')
    return result


def run(directory,bundle,identities,out,gaf=None):
    directory=Path(directory);out=Path(out);out.mkdir(parents=True,exist_ok=True)
    depth=[];metadata=json.loads((directory/'denominators.json').read_text())
    for unit in ('haplotype','individual'):
        n=metadata[unit];bins=read_hist(directory/(unit+'.hist.tsv'),n)
        depth.extend(dict(graph_role='CLIP',scope='whole graph',unit=unit,denominator=n,carrier_count=k,bp=bp) for k,bp in bins.items())
    for row in rows(directory/'regional_coverage.tsv'):
        if row['scope']=='chromosome':
            depth.append(dict(graph_role='CLIP',scope=row['chromosome'],unit='haplotype',denominator=int(row['denominator']),
                              carrier_count=int(row['coverage']),bp=int(row['bp'])))
    write(out/'carrier_depth_histograms.tsv',depth,['graph_role','scope','unit','denominator','carrier_count','bp'])
    grouped=defaultdict(list)
    for row in depth:grouped[row['graph_role'],row['scope'],row['unit'],row['denominator']].append(row)
    summaries=[]
    for (role,scope,unit,n),items in sorted(grouped.items()):
        total=sum(r['bp'] for r in items);represented=sum(r['bp'] for r in items if r['carrier_count']>0)
        summaries.append(dict(graph_role=role,scope=scope,unit=unit,denominator=n,distinct_graph_bp=total,
            represented_graph_bp=represented,unrepresented_graph_bp=total-represented,
            bp_weighted_mean_carriers=sum(r['carrier_count']*r['bp'] for r in items)/represented if represented else ''))
    write(out/'carrier_depth_summary.tsv',summaries,list(summaries[0]))
    graph=rows(directory/'full_clip_graph.tsv')
    if {r['graph'] for r in graph}!={'FULL_support','CLIP_biological'}:raise ValueError('Unexpected FULL/CLIP graph roles')
    if int(next(r['sequence_bp'] for r in graph if r['graph']=='CLIP_biological'))!=sum(read_hist(directory/'haplotype.hist.tsv',metadata['haplotype']).values()):
        raise ValueError('Cached FULL/CLIP accounting and Panacus belong to different graphs')
    write(out/'full_clip_graph.tsv',graph,list(graph[0]))
    partitions=partition_stats(bundle,out)
    alignment=gaf_summary(gaf,identities,out) if gaf else dict(status='unavailable',reason='No retained construction GAF; no alignments were regenerated')
    status=dict(status='completed',graph_roles=['CLIP','FULL support','CLIP construction partitions'],construction_partitions=partitions,
        carrier_depth='distinct biological-unit presence; not read depth or copy number',
        chromosome_additivity='Chromosome unions can overlap; never sum as an additive partition',construction_gaf=alignment,
        full_topology='not measured; retained FULL node/base counts only',independent_read_mapping='not run')
    (out/'evidence_scope.json').write_text(json.dumps(status,indent=2)+'\n')
    (out/'graph_evidence_report.md').write_text('# Graph coverage and retained alignment evidence\n\n'
        '[QC figure](graph_evidence.png) · [PDF](graph_evidence.pdf) · [Explicit scope](evidence_scope.json)\n\n'
        '## Distinct sequence carrier depth\n\n'
        '[Global/chromosome histograms](carrier_depth_histograms.tsv) · [Weighted summaries](carrier_depth_summary.tsv)\n\n'
        'Carrier depth counts biological units visiting distinct graph sequence, deduplicating repeated traversals. It is not read depth or copy number. '
        'Chromosome labels follow existing regional attribution, keep composites/unplaced explicit, and can overlap. '
        'Whole-graph bins include unrepresented sequence; regional attribution contains represented sequence only. '
        'The summary figure shows regular chromosome and unplaced scopes; composite scopes remain in the linked tables to avoid overlapping labels.\n\n'
        '## Retained graph scope\n\n'
        '[FULL/CLIP node and sequence counts](full_clip_graph.tsv) · [Cactus construction-partition counts](construction_partition_stats.tsv)\n\n'
        'FULL is a support graph, not a parallel biological growth analysis. Cactus partition statistics describe its CLIP construction stage before final joined export; '
        'they are not silently equated with final harmonized chromosome unions. FULL topology was not rescanned.\n\n'
        '## Construction GAF\n\n'+
        ('[Assembly-level alignment statistics](construction_gaf_summary.tsv)\n\n' if gaf else 'No retained GAF was available; this is missing evidence, not zero support.\n\n')+
        'These are retained assembly-to-construction-graph alignments, not independent reads or a new alignment to the finalized CLIP graph. '
        'Match fraction is summed residue matches / summed alignment block length over scoreable records; secondary and overlapping records remain included and counted. '
        'Nonmatch fraction is 1 minus that ratio, not an NM edit rate. NM edit rate uses NM-tagged scoreable records only; missing tags remain unavailable. '
        'Unique query coverage is the union of reported query intervals; summed alignment span is not unique coverage. '
        'A missing primary/secondary tag is unspecified, not assumed primary. Query-dictionary bp covers queries appearing in this GAF, not the entire assembly.\n')
    return status


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--degree');p.add_argument('--gaf')
    for name in ('directory','bundle','identities'):p.add_argument('--'+name)
    p.add_argument('--out',required=True);a=p.parse_args();Path(a.out).mkdir(parents=True,exist_ok=True)
    if a.degree:degree_summary(a.degree,a.out)
    else:run(a.directory,a.bundle,a.identities,a.out,a.gaf)
