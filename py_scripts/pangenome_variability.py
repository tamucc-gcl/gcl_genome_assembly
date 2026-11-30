"""Carrier-preserving subset variability of CLIP sequence unions.

One bit per biological haplotype, not per path or traversal. Node sequences stay
linked through their common carrier pattern. No independent-base variance or
population confidence intervals are computed.
"""
import argparse
from array import array
from collections import defaultdict
import csv
import gzip
import hashlib
import itertools
import json
import math
from pathlib import Path
import random
import re
import tempfile

import numpy as np
from pangenome_sharing import read_hist
from pangenome_growth_fit import union_points


def table(path,rows,columns):
    with Path(path).open('w',newline='') as f:
        w=csv.DictWriter(f,columns,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(rows)


def groups(path):
    with Path(path).open() as f:rows=list(csv.reader(f,delimiter='\t'))
    if not rows or any(len(r)!=2 or not all(r) for r in rows):raise ValueError('Invalid group map')
    result=dict(rows)
    if len(result)!=len(rows):raise ValueError('Duplicate group path')
    return result


def walk_nodes(kind,walk):
    if kind=='P' and walk.endswith(','):raise ValueError('Unsupported graph walk')
    pattern=r'[<>](\d+)' if kind=='W' else r'(\d+)[+-](?:,|$)'
    end=0
    for match in re.finditer(pattern,walk):
        if match.start()!=end:raise ValueError('Unsupported graph walk')
        end=match.end();yield int(match.group(1))
    if end!=len(walk) or not end:raise ValueError('Unsupported graph walk')


def carriers(gfa,hap_groups,individual_groups,maximum_patterns=1000000):
    h=groups(hap_groups);i=groups(individual_groups)
    if h.keys()!=i.keys():raise ValueError('Haplotype/individual path scopes disagree')
    units=sorted(set(h.values()));individuals=sorted(set(i.values()))
    owners={}
    for p in h:
        if h[p] in owners and owners[h[p]]!=i[p]:raise ValueError('Haplotype belongs to multiple individuals')
        owners[h[p]]=i[p]
    if len(units)>64:raise ValueError('Carrier extraction supports at most 64 haplotypes')
    bits={u:np.uint64(1<<n) for n,u in enumerate(units)}
    ids=array('Q');lengths=array('Q');seen_paths=set()
    opener=gzip.open if str(gfa).endswith('.gz') else open
    with tempfile.TemporaryFile(mode='w+t') as walks:
        with opener(gfa,'rt') as f:
            for line in f:
                if line.startswith('S\t'):
                    fields=line.rstrip('\n').split('\t');node=int(fields[1])
                    if node<0:raise ValueError('Negative graph node ID')
                    if fields[2]=='*':
                        tags=[x[5:] for x in fields[3:] if x.startswith('LN:i:')]
                        if len(tags)!=1:raise ValueError('Sequence-less segment requires one LN tag')
                        length=int(tags[0])
                    else:length=len(fields[2])
                    if length<0:raise ValueError('Negative segment length')
                    ids.append(node);lengths.append(length)
                elif line.startswith(('W\t','P\t')):
                    fields=line.rstrip('\n').split('\t')
                    path='#'.join(fields[1:4]) if fields[0]=='W' else fields[1]
                    if path not in h:raise ValueError('Graph path absent from audited groups: '+path)
                    seen_paths.add(path)
                    walk=fields[6] if fields[0]=='W' else fields[2]
                    walks.write(f'{h[path]}\t{fields[0]}\t{walk}\n')
        if seen_paths!=h.keys():raise ValueError('Audited paths absent from graph')
        node_ids=np.asarray(ids,dtype=np.uint64);node_lengths=np.asarray(lengths,dtype=np.uint64)
        order=np.argsort(node_ids);node_ids=node_ids[order];node_lengths=node_lengths[order]
        del ids,lengths,order
        if not len(node_ids) or np.any(node_ids[1:]==node_ids[:-1]):raise ValueError('Empty/duplicate graph nodes')
        masks=np.zeros(len(node_ids),dtype=np.uint64)
        walks.seek(0)
        for line in walks:
            owner,kind,walk=line.rstrip('\n').split('\t')
            values=walk_nodes(kind,walk)
            while True:
                chunk=np.fromiter(itertools.islice(values,100000),dtype=np.uint64)
                if not len(chunk):break
                index=np.searchsorted(node_ids,chunk)
                if np.any(index>=len(node_ids)):raise ValueError('Unknown node in graph path')
                if np.any(node_ids[index]!=chunk):raise ValueError('Unknown node in graph path')
                # Repeated indices in this assignment all OR the same owner bit.
                masks[index]=masks[index] | bits[owner]
        weights=defaultdict(int)
        for start in range(0,len(masks),1000000):
            a=masks[start:start+1000000];b=node_lengths[start:start+1000000]
            order=np.argsort(a);a=a[order];b=b[order]
            cuts=np.r_[0,np.flatnonzero(a[1:]!=a[:-1])+1]
            sums=np.add.reduceat(b,cuts)
            for pos,weight in zip(cuts,sums):weights[int(a[pos])]+=int(weight)
            if len(weights)>maximum_patterns:raise ValueError('Carrier-pattern resource limit exceeded')
    return dict(weights),units,individuals,owners


def fold_individuals(weights,haplotypes,individuals,owners):
    bits={u:1<<n for n,u in enumerate(individuals)};result=defaultdict(int)
    for mask,bp in weights.items():
        folded=0
        for n,h in enumerate(haplotypes):
            if mask & (1<<n):folded |= bits[owners[h]]
        result[folded]+=bp
    return dict(result)


def hist(weights,n):
    result=dict.fromkeys(range(n+1),0)
    for mask,bp in weights.items():result[mask.bit_count()]+=bp
    return result


def expected(weights,n,m):
    denominator=math.comb(n,m)
    return sum(bp*(1-(math.comb(n-mask.bit_count(),m) if n-mask.bit_count()>=m else 0)/denominator)
               for mask,bp in weights.items())


def distribution(weights,n,maximum_exact=65536,replicates=1000,seed=42,work_budget=100000000):
    if not 1<=n<=64:raise ValueError('Invalid number of biological units')
    if replicates<100 or maximum_exact<1 or work_budget<1:raise ValueError('Invalid variability resource controls')
    patterns=np.array(sorted(weights),dtype=np.uint64)
    bp=np.array([weights[int(x)] for x in patterns],dtype=np.uint64)
    count=(1<<n)-1
    exact=count<=maximum_exact
    sampled_replicates=min(replicates,work_budget//max(1,n*len(patterns)))
    if not exact and sampled_replicates<100:
        return [],dict(status='not estimated',reason='Work budget supports fewer than 100 subsets per size')
    if exact and count*len(patterns)>work_budget:
        return [],dict(status='not estimated',reason='Exact subset evaluation exceeds work budget')
    rng=random.Random(seed);rows=[]
    for m in range(1,n+1):
        combinations=math.comb(n,m)
        enumerated=exact or combinations<=sampled_replicates
        if enumerated:
            subsets=(sum(1<<j for j in c) for c in itertools.combinations(range(n),m))
        else:
            # Independent uniform subsets, sampled with replacement, conditional on m.
            subsets=(sum(1<<j for j in rng.sample(range(n),m)) for _ in range(sampled_replicates))
        values=np.array([int(bp[(patterns & np.uint64(s))!=0].sum()) for s in subsets],dtype=np.float64)
        mean=float(values.mean());theory=expected(weights,n,m)
        if enumerated and abs(mean-theory)>max(1,abs(theory)*1e-12):raise ValueError('Subset mean disagrees with exact expectation')
        # Discrete empirical quantiles: interpolation can exclude every observed
        # value when a tiny cohort has just two possible subset outcomes.
        lo,hi=np.quantile(values,[.025,.975],method='inverted_cdf')
        rows.append(dict(cohort_size=m,expected_bp=theory,subset_mean_bp=mean,lower_bp=lo,upper_bp=hi,
                         subset_sd_bp=float(values.std(ddof=0)),subsets=len(values),
                         method='exact enumeration' if enumerated else 'uniform subset sampling with replacement'))
    return rows,dict(status='estimated',reason='',seed=seed,quantiles=[.025,.975],
                     quantile_method='inverted_cdf',maximum_exact=maximum_exact,replicates=sampled_replicates,
                     interpretation='central 95% subset variability conditional on the observed cohort; not a population confidence interval')


def run(gfa,directory,out,maximum_exact=65536,replicates=1000,seed=42,work_budget=100000000):
    directory=Path(directory);out=Path(out);out.mkdir(parents=True,exist_ok=True)
    meta=json.loads((directory/'denominators.json').read_text())
    if meta['haplotype']>64:
        status=dict(status='not estimated',reason='Carrier extraction supports at most 64 observed haplotypes')
        (out/'variability_scope.json').write_text(json.dumps(status,indent=2)+'\n')
        (out/'variability_report.md').write_text('# Observed-cohort growth variability\n\n'+status['reason']+'\n')
        table(out/'growth_variability.tsv',[],['unit','cohort_size','expected_bp','subset_mean_bp','lower_bp','upper_bp','subset_sd_bp','subsets','method'])
        return status
    weights,haplotypes,individuals,owners=carriers(gfa,directory/'haplotype.groups.tsv',directory/'individual.groups.tsv')
    if (len(haplotypes),len(individuals))!=(meta['haplotype'],meta['individual']):raise ValueError('Biological cohort denominator mismatch')
    table(out/'haplotype_availability.tsv',[dict(individual=i,haplotypes=';'.join(h for h in haplotypes if owners[h]==i),
        observed_haplotypes=sum(owners[h]==i for h in haplotypes)) for i in individuals],['individual','haplotypes','observed_haplotypes'])
    summaries={};all_rows=[];patterns=[];depth=[]
    for unit,units,current in [('haplotype',haplotypes,weights),('individual',individuals,fold_individuals(weights,haplotypes,individuals,owners))]:
        n=len(units)
        bins=hist(current,n)
        if bins!=read_hist(directory/(unit+'.hist.tsv'),n):raise ValueError('Carrier table disagrees with accepted Panacus histogram: '+unit)
        points=dict(union_points(directory/(unit+'.growth.tsv')))
        for m,point in points.items():
            if abs(expected(current,n,m)-point)>1:raise ValueError('Carrier expectation disagrees with Panacus union: '+unit)
        rows,scope=distribution(current,n,maximum_exact,replicates,seed,work_budget)
        scope.update(observed_units=n,carrier_patterns=len(current),histogram_reconciliation='PASS',panacus_union_reconciliation='PASS' if points else 'union curve not requested')
        summaries[unit]=scope
        all_rows.extend(dict(unit=unit,**r) for r in rows)
        patterns.extend(dict(unit=unit,carrier_mask=str(mask),bp=bp) for mask,bp in sorted(current.items()))
        depth.extend(dict(unit=unit,denominator=n,carrier_count=k,distinct_graph_bp=bp) for k,bp in bins.items())
    table(out/'carrier_patterns.tsv',patterns,['unit','carrier_mask','bp'])
    (out/'carrier_units.json').write_text(json.dumps(dict(haplotype=haplotypes,individual=individuals),indent=2)+'\n')
    table(out/'growth_variability.tsv',all_rows,['unit','cohort_size','expected_bp','subset_mean_bp','lower_bp','upper_bp','subset_sd_bp','subsets','method'])
    table(out/'distinct_sequence_depth.tsv',depth,['unit','denominator','carrier_count','distinct_graph_bp'])
    status=dict(graph_role='CLIP',status='completed',groupings=summaries,independent_bases=False,
                fit_parameter_confidence_intervals='not estimated',population_inference='not supplied')
    digest=hashlib.sha256()
    with Path(gfa).open('rb') as f:
        for chunk in iter(lambda:f.read(8*1024*1024),b''):digest.update(chunk)
    status.update(source_gfa=Path(gfa).name,source_gfa_sha256=digest.hexdigest(),source_gfa_bytes=Path(gfa).stat().st_size)
    (out/'variability_scope.json').write_text(json.dumps(status,indent=2)+'\n')
    scope_table='| Unit | Observed units | Status | Reason |\n|---|---:|---|---|\n'+''.join(
        f"| {u} | {s['observed_units']} | {s['status']} | {s['reason']} |\n" for u,s in summaries.items())+'\n'
    (out/'variability_report.md').write_text('# Observed-cohort growth variability\n\n'+scope_table+
        'CLIP distinct graph sequence; a carrier pattern keeps co-occurring sequence linked. Individual presence is the union of its included haplotypes. '
        'The central 95% band describes subsets of this observed cohort, not uncertainty about an unsampled population or fitted model parameters. '
        'It collapses at the full observed cohort by construction. Discrete inverse-CDF quantiles retain actual subset outcomes rather than interpolating between them. '
        'Graph clipping and assembly missingness affect apparent absence.\n\n'
        '[Variability figure](growth_variability.png) · [PDF](growth_variability.pdf) · [All values](growth_variability.tsv) · '
        '[Exact scope and sampling controls](variability_scope.json) · [Carrier patterns](carrier_patterns.tsv) · '
        '[Carrier bit ordering](carrier_units.json) · [Observed haplotype availability](haplotype_availability.tsv) · '
        '[Distinct-sequence carrier-depth histogram](distinct_sequence_depth.tsv)\n\n'
        'Repeated path traversals count once per biological unit. Carrier depth is the number of biological units visiting sequence, '
        'not read depth or inferred copy number. Ordinary regression confidence intervals are deliberately not supplied.\n')
    return status


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('gfa','directory','out'):p.add_argument('--'+name,required=True)
    p.add_argument('--maximum-exact',type=int,default=65536);p.add_argument('--replicates',type=int,default=1000)
    p.add_argument('--seed',type=int,default=42);p.add_argument('--work-budget',type=int,default=100000000)
    a=p.parse_args();run(a.gfa,a.directory,a.out,a.maximum_exact,a.replicates,a.seed,a.work_budget)
