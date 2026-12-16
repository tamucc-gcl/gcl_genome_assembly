"""Native assembly alignment and canonical read-kmer evidence for selected windows.

Outputs are measurements with availability, never private/novel/repeat verdicts.
"""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re
import statistics

from pangenome_private_candidates import table,rc,rows
from pangenome_read_alignments import edit_intervals,size


def fasta(path):
    result={};name=None;parts=[]
    with open(path) as handle:
        for line in handle:
            if line.startswith('>'):
                if name is not None:result[name]=''.join(parts)
                name=line[1:].split()[0]
                if name in result:raise ValueError('Duplicate query FASTA name')
                parts=[]
            else:parts.append(line.strip())
    if name is not None:result[name]=''.join(parts)
    if not result:raise ValueError('Empty query FASTA')
    return result


def assembly(paf,queries,regions,target,out):
    seqs=fasta(queries);ledger={r['region_id']:r for r in rows(regions)}
    if seqs.keys()!=ledger.keys():raise ValueError('Query/coordinate ledger mismatch')
    data={name:dict(paired=[],matching=[],records=0,best_match=0,best_identity=None,mapqs=[]) for name in seqs}
    opener=gzip.open if str(paf).endswith('.gz') else open
    with opener(paf,'rt') as source:
        for line in source:
            f=line.rstrip().split('\t')
            if len(f)<12 or f[0] not in data:raise ValueError('Malformed PAF or unexpected query')
            if int(f[1])!=len(seqs[f[0]]):raise ValueError('PAF query length mismatch')
            start,end=int(f[2]),int(f[3])
            if not 0<=start<end<=int(f[1]) or not 0<=int(f[7])<int(f[8])<=int(f[6]):raise ValueError('Invalid PAF coordinates')
            tags={t.split(':',2)[0]:t.split(':',2)[-1] for t in f[12:]}
            paired,matching,ref=edit_intervals(tags,start,end,f[4])
            # Minimap2 --eqx can encode N/N as '='. Those columns are not
            # native residue matches: retain only unambiguous query bases.
            sequence=seqs[f[0]].upper()
            matching=[(a+m.start(),a+m.end()) for a,b in matching
                      for m in re.finditer('[ACGT]+',sequence[a:b])]
            if ref!=int(f[8])-int(f[7]) or size(matching)!=int(f[9]):raise ValueError('PAF edit script disagrees with native counts')
            ops=re.findall(r'(\d+)([=XID])',tags['cg']);columns=sum(int(n) for n,_ in ops)
            # Minimap2 2.31 align.c:mm_update_extra excludes ambiguous columns
            # from PAF blen but retains them in cg; nn records that difference.
            ambiguous=int(tags.get('nn','0'))
            if not 0<=ambiguous<=columns or columns!=int(f[10])+ambiguous:
                raise ValueError('PAF block length plus nn differs from edit-script columns')
            r=data[f[0]];r['paired']+=paired;r['matching']+=matching;r['records']+=1
            if int(f[9])>r['best_match']:
                r['best_match']=int(f[9]);r['best_identity']=int(f[9])/columns
            mapq=int(f[11])
            if not 0<=mapq<=255:raise ValueError('Invalid MAPQ')
            if mapq!=255:r['mapqs'].append(mapq)
    result=[]
    for name,seq in seqs.items():
        r=data[name];region=ledger[name]
        relation='source_assembly' if region['assembly']==target['id'] else 'same_individual_other_assembly' if region['individual']==target['sample'] else 'other_individual'
        result.append(dict(region_id=name,category=region['category'],source_assembly=region['assembly'],source_individual=region['individual'],
            target_assembly=target['id'],target_individual=target['sample'],relation=relation,query_bp=len(seq),
            search_status='alignment_reported' if r['records'] else 'no_alignment_reported',native_records=r['records'],
            paired_query_fraction=size(r['paired'])/len(seq),matching_query_fraction=size(r['matching'])/len(seq),
            best_record_matching_fraction=r['best_match']/len(seq),best_record_identity=r['best_identity'] if r['best_identity'] is not None else '',
            max_available_mapq=max(r['mapqs']) if r['mapqs'] else ''))
    table(Path(out)/'assembly_evidence.tsv',result,list(result[0]))


def query_kmers(seq,k):
    unique=set();valid=0
    for start in range(max(0,len(seq)-k+1)):
        mer=seq[start:start+k].upper()
        if re.fullmatch('[ACGT]+',mer):unique.add(min(mer,rc(mer)));valid+=1
    return unique,valid


def kmers(counts,queries,regions,individual,k,statistics_file,out):
    stats=Path(statistics_file).read_text()
    match=re.search(r'Number of (\d+)-mers',stats)
    if not match or int(match[1])!=k:raise ValueError('Native read database k differs from requested k')
    seqs=fasta(queries);ledger={r['region_id']:r for r in rows(regions)}
    sets={name:query_kmers(seq,k) for name,seq in seqs.items()}
    expected=set().union(*(x[0] for x in sets.values()));observed={}
    opener=gzip.open if str(counts).endswith('.gz') else open
    with opener(counts,'rt') as source:
        for line in source:
            f=line.split()
            if len(f)!=2:raise ValueError('Unexpected meryl print format')
            # Meryl's packed-base ordering can choose the other strand from Python's
            # lexical minimum. Normalize strand equivalence, preserving native counts.
            printed=f[0].upper();mer=min(printed,rc(printed));n=int(f[1])
            if len(mer)!=k or mer not in expected or n<=0 or mer in observed:raise ValueError('Invalid/unexpected sparse canonical kmer count')
            observed[mer]=n
    result=[]
    for name,(mers,valid) in sets.items():
        region=ledger[name];values=[observed.get(mer,0) for mer in mers]
        result.append(dict(region_id=name,category=region['category'],source_assembly=region['assembly'],source_individual=region['individual'],
            read_individual=individual,relation='own_individual' if individual==region['individual'] else 'other_individual',
            status='assessed' if values else 'no_valid_query_kmers',k=k,query_bp=len(seqs[name]),valid_query_positions=valid,
            distinct_query_kmers=len(mers),distinct_observed_kmers=sum(n>0 for n in values),
            fraction_observed=sum(n>0 for n in values)/len(values) if values else '',
            median_read_multiplicity=statistics.median(values) if values else '',mean_read_multiplicity=statistics.mean(values) if values else '',
            max_read_multiplicity=max(values) if values else '',control_for=region['control_for']))
    table(Path(out)/'read_kmer_evidence.tsv',result,list(result[0]))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest='command',required=True)
    a=sub.add_parser('assembly')
    for name in ('paf','queries','regions','target','out'):a.add_argument('--'+name,type=Path,required=True)
    a=sub.add_parser('kmers')
    for name in ('counts','queries','regions','statistics','out'):a.add_argument('--'+name,type=Path,required=True)
    a.add_argument('--individual',required=True);a.add_argument('--k',type=int,required=True)
    args=p.parse_args();args.out.mkdir(parents=True,exist_ok=True)
    if args.command=='assembly':assembly(args.paf,args.queries,args.regions,json.loads(args.target.read_text()),args.out)
    else:kmers(args.counts,args.queries,args.regions,args.individual,args.k,args.statistics,args.out)
