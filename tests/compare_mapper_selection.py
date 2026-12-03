#!/usr/bin/env python3
"""Paired descriptive comparison of independently audited mapper read tables.

Input tables come from the edit-script audit of retained GAFs. No alignment
filter, statistical independence assumption or biological threshold is added.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import statistics


def read(path):
    with path.open() as handle:
        rows=list(csv.DictReader(handle,delimiter='\t'))
    result={r['read']:r for r in rows}
    if len(result)!=len(rows):raise ValueError(f'Duplicate read IDs: {path}')
    return result


def write(path,rows):
    with path.open('w',newline='') as handle:
        writer=csv.DictWriter(handle,list(rows[0]),delimiter='\t')
        writer.writeheader();writer.writerows(rows)


def summarize(label,rows):
    bp=sum(r['length'] for r in rows)
    g=sum(r['giraffe_matching_bp'] for r in rows)
    a=sum(r['graphaligner_matching_bp'] for r in rows)
    return dict(group=label,reads=len(rows),query_bp=bp,giraffe_matching_bp=g,
        graphaligner_matching_bp=a,net_extra_matching_bp=a-g,
        giraffe_matching_pct=100*g/bp if bp else None,
        graphaligner_matching_pct=100*a/bp if bp else None)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--audit',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    args=p.parse_args();args.out.mkdir(parents=True,exist_ok=True)
    rows=[];sources=[]
    for file in sorted(args.audit.glob('*.giraffe.reads.tsv')):
        sample=file.name.split('.giraffe')[0]
        other=args.audit/f'{sample}.graphaligner.reads.tsv'
        a,b=read(file),read(other)
        if set(a)!=set(b):raise ValueError(f'Mismatched read sets: {sample}')
        for source in (file,other):
            sources.append(dict(file=str(source.resolve()),sha256=hashlib.sha256(source.read_bytes()).hexdigest()))
        for name,r in a.items():
            s=b[name]
            if r['length']!=s['length']:raise ValueError(f'Mismatched read length: {sample}/{name}')
            rows.append(dict(sample=sample,read=name,length=int(r['length']),
                giraffe_matching_bp=int(r['matching_bp']),graphaligner_matching_bp=int(s['matching_bp']),
                graphaligner_best_matching_bp=int(s['best_record_matching_bp']),
                giraffe_records=int(r['records']),graphaligner_records=int(s['records'])))
    if not rows:raise ValueError('No paired operation-audit tables')
    groups=[summarize('all',rows),
        summarize('GA one record',[r for r in rows if r['graphaligner_records']==1]),
        summarize('GA multiple records',[r for r in rows if r['graphaligner_records']>1]),
        summarize('Giraffe no record',[r for r in rows if r['giraffe_records']==0])]
    fractions=[100*r['graphaligner_matching_bp']/r['length'] for r in rows if not r['giraffe_records']]
    summary=dict(groups=groups,
        GA_more_matching_reads=sum(r['graphaligner_matching_bp']>r['giraffe_matching_bp'] for r in rows),
        Giraffe_more_matching_reads=sum(r['graphaligner_matching_bp']<r['giraffe_matching_bp'] for r in rows),
        GA_fraction_for_giraffe_unmapped=dict(min=min(fractions),median=statistics.median(fractions),max=max(fractions)) if fractions else None,
        higher_ga_single_record_bp_reads=sum(r['graphaligner_best_matching_bp']>r['giraffe_matching_bp'] for r in rows))
    write(args.out/'paired_real_reads.tsv',rows)
    write(args.out/'paired_real_groups.tsv',groups)
    write(args.out/'paired_real_sources.tsv',sources)
    (args.out/'paired_real_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))


if __name__=='__main__':main()
