"""Summarize retained Swave records without invoking the caller or modifying evidence."""
import argparse
import csv
import json
import math
import re
from collections import Counter
from pathlib import Path


def read(path):
    with path.open() as handle:
        yield from csv.DictReader(handle, delimiter='\t')


def write(path, header, data):
    with path.open('w', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(header.split())
        writer.writerows(data)


def group(label):
    if '+' in label:
        return 'Compound'
    if label.startswith('hyperCPX_'):
        return 'hyperCPX'
    return label or 'Unclassified'


def summarize(source, prepared, out):
    csv.field_size_limit(2**31-1)
    plan = json.loads((source/'scope.json').read_text())
    if plan != json.loads((prepared/'plan.json').read_text()):
        raise ValueError('Prepared graph and retained Swave scope differ')
    out.mkdir(parents=True, exist_ok=True)
    lengths = {}
    for key, chrom in plan['parts'].items():
        with (prepared/key/'reference.fasta').open() as handle:
            if next(handle).strip() != '>'+chrom:
                raise ValueError('Unexpected reference for '+chrom)
            lengths[chrom] = sum(len(line.strip()) for line in handle)
    types, filters, bins, compounds, native = (Counter() for _ in range(5))
    for row in read(source/'native_events.tsv'):
        chrom, label = row['chromosome'], row['native_type']
        category = group(label)
        native[chrom, label] += 1
        types[chrom, category] += 1
        filters[category, row['native_filter'] or 'Unspecified'] += 1
        if category == 'Compound':
            compounds[label] += 1
        value = row['native_svlen']
        size = abs(int(value)) if re.fullmatch(r'-?[0-9]+', value) else 0
        if size:
            bins[category, math.floor(math.log10(size)*10)] += 1
    expected = {(r['chromosome'], r['call_type']): int(r['records']) for r in read(source/'type_sizes.tsv')}
    if native != Counter(expected):
        raise ValueError('Retained calls disagree with chromosome and type totals')
    windows, sites, records, called, failed = (Counter() for _ in range(5))
    width = 1000000
    if plan['parts']:
        for row in read(source/'site_outcomes.tsv'):
            chrom, pos = row['chromosome'], int(row['source_vcf_pos'])
            if not 1 <= pos <= lengths[chrom]:
                raise ValueError(f'Invalid reference position {chrom}:{pos}')
            sites[chrom] += 1
            count = int(row['native_split_records'])
            records[chrom] += count
            if row['status'] == 'unassessed_projection_error':
                failed[chrom] += 1
                if count:
                    raise ValueError('Unassessed site has calls')
            elif count:
                windows[chrom, (pos-1)//width] += 1
                called[chrom] += 1
    for chrom, counts in plan['counts'].items():
        if sites[chrom] != counts.get('eligible', 0) or records[chrom] != sum(n for (c,_),n in native.items() if c==chrom):
            raise ValueError('Site and record totals disagree for '+chrom)
    write(out/'sv_counts.tsv','chromosome category records',((*k,n) for k,n in sorted(types.items())))
    write(out/'sv_filters.tsv','category filter records',((*k,n) for k,n in sorted(filters.items())))
    write(out/'sv_lengths.tsv','category log10_lower log10_upper records',((c,b/10,(b+1)/10,n) for (c,b),n in sorted(bins.items())))
    write(out/'sv_compounds.tsv','label records',sorted(compounds.items(),key=lambda x:(-x[1],x[0])))
    def density():
        for chrom, length in lengths.items():
            for start in range(0,length,width):
                end = min(start+width,length)
                n = windows[chrom,start//width]
                yield chrom,start,end,n,n*width/(end-start)
    write(out/'sv_density.tsv','chromosome start0 end_exclusive sites sites_per_mb',density())
    total, eligible, emitting, skipped = map(lambda c:sum(c.values()), (types,sites,called,failed))
    categories = Counter()
    for (_,cat),n in types.items():
        categories[cat] += n
    lines = ['# Structural variation across the graph','',
        f'Scope covers {len(plan["counts"]):,} reference sequences with raw records. Of {eligible:,} eligible top-level sites, {emitting:,} produced {total:,} split allele records, {eligible-emitting-skipped:,} had no split record and {skipped:,} remained unassessed due to projection errors.','',
        'Call types — '+(', '.join(f'{k} {v:,}' for k,v in categories.most_common()) or 'none'),'',
        '![Split allele records by type and chromosome](native_calls.png)','',
        'Counts include all filter levels. Compound records have a + in the native label. The hyperCPX category groups remaining hyperCPX subtypes. [Counts](sv_counts.tsv)','',
        '![Affected lengths by type](sv_lengths.png)','',
        f'Absolute SVLEN describes affected length. Each panel shows percentages within its group in equal log-width bins. {total-sum(bins.values()):,} records lacked a positive absolute length. [Length bins](sv_lengths.tsv)','',
        '## Distribution along reference sequences','',
        '![Source sites per Mb](sv_density.png)','',
        'Each site with one or more split records contributes once at its raw VCF position. Windows span 1 Mb except at sequence ends, where short windows can amplify rates. Blank space is outside the reference. Sequences without eligible sites are omitted. [Window counts and spans](sv_density.tsv)','',
        '## Caller filters','',
        '![Filter proportions by type](sv_filters.png)','',
        'Filter labels describe native caller assessments. They do not independently validate variants. [Filter counts](sv_filters.tsv)','',
        '## Compound records','',
        '![Most frequent compound labels](sv_compounds.png)','',
        'Ordered combinations retain the original component order. Each record is counted once. [All compound labels](sv_compounds.tsv)','']
    (out/'sv_summary.md').write_text('\n'.join(lines)+'\n')
    if source.resolve() == out.resolve():
        detail = out/'swave_pilot_report.md'
        old = detail.read_text()
        detail.write_text('\n'.join(lines)+'\n## Reference and site accounting\n\n'+old.split('\n\n',2)[2])
    print(f'{total} records, {emitting} emitting sites, {skipped} unassessed')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    for name in ('source','prepared','out'):
        parser.add_argument('--'+name,type=Path,required=True)
    args=parser.parse_args()
    summarize(args.source,args.prepared,args.out)
