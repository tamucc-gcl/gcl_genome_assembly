"""Normalize the two annotation deliveries and assemble the plant organelle summary."""
from pathlib import Path
import argparse
from collections import Counter
import csv
import json
from urllib.parse import quote

from Bio import SeqIO
from Bio.SeqFeature import SeqFeature, SimpleLocation

NAMES={'mt':'mitogenome','pt':'plastome'}
TOOLS={'mt':'PMGA','pt':'PGA2'}


def read(path):
    with Path(path).open() as handle:
        return list(csv.DictReader(handle,delimiter='\t'))


def value(f,key,default=''):
    return f.qualifiers.get(key,[default])[0]


def write_gff(record,path,tool):
    """Export features using their GenBank parts, retaining biological CDS order."""
    def escape(text):
        return quote(str(text),safe='._-:+')
    with path.open('w') as handle:
        print('##gff-version 3',file=handle)
        print(f'##sequence-region {record.id} 1 {len(record)}',file=handle)
        for i,f in enumerate(record.features,1):
            if f.type=='source':
                continue
            fields={'ID':f'{record.id}.{i}'}
            for key in ('gene','product','locus_tag','trans_splicing','pseudo'):
                if key in f.qualifiers:
                    fields[key]=value(f,key) or 'true'
            attrs=';'.join(k+'='+escape(v) for k,v in fields.items())
            phase=int(value(f,'codon_start','1'))-1
            for part in f.location.parts:
                start=int(part.start)+1
                end=int(part.end)
                if not 1<=start<=end<=len(record) or part.ref:
                    raise ValueError(f'Invalid or remote feature in {record.id}: {part}')
                strand={1:'+',-1:'-'}.get(part.strand,'.')
                print(record.id,tool,f.type,start,end,'.',strand,phase if f.type=='CDS' else '.',attrs,
                      file=handle,sep='\t')
                phase=(phase-len(part))%3


def normalize(sample,tag,species):
    native=Path('pga' if tag=='pt' else 'pmga_native')
    out=Path(NAMES[tag])
    out.mkdir()
    stem=sample+'_'+NAMES[tag]
    seq=SeqIO.read(f'paths/header_{tag}.fa','fasta').seq.upper()
    choices=[]
    for f in sorted(native.rglob('*')):
        if not f.is_file() or f.suffix.lower() not in ('.gb','.gbk','.gbff','.gbf','.genbank'):
            continue
        if not f.stat().st_size:
            continue
        for rec in SeqIO.parse(f,'genbank'):
            if rec.seq.defined and rec.seq.upper()==seq:
                choices.append((len(rec.features),f,rec))
    if not choices:
        raise ValueError(f'No GenBank record exactly matches the {len(seq)} bp {tag} input. Inspect native outputs.')
    _,src,rec=max(choices,key=lambda x:x[0])
    rec.annotations.pop('references',None)  # Exclude template author and submission placeholders.
    rec.id=stem
    rec.name=sample[:12]+'_'+tag
    rec.description=f'{species} {sample} {NAMES[tag]}, candidate sequence'
    rec.annotations.update(molecule_type='DNA',topology='circular',organism=species,source=species)
    source=[f for f in rec.features if f.type=='source']
    if not source:
        source=[SeqFeature(SimpleLocation(0,len(seq),strand=1),type='source')]
        rec.features.insert(0,source[0])
    for f in source:
        f.qualifiers.update(organism=[species],organelle=['mitochondrion' if tag=='mt' else 'plastid:chloroplast'])
    counts=Counter(f.type for f in rec.features)
    if not counts['CDS'] or not (counts['rRNA'] or counts['tRNA']):
        raise ValueError(f'Incomplete annotation classes from {TOOLS[tag]}: {counts}')
    issues=[]
    names=set()
    for f in rec.features:
        if f.location is None:
            raise ValueError('Missing feature location')
        name=value(f,'gene')
        if name and f.type=='CDS':
            names.add(name.lower())
        if f.type!='CDS' or 'pseudo' in f.qualifiers or 'pseudogene' in f.qualifiers:
            continue
        coding=f.extract(seq)[int(value(f,'codon_start','1'))-1:]
        checks=[]
        if len(coding)%3:
            checks.append('length not divisible by three')
        if len(coding)>=3:
            aa=coding[:len(coding)//3*3].translate(table=int(value(f,'transl_table','11')))
            if '*' in aa[:-1]:
                checks.append('internal stop')
        if checks:
            issues.append([name or value(f,'product','unknown'),str(f.location),', '.join(checks)])
    SeqIO.write(rec,out/(stem+'.gb'),'genbank')
    SeqIO.write(rec,out/(stem+'.fasta'),'fasta')
    if SeqIO.read(out/(stem+'.gb'),'genbank').seq.upper()!=seq:
        raise ValueError('GenBank sequence changed on export')
    write_gff(rec,out/(stem+'.gff3'),TOOLS[tag])
    with (out/'coding_checks.tsv').open('w') as h:
        writer=csv.writer(h,delimiter='\t',lineterminator='\n')
        writer.writerow(['name','location','check'])
        writer.writerows(issues)
    stats=dict(sample=sample,organelle=NAMES[tag],annotator=TOOLS[tag],bp=len(seq),
               gc_percent=round(100*(seq.count('G')+seq.count('C'))/len(seq),2),
               CDS=counts['CDS'],tRNA=counts['tRNA'],rRNA=counts['rRNA'],
               nad7=('annotated' if 'nad7' in names else 'not detected') if tag=='mt' else 'NA',
               coding_checks=len(issues),native_record=str(src))
    with (out/(stem+'_stats.tsv')).open('w') as h:
        w=csv.DictWriter(h,fieldnames=list(stats),delimiter='\t',lineterminator='\n')
        w.writeheader()
        w.writerow(stats)


def report(sample,species,reference):
    title=f'{species} · {sample}'
    lines=['# Plant organelle assemblies','',title,'',
           'Both annotated candidates follow the segment order and strand signs printed in the PMAT2 FASTA headers. '
           'The original exports are preserved separately. Each map displays one candidate circular path. '
           'Other configurations may coexist.', '',
           '| Organelle | Length (bp) | GC | CDS | tRNA | rRNA | Annotator | Coding features flagged |',
           '|---|---:|---:|---:|---:|---:|---|---:|']
    links=[]
    stats={}
    for tag,name in NAMES.items():
        stem=f'{name}/{sample}_{name}'
        stats[tag]=s=read(stem+'_stats.tsv')[0]
        lines.append(f"| {name.capitalize()} | {int(s['bp']):,} | {s['gc_percent']}% | {s['CDS']} | "
                     f"{s['tRNA']} | {s['rRNA']} | {s['annotator']} | {s['coding_checks']} |")
        links+=[f'## {name.capitalize()}', '',
                ' · '.join(f'[{label}]({stem}{ext})' for label,ext in
                    [('FASTA','.fasta'),('GenBank','.gb'),('GFF3','.gff3'),('Statistics','_stats.tsv')])+
                f' · [Coding checks]({name}/coding_checks.tsv)','',
                f'![{name} gene map]({stem}_circular.png)','']
    lines+=['','Counts include repeated features. Coding checks flag incomplete codon lengths or internal stops '
            'in the genomic sequence. RNA editing, annotation boundaries and sequence errors can affect these checks.',
            '',f"PMGA mitochondrial *nad7* status — **{stats['mt']['nad7']}**. PGA2 plastid reference — {reference}.",'']
    for tag,name in NAMES.items():
        flags=Counter(r['name'] for r in read(f'{name}/coding_checks.tsv'))
        if flags:
            lines += [f"{name.capitalize()} coding features for review — "+', '.join(f'{k} ({v})' for k,v in flags.items())+'.','']
    warnings=Path('pga/warning.log')
    if warnings.exists():
        lines += ['- '+s.strip() for s in warnings.read_text().splitlines() if s.startswith('Warning')]
        lines+=['']
    lines+=['## Read support for joins','',
            '| Organelle | Distinct windows | Header only | Export only | Both | Neither | Closing window reads (header / export) |',
            '|---|---:|---:|---:|---:|---:|---:|']
    totals=json.loads(Path('validation/validation.json').read_text())
    junctions=read('validation/junctions.tsv')
    for tag,name in NAMES.items():
        rows=[r for r in junctions if r['target']==tag]
        closing,=[r for r in rows if r['closing']=='1']
        unique={(r['start0'],r['span_bp']):r for r in rows}
        counts=Counter(r['evidence'] for r in unique.values())
        lines.append(f"| {name.capitalize()} | {len(unique)} | {counts['header only']} | {counts['export only']} | "
                     f"{counts['both']} | {counts['neither']} | {closing['header_reads']} / {closing['exported_reads']} |")
    lines+=['',f"The reserved ONT partition contained {totals['reads']:,} reads ({totals['bp']:,} bp). "
            'Header uses the printed strand signs. Export uses the opposite strand for each segment, in the same order, '
            'and follows the main GFA links. Header only and Export only count windows with qualifying reads for just that alternative. '
            'A read must span the join and any adjacent repeated segment in one alignment, '
            'including 500 bp on each side, an exact unique 31-mer in each flank, MAPQ 20–254 and no gap of 50 bp or more. '
            'The two organelles were mapped together for each orientation at two start positions. '
            'Counts use distinct read IDs within each window. Several joins can share a window. '
            'Neither means no qualifying span was observed for either orientation. '
            '[Inspect individual joins](../evidence/validation/junctions.tsv).','',
            '## Comparison with Illumina assemblies','',
            '| Organelle | Aligned bp | Bases with an exact match | Unaligned bp | Differences |',
            '|---|---:|---:|---:|---:|']
    for row in read('comparison/alignment.tsv'):
        tag=row['target']
        lines.append(f"| {NAMES[tag].capitalize()} | {int(row['aligned_bp']):,} | {int(row['exact_bp']):,} | "
                     f"[{int(row['unaligned_bp']):,}](../evidence/comparison/{tag}.unaligned.tsv) | "
                     f"[{row['events']}](../evidence/comparison/{tag}.differences.tsv) |")
    lines+=['','GetOrganelle segments were aligned to each candidate with minimap2. Overlapping segments '
            'and repeat copies may give different evidence at one position. An exact match means at least '
            'one alignment agrees at that base. Difference rows are distinct alignment events in zero-based, '
            'half-open candidate coordinates. I indicates extra Illumina bases, D extra candidate bases, X a substitution. '
            'These events require review before polishing.', '',
            '## Gene maps','',
            'The outer tracks show coding regions, tRNAs and rRNAs. The inner track shows GC content. '
            'Split features appear as separate exons with a label on the longest exon where space permits.', '', *links]
    Path('report.md').write_text('\n'.join(lines),encoding='utf-8')


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('step',choices=['normalize','report'])
    p.add_argument('--sample',required=True)
    p.add_argument('--species',required=True)
    p.add_argument('--tag',choices=NAMES)
    p.add_argument('--reference')
    args=p.parse_args()
    if args.step=='normalize':
        normalize(args.sample,args.tag,args.species)
    else:
        report(args.sample,args.species,args.reference)
