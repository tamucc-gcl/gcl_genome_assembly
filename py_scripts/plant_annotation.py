"""Normalize the two annotation deliveries and assemble the plant organelle summary."""
from pathlib import Path
import argparse
from collections import Counter
import csv
import json
from io import StringIO
import re
import warnings
from Bio.Data import CodonTable
from urllib.parse import quote

from Bio import BiopythonParserWarning, SeqIO
from Bio.SeqFeature import SeqFeature, SimpleLocation

NAMES={'mt':'mitogenome','pt':'plastome'}
TOOLS={'mt':'PMGA','pt':'PGA2'}


def read(path):
    with Path(path).open() as handle:
        return list(csv.DictReader(handle,delimiter='\t'))


def value(f,key,default=''):
    return f.qualifiers.get(key,[default])[0]


def read_pga(path):
    """Normalize PGA2's linked rps12 notation before parsing the feature table."""
    text=path.read_text()
    # PGA2 emits a compact LOCUS header with nonstandard column spacing.
    text=re.sub(r'^LOCUS +(\S{1,16}) +(\d+) bp +DNA +circular PLN (\d\d-[A-Z]{3}-\d{4})\n',
                lambda m: f'LOCUS       {m[1]:<16} {m[2]:>11} bp    DNA     circular PLN {m[3]}\n',
                text,count=1)
    edits=[]

    def linked(match):
        # Reverse-complementing two concatenated exons reverses their order.
        # This exact PGA2 form lists the pair in ascending genomic order.
        first,low,high=match.group(2,3,4)
        spans=[tuple(map(int,part.split('..'))) for part in (first,low,high)]
        if any(start<1 or start>end for start,end in spans) or spans[1][1]>=spans[2][0]:
            raise ValueError(f'Unexpected PGA2 rps12 exon order: {match[1]}')
        location=f'join({first},complement({high}),complement({low}))'
        edits.append(dict(gene='rps12',original=match[1],normalized=location))
        return '     CDS             '+location

    text=re.sub(r'^     CDS +('
                r'join\((\d+\.\.\d+),complement\((\d+\.\.\d+),(\d+\.\.\d+)\)\))'
                r'(?=\n +/gene="rps12"\s*$)',linked,text,flags=re.MULTILINE)
    with warnings.catch_warnings():
        # Never silently turn a malformed interval into an origin-spanning feature.
        warnings.filterwarnings('error',r'Attempting to fix invalid location|Could not parse feature location',
                                BiopythonParserWarning)
        return SeqIO.read(StringIO(text),'genbank'),edits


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
            for key in ('gene','product','locus_tag','trans_splicing','pseudo','pseudogene','note'):
                if key in f.qualifiers:
                    fields[key]=' / '.join(f.qualifiers[key]) or 'true'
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
    seq=SeqIO.read(f'validation/{tag}.fa','fasta').seq.upper()
    choices=[]
    for f in sorted(native.rglob('*')):
        if not f.is_file() or f.suffix.lower() not in ('.gb','.gbk','.gbff','.gbf','.genbank'):
            continue
        if not f.stat().st_size:
            continue
        records=[read_pga(f)] if tag=='pt' else ((r,[]) for r in SeqIO.parse(f,'genbank'))
        for rec,location_edits in records:
            if rec.seq.defined and rec.seq.upper()==seq:
                choices.append((len(rec.features),f,rec,location_edits))
    if not choices:
        raise ValueError(f'No GenBank record exactly matches the {len(seq)} bp {tag} input. Inspect native outputs.')
    _,src,rec,location_edits=max(choices,key=lambda x:x[0])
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
    notes=[]
    names=Counter()
    edits=[]
    split=[]
    for feature in rec.features:
        if feature.location is None:
            raise ValueError('Missing feature location')
        if feature.type not in ('CDS','tRNA','rRNA'):
            continue
        gene=value(feature,'gene')
        if gene:
            names[gene]+=1
        label=gene or value(feature,'product','unknown')
        if feature.type!='CDS' or 'pseudo' in feature.qualifiers or 'pseudogene' in feature.qualifiers:
            continue
        text=' / '.join(feature.qualifiers.get('note',[]))
        if text:
            notes.append(f'{label} — {text}')
        if 'editing' in text.lower() or 'editing' in value(feature,'exception').lower():
            edits.append(label)
        strands={p.strand for p in feature.location.parts}
        if len(strands)>1 or 'trans_splicing' in feature.qualifiers or 'trans-splicing' in text.lower():
            split.append(label)
        coding=feature.extract(seq)[int(value(feature,'codon_start','1'))-1:]
        table=CodonTable.unambiguous_dna_by_id[int(value(feature,'transl_table','11'))]
        checks=[]
        start,stop=str(coding[:3]),str(coding[-3:])
        if start not in table.start_codons or 'start codon is not determined' in text.lower():
            checks.append('check start')
        if len(coding)%3:
            checks.append('length not divisible by three')
        if len(coding)%3 or stop not in table.stop_codons or 'stop codon is not determined' in text.lower():
            checks.append('check stop')
        if len(coding)>=3:
            aa=coding[:len(coding)//3*3].translate(table=table.id)
            if '*' in (aa if len(coding)%3 else aa[:-1]):
                checks.append('internal stop')
        if checks:
            issues.append([label,str(feature.location),len(coding),start,stop,', '.join(checks),text])
    SeqIO.write(rec,out/(stem+'.gb'),'genbank')
    SeqIO.write(rec,out/(stem+'.fasta'),'fasta')
    if SeqIO.read(out/(stem+'.gb'),'genbank').seq.upper()!=seq:
        raise ValueError('GenBank sequence changed on export')
    write_gff(rec,out/(stem+'.gff3'),TOOLS[tag])
    with (out/'coding_checks.tsv').open('w') as h:
        writer=csv.writer(h,delimiter='\t',lineterminator='\n')
        writer.writerow(['name','location','bp','first_triplet','last_triplet','check','annotator_note'])
        writer.writerows(issues)
    # Earlier native submission checks sometimes describe a different gene model.
    native_warnings=[]
    if tag=='pt':
        warning=native/'warning.log'
        if warning.exists():
            native_warnings=[s for s in warning.read_text().splitlines() if s.startswith('Warning')]
    else:
        for file in ('errorsummary.val','plantmt.maker.val'):
            if (native/file).exists():
                (out/file).write_bytes((native/file).read_bytes())
        if (out/'errorsummary.val').exists():
            native_warnings=[s.strip() for s in (out/'errorsummary.val').read_text().splitlines() if s.strip()]
        else:
            native_warnings.append('Intermediate validator summary unavailable')
        log=(native/'run.log').read_text(errors='replace')
        if 'tar: Annotation: Cannot stat' in log:
            native_warnings.append('PMGA could not package its auxiliary Annotation directory. The final GenBank record was read directly.')
    stats=dict(sample=sample,organelle=NAMES[tag],annotator=TOOLS[tag],bp=len(seq),
               gc_percent=round(100*(seq.count('G')+seq.count('C'))/len(seq),2),
               CDS=counts['CDS'],tRNA=counts['tRNA'],rRNA=counts['rRNA'],
               nad7=('annotated' if any(value(f,'gene').lower()=='nad7' and f.type=='CDS' for f in rec.features)
                     else 'not detected') if tag=='mt' else 'NA',
               coding_checks=len(issues),native_record=str(src))
    write_stats(out/(stem+'_stats.tsv'),[stats])
    audit={'location_edits':location_edits,'warnings':native_warnings,'notes':sorted(set(notes)),'editing':sorted(set(edits)),
           'split':sorted(set(split)),'duplicate':[f'{k} ({v})' for k,v in sorted(names.items()) if v>1]}
    (out/'annotation_qc.json').write_text(json.dumps(audit,indent=2)+'\n')


def write_stats(path,rows):
    with path.open('w') as h:
        writer=csv.DictWriter(h,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def report(sample,species,reference,compare):
    info=json.loads(Path('validation/decision.json').read_text())
    totals=json.loads(Path('validation/validation.json').read_text())
    junctions=read('validation/junctions.tsv')
    aligned={r['target']:r for r in read('comparison/alignment.tsv')} if compare else {}
    lines=['# Plant organelle assemblies','',f'{species} · {sample}','',
           '| Organelle | Length (bp) | GC | CDS | tRNA | rRNA | Coding features flagged |',
           '|---|---:|---:|---:|---:|---:|---:|']
    support=['## ONT junction support','',
             '| Organelle | Export | Selected | Joins | Distinct windows | Header only | Opposite only | Both | Neither | Closing reads (header / opposite) |',
             '|---|---|---|---:|---:|---:|---:|---:|---:|---:|']
    details=[]
    summary=[]
    for tag,name in NAMES.items():
        record=info[tag]
        choice=record['choice']
        rows=[r for r in junctions if r['target']==tag]
        unique={(r['start0'],r['span_bp']):r for r in rows}
        counts=Counter(r['evidence'] for r in unique.values())
        closing=next((r for r in rows if r['closing']=='1'),None)
        closure=f"{closing['header_reads']} / {closing['opposite_reads']}" if closing else '—'
        support.append(f"| {name.capitalize()} | {record.get('export','—')} | {choice} | {len(rows)} | {len(unique)} | "
                       f"{counts['header only']} | {counts['opposite only']} | {counts['both']} | {counts['neither']} | {closure} |")
        entry=dict(sample=sample,organelle=name,bp='NA',choice=choice,windows=len(unique),
                   closing_reads='NA',CDS='NA',tRNA='NA',rRNA='NA',review='')
        summary.append(entry)
        details.extend(['## '+name.capitalize(),''])
        if choice=='unresolved':
            entry['review']=record.get('error','Ambiguous or incomplete junction support')
            details.extend([entry['review']+'. No sequence was used for nuclear filtering or annotation.',''])
            lines.append(f'| {name.capitalize()} | Unresolved | — | — | — | — | — |')
            continue
        stem=f'{name}/{sample}_{name}'
        stats=read(stem+'_stats.tsv')[0]
        entry.update({k:stats[k] for k in ('bp','CDS','tRNA','rRNA')})
        entry['closing_reads']=closing[choice+'_reads']
        qc=json.loads(Path(name,'annotation_qc.json').read_text())
        flags=read(f'{name}/coding_checks.tsv')
        flagged=Counter(r['name'] for r in flags)
        review=[]
        if flagged:
            review.append(f"{len(flags)} coding features to check ({', '.join(sorted(flagged))})")
        if tag=='mt' and stats['nad7']!='annotated':
            review.append('nad7 was not detected')
        if tag=='pt' and qc['warnings']:
            omitted=[]
            for warning in qc['warnings']:
                match=re.search(r'Warning:\s*(\S+).*?has not been annotated(?: due to (.*?))?[!.]*$',warning,re.I)
                if match:
                    gene, reason=match.groups()
                    omitted.append(gene + (f' ({reason})' if reason else ''))
            if omitted:
                review.append('PGA2 omitted ' + ', '.join(omitted))
                details+=['**Omitted from the plastome annotation**','',', '.join(omitted),'']
            other=len(qc['warnings'])-len(omitted)
            if other:
                review.append(f"{other} additional PGA2 warning{'s' if other!=1 else ''}" if omitted
                              else f"{other} PGA2 warning{'s' if other!=1 else ''}")
        if compare and tag not in aligned:
            review.append('Illumina comparison unavailable')
        entry['review']='. '.join(review)
        lines.append(f"| {name.capitalize()} | {int(stats['bp']):,} | {stats['gc_percent']}% | {stats['CDS']} | "
                     f"{stats['tRNA']} | {stats['rRNA']} | {len(flags)} |")
        details+=[' · '.join(f'[{label}]({stem}{ext})' for label,ext in
                            [('FASTA','.fasta'),('GenBank','.gb'),('GFF3','.gff3'),('Statistics','_stats.tsv')])+
                  f' · [Coding checks]({name}/coding_checks.tsv)','',
                  (f"PMGA annotated the mitochondrial genome. *nad7* was {stats['nad7']}." if tag=='mt'
                   else f'PGA2 used plastid reference {reference}.'),'',
                  '| Final annotation check | Features |','|---|---|']
        for check in ['check start','check stop','length not divisible by three','internal stop']:
            found=Counter(r['name'] for r in flags if check in r['check'])
            details.append(f"| {check.capitalize()} | "+(', '.join(f'{k} ({v})' for k,v in sorted(found.items())) or 'None')+' |')
        for label,key in [('Possible RNA editing from annotator notes','editing'),
                          ('Mixed-strand or trans-splicing candidates','split'),
                          ('Repeated feature names','duplicate')]:
            details.append(f"| {label} | "+(', '.join(qc[key]) or 'None')+' |')
        details+=['',f'![{name} gene map]({stem}_circular.png)','']
        if qc.get('location_edits'):
            details+=['### GenBank location formatting','',
                      'PGA2 grouped two reverse-strand exons under one complement. The exported CDS lists them separately in translation order. All exon boundaries are unchanged.','',
                      '| Gene | PGA2 location | Exported location |','|---|---|---|']
            details+=[f"| {x['gene']} | {x['original']} | {x['normalized']} |" for x in qc['location_edits']]
            details+=['']
        if qc['notes']:
            details+=['### Annotator notes','']+['- '+x for x in qc['notes']]+['']
        if tag=='mt':
            details+=['### PMGA intermediate validation','',
                      'These checks refer to earlier feature models. Coordinates and exon boundaries may differ from the final GenBank record.','']
            for f in ('errorsummary.val','plantmt.maker.val'):
                if Path(name,f).exists() and Path(name,f).stat().st_size:
                    details+=[f'[{f}]({name}/{f})','']
        if qc['warnings']:
            details+=['- '+x for x in qc['warnings']]+['']
    lines+=['','Counts include repeated features. Coding checks use the final genomic sequence before RNA editing. '
            'Flagged genes need review before submission. No bases or gene boundaries were adjusted.','',*support,'',
            f"Junction checks used {totals['reads']:,} raw ONT reads ({totals['bp']:,} bp). "
            'These reads participated in nuclear error correction. Their parent groups were excluded from the corrected reads supplied to PMAT2.','',
            'Header follows the printed segment signs. Opposite reverses each segment independently. '
            'A candidate is selected only if every distinct window has exclusive support, including the closing join. '
            'Multiple joins can share a window. These observations support local adjacencies and do not establish a unique physical chromosome structure.','',
            'A qualifying alignment spans adjacent repeats with 500 bp of flanking sequence on each side, '
            'an exact 31-mer unique among the candidate organelles in each flank, MAPQ 20–254 and no gap of 50 bp or more. '
            'Reads are counted once per window across two rotations. '
            '[All junctions](evidence/validation/junctions.tsv) · [Read partition](evidence/sampling.json) · '
            '[Corrected read selection](evidence/export.json)','']
    if compare:
        lines+=['## Illumina comparison','',
                '| Organelle | Aligned bp | Bases with an exact match | Unaligned bp | Difference events |',
                '|---|---:|---:|---:|---:|']
        for tag,name in NAMES.items():
            if tag not in aligned:
                lines.append(f'| {name.capitalize()} | Unavailable | — | — | — |')
                continue
            row=aligned[tag]
            lines.append(f"| {name.capitalize()} | {int(row['aligned_bp']):,} | {int(row['exact_bp']):,} | "
                         f"[{int(row['unaligned_bp']):,}](evidence/comparison/{tag}.unaligned.tsv) | "
                         f"[{row['events']}](evidence/comparison/{tag}.differences.tsv) |")
        lines+=['','GetOrganelle segments may overlap. One exact alignment is sufficient to count a base as matched. '
                'Difference events include alternative repeat matches and use zero-based, half-open candidate coordinates. '
                'I indicates extra Illumina bases, D extra candidate bases and X a substitution.','']
    lines+=['The maps show coding regions, tRNAs, rRNAs and GC content. Split features appear as separate exons.','',*details]
    Path('report.md').write_text('\n'.join(lines),encoding='utf-8')
    write_stats(Path('summary.tsv'),summary)
    Path('versions.tsv').write_text('process\ttool\tversion\nPLANT_ORGANELLES\tPMAT2\t2.2.0\n'
        'PLANT_ORGANELLES\thifiasm\t0.25.0\nPLANT_ORGANELLES\tminimap2\t2.31\n'+
        ('PLANT_ORGANELLES\tPGA2\t858d9b7\n' if info['pt']['choice']!='unresolved' else '')+
        ('PLANT_ORGANELLES\tPMGA\tFigshare-49723380\n' if info['mt']['choice']!='unresolved' else ''))


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('step',choices=['normalize','report'])
    p.add_argument('--sample',required=True)
    p.add_argument('--species',required=True)
    p.add_argument('--tag',choices=NAMES)
    p.add_argument('--reference')
    p.add_argument('--compare',action='store_true')
    args=p.parse_args()
    if args.step=='normalize':
        normalize(args.sample,args.tag,args.species)
    else:
        report(args.sample,args.species,args.reference,args.compare)
