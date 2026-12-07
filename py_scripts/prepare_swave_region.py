"""Raw-allele adapter. Keep source AT and GT evidence; do not re-call variants."""
import argparse,gzip,hashlib,json,re
from collections import Counter
from pathlib import Path
from swave_pilot import read_vcf,info,project_gt,table,fasta,node_fasta,rc,sha

def source_records(m):
    if not m.get('variants_raw_index'):
        yield from read_vcf(m['variants_raw']);return
    import pysam
    with pysam.TabixFile(m['variants_raw'],index=m['variants_raw_index']) as indexed:
        for line in indexed.header:yield line+'\n',None
        for line in indexed.fetch(m['chromosome'],m['start'],m['end']):yield line+'\n',line.split('\t')

def prepare(manifest,out,whole=False):
    m=json.loads(manifest.read_text());out.mkdir(parents=True,exist_ok=True)
    groups={};ref=next(r for r in m['members'] if r['id']==m['reference_id'])
    for row in m['members']:
        base,sep,hap=row['graph_name'].rpartition('.')
        column=base if sep and hap.isdigit() else row['graph_name'];phase=int(hap) if sep and hap.isdigit() else 0
        groups.setdefault(column,[]).append((phase,row))
    for values in groups.values():values.sort(key=lambda x:x[0])
    header=[];candidates=[];counts=Counter();seen_snarls=set();source_columns=None
    by_chrom={}
    if whole:
        reference_names=set()
        with open(ref['fasta']) as handle:
            for line in handle:
                if not line.startswith('>'):continue
                name=line[1:].split()[0]
                if name in reference_names:raise ValueError(f'Duplicate reference sequence {name!r}')
                reference_names.add(name)
        alternate=Counter()
        if not reference_names:raise ValueError(f"Empty reference FASTA: {ref['fasta']}")
        for key in ('chromosome','start','end','seed','limit','selection'):
            m.pop(key,None)
    for line,v in (read_vcf(m['variants_raw']) if whole else source_records(m)):
        if v is None:
            header.append(line)
            if line.startswith('#CHROM'):
                source_columns=line.rstrip().split('\t')[9:]
                if set(source_columns)!=set(groups):raise ValueError('Raw VCF columns differ from audited graph aliases')
            continue
        if whole:
            if v[0] not in reference_names:
                match=re.fullmatch(r'(.+)_[0-9]+_alt',v[0])
                if not match or match[1] not in reference_names:
                    raise ValueError(f"Unknown GREF coordinate {v[0]!r} at POS {v[1]} in {m['variants_raw']}. No exact reference or recognized alternate in {ref['fasta']}")
                alternate[v[0]]+=1
                continue
            if v[0] not in by_chrom:by_chrom[v[0]]=(Counter(),[],set())
            counts,candidates,seen_snarls=by_chrom[v[0]]
        elif v[0]!=m['chromosome']:continue
        pos=int(v[1])-1;end=pos+len(v[3])
        if not whole and not (m['start']<=pos and end<=m['end']):continue
        counts['records_in_interval']+=1;meta=info(v[7]);alleles=[v[3]]+v[4].split(',')
        if meta.get('LV')!='0':counts['excluded_non_top_level']+=1;continue
        if max(map(len,alleles))<50:counts['excluded_below_native_50bp']+=1;continue
        if not whole and (max(map(len,alleles))>50000 or len(alleles)>16):counts['excluded_pilot_size_cap']+=1;continue
        if 'AT' not in meta or not re.fullmatch(r'>[A-Za-z0-9]+>[A-Za-z0-9]+',v[2]):counts['excluded_missing_or_unsupported_path_contract']+=1;continue
        paths=meta['AT'].split(',')
        if len(paths)!=len(alleles):raise ValueError('AT count does not match raw alleles')
        adapted=list(v);adapted[8]='GT';gt_rows=[]
        try:
            for index,column in enumerate(source_columns,9):
                phases=[p for p,_ in groups[column]];gt,reason=project_gt(v[index],v[8],phases)
                if any(a!='.' and int(a)>=len(alleles) for a in re.split('[|/]',gt)):raise ValueError('GT allele outside AT')
                adapted[index]=gt;gt_rows.append(dict(source_id=v[2],vcf_column=column,source_gt=v[index],source_format=v[8],adapted_gt=gt,reason=reason or 'observed_phase_projection'))
        except ValueError:counts['excluded_identity_or_phase_contract']+=1;continue
        if v[2] in seen_snarls:counts['excluded_duplicate_snarl_native_first_record_policy']+=1;continue
        seen_snarls.add(v[2])
        if whole:
            candidates.append((None,v,adapted,gt_rows));counts['eligible']+=1
            continue
        rank=hashlib.sha256((m['seed']+'\0'+'\t'.join(v)).encode()).hexdigest();candidates.append((rank,v,adapted,gt_rows));counts['eligible']+=1
    if source_columns is None:raise ValueError('Missing raw VCF header')
    if whole:
        table(out/'alternate_coordinates.tsv',
              (dict(coordinate=k,reference=k.rsplit('_',2)[0],records=n) for k,n in alternate.items()),
              ['coordinate','reference','records'])
        counts_by_chrom={c:dict(vals[0]) for c,vals in by_chrom.items()}
        jobs=[(f'part{i:05d}',c,vals[1]) for i,(c,vals) in enumerate(by_chrom.items()) if vals[1]]
        (out/'plan.json').write_text(json.dumps(dict(counts=counts_by_chrom,
            alternate_coordinates=len(alternate),excluded_alternate_records=sum(alternate.values()),
            raw_records=sum(alternate.values())+sum(c['records_in_interval'] for c in counts_by_chrom.values()),
            parts={key:c for key,c,_ in jobs},
            source={k:m[k] for k in ('taxid','variant_gfa_sha256','variants_raw_sha256','reference_id')}),indent=2))
    else:
        selected=sorted(candidates,key=lambda x:x[0])[:m['limit']]
        if not selected:raise ValueError('No eligible raw sites in declared region')
        jobs=[('',m['chromosome'],selected)]
    if not jobs:return
    needed=set()
    for _,_,selected in jobs:
        for _,v,_,_ in selected:
            for path in info(v[7])['AT'].split(','):
                tokens=re.findall('[><][A-Za-z0-9]+',path)
                if ''.join(tokens)!=path or len(tokens)<2:raise ValueError('Malformed raw AT traversal')
                needed.update(t[1:] for t in tokens)
    nodes={};opener=gzip.open if m['variant_gfa'].endswith('.gz') else open
    with opener(m['variant_gfa'],'rt') as f:
        for line in f:
            if line.startswith('S\t'):
                v=line.rstrip().split('\t')
                if v[1] in needed:
                    if v[1] in nodes or v[2]=='*':raise ValueError('Duplicate/sequence-less selected graph node')
                    nodes[v[1]]=v[2]
                if len(nodes)==len(needed):break
    if nodes.keys()!=needed:raise ValueError('Raw VCF allele nodes absent from matched GREF GFA')
    for key,chrom,selected in jobs:
        local=dict(m,chromosome=chrom)
        write_part(local,out/key,ref,groups,source_columns,header,selected,nodes,
                   by_chrom[chrom][0] if whole else counts,whole)


def write_part(m,out,ref,groups,source_columns,header,selected,nodes,counts,whole):
    out.mkdir(exist_ok=True)
    needed={token for _,v,_,_ in selected for token in re.findall('[><]([A-Za-z0-9]+)',info(v[7])['AT'])}
    # Swave consumes graph-node DNA plus raw AT, not links/assembly paths here.
    # This is explicitly an allele-node bundle, not a reconstructed regional graph.
    with open(out/'graph.gfa','w') as f:
        f.write('H\tVN:Z:1.1\n')
        for node in sorted(needed):f.write('S\t'+node+'\t'+nodes[node]+'\n')
    sequence={};name=None;parts=[]
    with open(ref['fasta']) as f:
        for line in f:
            if line.startswith('>'):
                if name==m['chromosome']:break
                name=line[1:].split()[0];parts=[]
            elif name==m['chromosome']:parts.append(line.strip())
    if name!=m['chromosome'] or not parts:raise ValueError(f"Missing or empty reference sequence {m['chromosome']!r} in {ref['fasta']}")
    sequence[m['chromosome']]=''.join(parts);fasta(out/'reference.fasta',sequence)
    reference=sequence[m['chromosome']];site_rows=[];gt_rows=[]
    for _,v,_,gts in selected:
        pos=int(v[1])-1
        site=f'{v[0]}:{v[1]} ID={v[2]}'
        if reference[pos:pos+len(v[3])].upper()!=v[3].upper():raise ValueError(f'{site}: raw VCF REF differs from audited source FASTA')
        # vg deconstruct can omit the preceding base for equal-length substitutions.
        # Require a single exact spelling convention across the entire record.
        alleles=[v[3]]+v[4].split(',')
        modes={'anchored'}
        if len(set(map(len,alleles)))==1:modes.add('unanchored')
        for index,(allele,path) in enumerate(zip(alleles,info(v[7])['AT'].split(','))):
            tokens=re.findall('[><][A-Za-z0-9]+',path)
            internal=''.join(nodes[t[1:]] if t[0]=='>' else rc(nodes[t[1:]]) for t in tokens[1:-1])
            anchor=(nodes[tokens[0][1:]] if tokens[0][0]=='>' else rc(nodes[tokens[0][1:]]))[-1]
            spellings={'anchored':anchor+internal,'unanchored':internal}
            allowed=sorted(modes)
            modes={mode for mode in modes if spellings[mode].upper()==allele.upper()}
            if not modes:
                raise ValueError(f'{site}: AT/DNA mismatch allele={index} (0=REF) '
                                 f'VCF_bp={len(allele)} internal_bp={len(internal)} '
                                 f'allowed={allowed} boundaries={tokens[0]},{tokens[-1]}')
        site_rows.append(dict(source_id=v[2],chromosome=v[0],source_vcf_pos=v[1],reference_allele_bp=len(v[3]),alt_allele_bp=','.join(str(len(a)) for a in v[4].split(',')),LV=info(v[7]).get('LV',''),PS=info(v[7]).get('PS',''),AT=info(v[7])['AT']))
        gt_rows+=gts
    with open(out/'raw.selected.vcf','w') as f:f.write(''.join(header)+''.join('\t'.join(x[1])+'\n' for x in selected))
    with open(out/'input.vcf','w') as f:f.write(''.join(header)+''.join('\t'.join(x[2])+'\n' for x in selected))
    with open(out/'assemblies.tsv','w') as f:
        for column in source_columns:
            f.write(column+'\t'+'\t'.join('reference.fasta' if r['id']==ref['id'] else r['fasta'] for _,r in groups[column])+'\n')
    table(out/'site_ledger.tsv',site_rows,list(site_rows[0]));table(out/'genotype_adaptation.tsv',gt_rows,list(gt_rows[0]))
    table(out/'identity.tsv',[dict(vcf_column=col,graph_phase=phase,assembly=r['id'],individual=r['sample']) for col in source_columns for phase,r in groups[col]],['vcf_column','graph_phase','assembly','individual'])
    node_fasta(out/'graph.gfa',out/'graph.gfa.gfa2fa.fa')
    scope=dict(m,kind='whole_graph_chromosome' if whole else 'bounded_real',selected_sites=len(selected),selection_counts=dict(counts),selected_graph_nodes=len(needed),
        source_reader='native_tabix_region' if not whole and m.get('variants_raw_index') else 'sequential_raw_vcf',
        graph_subset_kind='allele-node DNA bundle from exact GREF GFA; not a regional graph',maximum_selected_allele_bp=None if whole else 50000,
        reference_subset_sha256=sha(out/'reference.fasta'),limitations='Top-level raw sites only; no interchromosomal linkage, nested event recovery, read validation, exact breakpoint or cohort frequency claim')
    (out/'scope.json').write_text(json.dumps(scope,indent=2)+'\n')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--manifest',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
    p.add_argument('--whole',action='store_true');a=p.parse_args();prepare(a.manifest,a.out,a.whole)
