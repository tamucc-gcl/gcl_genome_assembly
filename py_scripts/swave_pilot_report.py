"""Retain native Swave calls and known-answer outcomes without changing calls."""
import argparse,csv,hashlib,json,re,shutil
from pathlib import Path
from swave_pilot import read_vcf,info,rows,table

def site_coordinates(path):
    # Keep the full traversal in the copied ledger, not in the in-memory join.
    previous = csv.field_size_limit(2**31 - 1)
    try:
        with path.open() as handle:
            return [{key: row[key] for key in ('source_id','chromosome','source_vcf_pos')}
                    for row in csv.DictReader(handle, delimiter='\t')]
    finally:
        csv.field_size_limit(previous)


def collect(prepared,native,out,kind,prefix=""):
    from collections import defaultdict
    by_site=defaultdict(list)
    out.mkdir(parents=True,exist_ok=True)
    for p in prepared.glob('*.tsv'):shutil.copyfile(p,out/p.name)
    shutil.copyfile(prepared/'scope.json',out/'scope.json')
    for p in native.iterdir():
        if p.is_file() and p.suffix in ('.vcf','.json','.log'):shutil.copyfile(p,out/p.name)
    events=[];genotypes=[]
    source_sites=site_coordinates(prepared/'site_ledger.tsv') if kind=='real' else []
    ids={r['source_id'] for r in source_sites}
    columns=[]
    for line,v in read_vcf(native/'swave.sample_level.split.vcf'):
        if line.startswith('#CHROM'):columns=line.rstrip().split('\t')[9:]
        if v is None:
            continue
        index=len(events)+1;digest=hashlib.sha256(line.rstrip('\r\n').encode()).hexdigest()
        key=prefix+'E{:06d}_{}'.format(index,digest[:12])
        parent=''
        if kind=='real':
            parent=v[2].split('_',1)[0]
            if parent not in ids:raise ValueError('Unrecognized source snarl '+v[2])
        meta=info(v[7]);events.append(dict(event_key=key,native_record_index=index,native_record_sha256=digest,source_parent_id=parent,chromosome=v[0],native_pos=int(v[1]),native_end=meta.get('END',''),native_id=v[2],native_type=meta.get('SVTYPE',''),
            native_filter=v[6],native_svlen=meta.get('SVLEN',''),native_BKPS=meta.get('BKPS',''),native_REF=v[3],native_ALT=v[4],
            native_AC=meta.get('AC',''),native_AN=meta.get('AN',''),native_AF=meta.get('AF',''),native_NS=meta.get('NS','')))
        by_site[parent].append(events[-1])
        if len(v[9:])!=len(columns):raise ValueError('Native genotype columns differ from the VCF header')
        for column,gt in zip(columns,v[9:]):genotypes.append(dict(event_key=key,native_record_index=index,native_id=v[2],vcf_column=column,native_format=v[8],native_genotype=gt))
    fields=['event_key','native_record_index','native_record_sha256','source_parent_id','chromosome','native_pos','native_end','native_id','native_type','native_filter','native_svlen','native_BKPS','native_REF','native_ALT','native_AC','native_AN','native_AF','native_NS']
    table(out/'native_events.tsv',events,fields)
    table(out/'native_genotypes.tsv',genotypes,['event_key','native_record_index','native_id','vcf_column','native_format','native_genotype'])
    if kind=='real':
        skipped=set(json.loads((native/'native_run.json').read_text()).get('projection_skips',[]))
        if not skipped.issubset(ids) or skipped.intersection(by_site):
            raise ValueError('Unknown skipped site or conflicting emitted record')
        outcomes=[]
        for row in source_sites:
            emitted=by_site[row['source_id']]
            outcomes.append(dict(source_id=row['source_id'],chromosome=row['chromosome'],source_vcf_pos=row['source_vcf_pos'],
                native_split_records=len(emitted),event_keys=','.join(r['event_key'] for r in emitted),native_types=','.join(sorted({r['native_type'] for r in emitted})),
                status='unassessed_projection_error' if row['source_id'] in skipped else 'native_split_records_emitted' if emitted else 'no_native_split_record'))
        table(out/'site_outcomes.tsv',outcomes,['source_id','chromosome','source_vcf_pos','native_split_records','event_keys','native_types','status'])
    if prefix:return events,outcomes
    known=[]
    if kind=='known':
        for row in rows(prepared/'truth.tsv'):
            observed=[r for r in events if r['chromosome']==row['case']]
            expected=set() if row['expected_components']=='NONE' else set(row['expected_components'].split(','))
            detected={x.split('_',1)[0] for r in observed for x in r['native_BKPS'].split(',') if x}
            known.append(dict(row,native_components=','.join(sorted(detected)) or 'NONE',class_agreement='yes' if expected==detected else 'no',native_filters=','.join(r['native_filter'] for r in observed),
                native_positions=','.join(str(r['native_pos']) for r in observed),native_ends=','.join(str(r['native_end']) for r in observed),
                native_lengths=','.join(str(r['native_svlen']) for r in observed),native_record_count=len(observed)))
        table(out/'known_answer_outcomes.tsv',known,list(known[0]))
        if any(g['native_genotype']!='.' for g in genotypes if g['vcf_column']=='MISSING'):raise ValueError('Native Swave changed an explicitly missing fixture genotype')
    scope=json.loads((prepared/'scope.json').read_text());native_meta=json.loads((native/'native_run.json').read_text())
    status=dict(kind=kind,native_exit=native_meta['exit_code'],native_records=len(events),known_answer_class_agreements=sum(r['class_agreement']=='yes' for r in known),known_answer_cases=len(known),
        scientific_scope='Bounded caller evaluation; not population accuracy, exact breakpoints or read validation')
    (out/'assessment.json').write_text(json.dumps(status,indent=2)+'\n')
    (out/'swave_pilot_report.md').write_text('''# Swave bounded caller pilot: '''+kind+'''

Native Swave 1.6 with its pinned trained model, CPU inference and unchanged default calling thresholds. [Runtime/model provenance](native_run.json). [Source and selected scope](scope.json).

![Native call overview](native_calls.png)

[Native event measurements](native_events.tsv) and [native genotypes](native_genotypes.tsv) preserve the caller's types, filters, coordinates, paths and multiplicities. [Original multiallelic output](swave.sample_level.vcf), [original split output](swave.sample_level.split.vcf), [native log](swave.log).

Join these tables by `event_key`. Swave's native ID can repeat across alternative alleles; it is retained as provenance, not treated as a unique event identifier. The record index and SHA-256 identify the exact native VCF row. Counts refer to split call records, not deduplicated biological loci or independent events.

The raw REF/ALT fields encode graph paths, not standard allele DNA. Native PASS/MediumQual/LowQual are Swave's own sequence-consistency labels; they are not independent validation. Native AC/AN/AF/NS are retained rather than recomputed as cohort frequencies. In the fixture Swave reports the reference input column as missing even when its source GT is zero: do not impute that as a biological absence or silently merge it into individual genotypes.

'''+('''[Known-answer outcomes](known_answer_outcomes.tsv) compare component classes with engineered truth. Native positions/ends/lengths are retained separately: class agreement does not assert exact breakpoints. One-base substitution is the negative control. Missing genotypes must remain missing. This is an allele-caller test with a hand-engineered GFA/raw-VCF pair; it does not measure graph construction sensitivity.
''' if kind=='known' else '''[All selected source-site outcomes, including sites with no split call](site_outcomes.tsv), [source sites and original AT traversals](site_ledger.tsv), [identity mapping](identity.tsv), and [explicit genotype projection](genotype_adaptation.tsv). A site with no native split record is not automatically a reference or absence call. Raw GT:other-format fields are reduced to GT without changing allele indexes. Unphased heterozygotes are masked, not arbitrarily phased. An unobserved padded phase is dropped only when explicitly missing. Individual biological identities remain in the ledger; native graph-column aliases are not automatically treated as independent individuals.

This pilot selects at most {limit} eligible top-level raw sites, wholly within {chromosome}:{start:,}–{end:,} (zero-based half-open), by reproducible hash ranks. The 50kb allele and 16-allele limits cap pilot cost, not biological priority. The source GREF graph/raw VCF are a matched pair. The extracted node-DNA bundle contains exact AT nodes and is not a reconstructed regional graph. Raw anchored REF/ALT DNA and the original reference FASTA are checked before calling. No normalized/decomposed allele strings are substituted for the source AT contract.
'''.format(**scope))+'''
Interchromosomal linkage, nested/whole-chromosome rearrangement recovery, read validation, nonhuman population accuracy and exhaustive cohort calling remain unassessed. Event count, native affected-length estimates and net sequence change are different quantities. Do not promote this pilot into the main graph report as validated genome-wide SV calls.
''')

def whole(prepared,native,out):
    from collections import Counter
    plan=json.loads((prepared/'plan.json').read_text())
    parts=plan['parts']
    if {p.name for p in native.glob('calls_*')}!={'calls_'+k for k in parts}:
        raise ValueError('Incomplete or unexpected Swave chromosome results')
    out.mkdir(parents=True,exist_ok=True)
    shutil.copyfile(prepared/'plan.json',out/'scope.json')
    shutil.copyfile(prepared/'alternate_coordinates.tsv',out/'alternate_coordinates.tsv')
    with (out/'alternate_coordinates.tsv').open() as stream:
        alt_records=sum(int(r['records']) for r in csv.DictReader(stream,delimiter='\t'))
    if alt_records!=plan['excluded_alternate_records'] or alt_records+sum(r['records_in_interval'] for r in plan['counts'].values())!=plan['raw_records']:
        raise ValueError('Reference and alternate records do not reconcile with the raw VCF')
    failures=[]
    runtime={};types=Counter();summary=[];details=[];sizes=[]
    names=['native_events','native_genotypes','site_outcomes','site_ledger','genotype_adaptation']
    for key,chrom in sorted(parts.items()):
        folder=out/key
        events,outcomes=collect(prepared/key,native/('calls_'+key),folder,'real',key+'_')
        meta=json.loads((folder/'native_run.json').read_text())
        versions={k:meta[k] for k in ('source_revision','model_sha256','python','torch','numpy','pysam','opencv','matplotlib')}
        if runtime and runtime!=versions:raise ValueError('Inconsistent Swave runtimes')
        runtime=versions
        if len(outcomes)!=plan['counts'][chrom]['eligible'] or any(e['chromosome']!=chrom for e in events):
            raise ValueError('Swave chromosome or source-site count mismatch')
        for name in names:
            with (folder/(name+'.tsv')).open() as f,(out/(name+'.tsv')).open('a') as dest:
                if dest.tell():next(f)
                shutil.copyfileobj(f,dest)
        failures.extend(r for r in outcomes if r['status']=='unassessed_projection_error')
        counts=Counter(e['native_type'] for e in events)
        types.update(counts)
        for typ,n in sorted(counts.items()):
            lengths=sorted(abs(int(e['native_svlen'])) for e in events if e['native_type']==typ and re.fullmatch(r'-?[0-9]+',e['native_svlen']))
            sizes.append(dict(chromosome=chrom,call_type=typ,records=n,measured=len(lengths),
                min_bp=min(lengths,default=''),max_bp=max(lengths,default='')))
        details.append(f'| {chrom} | {len(outcomes):,} | {sum(bool(v["event_keys"]) for v in outcomes):,} | {len(events):,} | [Split VCF]({key}/swave.sample_level.split.vcf) · [Multiallelic VCF]({key}/swave.sample_level.vcf) · [Run]({key}/native_run.json) |')
    (out/'native_run.json').write_text(json.dumps(runtime,indent=2))
    fields=['chromosome','records_in_interval','eligible']+sorted({k for d in plan['counts'].values() for k in d if k.startswith('excluded_')})
    for chrom,d in plan['counts'].items():
        if sum(d.get(k,0) for k in fields[2:])!=d['records_in_interval']:raise ValueError('Unreconciled records for '+chrom)
        summary.append(dict(chromosome=chrom,**{k:d.get(k,0) for k in fields[1:]}))
        if not d.get('eligible'):details.append(f'| {chrom} | 0 | 0 | 0 | No eligible sites |')
    table(out/'eligibility.tsv',summary,fields)
    table(out/'type_sizes.tsv',sizes,['chromosome','call_type','records','measured','min_bp','max_bp'])
    if not parts:table(out/'native_events.tsv',[],['event_key','native_type','native_filter','native_svlen'])
    table(out/'unassessed_sites.tsv',failures,['source_id','chromosome','source_vcf_pos','native_split_records','event_keys','native_types','status'])
    n=sum(r['eligible'] for r in summary)
    lines=['# Structural variation across the graph','',
        f'Scope covers {len(summary):,} reference sequences with raw records. Of {n:,} eligible top-level sites, {len(failures):,} were unassessed due to projection errors. Swave emitted {sum(types.values()):,} split allele records.','',
        f"Of {plan['raw_records']:,} raw records, {alt_records:,} use {plan['alternate_coordinates']:,} graph-derived alternate coordinates. These lack an assembly reference sequence for Swave and were excluded. [Alternate coordinate counts](alternate_coordinates.tsv)",'',
        '[Unassessed sites and coordinates](unassessed_sites.tsv). These sites provide no evidence for presence or absence.','',
        'Call types — '+(', '.join(f'{k} {v:,}' for k,v in sorted(types.items())) or 'none'),'',
        '![Affected lengths by call type](native_calls.png)','',
        'The scan includes all raw GREF records. Eligibility requires an exact assembly reference coordinate, a top-level site with at least one allele of 50 bp or longer, supported graph traversals and compatible genotype columns. The first occurrence of a repeated site identifier is retained per chromosome.','',
        '[Eligibility and exclusion counts](eligibility.tsv) · [Counts and absolute lengths by chromosome and type](type_sizes.tsv) · [Scope](scope.json)','',
        '| Reference sequence | Eligible sites | Sites with records | Split records | Evidence |','|---|---:|---:|---:|---|',*details,'']
    if parts:
        lines+=['[Site outcomes](site_outcomes.tsv) · [Events](native_events.tsv) · [Genotypes](native_genotypes.tsv) · [Source traversals](site_ledger.tsv) · [Genotype projection](genotype_adaptation.tsv)','',
          'Join events and genotypes by event_key. A site without a split record is unresolved. REF and ALT in native output encode graph paths. Missing reference genotypes are preserved. Counts do not establish cohort frequencies. Absolute SVLEN describes affected length, not net sequence change.','']
    lines+=['Nested rearrangements and interchromosomal linkage are outside this analysis. Breakpoints and read support have not been independently validated.']
    (out/'swave_pilot_report.md').write_text(chr(10).join(lines)+chr(10))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for n in ('prepared','native','out'):p.add_argument('--'+n,type=Path,required=True)
    p.add_argument('--kind',choices=['known','real','whole'],required=True)
    a=p.parse_args()
    if a.kind=='whole':whole(a.prepared,a.native,a.out)
    else:collect(a.prepared,a.native,a.out,a.kind)
