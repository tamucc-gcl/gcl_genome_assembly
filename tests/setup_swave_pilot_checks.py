"""Real native caller plus adapter fixture, independent engineered event truth."""
import csv,hashlib,json,shutil,sys
from pathlib import Path
repo=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(repo/'scripts/comparisons'))
from swave_pilot import fixtures,sha,rows
from prepare_swave_region import prepare

root=Path(sys.argv[1]);source=Path(sys.argv[2]);mode=sys.argv[3] if len(sys.argv)>3 else 'setup'
if mode=='setup':
    root.mkdir(parents=True,exist_ok=True);inputs=root/'original';fixtures(inputs)
    import pysam
    pysam.tabix_compress(str(inputs/'raw.vcf'),str(inputs/'raw.vcf.gz'),force=True)
    pysam.tabix_index(str(inputs/'raw.vcf.gz'),preset='vcf',force=True)
    upstream=root/'source'
    if not upstream.exists():shutil.copytree(source,upstream,ignore=shutil.ignore_patterns('__pycache__','*.pyc'))
    members=[]
    for name,sample,hap,filename,ref in [('REF','reference',0,'reference.fasta',True),('SAMPLE','sample',1,'sample1.fasta',False),('SAMPLE','sample',2,'sample2.fasta',False),('MISSING','masked',1,'missing.fasta',False)]:
        path=(inputs/filename).resolve();members.append(dict(id=filename[:-6],sample=sample,graph_name=name if hap==0 else name+'.'+str(hap),fasta=str(path),sha256=sha(path),is_reference=str(ref)))
    m=dict(variant_gfa=str((inputs/'graph.gfa').resolve()),variant_gfa_sha256=sha(inputs/'graph.gfa'),variants_raw=str((inputs/'raw.vcf.gz').resolve()),variants_raw_sha256=sha(inputs/'raw.vcf.gz'),
        variants_raw_index=str((inputs/'raw.vcf.gz.tbi').resolve()),variants_raw_index_sha256=sha(inputs/'raw.vcf.gz.tbi'),
        members=members,reference_id='reference',chromosome='ins',start=0,end=10000,limit=24,seed='test')
    (root/'inputs.json').write_text(json.dumps(m,indent=2))
    sequential=dict(m);sequential.pop('variants_raw_index');sequential.pop('variants_raw_index_sha256')
    (root/'sequential.json').write_text(json.dumps(sequential))
    prepare(root/'inputs.json',root/'tabix-proof');prepare(root/'sequential.json',root/'sequential-proof')
    for name in ('raw.selected.vcf','input.vcf','site_ledger.tsv','genotype_adaptation.tsv'):
        assert (root/'tabix-proof'/name).read_bytes()==(root/'sequential-proof'/name).read_bytes(),'Tabix changed source records or genotype projection'
    (root/'params.json').write_text(json.dumps(dict(swave_inputs=str(root/'inputs.json'),swave_source=str(upstream),outdir=str(root/'results'))))
    hashes={str(p.relative_to(upstream)):sha(p) for p in upstream.rglob('*') if p.is_file()}
    (root/'source_hashes.json').write_text(json.dumps(hashes))
else:
    known=root/'results/known/report';real=root/'results/real/report'
    truth=rows(known/'known_answer_outcomes.tsv')
    assert len(truth)==7 and all(r['class_agreement']=='yes' for r in truth),truth
    assert all(r['native_genotype']=='.' for r in rows(known/'native_genotypes.tsv') if r['vcf_column']=='MISSING')
    calls=rows(real/'native_events.tsv');assert len(calls)==1 and calls[0]['native_type']=='INS',calls
    assert len(rows(real/'genotype_adaptation.tsv'))==3
    original=json.loads((root/'source_hashes.json').read_text());now={str(p.relative_to(root/'source')):sha(p) for p in (root/'source').rglob('*') if p.is_file()}
    assert original==now,'Native inference modified immutable source package'
    for p in (root/'results').glob('*/inputs'):
        assert not list(p.glob('*.fai')),'Native indexing mutated a prior task input'
    import re
    for report in (known,real):
        for link in re.findall(r'!?\[[^\]]*\]\(([^)]+)\)',(report/'swave_pilot_report.md').read_text()):assert (report/link).is_file(),link
    print('PASS: seven engineered class outcomes, small-variant negative control, preserved missingness, real adapter, source/input immutability and report links')
