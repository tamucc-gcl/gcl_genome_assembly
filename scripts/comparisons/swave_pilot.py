"""Bounded Swave evaluation. Preserve native calls; never promote them to truth."""
import argparse,csv,gzip,hashlib,json,os,re,shutil,subprocess,sys,time
from pathlib import Path
import random

REVISION='30f565cdc2d4dd231636e6e412bb08710fb70018'
ARCHIVE_SHA256='56becf5d0300d4eaad677b707bdffe9ba41af1708b3b6931e2a90b2db55bf09f'

def sha(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
    return h.hexdigest()

def rows(path):
    with open(path) as f:return list(csv.DictReader(f,delimiter='\t'))

def table(path,data,fields):
    with open(path,'w',newline='') as f:
        w=csv.DictWriter(f,fields,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(data)

def rc(seq):return seq.translate(str.maketrans('ACGTNacgtn','TGCANtgcan'))[::-1]

def fasta(path,sequences):
    with open(path,'w') as f:
        for name,seq in sequences.items():
            f.write('>'+name+'\n')
            for i in range(0,len(seq),80):f.write(seq[i:i+80]+'\n')

def read_vcf(path):
    opener=gzip.open if str(path).endswith('.gz') else open
    with opener(path,'rt') as f:
        for line in f:
            if line.startswith('#'):yield line,None
            elif line.strip():yield line,line.rstrip().split('\t')

def info(text):return dict(x.split('=',1) if '=' in x else (x,True) for x in text.split(';'))

def project_gt(text,fmt,phases):
    """Keep observed haplotypes; never assign phase to an unphased heterozygote."""
    fields=fmt.split(':')
    if 'GT' not in fields:raise ValueError('Missing native GT format')
    if text=='.':return '|'.join('.' for _ in phases),'fully_missing_genotype'
    values=text.split(':')
    if fields.index('GT')>=len(values):raise ValueError('Missing GT value')
    gt=values[fields.index('GT')]
    alleles=re.split(r'[|/]',gt)
    if any(not re.fullmatch(r'\d+|\.',a) for a in alleles):raise ValueError('Invalid source GT')
    reason=''
    if all(a=='.' for a in alleles):return '|'.join('.' for _ in phases),'fully_missing_genotype'
    if '/' in gt and len(set(alleles))>1:
        alleles=['.']*len(alleles);reason='unphased_heterozygote_masked'
    phases=sorted(phases)
    if len(phases)==1 and len(alleles)==1:positions=[0]
    elif phases==[0] and len(alleles)==1:positions=[0]
    elif all(p>=1 for p in phases) and len(alleles)==max(phases):positions=[p-1 for p in phases]
    else:raise ValueError('GT ploidy does not match audited observed graph phases')
    if any(alleles[i]!='.' for i in range(len(alleles)) if i not in positions):raise ValueError('Unobserved graph phase has a called genotype')
    return '|'.join(alleles[i] for i in positions),reason

def node_fasta(gfa,dest):
    opener=gzip.open if str(gfa).endswith('.gz') else open
    with opener(gfa,'rt') as f,open(dest,'w') as o:
        for line in f:
            if line.startswith('S\t'):
                v=line.rstrip().split('\t');o.write('>'+v[1]+'\n'+v[2]+'\n')

def fixtures(out):
    out.mkdir(parents=True,exist_ok=True);rng=random.Random(20261204)
    dna=lambda n:''.join(rng.choices('ACGT',k=n))
    nodes={};ref={};alt={};gfa=[];edges=set();records=[];truth=[]
    cases={'control':[], 'ins':['INS'],'del':['DEL'],'inv':['INV'],'dup':['DUP'],'invdup':['invDUP'],'complex':['DEL','INV']}
    for index,(name,expected) in enumerate(cases.items()):
        base=100*index+1;left=base;body=[base+i for i in range(1,5)];right=base+5
        nodes[left]=dna(3000);nodes[right]=dna(3000)
        for n in body:nodes[n]=dna(1000)
        a,b,c,d=body;extra=base+8
        if name=='control':nodes[extra]=nodes[b][:500]+('A' if nodes[b][500]!='A' else 'C')+nodes[b][501:];walk=[(a,1),(extra,1),(c,1),(d,1)]
        elif name=='ins':nodes[extra]=dna(1000);walk=[(a,1),(b,1),(extra,1),(c,1),(d,1)]
        elif name=='del':walk=[(a,1),(c,1),(d,1)]
        elif name=='inv':walk=[(a,1),(c,0),(b,0),(d,1)]
        elif name=='dup':walk=[(a,1),(b,1),(b,1),(c,1),(d,1)]
        elif name=='invdup':walk=[(a,1),(b,1),(c,1),(b,0),(d,1)]
        else:walk=[(a,1),(c,0),(d,1)]
        original=''.join(nodes[n] for n in body);alternative=''.join(nodes[n] if forward else rc(nodes[n]) for n,forward in walk)
        ref[name]=nodes[left]+original+nodes[right];alt[name]=nodes[left]+alternative+nodes[right]
        refpath='>'+str(left)+''.join('>'+str(n) for n in body)+'>'+str(right)
        altpath='>'+str(left)+''.join(('>' if forward else '<')+str(n) for n,forward in walk)+'>'+str(right)
        records.append([name,'3000','>'+str(left)+'>'+str(right),nodes[left][-1]+original,nodes[left][-1]+alternative,'.','PASS',
            'AT='+refpath+','+altpath+';LV=0','GT:PS','0:1','0|1:1','.:.'])
        for sample,hap,path in [('REF',0,refpath),('SAMPLE',1,refpath),('SAMPLE',2,altpath)]:
            gfa.append('W\t{}\t{}\t{}\t0\t{}\t{}\n'.format(sample,hap,name,len(ref[name]) if hap!=2 else len(alt[name]),path))
            steps=re.findall(r'([><])(\d+)',path)
            for (a,first),(b,second) in zip(steps,steps[1:]):edges.add((first,'+' if a=='>' else '-',second,'+' if b=='>' else '-'))
        truth_start=4500 if name=='control' else 5000 if name=='ins' else 4000
        truth_end=4501 if name=='control' else 5000 if name=='ins' else 6000 if name in ('inv','complex') else 5000
        truth.append(dict(case=name,expected_components=','.join(expected) or 'NONE',reference_start=truth_start,reference_end=truth_end,
            insertion_boundary=5000 if name in ('ins','dup') else 6000 if name=='invdup' else '',
            expected_component_bp=0 if name=='control' else 2000 if name in ('inv','complex') else 1000,
            net_sequence_change_bp=len(alternative)-len(original),
            scope='Caller-only engineered allele paths, not graph-construction accuracy; control is one SNP'))
    gfa=['H\tVN:Z:1.1\n']+['S\t{}\t{}\n'.format(n,seq) for n,seq in sorted(nodes.items())]+['L\t{}\t{}\t{}\t{}\t0M\n'.format(*edge) for edge in sorted(edges)]+gfa
    (out/'graph.gfa').write_text(''.join(gfa))
    for filename,sequences in [('reference.fasta',ref),('sample1.fasta',ref),('sample2.fasta',alt),('missing.fasta',ref)]:fasta(out/filename,sequences)
    header=['##fileformat=VCFv4.2\n','##INFO=<ID=AT,Number=R,Type=String,Description="Full allele traversals">\n','##INFO=<ID=LV,Number=1,Type=Integer,Description="Level">\n',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n','##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n']
    header+=['##contig=<ID={},length={}>\n'.format(n,len(s)) for n,s in ref.items()]
    header+=['#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tREF\tSAMPLE\tMISSING\n']
    (out/'raw.vcf').write_text(''.join(header)+''.join('\t'.join(r)+'\n' for r in records))
    adapted=[];audit=[]
    for v in records:
        v=list(v);fmt=v[8];v[8]='GT'
        for index,phases in enumerate(([0],[1,2],[1]),9):v[index],_=project_gt(v[index],fmt,phases)
        adapted.append(v)
    (out/'input.vcf').write_text(''.join(header)+''.join('\t'.join(r)+'\n' for r in adapted))
    (out/'assemblies.tsv').write_text('REF\treference.fasta\nSAMPLE\tsample1.fasta\tsample2.fasta\nMISSING\tmissing.fasta\n')
    node_fasta(out/'graph.gfa',out/'graph.gfa.gfa2fa.fa')
    table(out/'truth.tsv',truth,list(truth[0]));(out/'scope.json').write_text(json.dumps(dict(kind='known_answer',seed=20261204,cases=len(cases),coordinates='truth zero-based half-open; native VCF coordinates retained',
        unassessed=['interchromosomal translocation linkage','whole-chromosome rearrangements','population accuracy','read validation']),indent=2)+'\n')

def run(source,prepared,out,threads=1):
    import platform
    out.mkdir(parents=True,exist_ok=True)
    if any(out.iterdir()):raise ValueError('Use a fresh native output directory; do not reuse Swave tmp files')
    # Pysam creates adjacent FASTA indexes. Keep those writes in this task,
    # never in a preceding prepared-output directory (which would break cache).
    runtime=out/'runtime_inputs';runtime.mkdir()
    for name in ('reference.fasta','graph.gfa','graph.gfa.gfa2fa.fa'):
        shutil.copyfile(prepared/name,runtime/name)
    # Materialize task-local absolute names after Nextflow staging, not in a
    # preceding scratch task whose absolute directory will have been removed.
    with open(out/'assemblies.tsv','w') as f:
        for line in (prepared/'assemblies.tsv').read_text().splitlines():
            fields=line.split('\t');paths=[]
            for p in fields[1:]:
                path=(prepared/p).resolve() if not Path(p).is_absolute() else Path(p)
                if path==(prepared/'reference.fasta').resolve():path=(runtime/'reference.fasta').resolve()
                paths.append(str(path))
            if any(re.search(r'\s',p) for p in paths):raise ValueError('Swave upstream input TSV does not support whitespace in FASTA paths; use a native Linux task directory without spaces')
            f.write(fields[0]+'\t'+'\t'.join(paths)+'\n')
    command=[sys.executable,str(source/'Swave.py'),'call','--input_path',str((out/'assemblies.tsv').resolve()),'--ref_path',str((runtime/'reference.fasta').resolve()),
        '--gfa_path',str((runtime/'graph.gfa').resolve()),'--decomposed_vcf',str((prepared/'input.vcf').resolve()),'--gfa_source','cactus','--output_path',str(out.resolve()),'--thread_num',str(threads)]
    start=time.monotonic()
    with open(out/'stdout.log','w') as stdout,open(out/'stderr.log','w') as stderr:
        environment=dict(os.environ,PYTHONDONTWRITEBYTECODE='1',PYTHONHASHSEED='0')
        result=subprocess.run(command,cwd=str(source),stdout=stdout,stderr=stderr,env=environment)
    import torch,numpy,pysam,cv2,matplotlib
    metadata=dict(command=command,exit_code=result.returncode,seconds=time.monotonic()-start,python=platform.python_version(),torch=torch.__version__,numpy=numpy.__version__,pysam=pysam.__version__,opencv=cv2.__version__,matplotlib=matplotlib.__version__,
        source_revision=REVISION,model_sha256=sha(source/'src/pack_model/LSTM-l1-fc64-bi.pth'))
    (out/'native_run.json').write_text(json.dumps(metadata,indent=2)+'\n')
    if result.returncode:raise ValueError('Native Swave failed; inspect stdout/stderr and swave.log')
    for path in [out/'stdout.log',out/'stderr.log',out/'swave.log']:
        if path.is_file() and re.search(r'\[ERROR\]|Error log:|Traceback \(most recent call last\)',path.read_text()):raise ValueError('Swave reported a child/interpretation error despite process exit status; inspect native logs')
    for name in ['swave.sample_level.vcf','swave.sample_level.split.vcf']:
        if not (out/name).is_file():raise ValueError('Missing native Swave output: '+name)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest='command',required=True)
    a=sub.add_parser('fixtures');a.add_argument('--out',type=Path,required=True)
    a=sub.add_parser('run')
    for name in ('source','prepared','out'):a.add_argument('--'+name,type=Path,required=True)
    a.add_argument('--threads',type=int,default=1)
    args=p.parse_args()
    if args.command=='fixtures':fixtures(args.out)
    else:run(args.source.resolve(),args.prepared.resolve(),args.out.resolve(),args.threads)
