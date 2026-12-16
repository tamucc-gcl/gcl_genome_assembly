"""Shared allele projection and native Swave execution for chromosome tasks."""
import csv,gzip,hashlib,json,os,re,shutil,subprocess,sys,time
from pathlib import Path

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
                # FASTAs are staged again for this chromosome task. Never use
                # paths into the previous task's scratch or published results.
                if p == 'reference.fasta':
                    path = (runtime/p).resolve(strict=True)
                elif Path(p).parent == Path('assemblies') and Path(p).name not in ('.','..'):
                    path = Path(p).absolute()
                    if not path.is_file():
                        raise ValueError('Missing staged assembly '+p)
                else:
                    raise ValueError('Invalid assembly path in Swave input table: '+p)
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
