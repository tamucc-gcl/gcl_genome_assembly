"""Resolve a matched GREF/raw-VCF pair, audited FASTAs, and immutable Swave source."""
import argparse,hashlib,json,tarfile,urllib.request
from pathlib import Path
from swave_pilot import rows,sha,REVISION,ARCHIVE_SHA256

def write(path,data):
    content=json.dumps(data,indent=2)+'\n'
    if not path.exists() or path.read_text()!=content:path.write_text(content)

def configure(a):
    source=a.source.resolve(strict=True);root=source/'pangenome'/a.taxid
    manifest=rows(root/'pangenome_manifest.tsv');inputs={}
    for role in ('variant_gfa','variants_raw'):
        choices=[r for r in manifest if r['role']==role and r['graph']=='gref_clip']
        if len(choices)!=1:raise ValueError('Expected matched GREF CLIP graph and raw VCF: '+role)
        path=(root/choices[0]['file']).resolve(strict=True);inputs[role]=str(path);inputs[role+'_sha256']=sha(path)
    ledger=root/'pangenome_identity.tsv';members=rows(ledger);references=[r for r in members if r['is_reference'].lower()=='true']
    raw_index=Path(inputs['variants_raw']+'.tbi')
    if raw_index.is_file():inputs.update(variants_raw_index=str(raw_index.resolve()),variants_raw_index_sha256=sha(raw_index))
    if len(references)!=1:raise ValueError('Expected one audited graph reference')
    for r in members:
        options=[Path(r['fasta']),source/'assembly/final'/(r['id']+'.fasta')]
        fasta=next((p for p in options if p.is_file()),None)
        if fasta is None or sha(fasta)!=r['sha256']:raise ValueError('Audited assembly identity missing or changed: '+r['id'])
        r['fasta']=str(fasta.resolve())
    native_names=['reference.fasta' if r['id']==references[0]['id'] else Path(r['fasta']).name for r in members]
    if len(native_names)!=len(set(native_names)):raise ValueError('Swave requires unique FASTA basenames for audited assembly identities')
    if a.start<0 or a.end<=a.start or not 1<=a.limit<=100:raise ValueError('Invalid bounded region or quota (1..100)')
    a.out.mkdir(parents=True,exist_ok=True);bundle=a.out/'source';bundle.mkdir(exist_ok=True)
    archive=bundle/'swave.tar.gz'
    if not archive.exists():
        with urllib.request.urlopen('https://codeload.github.com/songbowang125/Swave/tar.gz/'+REVISION) as f:archive.write_bytes(f.read())
    if sha(archive)!=ARCHIVE_SHA256:raise ValueError('Pinned Swave archive SHA-256 mismatch')
    upstream=bundle/('Swave-'+REVISION)
    with tarfile.open(archive) as t:
        if not upstream.exists():t.extractall(bundle,filter='data')
        # Verify all tracked files without rewriting mtimes on an unchanged
        # preparation; ordinary Nextflow directory caching stays meaningful.
        for member in t.getmembers():
            if member.isfile():
                path=bundle/member.name
                if not path.is_file() or hashlib.sha256(t.extractfile(member).read()).hexdigest()!=sha(path):raise ValueError('Pinned Swave source file changed: '+member.name)
    upstream=upstream.resolve(strict=True)
    expected='bc9d4c41cb6256a161b57f57be39e19fb04eb7eec8469c5340a9488c3ccb296e'
    if sha(upstream/'src/pack_model/LSTM-l1-fc64-bi.pth')!=expected:raise ValueError('Pinned model identity mismatch')
    data=dict(inputs,ledger_sha256=sha(ledger),taxid=a.taxid,members=members,reference_id=references[0]['id'],chromosome=a.chromosome,start=a.start,end=a.end,limit=a.limit,
        selection='Lowest seeded SHA-256 ranks of eligible raw top-level sites within the declared interval; quota limits pilot cost, not biological priority',seed='swave-pilot-01',source_revision=REVISION,source_archive_sha256=ARCHIVE_SHA256)
    if getattr(a,'whole',False):
        for key in ('chromosome','start','end','limit','selection','seed'):data.pop(key)
        data['scope']='whole_graph'
    write(a.out/'inputs.json',data);write(a.out/'params.json',dict(swave_inputs=str((a.out/'inputs.json').resolve()),swave_source=str(upstream)))
    print('Verified matched GREF inputs and',len(members),'assembly identities; source:',REVISION)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source',type=Path,required=True);p.add_argument('--taxid',required=True);p.add_argument('--out',type=Path,required=True)
    p.add_argument('--chromosome',default='chr1_1');p.add_argument('--start',type=int,default=1000000);p.add_argument('--end',type=int,default=2000000);p.add_argument('--limit',type=int,default=24)
    p.add_argument('--whole',action='store_true');configure(p.parse_args())
