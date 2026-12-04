"""Validate optional-consumer scope and collect reports without changing evidence."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
import shutil


def sha(path):
    digest=hashlib.sha256()
    with open(path,'rb') as handle:
        for block in iter(lambda:handle.read(8*1024*1024),b''):digest.update(block)
    return digest.hexdigest()


def validate_swave(manifest,graph,vcf,ledger,taxid):
    m=json.loads(Path(manifest).read_text())
    if str(m['taxid'])!=str(taxid):raise ValueError('Swave species differs from current graph')
    for current,key in [(graph,'variant_gfa'),(vcf,'variants_raw')]:
        expected=m[key+'_sha256']
        if sha(current)!=expected or sha(m[key])!=expected:
            raise ValueError('Swave input differs from current matched GREF: '+key)
    if m.get('variants_raw_index') and sha(m['variants_raw_index'])!=m['variants_raw_index_sha256']:
        raise ValueError('Swave source tabix index changed')
    with open(ledger) as handle:members=list(csv.DictReader(handle,delimiter='\t'))
    identity=lambda rows:{(r['id'],r['sample'],r['graph_name'],r['sha256']) for r in rows}
    if identity(members)!=identity(m['members']) or len(members)!=len(m['members']):
        raise ValueError('Swave cohort differs from current graph identity ledger')
    for member in m['members']:
        if sha(member['fasta'])!=member['sha256']:raise ValueError('Swave source assembly changed: '+member['id'])
    if m['start']<0 or m['end']<=m['start'] or not 1<=m['limit']<=100:
        raise ValueError('Swave requires an explicit bounded interval and quota 1..100')


def private_index(focals,out):
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    inputs=sorted(Path('.').glob('focal*/report'))
    if len(inputs)!=len(focals) or len(focals)!=len(set(focals)):
        raise ValueError('Private report count or focal identities differ')
    lines=['# Private/accessory sequence support','',
        'Bounded windows from each configured focal individual; all current cohort assemblies and available full-read databases are compared. '
        'Graph-private membership is not validated novelty; missing read evidence and missing controls remain explicit.','']
    # Recover identity from scope, rather than trusting filesystem staging order.
    seen=set()
    for source in inputs:
        scope=json.loads((source/'private_scope.json').read_text());focal=scope['focal']
        if focal not in focals or focal in seen or not re.fullmatch(r'[A-Za-z0-9_.-]+',focal):raise ValueError('Unexpected private focal report')
        seen.add(focal);shutil.copytree(source,out/focal)
        lines += ['## '+focal,'',f'[Window selection, all evidence and controls]({focal}/private_evidence_report.md)','',
            f'![Assembly sequence recovery]({focal}/assembly_recovery.png)','']
        if (source/'read_kmers.png').is_file():lines += [f'![Full-read constituent k-mer support]({focal}/read_kmers.png)','']
    (out/'private_evidence_report.md').write_text('\n'.join(lines)+'\n')
    versions=set()
    for source in inputs:
        for tool,filename in [('minimap2','minimap2_version.txt'),('meryl','meryl_version.txt')]:
            for path in (source/'native').rglob(filename):
                value=' '.join(path.read_text().split())
                if value:versions.add(('PANGENOME_PRIVATE_EVIDENCE',tool,value))
    with (out/'private_versions.tsv').open('w',newline='') as handle:
        writer=csv.writer(handle,delimiter='\t',lineterminator='\n');writer.writerow(['process','tool','version']);writer.writerows(sorted(versions))


def main():
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest='command',required=True)
    s=sub.add_parser('swave')
    for name in ['manifest','graph','vcf','ledger','taxid']:s.add_argument('--'+name,required=True)
    s=sub.add_parser('private-index');s.add_argument('--focals',required=True);s.add_argument('--out',required=True)
    a=p.parse_args()
    if a.command=='swave':validate_swave(a.manifest,a.graph,a.vcf,a.ledger,a.taxid)
    else:private_index(json.loads(a.focals),a.out)

if __name__=='__main__':main()
