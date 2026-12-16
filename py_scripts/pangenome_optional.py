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


def members(ledger, taxid, assemblies):
    """Match staged files by assembly ID, independently of channel arrival order."""
    with open(ledger) as handle:
        rows = list(csv.DictReader(handle, delimiter='\t'))
    files = {m['id']: m for m in assemblies}
    if (not rows or len(rows) != len(files) or len(files) != len(assemblies)
            or set(files) != {r['id'] for r in rows}
            or len({m['name'] for m in assemblies}) != len(files)):
        raise ValueError('Duplicate or missing assembly in the graph cohort')
    for row in rows:
        actual = files[row['id']]
        if (row['taxid'] != str(taxid) or row['sample'] != actual['sample']
                or Path(row['fasta']).name != actual['name']
                or not re.fullmatch(r'[A-Za-z0-9_.-]+', row['sample'])
                or row['sample'] in ('.', '..')):
            raise ValueError('Graph contributor identity mismatch for '+row['id'])
        row['bases'] = int(row['bases'])
        row['fasta'] = str(Path('assemblies') / actual['name'])
    return rows


def private_index(focals,out):
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    inputs=sorted(Path('.').glob('focal*/report'))
    if len(inputs)!=len(focals) or len(focals)!=len(set(focals)):
        raise ValueError('Private report count or focal identities differ')
    lines=['# Private/accessory sequence support','',
        'Bounded windows from each contributing individual; all current cohort assemblies and available full-read databases are compared. '
        'Graph-private membership is not validated novelty; missing read evidence and missing controls remain explicit.','']
    # Recover identity from scope, rather than trusting filesystem staging order.
    seen=set()
    for source in inputs:
        scope=json.loads((source/'private_scope.json').read_text());focal=scope['focal']
        if focal not in focals or focal in seen or not re.fullmatch(r'[A-Za-z0-9_.-]+',focal):raise ValueError('Unexpected private focal report')
        seen.add(focal);shutil.copytree(source,out/focal)
        lines += ['## '+focal,'',f'[Window selection, all evidence and controls]({focal}/private_evidence_report.md)','']
        if scope['sampled_windows']:
            lines += [f'![Assembly sequence recovery]({focal}/assembly_recovery.png)','']
        else:
            lines += ['No eligible private or accessory windows.','']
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
    s=sub.add_parser('private-index');s.add_argument('--focals',required=True);s.add_argument('--out',required=True)
    a=p.parse_args()
    private_index(json.loads(a.focals),a.out)

if __name__=='__main__':main()
