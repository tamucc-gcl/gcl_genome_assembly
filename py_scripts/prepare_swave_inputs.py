"""Fetch pinned Swave once, then bind the current raw GREF and staged assemblies."""
import argparse
import json
import shutil
import tarfile
import urllib.request
from pathlib import Path

from pangenome_optional import members
from swave_runtime import sha, REVISION, ARCHIVE_SHA256

MODEL_SHA256 = 'bc9d4c41cb6256a161b57f57be39e19fb04eb7eec8469c5340a9488c3ccb296e'


def fetch():
    url = 'https://codeload.github.com/songbowang125/Swave/tar.gz/' + REVISION
    archive = Path('swave.tar.gz')
    with urllib.request.urlopen(url, timeout=180) as upstream, archive.open('wb') as dest:
        shutil.copyfileobj(upstream, dest)
    if sha(archive) != ARCHIVE_SHA256:
        raise ValueError('Pinned Swave archive SHA-256 mismatch')
    with tarfile.open(archive) as tar:
        tar.extractall(filter='data')
    source = Path('Swave-' + REVISION)
    if not (source/'Swave.py').is_file() or sha(source/'src/pack_model/LSTM-l1-fc64-bi.pth') != MODEL_SHA256:
        raise ValueError('Pinned Swave caller or model identity mismatch')
    source.rename('swave_source')


def configure(spec, graph, vcf, ledger, index=None):
    rows = members(ledger, spec['taxid'], spec['assemblies'])
    refs = [r for r in rows if r['is_reference'].lower() == 'true']
    if len(refs) != 1:
        raise ValueError('Expected one graph reference')
    for row in rows:
        if sha(row['fasta']) != row['sha256']:
            raise ValueError('Assembly identity changed: '+row['id'])
    data = dict(scope='whole_graph', taxid=spec['taxid'], reference_id=refs[0]['id'],
                members=rows, ledger_sha256=sha(ledger), source_revision=REVISION,
                source_archive_sha256=ARCHIVE_SHA256, model_sha256=MODEL_SHA256)
    for key, path, suffix in [('variant_gfa', graph, '.gref.gfa.gz'),
                              ('variants_raw', vcf, '.gref.raw.vcf.gz'),
                              ('variants_raw_index', index, '.gref.raw.vcf.gz.tbi')]:
        if path is None:
            continue
        if path.name != str(spec['taxid']) + suffix or not path.stat().st_size:
            raise ValueError('Missing or mismatched raw GREF input: '+str(path))
        data[key] = str(path)
        data[key+'_sha256'] = sha(path)
    Path('inputs.json').write_text(json.dumps(data, indent=2)+'\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='command', required=True)
    sub.add_parser('fetch')
    inputs = sub.add_parser('inputs')
    for key in ('spec','graph','vcf','ledger'):
        inputs.add_argument('--'+key, type=Path, required=True)
    inputs.add_argument('--index', type=Path)
    args = parser.parse_args()
    if args.command == 'fetch':
        fetch()
    else:
        configure(json.loads(args.spec.read_text()), args.graph, args.vcf, args.ledger, args.index)
