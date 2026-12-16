"""Build a private-evidence plan from the current graph ledger and HiFi task outputs."""
import argparse
import json
from pathlib import Path

from pangenome_optional import members, sha


def prepare(ledger, spec):
    targets = members(ledger, spec['taxid'], spec['assemblies'])
    samples = sorted({r['sample'] for r in targets})
    k = int(spec['k'])
    if not 1 <= k <= 1000:
        raise ValueError('Private evidence requires a positive k no larger than its 1000 bp windows')
    sources = {r['sample']: r for r in spec['reads']}
    if len(sources) != len(spec['reads']) or set(sources) - set(samples):
        raise ValueError('Duplicate or non-contributor read database')
    reads = []
    for sample in samples:
        row = dict(individual=sample, k=k)
        if sample not in sources:
            row.update(status='not_assessed', reason='No full-individual HiFi reads')
        else:
            source = sources[sample]
            fastq = Path('reads') / source['fastq']
            index = Path('db') / source['database'] / 'merylIndex'
            if not fastq.stat().st_size or not index.stat().st_size:
                raise ValueError('Missing HiFi input or empty meryl index for '+sample)
            row.update(status='available', reason='', database=source['database'], full_hifi_sha256=sha(fastq),
                       index_sha256=sha(index), verification_method='current_hifi_and_meryl_tasks')
        reads.append(row)
    return dict(taxid=spec['taxid'], targets=targets, reads=reads, k=k,
                ledger_sha256=sha(ledger), window=1000, quota=50, seed='private-evidence-01')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--ledger', required=True, type=Path)
    parser.add_argument('--spec', required=True, type=Path)
    args = parser.parse_args()
    plan = prepare(args.ledger, json.loads(args.spec.read_text()))
    Path('private.json').write_text(json.dumps(plan, indent=2)+'\n')
