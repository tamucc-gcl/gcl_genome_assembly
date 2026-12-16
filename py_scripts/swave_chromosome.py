"""Accept only explicitly identified, uncalled Swave projection failures."""
import argparse
import csv
import json
import re
from pathlib import Path
from swave_runtime import run, read_vcf


def projection_skips(prepared, out):
    skipped = set()
    pattern = re.compile(
        r"\[WARNING\]\s+Skip generating for snarl (>[A-Za-z0-9]+>[A-Za-z0-9]+)\. "
        r"Error log: <class 'IndexError'>: index \d+ is out of bounds for axis 0 with size \d+\. "
        r"Locate At: .*op_projection\.py, line \d+ in boost_diags>\]$")
    for name in ('stdout.log', 'stderr.log', 'swave.log'):
        for line in (out/name).read_text().splitlines():
            if not re.search(r'\[ERROR\]|Error log:|Traceback \(most recent call last\)', line):
                continue
            match = pattern.search(line)
            if not match or line.count('Error log:') != 1 or '[ERROR]' in line or 'Traceback' in line:
                raise ValueError(f'Unexpected Swave failure in {name}: {line[:500]}')
            skipped.add(match[1])
    if not skipped or 'Swave call v1.6 successfully finished.' not in (out/'swave.log').read_text():
        raise ValueError('No confirmed Swave completion with isolated projection skips')
    with (prepared/'site_ledger.tsv').open() as handle:
        # Whole-graph AT traversals can exceed the CSV default of 128 KiB.
        previous = csv.field_size_limit(2**31 - 1)
        try:
            sites = {r['source_id'] for r in csv.DictReader(handle, delimiter='\t')}
        finally:
            csv.field_size_limit(previous)
    if not skipped < sites:
        raise ValueError('Unknown skipped site or no assessable Swave sites remain')
    for name in ('swave.sample_level.vcf', 'swave.sample_level.split.vcf'):
        header = False
        for line, record in read_vcf(out/name):
            if line.startswith('#CHROM\t'):
                header = True
            if record and (not header or record[2].split('_', 1)[0] in skipped):
                raise ValueError(f'Invalid header or conflicting call in {name}')
        if not header:
            raise ValueError(f'Missing VCF header in {name}')
    return sorted(skipped)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    for name in ('source', 'prepared', 'out'):
        parser.add_argument('--'+name, type=Path, required=True)
    parser.add_argument('--threads', type=int, required=True)
    args = parser.parse_args()
    try:
        run(args.source.resolve(), args.prepared.resolve(), args.out.resolve(), args.threads)
    except ValueError as exc:
        if not str(exc).startswith('Swave reported a child/interpretation error despite process exit status'):
            raise
        skipped = projection_skips(args.prepared, args.out)
        metadata = args.out/'native_run.json'
        data = json.loads(metadata.read_text())
        data['projection_skips'] = skipped
        metadata.write_text(json.dumps(data, indent=2)+'\n')
        print(f'WARNING: {len(skipped)} unassessed sites due to Swave projection errors')
