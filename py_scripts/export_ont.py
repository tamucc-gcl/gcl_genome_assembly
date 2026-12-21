"""Select the PMAT2 subset by raw read ID from the nuclear hifiasm export."""
import gzip
import json
import sys
from pathlib import Path

def convert(src, ids):
    remaining = set()
    with gzip.open(ids,'rb') as handle:
        for line in handle:
            key = line.strip()
            if not key or key in remaining:
                raise ValueError(f'Empty or duplicate ONT read ID: {key!r}')
            remaining.add(key)
    requested = len(remaining)
    count = bases = total = total_bp = 0
    with gzip.open('corrected.fasta.gz','wb',compresslevel=1) as out:
        for header in src:
            seq, sep, qual = src.readline().rstrip(), src.readline(), src.readline().rstrip()
            if not (header.startswith(b'@') and header[1:].strip() and sep.startswith(b'+')
                    and seq and len(seq)==len(qual)):
                raise ValueError(f'Malformed exported read {total+1}')
            total += 1
            total_bp += len(seq)
            key = header[1:].split()[0]
            if key not in remaining:
                continue
            remaining.remove(key)
            out.write(b'>'+key+b'\n'+seq+b'\n')
            count += 1
            bases += len(seq)
    if not bases:
        raise ValueError('No selected ONT read IDs matched the hifiasm corrected reads')
    # hifiasm can discard short or low-quality reads before writing the export.
    stats = dict(reads=count,bp=bases,source='native.ec.fq.gz',exported_reads=total,
                 exported_bp=total_bp,requested_ids=requested,not_exported=len(remaining))
    Path('export.json').write_text(json.dumps(stats,indent=2)+'\n')

if __name__=='__main__':
    convert(sys.stdin.buffer,Path(sys.argv[1]))
