"""Select reproducible, disjoint ONT read groups for a single plant organelle pilot."""
import gzip
import hashlib
import json
import re
import sys
from pathlib import Path

def split(source, train, holdout):
    if min(train, holdout) < 1 or train + holdout > 10000:
        raise ValueError("Specify positive fractions in ten-thousandths adding to at most 10000")
    stats = {k:dict(reads=0, bp=0) for k in ('correction','validation','unused')}
    with gzip.open(source,'rb') as raw, gzip.open('correction.fq.gz','wb',compresslevel=1) as a, \
            gzip.open('validation.fq.gz','wb',compresslevel=1) as b:
        for name in raw:
            seq, sep, qual = raw.readline(), raw.readline(), raw.readline()
            n = len(seq.rstrip())
            if not (name.startswith(b'@') and sep.startswith(b'+') and n and len(qual.rstrip())==n):
                raise ValueError("Malformed or truncated four-line FASTQ")
            parent = re.search(rb'\bparent_read_id=(\S+)', name)
            key = parent[1] if parent else name[1:].split()[0]
            bucket = int.from_bytes(hashlib.blake2b(key,digest_size=8,person=b'org-pilot-v1').digest(),'big') % 10000
            group = 'correction' if bucket < train else 'validation' if bucket < train + holdout else 'unused'
            stats[group]['reads'] += 1
            stats[group]['bp'] += n
            if group != 'unused':
                (a if group=='correction' else b).writelines((name, seq, sep, qual))
    if not stats['correction']['bp'] or not stats['validation']['bp']:
        raise ValueError("An ONT partition is empty")
    stats['selection'] = dict(correction_per_10000=train, validation_per_10000=holdout,
                              key="parent_read_id or read ID", hash="blake2b-64 org-pilot-v1")
    Path('sampling.json').write_text(json.dumps(stats, indent=2)+'\n')

if __name__=='__main__':
    split(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]))
