"""Partition ONT reads by parent for plant organelle assembly and validation."""
import gzip
import hashlib
import json
import re
import sys
from pathlib import Path

# The existing 10%/1% runs used buckets 0..999 and 1000..1099. Grow the
# candidate pool backwards and validation forwards from that same boundary.
VALIDATION_START = 1000


def group_for(key, selected, holdout):
    bucket = int.from_bytes(hashlib.blake2b(key,digest_size=8,person=b'org-pilot-v1').digest(),'big') % 10000
    offset = (bucket - VALIDATION_START) % 10000
    if offset < holdout:
        return 'validation'
    if offset >= 10000 - selected:
        return 'pmat_candidates'
    return 'unused'


def split(source, selected, holdout):
    if min(selected, holdout) < 1 or selected + holdout > 10000:
        raise ValueError("Specify positive fractions in ten-thousandths adding to at most 10000")
    stats = {k:dict(reads=0, bp=0) for k in ('pmat_candidates','validation','unused')}
    with gzip.open(source,'rb') as raw, gzip.open('pmat.ids.gz','wb',compresslevel=1) as ids, \
            gzip.open('validation.fq.gz','wb',compresslevel=1) as validation:
        for name in raw:
            seq, sep, qual = raw.readline(), raw.readline(), raw.readline()
            n = len(seq.rstrip())
            if not (name.startswith(b'@') and sep.startswith(b'+') and n and len(qual.rstrip())==n):
                raise ValueError("Malformed or truncated four-line FASTQ")
            read_id = name.split(maxsplit=1)[0][1:]
            if not read_id:
                raise ValueError("Empty ONT read ID")
            parent = re.search(rb'\bparent_read_id=(\S+)', name)
            key = parent[1] if parent else read_id
            group = group_for(key, selected, holdout)
            stats[group]['reads'] += 1
            stats[group]['bp'] += n
            # hifiasm retains read IDs but drops parent metadata during export.
            if group == 'pmat_candidates':
                ids.write(read_id+b'\n')
            elif group == 'validation':
                validation.writelines((name, seq, sep, qual))
    if not stats['pmat_candidates']['bp'] or not stats['validation']['bp']:
        raise ValueError("An ONT partition is empty")
    stats['selection'] = dict(pmat_per_10000=selected, validation_per_10000=holdout,
                              validation_start=VALIDATION_START,
                              correction="Full nuclear ONT input including validation reads",
                              key="parent_read_id or read ID", hash="blake2b-64 org-pilot-v1")
    Path('sampling.json').write_text(json.dumps(stats, indent=2)+'\n')

if __name__=='__main__':
    split(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]))
