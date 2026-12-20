"""Check hifiasm ONT export and stream the corrected bases to PMAT2."""
import gzip
import json
import sys
from pathlib import Path

def convert(path):
    count = bases = 0
    with path.open('rb') as src, gzip.open('corrected.fasta.gz','wb',compresslevel=1) as out:
        for header in src:
            seq, sep, qual = src.readline().rstrip(), src.readline(), src.readline().rstrip()
            if not (header.startswith(b'@') and header[1:].strip() and sep.startswith(b'+')
                    and seq and len(seq)==len(qual)):
                raise ValueError(f'Malformed exported read {count+1}')
            out.write(b'>'+header[1:].split()[0]+b'\n'+seq+b'\n')
            count += 1
            bases += len(seq)
    if not bases:
        raise ValueError('No corrected sequence')
    Path('export.json').write_text(json.dumps(dict(reads=count,bp=bases,source=path.name),indent=2)+'\n')

if __name__=='__main__':
    convert(Path(sys.argv[1]))
