#!/usr/bin/env python3
"""Bounded, read-only HiFi mapper comparison. Evidence, not biological calls."""
import argparse
import csv
import gzip
import hashlib
import heapq
import json
import os
from pathlib import Path
import re
import sqlite3
import subprocess
import time


def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def write_json(path, data):
    Path(path).write_text(json.dumps(data, indent=2) + '\n')


def table(path, rows, fields):
    with open(path, 'w', newline='') as handle:
        writer = csv.DictWriter(handle, fields, delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)


def configure(args):
    if args.count < 1 or not re.fullmatch(r'[A-Za-z0-9_.-]+', args.seed):
        raise ValueError('Count must be positive and seed must use letters, digits, dot, underscore or hyphen')
    source = args.source.resolve(strict=True)
    graph = source / 'pangenome' / str(args.taxid)
    with open(graph / 'pangenome_manifest.tsv') as handle:
        entries = [r for r in csv.DictReader(handle, delimiter='\t')
                   if r['role'] == 'biological_gbz' and r['graph'] == 'clip']
    if len(entries) != 1:
        raise ValueError('Expected one biological CLIP GBZ in production manifest')
    gbz = (graph / entries[0]['file']).resolve(strict=True)
    with open(graph / 'pangenome_identity.tsv') as handle:
        identities = list(csv.DictReader(handle, delimiter='\t'))
    samples = sorted({r['sample'] for r in identities if r['taxid'] == str(args.taxid)})
    if not samples:
        raise ValueError('No contributors in graph identity ledger')
    requested = args.samples.split(',') if args.samples else samples
    if len(set(requested)) != len(requested) or set(requested) - set(samples):
        raise ValueError('Requested samples must be unique graph contributors')
    if any(not re.fullmatch(r'[A-Za-z0-9_.-]+', s) for s in requested):
        raise ValueError('Unsafe contributor identifier')
    rows = []
    for sample in requested:
        # Use published full-individual HiFi reads, never Hi-C or phased assembly sequence.
        reads = (args.reads_dir or source / 'fastq' / 'hifi') / f'{sample}.fastq.gz'
        if not reads.is_file():
            raise ValueError(f'Missing published HiFi FASTQ: {reads}; supply --reads-dir if relocated')
        reads = reads.resolve(strict=True)
        rows.append(dict(sample=sample, reads=str(reads)))
    args.out.mkdir(parents=True, exist_ok=True)
    table(args.out / 'reads.tsv', rows, ['sample', 'reads'])
    write_json(args.out / 'scope.json', dict(taxid=str(args.taxid), graph_role='biological_clip',
        gbz=str(gbz), gbz_sha256=sha(gbz), contributors=samples, selected_samples=requested,
        reads_per_sample=args.count, seed=args.seed, read_type='HiFi',
        identity_ledger_sha256=sha(graph / 'pangenome_identity.tsv')))


def fastq(path):
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rt') as handle:
        while True:
            header = handle.readline()
            if not header:
                break
            seq, plus, qual = (handle.readline().rstrip('\r\n') for _ in range(3))
            if not header.startswith('@') or not plus.startswith('+') or not seq or len(seq) != len(qual):
                raise ValueError('Invalid four-line FASTQ record')
            name = header[1:].split()[0]
            if not name or any(c.isspace() for c in seq + qual):
                raise ValueError('Invalid FASTQ name, sequence or quality')
            yield name, seq, qual


def sample_reads(args):
    if args.count < 1:
        raise ValueError('Read count must be positive')
    args.out.mkdir(parents=True, exist_ok=True)
    database = args.out / 'seen.sqlite'
    connection = sqlite3.connect(database)
    connection.execute('create table names (name text primary key)')
    selected, count, bases = [], 0, 0
    try:
        for name, seq, qual in fastq(args.reads):
            connection.execute('insert into names values (?)', (name,))
            rank = int.from_bytes(hashlib.sha256(f'{args.seed}\0{name}'.encode()).digest(), 'big')
            item = (-rank, name, seq, qual)
            if len(selected) < args.count:
                heapq.heappush(selected, item)
            elif item > selected[0]:
                heapq.heapreplace(selected, item)
            count += 1
            bases += len(seq)
        connection.commit()
    finally:
        connection.close()
        database.unlink()
    if count < args.count:
        raise ValueError(f'Only {count} reads available; requested {args.count}')
    selected.sort(key=lambda x: (-x[0], x[1]))
    with open(args.out / 'reads.fastq', 'w') as handle:
        for _, name, seq, qual in selected:
            handle.write(f'@{name}\n{seq}\n+\n{qual}\n')
    table(args.out / 'reads.tsv', [dict(read=name, length=len(seq)) for _, name, seq, _ in selected], ['read', 'length'])
    write_json(args.out / 'sampling.json', dict(sample=args.sample, read_type='HiFi', seed=args.seed,
        method='smallest SHA256(seed NUL read_id), whole-file scan, without replacement',
        source=str(args.reads.resolve()), source_sha256=sha(args.reads), available_reads=count,
        available_bp=bases, sampled_reads=len(selected), sampled_bp=sum(len(x[2]) for x in selected),
        reads_sha256=sha(args.out / 'reads.fastq')))


def measure(args):
    """Linux wait4 measures the command and descendants, with no other active children."""
    command = args.argv[1:] if args.argv[:1] == ['--'] else args.argv
    if not command:
        raise ValueError('No command to measure')
    start = time.monotonic()
    with open(args.stdout, 'wb') as output, open(args.stderr, 'wb') as error:
        child = subprocess.Popen(command, stdout=output, stderr=error)
        _, status, usage = os.wait4(child.pid, 0)
        code = os.waitstatus_to_exitcode(status)
        child.returncode = code
    write_json(args.out, dict(command=command, wall_seconds=time.monotonic() - start,
        cpu_seconds=usage.ru_utime + usage.ru_stime, peak_rss_kib=usage.ru_maxrss,
        exit_code=code, hostname=os.uname().nodename))
    if code:
        raise SystemExit(code if code > 0 else 128 - code)


def union(intervals):
    end, total = -1, 0
    for start, stop in sorted(intervals):
        total += max(0, stop - max(end, start))
        end = max(end, stop)
    return total


def summarize(args):
    args.out.mkdir(parents=True, exist_ok=True)
    with open(args.reads) as handle:
        rows = list(csv.DictReader(handle, delimiter='\t'))
    reads = {r['read']: dict(length=int(r['length']), intervals=[], records=0, primary=0,
        secondary=0, untyped=0, matches=0, blocks=0, mapqs=[]) for r in rows}
    if len(reads) != len(rows) or any(r['length'] <= 0 for r in reads.values()):
        raise ValueError('Invalid or duplicate sampled read ledger')
    with open(args.gaf) as handle:
        for line in handle:
            f = line.rstrip('\n').split('\t')
            # New vg GAF header records; an alignment read named @HD is still a read.
            if len(f) < 12 and line.startswith(('@HD\t', '@RN\t')):
                continue
            if len(f) < 12 or f[0] not in reads:
                raise ValueError('Malformed GAF or unknown read ID')
            r = reads[f[0]]
            length = int(f[1])
            if length != r['length']:
                raise ValueError('GAF query coordinates differ from sampled read')
            if f[5] == '*':
                continue
            start, stop = map(int, f[2:4])
            if not 0 <= start <= stop <= length:
                raise ValueError('Invalid GAF query interval')
            matches, block, mapq = map(int, f[9:12])
            if not 0 <= matches <= block or block <= 0 or stop == start or not 0 <= mapq <= 255:
                raise ValueError('Invalid GAF alignment counts or MAPQ')
            r['intervals'].append((start, stop))
            r['records'] += 1
            tags = {x.split(':', 2)[0]: x.split(':', 2)[-1] for x in f[12:]}
            r[{'P': 'primary', 'S': 'secondary'}.get(tags.get('tp'), 'untyped')] += 1
            r['matches'] += matches
            r['blocks'] += block
            if mapq != 255:
                r['mapqs'].append(mapq)
    details = []
    for name, r in reads.items():
        aligned = union(r['intervals'])
        details.append(dict(read=name, length=r['length'], mapped=int(bool(r['records'])),
            aligned_query_bp=aligned, aligned_query_fraction=aligned / r['length'],
            records=r['records'], primary_records=r['primary'], secondary_records=r['secondary'],
            untyped_records=r['untyped'], record_matches=r['matches'], record_block_bp=r['blocks'],
            record_identity=r['matches'] / r['blocks'] if r['blocks'] else '',
            max_available_mapq=max(r['mapqs']) if r['mapqs'] else ''))
    table(args.out / 'per_read.tsv', details, list(details[0]))
    mapped = sum(x['mapped'] for x in details)
    total_bp = sum(r['length'] for r in reads.values())
    blocks = sum(r['blocks'] for r in reads.values())
    summary = dict(sample=args.sample, mapper=args.mapper, reads=len(reads), sampled_bp=total_bp,
        mapped_reads=mapped, mapped_fraction=mapped / len(reads),
        aligned_query_fraction=sum(x['aligned_query_bp'] for x in details) / total_bp,
        record_weighted_identity=sum(r['matches'] for r in reads.values()) / blocks if blocks else '',
        multi_record_reads=sum(r['records'] > 1 for r in reads.values()),
        untyped_records=sum(r['untyped'] for r in reads.values()),
        reads_without_available_mapq=sum(bool(r['records']) and not r['mapqs'] for r in reads.values()),
        gaf_sha256=sha(args.gaf), reads_ledger_sha256=sha(args.reads))
    table(args.out / 'summary.tsv', [summary], list(summary))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='command', required=True)
    p = sub.add_parser('configure')
    p.add_argument('--source', type=Path, required=True)
    p.add_argument('--taxid', required=True)
    p.add_argument('--samples', default='')
    p.add_argument('--reads-dir', type=Path)
    p.add_argument('--count', type=int, default=10000)
    p.add_argument('--seed', default='373251-mapper-pilot-01')
    p.add_argument('--out', type=Path, required=True)
    p = sub.add_parser('sample')
    p.add_argument('--reads', type=Path, required=True)
    p.add_argument('--sample', required=True)
    p.add_argument('--count', type=int, required=True)
    p.add_argument('--seed', required=True)
    p.add_argument('--out', type=Path, required=True)
    p = sub.add_parser('measure')
    p.add_argument('--stdout', required=True)
    p.add_argument('--stderr', required=True)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('argv', nargs=argparse.REMAINDER)
    p = sub.add_parser('summarize')
    p.add_argument('--reads', type=Path, required=True)
    p.add_argument('--gaf', type=Path, required=True)
    p.add_argument('--sample', required=True)
    p.add_argument('--mapper', choices=['giraffe', 'graphaligner'], required=True)
    p.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    {'configure': configure, 'sample': sample_reads, 'measure': measure, 'summarize': summarize}[args.command](args)


if __name__ == '__main__':
    main()
