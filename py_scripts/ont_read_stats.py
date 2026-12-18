"""One pass over four-line FASTQ. Keep compact metrics and a uniform read sample."""
import argparse
from array import array
from collections import Counter
import csv
import gzip
import json
from pathlib import Path
import random
import re
import sys
import time

import numpy as np

ERROR = np.zeros(256)
ERROR[33:127] = 10.0 ** (-np.arange(94) / 10.0)
ATTRIBUTES = (b"runid", b"flow_cell_id", b"sample_id", b"basecall_model_version_id")
INVALID = re.compile(b"[^ACGTRYSWKMBDHVNUacgtryswkmbdhvnu]")


def read_metrics(stream, destination, sample, capacity, seed):
    # Batch the error-probability calculation rather than looping over bases in Python.
    lengths = array("Q")
    qualities = array("d")
    reservoir = []
    rng = random.Random(seed)
    sources = Counter()
    yields = Counter()
    batch = []
    bases = total = 0
    next_log = 5_000_000_000
    start = time.monotonic()

    def flush():
        buf = np.frombuffer(b"".join(batch), dtype=np.uint8)
        if buf.min() < 33 or buf.max() > 126:
            raise ValueError(f"Invalid Phred+33 character in records {len(qualities)+1}–{len(lengths)}")
        sizes = np.fromiter(map(len, batch), dtype=np.int64)
        offsets = sizes.cumsum() - sizes
        # Full-read mean error probability, Phred scaled. No leading bases excluded.
        scores = -10 * np.log10(np.add.reduceat(ERROR[buf], offsets) / sizes)
        qualities.frombytes(scores.astype(np.float64).tobytes())
        batch.clear()

    for header in iter(stream.readline, b""):
        idx = len(lengths)
        seq = stream.readline().rstrip(b"\r\n")
        plus = stream.readline()
        quality = stream.readline().rstrip(b"\r\n")
        if not header.startswith(b"@") or not header[1:].strip() or not plus.startswith(b"+"):
            raise ValueError(f"Invalid FASTQ header or separator at record {idx+1}")
        if not seq or len(seq) != len(quality) or INVALID.search(seq):
            raise ValueError(f"Invalid sequence or mismatched quality length at record {idx+1}")
        fields = {}
        for token in header.split()[1:]:
            k, sep, v = token.partition(b"=")
            if sep and k in ATTRIBUTES and v:
                fields[k] = v.decode("ascii", "replace")
        key = tuple(fields.get(k, "unknown") for k in ATTRIBUTES)
        sources[key] += 1
        yields[key] += len(seq)
        lengths.append(len(seq))
        batch.append(quality)
        bases += len(seq)
        total += len(seq)
        if bases >= 4_000_000:
            flush()
            bases = 0
        if capacity:
            j = idx if idx < capacity else rng.randrange(idx + 1)
            if j < capacity:
                # No instrument identifiers or comments in the preview FASTQ.
                value = (idx, seq, quality)
                if j == idx:
                    reservoir.append(value)
                else:
                    reservoir[j] = value
        if total >= next_log:
            print(f"{sample}  {idx+1:,} reads  {total/1e9:.1f} Gb  {time.monotonic()-start:.0f}s",
                  file=sys.stderr, flush=True)
            next_log += 5_000_000_000

    if not lengths:
        raise ValueError("Empty ONT FASTQ")
    if batch:
        flush()
    if len(lengths) != len(qualities):
        raise ValueError("Read and quality totals disagree")
    destination.mkdir(exist_ok=True)
    np.savez(destination / "metrics.npz", bp=np.asarray(lengths), q=np.asarray(qualities))
    with (destination / "sources.tsv").open("w", newline="", encoding="utf8") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow([x.decode() for x in ATTRIBUTES] + ["reads", "bases"])
        for key in sorted(sources):
            writer.writerow([*key, sources[key], yields[key]])
    with (destination / "sample.fastq").open("wb") as out:
        for i, seq, quality in sorted(reservoir):
            out.write(b"@read_%d\n%s\n+\n%s\n" % (i+1, seq, quality))
    summary = dict(sample=sample, reads=len(lengths), bases=total, sample_reads=len(reservoir),
                   sampling_seed=seed, elapsed_seconds=round(time.monotonic()-start, 2),
                   python=sys.version.split()[0], numpy=np.__version__)
    (destination / "scan.json").write_text(json.dumps(summary, indent=2)+"\n")
    print(json.dumps(summary), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fastq", type=Path, help="Gzip FASTQ, otherwise uncompressed stdin")
    p.add_argument("--sample", required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--capacity", type=int, default=10000)
    p.add_argument("--seed", type=int, default=1729)
    a = p.parse_args()
    if a.capacity < 0:
        p.error("capacity must be nonnegative")
    with (gzip.open(a.fastq, "rb") if a.fastq else sys.stdin.buffer) as fh:
        read_metrics(fh, a.out, a.sample, a.capacity, a.seed)
