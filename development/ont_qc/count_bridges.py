"""Count full-read graph evidence and verify the alignment covered the specified input."""
import json
import re
import shutil
from pathlib import Path
from organelle_bridges import TARGETS, OUT, read_graph, score, report, unique_kmers, canonical, table


def verify(log, sampling):
    matches = re.findall(r'Input reads:\s*(\d+)\s*\((\d+)bp\)', log)
    if len(matches) != 1:
        raise ValueError("Missing GraphAligner input totals")
    totals = tuple(sum(int(sampling[key][field]) for key in ('correction','validation','unused'))
                   for field in ('reads','bp'))
    if tuple(map(int, matches[0])) != totals:
        raise ValueError(f"Expected full ONT reads and bases {totals}, got {matches[0]}")
    return totals


def main():
    log = Path('align.log').read_text()
    reads, bp = verify(log, json.loads(Path('sampling.json').read_text()))
    graphs = {tag: read_graph(Path('go_embplant_'+tag),tag) for tag in TARGETS}
    evidence, qc = score(graphs, unique_kmers(graphs), edges=True, gaf='reads.gaf.gz')
    aligned = re.search(r'Reads with an alignment:\s*(\d+)', log)
    count = re.search(r'Alignments:\s*(\d+)', log)
    if not aligned or not count or int(count[1]) != qc['alignments']:
        raise ValueError('Alignment log and GAF count disagree')
    qc.update(input_reads=reads, input_bp=bp, aligned_reads=int(aligned[1]))
    report(graphs,evidence,qc)
    table('edge_counts.tsv','target walk spanning_reads',
          ([t,','.join(w),len(evidence[t].get(w,()))] for t,(_,ov) in graphs.items()
           for w in sorted(ov) if canonical(w)==w))
    shutil.copyfile('align.log',OUT/'align.log')


if __name__ == '__main__':
    main()
