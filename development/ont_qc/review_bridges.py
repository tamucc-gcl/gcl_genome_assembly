"""Review local graph evidence without editing or selecting GetOrganelle sequences."""
import csv
import json
import re
import shutil
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

from organelle_bridges import TARGETS, FLANK, K, canonical, flip, rc, read_graph, unique_kmers

SRC = Path('support')
OUT = Path('review')


def read(name):
    with (SRC / name).open() as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def write(name, fields, rows):
    with (OUT / name).open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fields.split(), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def flank_check(graph, unique):
    """Determine whether ANY available graph context can meet the exact flank filter."""
    seq, ov = graph
    incoming = defaultdict(list)
    for u, v in ov:
        incoming[v].append(u)

    @lru_cache(None)
    def check(a, b):
        todo = [(a, seq[a][:len(seq[a])-ov[a, b]][-FLANK:])]
        seen = set()
        reason = 'short context'
        while todo:
            u, context = todo.pop()
            if (u, context) in seen:
                continue
            seen.add((u, context))
            if len(context) == FLANK:
                reason = 'no unique anchor'
                for i in range(FLANK-K+1):
                    word = context[i:i+K]
                    if min(word, rc(word)) in unique:
                        return 'possible'
            else:
                for v in incoming[u]:
                    prefix = seq[v][:len(seq[v])-ov[v, u]]
                    todo.append((v, (prefix+context)[-FLANK:]))
        return reason
    return check


def assess(walk, check, n):
    left, right = check(*walk[:2]), check(*flip(walk[-2:]))
    possible = left == right == 'possible'
    if n and not possible:
        raise ValueError(f'Observed support inconsistent with graph context for {walk}')
    return dict(left_context=left, right_context=right,
                status='Supported' if n else 'Zero' if possible else 'Unassessable')


def annotate(graphs, routes, direct):
    unique = unique_kmers(graphs)
    nodes, edges = [], []
    for tag, graph in graphs.items():
        seq, ov = graph
        check = flank_check(graph, unique)
        proxy = defaultdict(int)
        for row in routes:
            if row['target'] != tag:
                continue
            w = tuple(row['walk'].split(','))
            n = int(row['spanning_reads'])
            row.update(assess(w, check, n))
            if len(w) == 3:
                # Display both flanks relative to the forward strand of the central node.
                a, b, c = w if w[1].endswith('+') else flip(w)
                row.update(central=b[:-1], bp=len(seq[b]), left=a, right=c)
                for link in (w[:2], w[1:]):
                    key = canonical(link)
                    proxy[key] = max(proxy[key], n)
        degree = Counter()
        for w in sorted(ov):
            if canonical(w) != w:
                continue
            key = ','.join(w)
            n = direct[tag, key] if direct is not None else proxy[w]
            degree.update(x[:-1] for x in w)
            context = assess(w, check, n) if direct is not None else dict(status='Supported' if n else 'No triplet')
            edges.append(dict(target=tag, walk=key, source=w[0][:-1], dest=w[1][:-1],
                              reads=n, max_triplet_reads=proxy[w], measure='link' if direct is not None else 'strongest triplet', **context))
        for u in sorted(seq):
            if u.endswith('+'):
                nodes.append(dict(target=tag, node=u[:-1], bp=len(seq[u]), degree=degree[u[:-1]]))
    write('nodes.tsv', 'target node bp degree', nodes)
    write('edges.tsv', 'target walk source dest reads max_triplet_reads measure left_context right_context status', edges)


def state(ids, rows):
    tested = [r for r in ids if rows[r]['status'] != 'Unassessable']
    observed = sum(rows[r]['status'] == 'Supported' for r in tested)
    status = ('Absent' if not ids else 'Unassessable' if not tested else 'All' if observed == len(tested)
              else 'Partial' if observed else 'Zero')
    return dict(status=status, tested=len(tested), observed=observed, unassessable=len(ids)-len(tested))


def configuration_name(i):
    return (configuration_name(i//26-1) if i >= 26 else '') + chr(65+i%26)


def compare(tag, routes, candidates, out):
    rows = {r['route_id']:r for r in routes
            if r['target'] == tag and r['segments'] == '3' and r['type'] == 'variable'}
    files = defaultdict(list)
    for row in candidates:
        if row['target'] == tag and row['segments'] == '3':
            sig = tuple(sorted(filter(None, row['variable_routes'].split(','))))
            files[sig].append(row['candidate'])
    size = sum(map(len, files.values()))
    if {i for sig in files for i in sig} != set(rows):
        raise ValueError('Candidate membership disagrees with route table')
    for i, row in rows.items():
        if int(row['candidate_files']) != sum(len(names) for sig,names in files.items() if i in sig):
            raise ValueError('Inconsistent candidate count for '+i)
    # Sort by the number of unobserved assessable routes, never by unassessable routes.
    def order(sig):
        stats = state(sig, rows)
        return (stats['tested']-stats['observed'], sig)
    # Keep file group identifiers stable across read subsets. Only display order uses counts.
    groups = {sig: tag[0].upper()+str(i).zfill(3) for i,sig in enumerate(sorted(files),1)}
    for sig in sorted(files,key=order):
        group = groups[sig]
        for f in files[sig]:
            out['compatibility'].append(dict(target=tag, candidate=f, group=group, routes=','.join(sig),
                                             **state(sig, rows)))
    for k in (1, 2, 5):
        observed = {i for i,r in rows.items() if int(r['spanning_reads']) >= k}
        tested = {i for i,r in rows.items() if r['status'] != 'Unassessable'}
        out['sensitivity'].append(dict(target=tag, minimum_reads=k, files=size, observed_routes=len(observed),
            assessable_routes=len(tested),
            all_assessable_observed=sum(len(fs) for sig,fs in files.items()
                                        if tested.intersection(sig) and not (tested.intersection(sig)-observed)),
            contains_all_observed=sum(len(fs) for sig,fs in files.items() if observed and observed.issubset(sig))))
    for central in sorted({r['central'] for r in rows.values()}):
        local = {i for i,r in rows.items() if r['central']==central}
        configs = {sig:tuple(sorted(local.intersection(sig))) for sig in files}
        labels = {s:configuration_name(i) for i,s in enumerate(sorted(set(configs.values())))}
        for ids, label in labels.items():
            counts = [rows[i]['spanning_reads'] if rows[i]['status']!='Unassessable' else 'NA' for i in ids]
            for i in ids:
                rows[i].setdefault('configuration', []).append(label)
            out['configurations'].append(dict(target=tag, central=central, configuration=label,
                files=sum(len(files[sig]) for sig,s in configs.items() if s==ids),
                routes=','.join(ids), reads=','.join(counts), **state(ids,rows)))
        for sig in sorted(files,key=order):
            group = groups[sig]
            ids = configs[sig]
            out['heatmap'].append(dict(target=tag, group=group, files=len(files[sig]), central=central,
                                       configuration=labels[ids], **state(ids, rows)))
    for r in rows.values():
        r['configuration'] = '/'.join(r['configuration'])
    return size, len(groups)


def main():
    OUT.mkdir(exist_ok=True)
    graphs = {tag:read_graph(Path('go_embplant_'+tag),tag) for tag in TARGETS}
    routes, candidates = read('routes.tsv'), read('candidates.tsv')
    direct = None
    if (SRC/'edge_counts.tsv').exists():
        direct = {(r['target'],r['walk']):int(r['spanning_reads']) for r in read('edge_counts.tsv')}
    annotate(graphs, routes, direct)
    out = defaultdict(list)
    sizes = {tag:compare(tag, routes, candidates, out) for tag in TARGETS}
    write('routes.tsv', 'target segments route_id walk type candidate_files spanning_reads left_context '
          'right_context status central bp left right configuration', routes)
    stats = ' status tested observed unassessable'
    write('configurations.tsv', 'target central configuration files routes reads'+stats, out['configurations'])
    write('compatibility.tsv', 'target candidate group routes'+stats, out['compatibility'])
    write('heatmap.tsv', 'target group files central configuration'+stats, out['heatmap'])
    write('sensitivity.tsv', 'target minimum_reads files observed_routes assessable_routes '
          'all_assessable_observed contains_all_observed', out['sensitivity'])
    for f in ['candidates.tsv','resolution.tsv','shared.tsv','qc.json','align.log']:
        shutil.copyfile(SRC/f,OUT/f)
    log = (SRC/'align.log').read_text()
    n,bp = map(int,re.search(r'Input reads:\s*(\d+)\s*\((\d+)bp\)',log).groups())
    scope = 'Full ONT input' if direct is not None else 'ONT subset'
    if (SRC/'sampling.json').exists():
        sample = json.loads((SRC/'sampling.json').read_text())
        if direct is None and (n,bp)==tuple(sample['validation'][x] for x in ('reads','bp')):
            scope = f"{sample['selection']['validation_per_10000']/100:g}% ONT sample"
    label = f'{scope}  |  {n:,} reads  |  {bp/1e9:.2f} Gb'
    (OUT/'scope.txt').write_text(label+'\n')
    markdown(label, sizes, out, routes, direct is not None)


def markdown(label, sizes, out, routes, direct):
    lines = ['# Long-read support for organelle assemblies','',label,'',
             '| Graph | Files | Local groups | Supported / assessable routes | Unassessable | Distinct spanning reads |',
             '|---|---:|---:|---:|---:|---:|']
    levels = read('resolution.tsv')
    for tag,name in TARGETS.items():
        files,groups = sizes[tag]
        r = next(r for r in levels if r['target']==tag and r['segments']=='3')
        s = next(s for s in out['sensitivity'] if s['target']==tag and s['minimum_reads']==1)
        lines.append(f"| {name} | {files} | {groups} | {s['observed_routes']} / {s['assessable_routes']} | "
                     f"{int(r['variable_routes'])-s['assessable_routes']} | {int(r['distinct_reads']):,} |")
    lines += ['', 'Each local group contains files with identical sets of variable three-segment routes. '
              'A route joins two flanks through a central segment. Support for separate routes cannot establish '
              'that they occur together on one molecule. All candidate files are retained.', '',
              '## Graph connections', '', '![Graph connections](graph.png)', '',
              ('Each link count requires one alignment through the overlap and both flanks. '
               'For links with no direct count, parentheses show the strongest observed three-segment route through the link. '
               'Two supported links can come from different reads.' if direct else
               'This sample records three-segment routes only. Each link shows the strongest single triplet '
               'using that link. Direct link counts are unavailable.'), '',
              '[Graph PDF](graph.pdf) · [Segments](nodes.tsv) · [Oriented links](edges.tsv)', '',
              '## Repeat configurations','', '![Spanning reads](repeats.png)', '',
              'Letters label alternative sets of routes within each central segment. Signs show flank orientation '
              'relative to the forward central segment. Counts are distinct read IDs per route. A read may '
              'support several routes. Zero means a qualifying flank is possible on both sides but no read '
              'passed. NA means the context is too short or lacks a unique anchor even with error-free reads.', '',
              '| Graph | Central segment | Configurations and reads per route | Local evidence |',
              '|---|---|---|---|']
    groups = defaultdict(list)
    for row in out['configurations']:
        groups[row['target'],row['central']].append(row)
    for (tag,central),configs in groups.items():
        complete = [r['configuration'] for r in configs if r['status']=='All']
        note = ('Multiple configurations match' if len(complete)>1 else f"{complete[0]} matches" if complete else
                'Unassessable' if not any(r['tested'] for r in configs) else 'No complete match')
        detail = ' / '.join(f"{r['configuration']} ({r['reads'] or 'absent'})" for r in configs)
        lines.append(f'| {TARGETS[tag]} | {central} | {detail} | {note} |')
    lines += ['', 'A match requires at least one read for each assessable route and at least one assessable route. '
              'Multiple matches leave alternatives open. A single read is weak evidence.', '']
    for r in read('shared.tsv'):
        lines += [f"Route {r['mt_route_id']} in {r['mt_files']} mitochondrial files exactly matches "
                  f"{int(r['exact_bp']):,} bp of plastid sequence. Reads restricted to that shared span "
                  'cannot identify its source.', '']
    lines += ['[Configuration PDF](repeats.pdf) · [Configurations](configurations.tsv) · [All routes](routes.tsv) · '
              '[Shared sequence](shared.tsv)', '', '## Candidate compatibility', '',
              '![Candidate groups](compatibility.png)', '',
              'Each row gives a local group and its file count. Each cell shows the configuration at one repeat. '
              'Colour indicates how many assessable routes in that configuration have a spanning read. '
              'Unassessable routes are excluded from the denominator.', '',
              '| Graph | Minimum reads per route | Routes reaching minimum | Files meeting minimum on every assessable route | Files containing every observed route |',
              '|---|---:|---:|---:|---:|']
    for r in out['sensitivity']:
        lines.append(f"| {TARGETS[r['target']]} | {r['minimum_reads']} | {r['observed_routes']} | "
                     f"{r['all_assessable_observed']} | {r['contains_all_observed'] if r['observed_routes'] else 'NA'} |")
    lines += ['', 'The first file count asks whether the reads cover each file’s own assessable variable routes. '
              'The second asks whether a single file includes all observed alternatives at that threshold. '
              'These cutoffs illustrate sensitivity. They do not select an assembly.', '',
              '[Matrix PDF](compatibility.pdf) · [File lookup](compatibility.tsv) · [Matrix data](heatmap.tsv) · '
              '[Threshold counts](sensitivity.tsv)', '', '## Longer connections', '',
              '| Graph | Segments | Variable routes observed / total | Distinct spanning reads |',
              '|---|---:|---:|---:|']
    for r in levels:
        if r['segments']!='3':
            lines.append(f"| {TARGETS[r['target']]} | {r['segments']} | {r['observed_variable_routes']} / "
                         f"{r['variable_routes']} | {r['distinct_reads']} |")
    outside = sum(r['type']=='outside_candidates' and r['segments']=='3' for r in routes)
    lines += ['', f'{outside} observed three-segment routes occur outside the candidate sets. '
              'Longer paths require more sequence in a single alignment. Low depth or short reads can leave '
              'a genuine route unobserved.', '',
              'GraphAligner aligned ONT reads to both graphs together. Each counted alignment spans the complete '
              f'internal path with {FLANK} bp on either side, an exact {K}-mer unique among the two graphs’ '
              'segment sequences in each flank, mapping quality 20–254 and no insertion or deletion of 50 bp '
              'or longer across that span. Nuclear sequence was not included in the uniqueness check.', '',
              '[All path lengths](resolution.tsv) · [File memberships](candidates.tsv) · '
              '[Alignment counts](qc.json) · [Alignment log](align.log)', '']
    (OUT/'report.md').write_text('\n'.join(lines),encoding='utf-8')


if __name__ == '__main__':
    main()
