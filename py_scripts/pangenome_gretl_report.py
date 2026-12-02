"""Presentation of retained Gretl evidence; no graph loading or native statistics."""
import argparse
import json
import math
from pathlib import Path
from pangenome_gretl import rows,table


def report(prepared,raw,out):
    prepared=Path(prepared);raw=Path(raw);out=Path(out);out.mkdir(parents=True,exist_ok=True)
    expected=json.loads((prepared/'expected.json').read_text());points=[];checks=[];versions=[]
    for unit,members in expected['groupings'].items():
        graph=rows(raw/f'{unit}.graph.tsv')
        if len(graph)!=1:raise ValueError('Unexpected Gretl graph schema')
        graph=graph[0]
        for field,key in [('Nodes','nodes'),('Edges','edges'),('Paths','paths'),('Graph size [bp]','graph_bp')]:
            if float(graph[field])!=expected[key]:raise ValueError('Native graph count mismatch: '+field)
        native_rows=rows(raw/f'{unit}.paths.tsv')
        if len(native_rows)!=len(members) or {r['Path'] for r in native_rows}!=members.keys():raise ValueError('Gretl grouping mismatch')
        for row in native_rows:
            k=members[row['Path']]
            for field,key in [('Sequence [bp]','traversed_bp'),('Nodes','traversed_nodes'),('Unique nodes [bp]','distinct_bp'),
                ('Unique nodes','distinct_nodes'),('Inverted nodes [bp]','reverse_bp')]:
                if float(row[field])!=k[key]:raise ValueError('Native grouped count mismatch: '+row['Path']+' '+field)
            for field,value in [('Unique nodes [bp] (normalized)',k['distinct_bp']/k['traversed_bp']),
                ('Inverted nodes [bp] (normalized)',k['reverse_bp']/k['traversed_bp'])]:
                if not math.isclose(float(row[field]),value,abs_tol=1e-10):raise ValueError('Native normalized value mismatch: '+field)
            for field,label,scale in [('Sequence [bp]','Traversed sequence (Mb)',1e6),('Unique nodes [bp]','Distinct sequence (Mb)',1e6),
                ('Nodes','Node traversals',1),('Unique nodes [bp] (normalized)','Distinct/traversed fraction',1),
                ('Inverted nodes [bp] (normalized)','Reverse-oriented bp fraction',1)]:
                points.append(dict(grouping=unit,unit=row['Path'],metric=label,value=float(row[field])/scale,
                    display_scale='native fraction' if 'fraction' in label else 'divided by grouping maximum'))
        checks.append(dict(grouping=unit,measurement='Graph/group displayed counts and ratios',status='PASS',native='',reference=''))
        actual=float(graph['Node degree (total)']);correct=2*expected['edges']/expected['nodes']
        checks.append(dict(grouping=unit,measurement='Graph mean degree (raw only)',status='PASS' if math.isclose(actual,correct,abs_tol=1e-12) else 'Known denominator discrepancy; excluded',native=actual,reference=correct))
        runtime=json.loads((raw/f'{unit}.runtime.json').read_text())
        versions.append(dict(process='PANGENOME_GRETL_STATS',tool='gretl',version=runtime['version'].removeprefix('gretl ')))
    for p in points:
        maximum=max(r['value'] for r in points if (r['grouping'],r['metric'])==(p['grouping'],p['metric']))
        p['heatmap_value']=p['value'] if p['display_scale']=='native fraction' else p['value']/maximum if maximum else 0
    table(out/'heatmap_values.tsv',points,['grouping','unit','metric','value','display_scale','heatmap_value'])
    table(out/'validation.tsv',checks,['grouping','measurement','status','native','reference'])
    table(out/'gretl_versions.tsv',versions,['process','tool','version'])
    (out/'gretl_report.md').write_text('# Gretl group comparisons\n\n![Actual group measurements](gretl_groups.png)\n\n'
        '[Group comparison PDF](gretl_groups.pdf) · [Native values](heatmap_values.tsv) · [Validation](validation.tsv) · '
        '[Whole-graph scope and expected counts](expected.json) · [Audited path identities](path_identity.tsv)\n\n'
        'Full accepted CLIP graph, separately grouped by haplotype and individual. The graph reference follows the same biological identity ledger. '
        'Gretl computes the measurements; the renderer selects nonduplicate validated fields. No clustering or pass/fail quality score is implied. '
        'Start with the labelled comparisons in actual units; panel axis ranges differ. Repeated traversal is 100 × (1 − distinct bp / traversed bp). '
        'Compare haplotypes with haplotypes and individuals with individuals.\n\n'
        '| Measurement | How to read it | Follow-up when unexpected |\n|---|---|---|\n'
        '| Distinct graph sequence | Graph bp visited by the group, deduplicated within that group; not private sequence | Compare source retention and chromosome sharing before inferring missing input sequence |\n'
        '| Repeated traversal | Revisited graph bp, including shared homologous sequence in individuals | Inspect haplotype values and retained paths; not an inferred copy-number measurement |\n'
        '| Reverse-oriented sequence | Traversed bp on reverse-oriented graph nodes | Compare strand/path conventions; not an inversion or error call by itself |\n\n'
        '## Relative differences across validated fields\n\n![Labelled Gretl comparisons](gretl_heatmap.png)\n\n'
        '[Heatmap PDF](gretl_heatmap.pdf) · [Display values and within-group deviations](display_values.tsv)\n\n'
        'Colour shows (value − group mean) / sample standard deviation, separately for each metric and grouping; constant columns are neutral. '
        'Cell labels retain actual Mb, millions of traversals or percentages. Colour can emphasize tiny differences: use actual values to assess magnitude. '
        'This is not a quality score or threshold. Original max-scaled columns remain in heatmap_values.tsv for compatibility but no longer drive colours.\n\n'
        'Distinct sequence is deduplicated within a group, not private sequence. Individual groups combine both included haplotypes, '
        'so shared homologous sequence lowers their distinct/traversed ratio without implying an assembly error. '
        'Reverse orientation follows graph strand conventions and is not a validated inversion call. '
        'Node-ID jumps, duplicate normalized depth columns, and the known graph mean-degree denominator issue are excluded from the heatmap; native raw values are retained.\n\n'
        'Raw outputs: [haplotype graph](haplotype.graph.tsv), [haplotype groups](haplotype.paths.tsv), '
        '[individual graph](individual.graph.tsv), [individual groups](individual.paths.tsv). '
        'Runtime and binary identity: [haplotype](haplotype.runtime.json), [individual](individual.runtime.json).\n',encoding='utf-8')


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--prepared",required=True);p.add_argument("--raw",required=True);p.add_argument("--out",required=True)
    report(**vars(p.parse_args()))
