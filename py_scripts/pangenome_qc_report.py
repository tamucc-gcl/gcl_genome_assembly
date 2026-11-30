"""Validate native ODGI/MultiQC products and describe their scope without QC scores."""
import argparse
import csv
import json
import math
from pathlib import Path
import yaml


def build(source, provenance, out):
    out=Path(out)
    data=yaml.safe_load(Path(source).read_text())
    required=('length','nodes','edges','paths','num_weakly_connected_components',
              'weakly_connected_components','num_nodes_self_loops',
              'mean_links_length','sum_of_path_node_distances')
    if not isinstance(data,dict) or any(k not in data for k in required):
        raise ValueError('Incomplete ODGI MultiQC schema; use odgi stats -m -l -s -g -d')
    components=[x['component'] for x in data['weakly_connected_components']]
    if len(components)!=data['num_weakly_connected_components']:
        raise ValueError('ODGI component count mismatch')
    if sum(x['nodes'] for x in components)!=data['nodes']:
        raise ValueError('ODGI components do not account for all nodes')
    cyclic=0
    for c in components:
        value=str(c['is_acyclic']).lower()
        if value not in ('yes','no','true','false'):
            raise ValueError('Unrecognized component acyclicity')
        cyclic+=value in ('no','false')
    for k in ('length','nodes','edges','paths'):
        if not isinstance(data[k],int) or data[k]<0:
            raise ValueError('Invalid ODGI count: '+k)
    if not data['nodes'] or not data['paths']:
        raise ValueError('Expected a nonempty path-bearing graph')
    with Path(provenance).open() as f:
        records=list(csv.DictReader(f,delimiter='\t'))
    if len(records)!=1 or records[0]['graph_role']!='CLIP':
        raise ValueError('Expected exactly one explicit CLIP graph identity')
    # Native producer names differ slightly between releases. Retain YAML and
    # let the pinned MultiQC parser expose its structured interpretation.
    mq=out/'multiqc_report_data'
    for name in ('multiqc_odgi_stats.txt','multiqc_bcftools_stats.txt'):
        path=mq/name
        if not path.is_file() or path.stat().st_size==0:
            raise ValueError('MultiQC did not parse a required module: '+name)
        with path.open() as f:parsed=list(csv.DictReader(f,delimiter='\t'))
        if not parsed:raise ValueError('MultiQC module contains no sample rows: '+name)
        if name=='multiqc_odgi_stats.txt':
            if len(parsed)!=1:raise ValueError('Expected one CLIP sample in MultiQC ODGI data')
            for key in ('length','nodes','edges','paths'):
                if float(parsed[0][key])!=data[key]:
                    raise ValueError('MultiQC changed native ODGI metric: '+key)
    if not (out/'multiqc_report.html').is_file():
        raise ValueError('Missing MultiQC HTML')
    numeric={k:data[k] for k in ('length','nodes','edges','paths')}
    numeric.update(components=len(components),cyclic_components=cyclic,
                   self_loops=data['num_nodes_self_loops']['total'])
    for key,value in numeric.items():
        if not isinstance(value,(int,float)) or not math.isfinite(value) or value<0:
            raise ValueError('Invalid metric: '+key)
    out.mkdir(parents=True,exist_ok=True)
    with (out/'graph_qc_summary.tsv').open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(['taxid','graph_role','metric','value'])
        w.writerows((records[0]['taxid'],'CLIP',k,v) for k,v in numeric.items())
    scope=dict(taxid=records[0]['taxid'],graph_role='CLIP',status='completed',
               full_graph='not assessed by this task',degree_distribution='separate node-degree consumer',
               independent_read_mapping='not run by this task',
               layout=records[0]['ordering'],source_sha256=records[0]['sha256'])
    (out/'graph_qc_scope.json').write_text(json.dumps(scope,indent=2)+'\n')
    # Keep the raw native evidence available beside the summary.
    raw=out/Path(source).name
    if raw.absolute()!=Path(source).absolute():raw.write_bytes(Path(source).read_bytes())
    lines=['# Pangenome graph QC','','Scope: **CLIP**, whole graph. These are descriptive measurements, not a pass/fail test of biological correctness.','',
           '[Interactive MultiQC report](multiqc_report.html) · [MultiQC data](multiqc_report_data/) · '
           '[Scope](graph_qc_scope.json) · [Graph identity and ordering](graph_qc_provenance.tsv)','',
           '| Metric | Value |','|---|---:|']
    lines += [f'| {k} | {v:,} |' for k,v in numeric.items()]
    lines += ['',f'[Native ODGI evidence]({raw.name}) · [Summary table](graph_qc_summary.tsv)','',
              'Cycles and self-loops can represent real variation and do not automatically fail QC. '
              'Link lengths and path-node distances describe the recorded 1D node ordering; '
              'they are not physical genomic distances or direct error rates. '
              'The accepted graph was not modified. Any task-local node-ID compaction is recorded in the provenance table.','',
              'The bcftools section describes the GREF VCF export; its record counts are not classified biological SV events. '
              'FULL graph metrics, node-degree distributions and independent read-to-graph QC are not claimed here. '
              'Existing source-retention flags remain in the separate source-accounting report; '
              'these metrics do not replace or clear them.','']
    (out/'graph_qc_report.md').write_text('\n'.join(lines))
    return scope


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--yaml',required=True);p.add_argument('--provenance',required=True);p.add_argument('--out',required=True)
    a=p.parse_args();build(a.yaml,a.provenance,a.out)
