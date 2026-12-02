"""Separate native ODGI GFA topology and original paths; reconcile accepted counts."""
import argparse
import gzip
import json
from pathlib import Path
import sys
import yaml


def split(expected,out):
    expected=yaml.safe_load(Path(expected).read_text());out=Path(out);out.mkdir(parents=True,exist_ok=True)
    counts=dict(nodes=0,edges=0,paths=0,steps=0,length=0)
    with (out/'topology.gfa').open('w') as topology,gzip.open(out/'original_paths.gfa.gz','wt',compresslevel=1) as paths:
        for line in sys.stdin:
            f=line.rstrip('\n').split('\t')
            if f[0]=='S':
                if len(f)<3 or f[2]=='*':raise ValueError('Native export must contain explicit node sequences')
                counts['nodes']+=1;counts['length']+=len(f[2]);topology.write(line)
            elif f[0]=='L':counts['edges']+=1;topology.write(line)
            elif f[0]=='H':topology.write(line)
            elif f[0]=='P':
                if len(f)<4:raise ValueError('Malformed native P record')
                counts['paths']+=1;counts['steps']+=0 if f[2]=='*' else f[2].count(',')+1;paths.write(line)
            else:raise ValueError('Unsupported native GFA record: '+f[0])
    for key,value in counts.items():
        if value!=expected[key]:raise ValueError('Native export count differs from accepted ODGI '+key)
    component_nodes=sorted(int(c['component']['nodes']) for c in expected['weakly_connected_components'])
    if len(component_nodes)!=expected['num_weakly_connected_components'] or sum(component_nodes)!=counts['nodes']:
        raise ValueError('Inconsistent accepted component inventory')
    (out/'export_scope.json').write_text(json.dumps(dict(**counts,component_node_counts=component_nodes),indent=2)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--expected',required=True);p.add_argument('--out',required=True)
    split(**vars(p.parse_args()))
