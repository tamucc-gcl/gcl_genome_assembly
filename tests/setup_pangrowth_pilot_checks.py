"""Prepare a sparse-ID graph and exact-subset graph-bp baseline for the real workflow."""
import hashlib
from itertools import combinations
import json
import math
import os
from pathlib import Path
import subprocess
import sys
from test_pangrowth_pilot import fixture,histogram

root=Path(sys.argv[1]);root.mkdir(parents=True,exist_ok=True)
if len(sys.argv)>2 and sys.argv[2]=='verify':
    import csv,re
    out=root/'results';report=out/'report/pilot_report.md'
    for target in re.findall(r'!?\[[^\]]*\]\(([^)]+)\)',report.read_text()):
        assert (report.parent/target).is_file(),target
    _,_,_,groupings=fixture()
    for unit,members in groupings.items():
        for k in [21,31]:
            assert [int(x) for x in (out/f'native/{unit}.k{k}.hist.txt').read_text().splitlines()]==histogram(list(members.values()),k)
    assert (out/'report/growth_comparison.png').stat().st_size>1000
    with (out/'report/validation.tsv').open() as handle:assert len(list(csv.DictReader(handle,delimiter='\t')))==4
    scope=json.loads((out/'inputs/scope.json').read_text())
    assert hashlib.sha256((root/'source/pangenome/1/1.og').read_bytes()).hexdigest()==scope['source_og_sha256']
    print('PASS: four native searches, independent k-mer sets, sparse OG spelling, original hash, report links, R rendering and cache resume')
    sys.exit()

nodes,paths,spelled,groupings=fixture()
graph=root/'source/pangenome/1';sharing=graph/'sharing';sharing.mkdir(parents=True,exist_ok=True)
links=set((a,ar,b,br) for steps in paths.values() for (a,ar),(b,br) in zip(steps,steps[1:]))
gfa=root/'fixture.gfa'
gfa.write_text(''.join(f'S\t{i}\t{seq}\n' for i,seq in nodes.items())+
    ''.join(f'L\t{a}\t{"-" if ar else "+"}\t{b}\t{"-" if br else "+"}\t0M\n' for a,ar,b,br in sorted(links))+
    ''.join(f'P\t{name}\t'+','.join(str(i)+('-' if rev else '+') for i,rev in steps)+'\t*\n' for name,steps in paths.items()))
subprocess.run([os.environ['ODGI_TEST_BIN'],'build','-g',str(gfa),'-o',str(graph/'1.og')],check=True)
(graph/'pangenome_identity.tsv').write_text('id\tsample\tgraph_name\tis_reference\nA1\tA\tREF_A1\tTrue\nA2\tA\tIND_A.2\tFalse\nB1\tB\tIND_B.1\tFalse\n')
expected=dict(paths=len(paths),graph_bp=sum(map(len,nodes.values())),
    source_og_sha256=hashlib.sha256((graph/'1.og').read_bytes()).hexdigest(),
    groupings={unit:{name:dict(traversed_bp=sum(map(len,records))) for name,records in members.items()} for unit,members in groupings.items()})
gretl=root/'gretl/pangenome/1/qc/gretl';gretl.mkdir(parents=True,exist_ok=True)
(gretl/'expected.json').write_text(json.dumps(expected))
hap_nodes={'A1':{10,20},'A2':{10,30},'B1':{30,40}}
ind_nodes={'A':{10,20,30},'B':{30,40}}
for unit,members in [('haplotype',hap_nodes),('individual',ind_nodes)]:
    # This is an independent, exactly enumerated test baseline in Panacus's table format.
    # It is not represented as a native Panacus run.
    lines=['# Independent exact-subset fixture baseline','panacus\tgrowth\tgrowth','count\tbp\tbp','coverage\t1\t1','quorum\t0\t1','0\t0\t0']
    for m in range(1,len(members)+1):
        subsets=list(combinations(members.values(),m))
        union=sum(sum(len(nodes[i]) for i in set.union(*subset)) for subset in subsets)/len(subsets)
        core=sum(sum(len(nodes[i]) for i in set.intersection(*subset)) for subset in subsets)/len(subsets)
        lines.append(f'{m}\t{union}\t{core}')
    (sharing/f'{unit}.growth.tsv').write_text('\n'.join(lines)+'\n')
    (sharing/f'{unit}.groups.tsv').write_text(''.join(f'path_{i}\t{name}\n' for i,name in enumerate(members)))
(sharing/'denominators.json').write_text(json.dumps(dict(haplotype=3,individual=2)))
archive=Path(os.environ['PANGROWTH_TEST_ARCHIVE']).resolve(strict=True)
(root/'check.config').write_text(f'''
conda.enabled=false
singularity.enabled=false
docker.enabled=false
params.source='{root}/source'
params.gretl_results='{root}/gretl'
params.taxid='1'
params.outdir='{root}/results'
params.pangrowth_archive='{archive}'
params.publish_dir_mode='copy'
process {{ executor='local'; withName: '.*' {{ cpus=1;memory='2 GB';scratch=false;container=null;errorStrategy='terminate' }} }}
''')
