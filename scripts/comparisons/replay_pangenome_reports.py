"""Re-render accepted graph measurements in a fresh comparison task only."""
import argparse
import csv
import json
import re
import shlex
import shutil
import subprocess
import sys
from pathlib import Path


def rows(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def stage_sources(task):
    """Read literal Nextflow staging declarations without running the wrapper."""
    runner = task/'.command.run'
    if not runner.is_file():
        return {}
    body = re.search(r'^nxf_stage\(\)\s*\{\s*\n(.*?)^\}', runner.read_text(), re.M|re.S)
    if not body:
        return {}
    sources = {}
    for line in body[1].replace('\\\n',' ').splitlines():
        # Nested stageAs destinations get a mkdir prefix on the same line.
        if re.match(r'^\s*mkdir\s+-p\s',line):
            line = line.partition('&&')[2]
        if not re.match(r'^\s*(?:ln|cp)\s',line):
            continue
        args = shlex.split(line,comments=True)
        if len(args)<3 or not all(re.fullmatch(r'-[-a-zA-Z]+',v) for v in args[1:-2]):
            continue
        source,dest = map(Path,args[-2:])
        if source.is_absolute() and not dest.is_absolute() and '..' not in dest.parts:
            sources.setdefault(dest,set()).add(source)
    return sources


def main_spec(task):
    # On scratch-backed tasks the staged script may be the only retained spec.
    script = (task/'.command.sh').read_text()
    payload = script.split("<<'REPORT_SPEC'", 1)[1].split('\nREPORT_SPEC', 1)[0].strip()
    spec = json.loads(payload)

    sources = stage_sources(task)
    missing = []
    recovered = []

    def absolute(value):
        if isinstance(value, list):
            return [absolute(v) for v in value]
        path = task/value
        if path.is_file():
            return str(path.absolute())
        options = sources.get(Path(value),set())
        if len(options)==1:
            original = next(iter(options))
            if original.is_file():
                recovered.append(value)
                return str(original)
        missing.append(f"{value} -> {', '.join(map(str,sorted(options))) or 'no staging declaration'}")
        return value

    for key in ('eligibility','name_maps','paintings','qc','decisions','verifications','versions'):
        spec[key] = absolute(spec[key])
    if missing:
        raise ValueError('Missing or ambiguous retained report inputs in '+str(task)+':\n'+'\n'.join(missing))
    print(f'Resolved {len(recovered)} scratch inputs from the original Nextflow staging paths',flush=True)
    return spec


def overlay(src, dest, skip=()):
    # Link only into gaps, after ALL renderers have finished writing.
    for child in src.iterdir():
        target = dest/child.name
        if target in skip or target.is_symlink():
            continue
        if not target.exists():
            target.symlink_to(child.absolute(), target_is_directory=child.is_dir())
        elif target.is_dir() and child.is_dir():
            overlay(child, target, skip)


def draw(script, *args):
    print('Rendering',script,flush=True)
    subprocess.run(['Rscript',str(Path(script+'.R').absolute()),*args], check=True)


def panels(graph, out):
    out.mkdir(parents=True)
    comp = graph/'comparison'
    draw('pangenome_comparison_plots',comp/'haplotype_similarity.tsv',comp/'pangenome_identity.tsv',out/'comparison')
    draw('pangenome_qc_extensions',graph/'sharing/variability',out/'sharing/variability','variability')
    reads = graph/'qc/reads'
    dest = out/'qc/reads'
    dest.mkdir(parents=True)
    for name in ['cases','index','read_qc_status.tsv','read_qc_scope.json']:
        (dest/name).symlink_to(reads/name)
    draw('pangenome_read_qc',dest)
    if rows(dest/'read_qc_cohort.tsv') != rows(reads/'read_qc_cohort.tsv'):
        raise ValueError('Read QC measurements changed')
    growth = graph/'pangrowth'
    target = out/'pangrowth/report'
    subprocess.run([sys.executable,'pangrowth_pilot.py','report','--directory',growth/'inputs',
                    '--raw',growth/'native','--panacus',growth/'panacus','--ks','21','--out',target],check=True)
    draw('pangrowth',target)
    private = graph/'private'
    output = out/'private'
    members = rows(graph/'pangenome_identity.tsv')
    for sample in sorted({r['sample'] for r in members}):
        if not re.fullmatch(r'[A-Za-z0-9_.-]+', sample) or sample in ('.','..'):
            raise ValueError('Invalid sample identifier')
        source = private/sample
        scope = json.loads((source/'private_scope.json').read_text())
        if scope['focal'] != sample or scope['haplotypes'] != len(members):
            raise ValueError('Private scope mismatch for '+sample)
        manifest = Path.cwd()/(sample+'.replay.json')
        focal = output/sample
        focal.mkdir(parents=True)
        manifest.write_text(json.dumps(dict(focal=sample,targets=members,reads=rows(source/'read_availability.tsv'),
                                           seed=scope['seed'],quota=scope['quota_per_assembly_class'],window=scope['window_bp'])))
        subprocess.run([sys.executable,Path('pangenome_private_report.py').absolute(),'--manifest',manifest,
                        '--windows',source/'windows','--out',focal],cwd=source/'native',check=True)
        for name in ('assembly_evidence.tsv','read_kmer_evidence.tsv'):
            if (source/name).read_bytes() != (focal/name).read_bytes():
                raise ValueError('Changed private measurements: '+sample+'/'+name)
    shutil.copyfile(private/'private_evidence_report.md',output/'private_evidence_report.md')
    draw('pangenome_private_cohort',output)


def replay(project,taxid,task,prepared):
    sys.path.insert(0,str(Path.cwd()))
    from pangenome_optional import validate_swave
    from swave_summary import summarize
    baseline = project/'genome_assembly'
    sub = Path('pangenome')/taxid
    graph = baseline/sub
    prior = project/'comparisons'/f'swave-whole-{taxid}-01'
    calls = prior/'results'/sub/'variants/swave'
    spec = main_spec(task)
    if not all(spec['run'].get(k) for k in ('swave_enabled','private_enabled','pangrowth_enabled')):
        raise ValueError('Expected the accepted optional-analysis report specification')
    manifest = prior/'inputs/inputs.json'
    files = {r['role']:graph/r['file'] for r in rows(graph/'pangenome_manifest.tsv') if r['graph']=='gref_clip'}
    validate_swave(manifest,files['variant_gfa'],files['variants_raw'],graph/'pangenome_identity.tsv',taxid)
    root = Path('results').absolute()
    root.mkdir()
    out = root/sub
    panels(graph,out)
    sv = out/'variants/swave'
    sv.mkdir(parents=True)
    summarize(calls,prepared,sv)
    draw('swave_summary',sv)
    old = (calls/'swave_pilot_report.md').read_text()
    tail = old.split('\n\n',2)[2]
    tail = re.sub(r'^(Call types .+|!\[.*\]\(native_calls.png\))\n','',tail,flags=re.M)
    (sv/'swave_pilot_report.md').write_text((sv/'sv_summary.md').read_text()+'\n## Reference and site accounting\n\n'+tail)
    for entry in spec['artifacts']:
        if entry['type']=='contamination' and entry['id']!='overview':
            entry['content']=(baseline/entry['path']).parent.joinpath('report/cohort_summary.tsv').read_text()
        if entry['path'].endswith('/swave_pilot_report.md'):
            entry['unassessed']=len(list(rows(calls/'unassessed_sites.tsv')))
        if not entry['path'].startswith(str(sub)+'/'):
            continue
        path = root/entry['path']
        if path.is_file() and 'content' in entry:
            entry['content'] = path.read_text()
        elif path.name in ('source_sequences.tsv','graph_qc_summary.tsv','sharing_summary.tsv'):
            if (baseline/entry['path']).read_text().strip() != entry['content'].strip():
                raise ValueError('Saved report and current graph differ: '+path.name)
    # Older main-report inputs predate the separate read-QC measurement channel.
    read_path = str(sub/'qc/reads/read_qc_cohort.tsv')
    if not any(e['path']==read_path for e in spec['artifacts']):
        spec['artifacts'].append(dict(type='pangenome_measurements',id=taxid,path=read_path,
                                      note='',content=(root/read_path).read_text()))
    spec_path = Path('replay.json').absolute()
    spec_path.write_text(json.dumps(spec))
    subprocess.run(['Rscript',Path('generate_main_report.R').absolute(),spec_path],cwd=root,check=True)
    hub = (root/'reports/main'/f'pangenome_{taxid}.md').read_text()
    main = (root/'assembly_report.md').read_text()
    for name in ['sv_density.png','haplotype_pcoa.png','Matching HiFi bases','## Needs attention','review_matrix.tsv','needs_attention.tsv']:
        if name not in main:
            raise ValueError('Missing assembly highlight: '+name)
    for name in ['All source sequences','cohort_support.png','read_qc_bases.png','growth_variability.png',
                 'sv_density.png','sv_lengths.png','haplotype_comparison.png','growth_comparison.png',
                 'component_chromosome.png','gretl_groups.png','Matching HiFi bases']:
        if name not in hub:
            raise ValueError('Missing graph report item: '+name)
    if not (root/'reports/main'/f'source_status_{taxid}.tsv').is_file():
        raise ValueError('Missing source accounting')
    overlay(calls,sv)
    overlay(baseline,root,(sv,root/'reports/main',root/'report_validation.json',root/'report_validation.md'))
    subprocess.run([sys.executable,'validate_report.py','--root',root],check=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('project',type=Path)
    parser.add_argument('taxid')
    parser.add_argument('task',type=Path)
    parser.add_argument('prepared',type=Path)
    a=parser.parse_args()
    if not a.taxid.isdigit() or (a.project/'comparisons').resolve() not in Path.cwd().resolve().parents:
        raise ValueError('Expected a comparisons work directory and numeric taxid')
    replay(a.project,a.taxid,a.task,a.prepared)
