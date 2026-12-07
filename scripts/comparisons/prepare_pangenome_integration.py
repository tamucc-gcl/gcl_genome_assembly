"""Prepare a recorded-settings production resume and explicit optional evidence scopes."""
import argparse
import importlib.util
import json
from pathlib import Path
import re


def write(path,data):
    text=json.dumps(data,indent=2)+'\n';path.parent.mkdir(parents=True,exist_ok=True)
    if not path.exists() or path.read_text()!=text:path.write_text(text)


def load(path,name):
    spec=importlib.util.spec_from_file_location(name,path);module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module);return module


def prepare(a):
    pipeline=Path(__file__).resolve().parents[2];project=a.project.resolve(strict=True);source=a.source.resolve(strict=True)
    out=a.out.resolve()
    if project/'comparisons' not in out.parent.parents or source in out.parents or out.parent==source:
        raise ValueError('Integration outputs must be isolated under comparisons')
    out.mkdir(parents=True,exist_ok=True)
    recorded=json.loads((source/'provenance/run_provenance.json').read_text())['context']['parameters']
    helper=load(pipeline/'scripts/comparisons/prepare_integration_params.py','baseline_params')
    params=helper.prepare(source,pipeline/'nextflow.config',out/'baseline.json')
    # Restore invocation-owned inputs explicitly from the accepted production run.
    for key in ['sample_sheet','hic_readsets','chimera_break','chimera_hifi_bam_manifest']:
        value=recorded.get(key)
        if value:
            path=Path(value);path=path if path.is_absolute() else project/path
            params[key]=str(path.resolve(strict=True))
    if not params.get('sample_sheet'):raise ValueError('Recorded production sample sheet is required')
    if not re.fullmatch(r'[0-9]+',a.taxid):raise ValueError('Numeric taxid required')
    # Prepare source fingerprints once, then use the same verified full cohort for
    # each focal individual. Per-focal queries retain the accepted bounded policy.
    p=load(pipeline/'scripts/comparisons/prepare_private_evidence_pilot.py','private_config')
    with open(source/'pangenome'/a.taxid/'pangenome_identity.tsv') as handle:
        import csv
        samples=sorted({r['sample'] for r in csv.DictReader(handle,delimiter='\t')})
    if not samples:raise ValueError('No audited graph contributors')
    p.prepare(argparse.Namespace(project=project,source=source,out=out/'private',taxid=a.taxid,focal=samples[0],
        trace=None,k=21,window=1000,quota=50,seed='private-evidence-01',require_read_evidence=True))
    original=json.loads((out/'private/private_inputs.json').read_text());private=[]
    for sample in samples:
        manifest=out/'private'/sample/'inputs.json';write(manifest,dict(original,focal=sample));private.append(dict(manifest=str(manifest)))
    s=load(pipeline/'scripts/comparisons/prepare_swave_pilot.py','swave_config')
    s.configure(argparse.Namespace(source=source,taxid=a.taxid,out=out/'swave',whole=True,chromosome=a.chromosome,start=a.start,end=a.end,limit=a.limit))
    configured=json.loads((out/'swave/params.json').read_text())
    optional=dict(private=private,swave=[dict(manifest=configured['swave_inputs'],source=configured['swave_source'])])
    write(out/'optional_inputs.json',optional)
    # This launcher exercises all accepted consumers; ordinary defaults stay optional.
    params.update(outdir=str(out.parent/"results"),run_pangenome=True,pangenome_validate_only=False,run_report=True,
        pangenome_growth=True,pangenome_popstruct=True,pangenome_gretl=True,pangenome_read_qc=True,
        pangenome_private_evidence=True,pangenome_swave=True,pangenome_pangrowth=True,pangenome_pangrowth_ks='21',
        pangenome_optional_inputs=str(out/'optional_inputs.json'))
    reuse=project/'comparisons/read-qc-integration-01/inputs/read_qc_params.json'
    if reuse.is_file():
        handoff=json.loads(reuse.read_text())
        params.update({k:v for k,v in handoff.items() if k.startswith('pangenome_read_qc')})
    write(out/'params.json',params)
    write(out/'scope.json',dict(baseline=str(source),comparison_output=params["outdir"],taxid=a.taxid,private_focals=samples,
        private_policy='Up to 50 1kb windows/class/assembly plus same-sequence core controls; full cohort targets and retained read databases',
        swave=dict(scope='whole_graph'),pangrowth_ks=[21],
        read_qc='Accepted pilot import when handoff is present, otherwise normal sampled mapping',
        cache='Separate comparison session and work directory'))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for key in ['project','source','out']:p.add_argument('--'+key,type=Path,required=True)
    p.add_argument('--taxid',required=True);p.add_argument('--chromosome',default='chr1_1')
    p.add_argument('--start',type=int,default=1000000);p.add_argument('--end',type=int,default=2000000);p.add_argument('--limit',type=int,default=24)
    prepare(p.parse_args())
