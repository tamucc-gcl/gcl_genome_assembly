"""Check immutable source/manifest preparation using a local pinned archive."""
import argparse,json,shutil,sys
from pathlib import Path
repo=Path(__file__).resolve().parents[1];sys.path.insert(0,str(repo/'scripts/comparisons'))
from prepare_swave_pilot import configure
from swave_pilot import table,sha

root=Path(sys.argv[1]);archive=Path(sys.argv[2]);m=json.loads((root/'inputs.json').read_text())
source=root/'config-production';graph=source/'pangenome/1';graph.mkdir(parents=True,exist_ok=True)
rawname='raw.vcf.gz' if m['variants_raw'].endswith('.gz') else 'raw.vcf'
shutil.copyfile(m['variant_gfa'],graph/'graph.gfa');shutil.copyfile(m['variants_raw'],graph/rawname)
if m.get('variants_raw_index'):shutil.copyfile(m['variants_raw_index'],graph/(rawname+'.tbi'))
table(graph/'pangenome_manifest.tsv',[dict(role='variant_gfa',graph='gref_clip',file='graph.gfa'),dict(role='variants_raw',graph='gref_clip',file=rawname)],['role','graph','file'])
table(graph/'pangenome_identity.tsv',m['members'],list(m['members'][0]))
out=root/'config-check';(out/'source').mkdir(parents=True,exist_ok=True);shutil.copyfile(archive,out/'source/swave.tar.gz')
a=argparse.Namespace(source=source,taxid='1',out=out,chromosome='ins',start=0,end=10000,limit=24)
configure(a);data=out/'inputs.json';upstream=next((out/'source').glob('Swave-*'))/'Swave.py'
before=(data.stat().st_mtime_ns,upstream.stat().st_mtime_ns,sha(upstream));configure(a)
assert before==(data.stat().st_mtime_ns,upstream.stat().st_mtime_ns,sha(upstream))
(out/'source/swave.tar.gz').write_bytes(b'corrupt archive fixture')
try:configure(a)
except ValueError as e:assert 'archive SHA-256 mismatch' in str(e)
else:raise AssertionError('Corrupt source should be rejected')
print('PASS: GREF manifest/FASTA identities, pinned source verification, stable timestamps and corrupt-archive rejection')
