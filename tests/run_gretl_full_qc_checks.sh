#!/usr/bin/env bash
# Real-tool whole-graph module, sparse IDs, report publication and cache resume.
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
: "${ODGI_TEST_BIN:?Set native ODGI 0.9.4 executable}"
: "${NEXTFLOW_TEST_JAR:?Set Nextflow 23.10.1 all jar}"
: "${JAVA_TEST_BIN:?Set Java 17 executable}"
root=${GRETL_FULL_TEST_ROOT:-/tmp/gretl-full-qc-checks}
python3 "$repo/tests/setup_gretl_pilot_checks.py" "$root"
mkdir -p "$root/launch";cd "$root/launch"
java_opens=()
for package in java.lang java.io java.nio java.net java.util java.util.concurrent.locks java.util.concurrent.atomic java.nio.file.spi sun.nio.ch sun.nio.fs sun.net.www.protocol.http sun.net.www.protocol.https sun.net.www.protocol.ftp sun.net.www.protocol.file jdk.internal.misc jdk.internal.vm java.util.regex; do
    java_opens+=("--add-opens=java.base/$package=ALL-UNNAMED")
done
export JAVA_TOOL_OPTIONS="${java_opens[*]} --add-exports=java.management/com.sun.jmx.mbeanserver=ALL-UNNAMED --add-opens=java.management/com.sun.jmx.mbeanserver=ALL-UNNAMED"
for pass in first resume; do
    options=();[[ "$pass" != resume ]] || options+=(-resume)
    "$JAVA_TEST_BIN" -jar "$NEXTFLOW_TEST_JAR" -log "$root/$pass.log" run "$repo/scripts/comparisons/gretl_full_qc.nf" \
        -c "$root/check.config" -w "$root/work" -ansi-log false "${options[@]}"
done
[[ $(grep -c 'Cached process >' "$root/resume.log") -eq 4 ]]
python3 - "$root" <<'PY'
import csv,hashlib,json,re,sys,statistics
from pathlib import Path
root=Path(sys.argv[1]);out=root/'results/pangenome/1/qc/gretl';report=out/'gretl_report.md'
for target in re.findall(r'!?\[[^\]]*\]\(([^)]+)\)',report.read_text()):
    assert (out/target).is_file(),target
assert (out/'gretl_heatmap.png').stat().st_size>1000
assert (out/'gretl_groups.png').stat().st_size>1000
with (out/'heatmap_values.tsv').open() as handle:values=list(csv.DictReader(handle,delimiter='\t'))
with (out/'display_values.tsv').open() as handle:display=list(csv.DictReader(handle,delimiter='\t'))
lookup={(r['grouping'],r['unit'],r['metric']):float(r['value']) for r in values}
for r in display:assert float(r['native_value'])==lookup[r['grouping'],r['unit'],r['metric']]
for key in {(r['grouping'],r['metric']) for r in display}:
    selected=[r for r in display if (r['grouping'],r['metric'])==key]
    nums=[float(r['native_value']) for r in selected];spread=statistics.stdev(nums) if len(nums)>1 else 0
    for r in selected:
        expected_value=(float(r['native_value'])-statistics.mean(nums))/spread if spread else 0
        assert abs(float(r['within_group_sd'])-expected_value)<1e-9
expected=json.loads((out/'expected.json').read_text())
assert expected['nodes']==24 and expected['graph_bp']==300
assert len(expected['groupings']['haplotype'])==3 and len(expected['groupings']['individual'])==2
assert hashlib.sha256((root/'source/pangenome/1/1.og').read_bytes()).hexdigest()==expected['source_og_sha256']
assert not list(out.glob('*.gfa'))
with (out/'validation.tsv').open() as handle:checks=list(csv.DictReader(handle,delimiter='\t'))
assert sum(r['status']=='PASS' for r in checks)==2
print('PASS: full graph, audited groups, raw evidence, R heatmap/report links, original identity and four cached tasks')
PY
